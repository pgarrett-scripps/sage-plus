#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "pyarrow"]
# ///
"""Compare the peak picker arms of each dataset at 1% FDR."""

from __future__ import annotations

import argparse
import json
import re
from pathlib import Path

import numpy as np
from run import load_protocol

HERE = Path(__file__).resolve().parent


def spectra(path: Path) -> dict[str, tuple[float, int, bool]]:
    """MS2 spectra of an mzML file: id -> (selected ion m/z, peaks, centroided)."""
    result, spectrum, peaks, mz, centroid = {}, None, 0, 0.0, False
    with path.open(encoding="utf-8", errors="replace") as handle:
        for line in handle:
            if "<spectrum " in line:
                spectrum = re.search(r'\bid="([^"]*)"', line)[1]
                peaks = int(re.search(r'defaultArrayLength="(\d+)"', line)[1])
                mz, centroid = 0.0, False
            elif spectrum is None:
                continue
            elif "MS:1000127" in line:
                centroid = True
            elif "MS:1000744" in line and not mz:
                mz = float(re.search(r'value="([^"]*)"', line)[1])
            elif "</spectrum>" in line:
                if spectrum in result:
                    raise ValueError(f"{path}: duplicate spectrum id {spectrum}")
                result[spectrum] = (mz, peaks, centroid)
                spectrum = None
    return result


def check_same_spectra(baseline: dict, other: dict, tolerance: float = 1e-4) -> None:
    """The arms must differ in peaks only, never in which spectra or precursors were searched."""
    if not baseline:
        raise ValueError("no MS2 spectra in the baseline arm")
    if baseline.keys() != other.keys():
        raise ValueError(f"arms hold different spectra: {len(baseline)} and {len(other)}, "
                         f"{len(baseline.keys() & other.keys())} shared")
    moved = [key for key in baseline if abs(baseline[key][0] - other[key][0]) > tolerance]
    if moved:
        raise ValueError(f"{len(moved)} spectra have different precursor m/z, for example {moved[0]}")


def accepted(score: np.ndarray, decoy: np.ndarray, threshold: float) -> int:
    """Targets passing q = min (decoys + 1) / targets <= threshold, with tied scores as one group."""
    if not len(score):
        return 0
    order = np.argsort(-score, kind="stable")
    score, decoy = score[order], decoy[order]
    last = np.append(score[1:] != score[:-1], True)
    targets = np.cumsum(~decoy)
    passing = last & (np.cumsum(decoy) + 1 <= threshold * targets)
    return int(targets[np.flatnonzero(passing)[-1]]) if passing.any() else 0


class Arm:
    """Rank-1 PSMs of one search, addressed by spectrum so that arms can be resampled together."""

    def __init__(self, table: dict, index: dict[tuple, int]):
        self.spectrum = np.array([index[key] for key in zip(table["filename"], table["scannr"])], dtype=np.int64)
        self.score = np.asarray(table["sage_discriminant_score"], dtype=np.float64)
        self.decoy = np.asarray(table["is_decoy"], dtype=bool)
        _, self.peptide = np.unique(np.asarray(table["peptide"], dtype=str), return_inverse=True)

    def counts(self, weight: np.ndarray, threshold: float) -> tuple[int, int]:
        copies = weight[self.spectrum]
        rows = np.repeat(np.arange(len(copies)), copies)
        psms = accepted(self.score[rows], self.decoy[rows], threshold)
        kept = np.flatnonzero(copies)
        kept = kept[np.argsort(-self.score[kept], kind="stable")]
        best = kept[np.unique(self.peptide[kept], return_index=True)[1]]
        return psms, accepted(self.score[best], self.decoy[best], threshold)


def paired_bootstrap(baseline: Arm, other: Arm, spectra_count: int, threshold: float,
                     replicates: int, seed: int) -> dict:
    """95% intervals for other minus baseline, resampling MS2 spectra and re-estimating FDR each time."""
    rng = np.random.default_rng(seed)
    differences = np.empty((replicates, 2))
    for replicate in range(replicates):
        weight = np.bincount(rng.integers(0, spectra_count, spectra_count), minlength=spectra_count)
        differences[replicate] = np.subtract(other.counts(weight, threshold), baseline.counts(weight, threshold))
    low, high = np.percentile(differences, [2.5, 97.5], axis=0)
    return {"psms": [float(low[0]), float(high[0])], "peptides": [float(low[1]), float(high[1])]}


def read_table(path: Path, columns: list[str]) -> dict:
    from pyarrow import parquet
    return parquet.read_table(path, columns=columns).to_pydict()


def rank_one(search: Path) -> dict:
    table = read_table(search / "results.sage.parquet", [
        "psm_id", "filename", "scannr", "rank", "peptide", "is_decoy", "sage_discriminant_score",
        "spectrum_q", "peptide_q", "matched_peaks"])
    keep = [i for i, rank in enumerate(table["rank"]) if rank == 1]
    return {name: [values[i] for i in keep] for name, values in table.items()}


def summarize_arm(directory: Path, table: dict, peaks: list[int], threshold: float) -> dict:
    target = ~np.asarray(table["is_decoy"], dtype=bool)
    passing = target & (np.asarray(table["spectrum_q"]) <= threshold)
    peptides = {p for p, t, q in zip(table["peptide"], target, table["peptide_q"]) if t and q <= threshold}
    ids = np.asarray(table["psm_id"])[passing]
    fragments = read_table(directory / "search" / "matched_fragments.sage.parquet",
                           ["psm_id", "fragment_mz_experimental", "fragment_mz_calculated"])
    keep = np.isin(np.asarray(fragments["psm_id"]), ids)
    observed = np.asarray(fragments["fragment_mz_experimental"])[keep]
    expected = np.asarray(fragments["fragment_mz_calculated"])[keep]
    error = (observed - expected) / expected * 1e6
    center = float(np.median(error)) if len(error) else None
    return {
        "psms": int(passing.sum()), "peptides": len(peptides), "ms2_spectra": len(peaks),
        "median_peaks_per_spectrum": float(np.median(peaks)),
        "median_matched_fragments": float(np.median(np.asarray(table["matched_peaks"])[passing])) if passing.any() else None,
        "fragment_error_median_ppm": center,
        "fragment_error_mad_ppm": float(np.median(np.abs(error - center))) if len(error) else None,
    }


def summarize_dataset(root: Path, name: str, protocol: dict) -> dict:
    baseline, threshold = protocol["baseline"], protocol["fdr"]
    names = [arm for arm in protocol["arms"] if (root / name / arm / "receipt.json").is_file()]
    if baseline not in names:
        raise ValueError(f"{name}: the baseline arm {baseline} has not run")
    receipts, found, tables = {}, {}, {}
    for arm in names:
        directory = root / name / arm
        receipts[arm] = json.loads((directory / "receipt.json").read_text())
        found[arm] = {(path.name, key): value for path in sorted((directory / "mzml").glob("*.mzML"))
                      for key, value in spectra(path).items()}
        profile = sum(not value[2] for value in found[arm].values())
        if profile:
            raise ValueError(f"{name}/{arm}: {profile} spectra are still profile")
        check_same_spectra(found[baseline], found[arm])
        tables[arm] = rank_one(directory / "search")
        if not tables[arm]["psm_id"]:
            raise ValueError(f"{name}/{arm}: the search wrote no PSMs")
    if len({(r["sage_sha256"], r["fasta_sha256"]) for r in receipts.values()}) != 1:
        raise ValueError(f"{name}: arms were searched with different Sage binaries or databases")

    index = {key: i for i, key in enumerate(sorted(found[baseline]))}
    arms = {arm: Arm(tables[arm], index) for arm in names}
    result = {"role": protocol["datasets"][name]["role"], "arms": {}}
    for arm in names:
        row = summarize_arm(root / name / arm, tables[arm], [v[1] for v in found[arm].values()], threshold)
        if arm != baseline:
            row["difference_95ci"] = paired_bootstrap(
                arms[baseline], arms[arm], len(index), threshold, **protocol["bootstrap"])
        result["arms"][arm] = row
    return result


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("datasets", nargs="*")
    parser.add_argument("--protocol", type=Path, default=HERE / "protocol.json")
    args = parser.parse_args()
    protocol = load_protocol(args.protocol)
    names = args.datasets or [d for d in protocol["datasets"] if (args.root / d).is_dir()]
    print(json.dumps({name: summarize_dataset(args.root, name, protocol) for name in names}, indent=2))


if __name__ == "__main__":
    main()
