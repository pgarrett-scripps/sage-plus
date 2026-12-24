#!/usr/bin/env -S uv run --script
# /// script
# requires-python = ">=3.10"
# dependencies = ["numpy", "pyarrow"]
# ///
"""Round 2: compare the picker arms of each dataset with its comparators, as PROTOCOL.md fixes.

For every arm: PSMs and peptides at 1% FDR (second search), entrapment FDP, fragment error, peaks per
spectrum. For every arm against each comparator of its family: the paired difference, its bootstrap
standard error over MS2 spectra stratified by file, the Bonferroni interval of the protocol, and a
plain 95% interval for reference arms. LFQ ratio error where the dataset has known ratios.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "peak_picking"))
sys.path.insert(0, str(HERE))
from summarize import Arm, check_same_spectra

from run_v2 import ENTRAPMENT_PREFIX, load


def read(path: Path, columns: list[str]) -> dict:
    from pyarrow import parquet
    return parquet.read_table(path, columns=columns).to_pydict()


def rank_one(search: Path) -> dict:
    table = read(search / "results.sage.parquet", [
        "psm_id", "filename", "scannr", "rank", "peptide", "proteins", "is_decoy",
        "sage_discriminant_score", "spectrum_q", "peptide_q"])
    keep = [i for i, rank in enumerate(table["rank"]) if rank == 1]
    return {name: [values[i] for i in keep] for name, values in table.items()}


def entrapment_only(proteins: str) -> bool:
    return all(ENTRAPMENT_PREFIX in p for p in proteins.split(";"))


def entrapment_ratio(fasta: Path) -> float:
    """r: entrapment over sample target proteins in the database (proteins approximate peptides)."""
    entrap = sample = 0
    with fasta.open() as handle:
        for line in handle:
            if line.startswith(">"):
                if ENTRAPMENT_PREFIX in line:
                    entrap += 1
                else:
                    sample += 1
    return entrap / sample


def fragment_error(search: Path, ids: np.ndarray) -> np.ndarray:
    f = read(search / "matched_fragments.sage.parquet",
             ["psm_id", "fragment_mz_experimental", "fragment_mz_calculated"])
    keep = np.isin(np.asarray(f["psm_id"]), ids)
    obs = np.asarray(f["fragment_mz_experimental"])[keep]
    exp = np.asarray(f["fragment_mz_calculated"])[keep]
    return (obs - exp) / exp * 1e6


def lfq_error(search: Path, files: list[str], expected: dict[str, float]) -> float | None:
    """Mean over species of the median |log2(A/B) - expected| of proteins seen in both conditions."""
    path = search / "lfq.parquet"
    if not path.is_file():
        return None
    t = read(path, None)
    species = {"human": "_HUMAN", "yeast": "_YEAST", "ecoli": "_ECOLI"}
    names = list(t)
    a_cols = [c for c in names if "Condition_A" in c]
    b_cols = [c for c in names if "Condition_B" in c]
    prot_col = "proteins" if "proteins" in t else names[0]
    if not a_cols or not b_cols:
        return None
    sums: dict[str, list[float]] = {}
    for i, prot in enumerate(t[prot_col]):
        a = sum(t[c][i] or 0.0 for c in a_cols)
        b = sum(t[c][i] or 0.0 for c in b_cols)
        sums.setdefault(prot, [0.0, 0.0])
        sums[prot][0] += a
        sums[prot][1] += b
    errors = []
    for name, tag in species.items():
        dev = [abs(np.log2(a / b) - expected[name]) for prot, (a, b) in sums.items()
               if tag in prot and ENTRAPMENT_PREFIX not in prot and a > 0 and b > 0]
        if dev:
            errors.append(float(np.median(dev)))
    return float(np.mean(errors)) if errors else None


def bootstrap_se(base: Arm, other: Arm, files: np.ndarray, threshold: float, replicates: int,
                 seed: int) -> tuple[float, float]:
    """SE of (PSMs, peptides) differences, resampling spectra within each file."""
    rng = np.random.default_rng(seed)
    groups = [np.flatnonzero(files == f) for f in np.unique(files)]
    n = len(files)
    diffs = np.empty((replicates, 2))
    for r in range(replicates):
        weight = np.zeros(n, dtype=np.int64)
        for g in groups:
            weight += np.bincount(g[rng.integers(0, len(g), len(g))], minlength=n)
        diffs[r] = np.subtract(other.counts(weight, threshold), base.counts(weight, threshold))
    return float(diffs[:, 0].std(ddof=1)), float(diffs[:, 1].std(ddof=1))


def summarize_dataset(root: Path, name: str, protocol: dict, replicates: int | None) -> dict:
    data = protocol["datasets"][name]
    threshold = protocol["fdr"]
    comparators = protocol["comparators"][data["family"]]
    z = protocol["multiplicity"]["z"]
    boot = protocol["bootstrap"]
    reps = replicates or boot["replicates"]
    names = [a for a in protocol["arms"] if (root / name / a / "receipt.json").is_file()]
    found, tables, rows, receipts = {}, {}, {}, {}
    for arm in names:
        d = root / name / arm
        receipts[arm] = json.loads((d / "receipt.json").read_text())
        files = json.loads((d / "spectra.json").read_text())
        found[arm] = {(f, k): v for f, s in files.items() for k, v in s.items()}
        tables[arm] = rank_one(d / "search")
    present = [c for c in comparators if c in names]
    if not present:
        raise ValueError(f"{name}: no comparator has run")
    ref = found[present[0]]
    for arm in names:
        check_same_spectra(ref, found[arm])
    if len({(r["sage_sha256"], r["fasta_sha256"]) for r in receipts.values()}) != 1:
        raise ValueError(f"{name}: arms were searched with different Sage binaries or databases")
    fasta = Path(json.loads((root / name / present[0] / "search.json").read_text())["database"]["fasta"])
    r = entrapment_ratio(fasta)
    keys = sorted(ref)
    index = {k: i for i, k in enumerate(keys)}
    file_of = np.array([k[0] for k in keys])
    arms = {a: Arm(tables[a], index) for a in names}
    for arm in names:
        t = tables[arm]
        target = ~np.asarray(t["is_decoy"], dtype=bool)
        passing = target & (np.asarray(t["spectrum_q"]) <= threshold)
        ent = np.array([entrapment_only(p) for p in t["proteins"]])
        n_e = int((passing & ent).sum())
        n_t = int((passing & ~ent).sum())
        peptides = {p for p, tt, q in zip(t["peptide"], target, t["peptide_q"]) if tt and q <= threshold}
        err = fragment_error(root / name / arm / "search", np.asarray(t["psm_id"])[passing])
        med = float(np.median(err)) if len(err) else None
        peaks = [v[1] for v in found[arm].values()]
        row = {
            "psms": int(passing.sum()), "peptides": len(peptides),
            "entrapment_psms": n_e, "entrapment_fdp": n_e * (1 + 1 / r) / max(1, n_t + n_e),
            "fragment_ppm_second_pass": receipts[arm]["tolerances"]["second"]["fragment_ppm"],
            "fragment_error_median_ppm": med,
            "fragment_error_mad_ppm": float(np.median(np.abs(err - med))) if len(err) else None,
            "median_peaks_per_ms2": float(np.median(peaks)),
        }
        if "lfq" in data:
            row["lfq_ratio_error"] = lfq_error(root / name / arm / "search", data["files"],
                                               data["lfq"]["expected_log2_A_over_B"])
        row["versus"] = {}
        for comp in present:
            if comp == arm:
                continue
            se_psm, se_pep = bootstrap_se(arms[comp], arms[arm], file_of, threshold, reps, boot["seed"])
            row["versus"][comp] = {"se_psms": se_psm, "se_peptides": se_pep}
        rows[arm] = row
    # differences after all rows exist
    for arm, row in rows.items():
        role = protocol["arms"][arm].get("role")
        k = 1.96 if role == "reference" else z
        for comp, v in row["versus"].items():
            for what in ("psms", "peptides"):
                d = row[what] - rows[comp][what]
                se = v[f"se_{what}"]
                v[f"difference_{what}"] = d
                v[f"interval_{what}"] = [d - k * se, d + k * se]
                v[f"difference_{what}_fraction"] = d / rows[comp][what] if rows[comp][what] else None
            v["interval_kind"] = "95% plain" if k == 1.96 else f"Bonferroni one-sided, z={z}"
    return {"role": data["role"], "family": data["family"], "entrapment_r": r, "arms": rows}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("datasets", nargs="*")
    parser.add_argument("--replicates", type=int, help="fewer bootstrap replicates for a quick look")
    parser.add_argument("--protocol", type=Path, default=HERE / "protocol.json")
    parser.add_argument("--datasets-file", type=Path, default=HERE / "datasets.json")
    args = parser.parse_args()
    protocol = load(args.protocol, args.datasets_file)
    names = args.datasets or [d for d in protocol["datasets"] if (args.root / d).is_dir()]
    print(json.dumps({n: summarize_dataset(args.root, n, protocol, args.replicates) for n in names}, indent=2))


if __name__ == "__main__":
    main()
