#!/usr/bin/env -S uv run --quiet --script
# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "pyarrow"]
# ///
"""Apply the rule in README.md to the searches run.py wrote."""

from __future__ import annotations

import json
import math
import sys
from itertools import pairwise
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

MINIMUM_PSMS = 5000
EDGES = (100, 300, 500, 800, 1200, 1700)


def accepted(weight: np.ndarray, decoy: np.ndarray, last: np.ndarray) -> int:
    """Targets with q = min (decoys + 1) / targets <= 1%, each PSM counted `weight` times.

    PSMs are in descending score order; `last` marks the end of each group of tied scores.
    """
    targets = np.cumsum(np.where(decoy, 0, weight))
    passing = last & (np.cumsum(np.where(decoy, weight, 0)) + 1 <= 0.01 * targets)
    return int(targets[np.flatnonzero(passing)[-1]]) if passing.any() else 0


def paired_interval(linear: dict, calibrated: dict, replicates: int, seed: int) -> list[float]:
    """95% interval of calibrated minus linear PSMs, resampling the spectra both searches share."""
    spectra = {key: i for i, key in enumerate(sorted(set(linear["scannr"]) | set(calibrated["scannr"])))}
    arms = []
    for table in (linear, calibrated):
        score = np.asarray(table["sage_discriminant_score"], dtype=float)
        order = np.argsort(-score, kind="stable")
        score = score[order]
        arms.append((np.array([spectra[key] for key in table["scannr"]])[order],
                     np.asarray(table["is_decoy"], dtype=bool)[order], np.append(score[1:] != score[:-1], True)))
    rng = np.random.default_rng(seed)
    differences = []
    for _ in range(replicates):
        weight = np.bincount(rng.integers(0, len(spectra), len(spectra)), minlength=len(spectra))
        low, high = (accepted(weight[index], decoy, last) for index, decoy, last in arms)
        differences.append(high - low)
    return [float(value) for value in np.percentile(differences, [2.5, 97.5])]


def is_loss(linear: int, calibrated: int, interval: list[float]) -> bool:
    return calibrated < 0.98 * linear or (calibrated < 0.995 * linear and interval[1] < 0)


def psm_rule(cells: dict[str, dict[int, tuple[int, int, list[float]]]], windows: list[int]) -> dict:
    """`cells[run][window] = (linear, calibrated, interval)` PSMs. Conditions 1 and 2."""
    deciding = [run for run, cell in cells.items() if cell[20][0] >= MINIMUM_PSMS]
    losses = [(run, w) for run in deciding for w in windows if is_loss(*cells[run][w])]
    means = {w: math.exp(sum(math.log(cells[run][w][1] / cells[run][w][0]) for run in deciding) / len(deciding))
             for w in windows}
    return {"deciding": deciding, "losses": losses, "geometric_mean_ratio": means,
            "condition_1": not losses, "condition_2": all(mean > 1 for mean in means.values())}


def species_of(proteins: str) -> str | None:
    """HUMAN, YEAST or ECOLI if every protein is of that one species."""
    found = {protein.split("_", 1)[0] for protein in proteins.split(";")}
    return found.pop() if len(found) == 1 else None


def complete(rows: list[dict], files: list[str]) -> dict[tuple, list[float]]:
    """Precursors at 1% q-value quantified in every file: key -> intensities in `files` order."""
    values: dict[tuple, dict[str, float]] = {}
    for row in rows:
        species = species_of(row["proteins"])
        if row["is_decoy"] or row["q_value"] > 0.01 or species is None or not (row["intensity"] or 0) > 0:
            continue
        values.setdefault((species, row["peptide"], row["charge"]), {})[row["filename"]] = row["intensity"]
    return {key: [value[file] for file in files] for key, value in values.items() if len(value) == len(files)}


def quantification(precursors: dict[tuple, list[float]], n_a: int, expected: dict[str, float]) -> dict:
    keys = [key for key in precursors if key[0] in expected]
    table = np.log2(np.array([precursors[key] for key in keys]))
    species = np.array([key[0] for key in keys])
    table -= np.median(table[species == "HUMAN"], axis=0)
    linear = 2.0 ** table
    a, b = linear[:, :n_a], linear[:, n_a:]
    ratio = np.log2(b.mean(axis=1) / a.mean(axis=1))
    errors = {name: float(np.median(np.abs(ratio[species == name] - want))) for name, want in expected.items()}
    cvs = np.concatenate([part.std(axis=1, ddof=1) / part.mean(axis=1) for part in (a, b)])
    return {"precursors": len(keys), "ratio_error": float(np.mean(list(errors.values()))),
            "ratio_error_by_species": errors, "cv": float(np.median(cvs)),
            "median_log2_ratio": {name: float(np.median(ratio[species == name])) for name in expected}}


def rank_one(folder: Path) -> dict:
    table = pq.read_table(folder / "search/results.sage.parquet",
                          columns=["psm_id", "scannr", "rank", "spectrum_q", "peptide_q", "is_decoy", "peptide",
                                   "sage_discriminant_score"]).to_pydict()
    keep = [i for i, rank in enumerate(table["rank"]) if rank == 1]
    return {name: [values[i] for i in keep] for name, values in table.items()}


def identification(folder: Path, psms: dict) -> dict:
    keep = [i for i in range(len(psms["psm_id"]))
            if psms["rank"][i] == 1 and psms["spectrum_q"][i] <= 0.01 and not psms["is_decoy"][i]]
    peptides = {p for p, r, q, d in zip(psms["peptide"], psms["rank"], psms["peptide_q"], psms["is_decoy"])
                if r == 1 and q <= 0.01 and not d}
    fragments = pq.read_table(folder / "search/matched_fragments.sage.parquet",
                              columns=["psm_id", "fragment_mz_experimental", "fragment_mz_calculated"])
    chosen = np.isin(fragments["psm_id"].to_numpy(), [psms["psm_id"][i] for i in keep])
    mz = fragments["fragment_mz_experimental"].to_numpy()[chosen].astype(float)
    error = (mz / fragments["fragment_mz_calculated"].to_numpy()[chosen] - 1) * 1e6
    median = float(np.median(error))
    bands = {f"{lo}-{hi}": round(float(np.median(error[(mz >= lo) & (mz < hi)])), 2)
             for lo, hi in pairwise(EDGES) if ((mz >= lo) & (mz < hi)).any()}
    return {"psms": len(keep), "peptides": len(peptides), "fragment_error_median_ppm": round(median, 2),
            "fragment_error_mad_ppm": round(float(np.median(np.abs(error - median))), 2),
            "fragment_error_median_by_mz": bands}


def check_receipts(folders: list[Path]) -> None:
    receipts = [json.loads((folder / "receipt.json").read_text()) for folder in folders]
    for key in ("sage_sha256", "runs_sha256"):
        if len({receipt[key] for receipt in receipts}) != 1:
            raise SystemExit(f"the searches do not share one {key}")


def main() -> None:
    out = Path(sys.argv[1])
    runs = json.loads((Path(__file__).resolve().parent / "runs.json").read_text())
    windows, result, folders = runs["fragment_ppm"], {"identification": {}, "quantification": {}}, []
    cells: dict[str, dict[int, tuple[int, int, list[float]]]] = {}
    for run in runs["identification"] + [r for r in runs["spare"] if (out / f"{r['name']}-linear-20").exists()]:
        rows = {}
        for window in windows:
            pair = [out / f"{run['name']}-{scale}-{window}" for scale in runs["scales"]]
            folders += pair
            tables = [rank_one(folder) for folder in pair]
            rows[window] = {scale: identification(folder, table)
                            for scale, folder, table in zip(runs["scales"], pair, tables)}
            rows[window]["difference_95ci"] = paired_interval(*tables, **runs["bootstrap"])
        result["identification"][run["name"]] = {"model": run["model"], "mode": run["mode"], "windows": rows}
        cells[run["name"]] = {w: (rows[w]["linear"]["psms"], rows[w]["calibrated"]["psms"],
                                  rows[w]["difference_95ci"]) for w in windows}
    result["rule"] = psm_rule(cells, windows)
    passed = True
    for name, data in runs["quantification"].items():
        files = data["A"] + data["B"]
        pair = [out / f"{name}-{scale}-20" for scale in runs["scales"]]
        folders += pair
        found = {scale: complete(pq.read_table(folder / "search/lfq.parquet").to_pylist(), files)
                 for scale, folder in zip(runs["scales"], pair)}
        common = found["linear"].keys() & found["calibrated"].keys()
        if not common:  # no ratio or CV to compare: the rule cannot be met on this set
            result["quantification"][name] = {scale: {"complete_precursors": len(values)}
                                              for scale, values in found.items()} | {"pass": None}
            passed = False
            continue
        expected = data["expected_log2_b_over_a"]
        rows = {scale: quantification({k: v for k, v in values.items() if k in common}, len(data["A"]), expected)
                | {"complete_precursors": len(values)} for scale, values in found.items()}
        linear, calibrated = rows["linear"], rows["calibrated"]
        rows["pass"] = (calibrated["ratio_error"] <= 1.02 * linear["ratio_error"]
                        and calibrated["cv"] <= 1.02 * linear["cv"]
                        and calibrated["complete_precursors"] >= 0.995 * linear["complete_precursors"])
        passed &= rows["pass"]
        result["quantification"][name] = rows
    result["rule"]["condition_3"] = passed
    check_receipts(folders)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
