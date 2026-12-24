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
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

ENTRAPMENT = "ARATH"
MINIMUM_COMPLETE = 1000  # below this in `fixed` a set does not decide
MINIMUM_GAINED = 200  # rule 4 applies from this many gained precursors
MINIMUM_PER_SPECIES = 20  # gained precursors of a species that enter their ratio error
USABLE = 0.50  # rule 5: highest share of false transfers in `fixed`
PSM_COLUMNS = ["filename", "scannr", "rank", "peptide", "charge", "sage_discriminant_score", "spectrum_q", "peptide_q"]


def species_of(proteins: str) -> str | None:
    """The entry-name suffix (HUMAN, YEAST, ECOLI, ARATH) if every protein has the same one."""
    found = {protein.rsplit("_", 1)[-1] for protein in proteins.split(";")}
    return found.pop() if len(found) == 1 else None


def load(folder: Path) -> list[dict]:
    """Target rows at 1% precursor q-value with an intensity: the documented filter of lfq.parquet."""
    names = ["peptide", "charge", "proteins", "is_decoy", "q_value", "filename", "intensity", "ms2_confirmed",
             "extraction_q_value"]
    table = pq.read_table(folder / "search/lfq.parquet", columns=names)
    keep = pc.and_(pc.and_(pc.invert(table["is_decoy"]), pc.less_equal(table["q_value"], 0.01)),
                   pc.greater(table["intensity"], 0))
    rows = table.filter(pc.fill_null(keep, False)).to_pylist()
    for row in rows:
        row["key"] = (species_of(row["proteins"]), row["peptide"], row["charge"])
    return rows


def complete(rows: list[dict], files: list[str], species: list[str]) -> dict[tuple, list[float]]:
    """Precursors of one species quantified in every file: key -> intensities in `files` order."""
    values: dict[tuple, dict[str, float]] = {}
    for row in rows:
        if row["key"][0] in species:
            values.setdefault(row["key"], {})[row["filename"]] = row["intensity"]
    return {key: [found[file] for file in files] for key, found in values.items() if all(f in found for f in files)}


def quantification(precursors: dict, keys: list[tuple], n_a: int, expected: dict[str, float],
                   reference: list[tuple] | None = None, minimum: int = 1) -> dict:
    """Ratio error and CV of `keys`, each file normalized to the human median of `reference` (default: `keys`)."""
    human = [key for key in (reference or keys) if key[0] == "HUMAN"]
    center = np.median(np.log2([precursors[key] for key in human]), axis=0)
    linear = 2.0 ** (np.log2([precursors[key] for key in keys]) - center)
    species = np.array([key[0] for key in keys])
    a, b = linear[:, :n_a], linear[:, n_a:]
    groups = [part for part in (a, b) if part.shape[1] > 1]
    result = {"precursors": len(keys),
              "cv": float(np.median(np.concatenate([g.std(axis=1, ddof=1) / g.mean(axis=1) for g in groups])))}
    if expected:
        ratio = np.log2(b.mean(axis=1) / a.mean(axis=1))
        by = {s: ratio[species == s] for s in expected if (species == s).sum() >= minimum}
        errors = {s: float(np.median(np.abs(values - expected[s]))) for s, values in by.items()}
        result |= {"ratio_error": float(np.mean(list(errors.values()))) if errors else None,
                   "ratio_error_by_species": errors, "median_log2_ratio": {s: float(np.median(v)) for s, v in by.items()}}
    return result


def resample(rng: np.random.Generator, n: int, replicates: int) -> np.ndarray:
    """Bootstrap weights of `n` peptides, one row per replicate."""
    return np.stack([np.bincount(rng.integers(0, n, n), minlength=n) for _ in range(replicates)])


def difference_interval(fixed: set, arm: set, bootstrap: dict) -> list[float]:
    """95% interval of the number in `arm` minus the number in `fixed`, resampling peptides."""
    units = sorted({key[1] for key in fixed | arm})
    index = {unit: i for i, unit in enumerate(units)}
    change = np.zeros(len(units))
    for keys, sign in ((arm, 1), (fixed, -1)):
        for key in keys:
            change[index[key[1]]] += sign
    weights = resample(np.random.default_rng(bootstrap["seed"]), len(units), bootstrap["replicates"])
    return [float(value) for value in np.percentile(weights @ change, [2.5, 97.5])]


def transfers(rows: list[dict], ecoli: str) -> dict[str, dict[tuple, bool]]:
    """Human and yeast precursors, and whether each gets an intensity without a PSM in the E. coli run.

    `q_value` counts every such row, `extraction_q_value` only those at 1% extraction q-value.
    """
    absent = {row["key"] for row in rows if row["key"][0] in ("HUMAN", "YEAST")}
    there = [row for row in rows if row["key"] in absent and row["filename"] == ecoli and not row["ms2_confirmed"]]
    found = {"q_value": {row["key"] for row in there},
             "extraction_q_value": {row["key"] for row in there if (row["extraction_q_value"] or 0) <= 0.01
                                    and row["extraction_q_value"] is not None}}
    return {name: {key: key in hit for key in absent} for name, hit in found.items()}


def share(found: dict[tuple, bool]) -> float:
    return sum(found.values()) / len(found) if found else 0.0


def share_interval(fixed: dict, arm: dict, bootstrap: dict) -> list[float]:
    """95% interval of the arm's share minus the fixed share, resampling peptides."""
    units = sorted({key[1] for key in fixed.keys() | arm.keys()})
    index = {unit: i for i, unit in enumerate(units)}
    counts = np.zeros((4, len(units)))
    for row, found in ((0, fixed), (2, arm)):
        for key, hit in found.items():
            counts[row, index[key[1]]] += hit
            counts[row + 1, index[key[1]]] += 1
    total = resample(np.random.default_rng(bootstrap["seed"]), len(units), bootstrap["replicates"]) @ counts.T
    return [float(value) for value in np.percentile(total[:, 2] / total[:, 3] - total[:, 0] / total[:, 1], [2.5, 97.5])]


def entrapment(rows: list[dict]) -> float:
    keys = {row["key"] for row in rows}
    return sum(key[0] == ENTRAPMENT for key in keys) / len(keys)


def psms(folder: Path) -> pa.Table:
    table = pq.read_table(folder / "search/results.sage.parquet", columns=PSM_COLUMNS)
    return table.sort_by([(name, "ascending") for name in PSM_COLUMNS]).combine_chunks()


def is_loss(fixed: int, arm: int, interval: list[float]) -> bool:
    return arm < 0.98 * fixed or (arm < 0.995 * fixed and interval[1] < 0)


def transfer_limit(fixed: float) -> float:
    """Largest allowed rise of the share: 0.5 points, or a tenth of the fixed share, never above 1 point."""
    return min(max(0.005, 0.1 * fixed), 0.01)


def compare(data: dict, fixed: list[dict], arm: list[dict], bootstrap: dict) -> dict:
    """Every measure of one arm on one set, and which of rules 1, 3, 4, 5 and 6 it meets."""
    files, n_a = data["A"] + data["B"], len(data["A"])
    expected = data["expected_log2_b_over_a"]
    base, new = (complete(rows, files, data["species"]) for rows in (fixed, arm))
    interval = difference_interval(set(base), set(new), bootstrap)
    result = {"complete": [len(base), len(new)], "difference_95ci": interval}
    checks = {"1": not is_loss(len(base), len(new), interval)}
    common, gained = sorted(base.keys() & new.keys()), sorted(new.keys() - base.keys())
    if common:
        pair = [quantification(values, common, n_a, expected) for values in (base, new)]
        result["common"] = pair
        checks["3"] = all(pair[1][name] <= 1.02 * pair[0][name] for name in ("ratio_error", "cv") if name in pair[0])
    if gained and expected:
        result["gained"] = quantification(new, gained, n_a, expected, sorted(new), MINIMUM_PER_SPECIES)
        if len(gained) >= MINIMUM_GAINED and base:
            limit = 1.5 * quantification(base, sorted(base), n_a, expected)["ratio_error"]
            error = result["gained"]["ratio_error"]
            result["gained"]["limit"] = limit
            checks["4"] = error is not None and error <= limit
    if data["ecoli"]:
        old, now = (transfers(rows, data["ecoli"][0]) for rows in (fixed, arm))
        result["false_transfers"] = {name: {"share": [share(old[name]), share(now[name])],
                                            "difference_95ci": share_interval(old[name], now[name], bootstrap)}
                                     for name in old}
        decides = next((name for name in ("q_value", "extraction_q_value") if share(old[name]) <= USABLE), None)
        result["false_transfers"]["decided_by"] = decides
        if decides:
            before, after = result["false_transfers"][decides]["share"]
            checks["5"] = after - before <= transfer_limit(before)
    foreign = [entrapment(rows) for rows in (fixed, arm)]
    result["entrapment"] = foreign
    checks["6"] = foreign[1] <= max(0.01, foreign[0])
    return result | {"checks": checks}


def verdict(runs: dict, sets: dict[str, dict], arm: str) -> dict:
    """Rules 1 to 6 over the deciding sets; `sets[name]` is compare()'s result, or None for a failed search."""
    deciding = [name for name in runs["deciding"] if name in sets]
    failed = [name for name in deciding if sets[name][arm] is None]
    cells = {name: sets[name][arm] for name in deciding if name not in failed}
    ratio = {name: cell["complete"][1] / cell["complete"][0] for name, cell in cells.items()
             if cell["complete"][0] >= MINIMUM_COMPLETE}
    counted = [name for name in cells if name in ratio]
    usable = [name for name in counted if "5" in cells[name]["checks"]]
    broken = {rule: [name for name in counted if not cells[name]["checks"].get(rule, True)] for rule in "13456"}
    mean = math.exp(sum(map(math.log, ratio.values())) / len(ratio)) if ratio and min(ratio.values()) > 0 else 0.0
    kinds = {runs["deciding"][name]["analyzer"] for name in usable}
    enough = len(usable) >= 3 and kinds == {"orbitrap", "tof"}
    return {"failed_searches": failed, "missing_sets": sorted(set(runs["deciding"]) - set(sets)),
            "not_counted": sorted(set(cells) - set(counted)), "ratio_by_set": ratio, "geometric_mean": mean,
            "sets_failing_rule": broken, "usable_for_5": usable, "enough_usable": enough,
            "passes_1_to_6": not failed and len(sets.keys() & runs["deciding"].keys()) == len(runs["deciding"])
            and mean >= 1.02 and enough and not any(broken.values())}


def main() -> None:
    out = Path(sys.argv[1])
    runs = json.loads((Path(__file__).resolve().parent / "runs.json").read_text())
    result: dict = {"sets": {}, "psms_differ": [], "cost": {}}
    receipts = []
    for name, data in (runs["deciding"] | runs["reported"]).items():
        if not (out / f"{name}-fixed").exists():
            continue
        folders = {arm: out / f"{name}-{arm}" for arm in runs["arms"]}
        reference, fixed = psms(folders["fixed"]), load(folders["fixed"])
        result["sets"][name] = {}
        for arm, folder in folders.items():
            if not folder.exists():
                result["sets"][name][arm] = None
                continue
            receipts.append(json.loads((folder / "receipt.json").read_text()))
            cost = json.loads((folder / "search/run-summary.json").read_text())
            result["cost"][folder.name] = {"seconds": cost["runtime_secs"], "peak_rss_gb": cost["peak_rss_bytes"] / 1e9}
            if arm != "fixed":
                if not psms(folder).equals(reference):
                    result["psms_differ"].append(folder.name)
                result["sets"][name][arm] = compare(data, fixed, load(folder), runs["bootstrap"])
    for key in ("sage_sha256", "runs_sha256"):
        if len({receipt[key] for receipt in receipts}) > 1:
            raise SystemExit(f"the searches do not share one {key}")
    result["verdict"] = {arm: verdict(runs, result["sets"], arm) for arm in runs["arms"] if arm != "fixed"}
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
