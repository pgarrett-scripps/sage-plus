#!/usr/bin/env -S uv run --quiet --script
# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "pyarrow"]
# ///
"""Descriptive, no rule: how good are transferred intensities with and without a filter on extraction_q_value?"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np

import summarize


def describe(data: dict, rows: list[dict]) -> dict:
    """Precursor counts, and ratios by the number of mixture runs in which the precursor was identified."""
    files, n_a, expected = data["A"] + data["B"], len(data["A"]), data["expected_log2_b_over_a"]
    mixture = [row for row in rows if row["filename"] in files and row["key"][0] in data["species"]]
    confirmed: dict[tuple, set[str]] = {}
    for row in mixture:
        confirmed.setdefault(row["key"], set())
        if row["ms2_confirmed"]:
            confirmed[row["key"]].add(row["filename"])
    found = summarize.complete(mixture, files, data["species"])
    result = {"precursors": len(confirmed), "rows": len(mixture), "complete": len(found), "ratios": {}}
    if not expected or not found:
        return result
    keys = sorted(found)
    values = np.log2([found[key] for key in keys])
    # Normalize on precursors identified in at least two runs, so that transfers do not set the scale.
    sure = np.array([key[0] == "HUMAN" and len(confirmed[key]) >= 2 for key in keys])
    linear = 2.0 ** (values - np.median(values[sure], axis=0))
    ratio = np.log2(linear[:, n_a:].mean(axis=1) / linear[:, :n_a].mean(axis=1))
    for species, want in expected.items():
        for label, low, high in (("0", 0, 0), ("1", 1, 1), ("2+", 2, len(files))):
            chosen = np.array([key[0] == species and low <= len(confirmed[key]) <= high for key in keys])
            if chosen.any():
                part = ratio[chosen]
                result["ratios"][f"{species} {label}"] = {
                    "n": int(chosen.sum()), "expected": want, "median_log2_ratio": round(float(np.median(part)), 2),
                    "off_by_more_than_1": round(float(np.mean(np.abs(part - want) > 1)), 3)}
    return result


def main() -> None:
    out = Path(sys.argv[1])
    runs = json.loads((Path(__file__).resolve().parent / "runs.json").read_text())
    result = {}
    for name, data in (runs["deciding"] | runs["reported"]).items():
        if not (out / f"{name}-fixed").exists():
            continue
        rows = summarize.load(out / f"{name}-fixed")
        strict = [row for row in rows if row["extraction_q_value"] is not None and row["extraction_q_value"] <= 0.01]
        result[name] = {"q_value": describe(data, rows), "with_extraction_q_value": describe(data, strict)}
        if data["ecoli"]:
            found = summarize.transfers(rows, data["ecoli"][0])
            result[name]["into_ecoli_run"] = {"precursors": len(found["q_value"]),
                                              **{key: round(summarize.share(value), 4) for key, value in found.items()}}
    print(json.dumps(result, indent=1))


if __name__ == "__main__":
    main()
