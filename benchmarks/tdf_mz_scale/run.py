#!/usr/bin/env python3
"""Search one entry of runs.json on one m/z scale at one fragment window."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent


def plan() -> dict:
    return json.loads((HERE / "runs.json").read_text())


def entry(runs: dict, name: str) -> dict:
    """An identification run or a quantification set, with its files as a list."""
    for run in runs["identification"] + runs["spare"]:
        if run["name"] == name:
            return {"mode": run["mode"], "fasta": run["fasta"], "files": [run["file"]], "lfq": False}
    data = runs["quantification"][name]
    return {"mode": "dda", "fasta": data["fasta"], "files": data["A"] + data["B"], "lfq": True}


def config(run: dict, scale: str, fragment_ppm: float, fasta: Path, files: list[Path]) -> dict:
    result = {
        "database": {
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 2, "min_len": 7, "max_len": 30,
                       "semi_enzymatic": False},
            "ion_kinds": ["b", "y"], "static_mods": {"C": 57.0215}, "variable_mods": {"M": [15.9949]},
            "max_variable_mods": 2, "decoy_tag": "rev_", "generate_decoys": True, "fasta": str(fasta),
        },
        "precursor_tol": {"ppm": [-20, 20]},
        "fragment_tol": {"ppm": [-fragment_ppm, fragment_ppm]},
        "isotope_errors": [-1, 2],
        "deisotope": True,
        "wide_window": run["mode"] == "dia",
        "annotate_matches": not run["lfq"],
        "bruker_config": {"mz_scale": scale},
        "mzml_paths": [str(path) for path in files],
    }
    if run["lfq"]:
        result["quant"] = {"lfq": True, "lfq_settings": {"mbr": True}}
    return result


def find(roots: list[Path], name: str) -> Path:
    for root in roots:
        for path in sorted(root.glob(f"**/{name}")):
            if (path / "analysis.tdf_bin").is_file():
                if (path / "calibration.sqlite").exists():
                    raise SystemExit(f"{path} is recalibrated; it cannot test the scale")
                return path.resolve()
    raise FileNotFoundError(name)


def sha256(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    parser.add_argument("scale", choices=["linear", "calibrated"])
    parser.add_argument("fragment_ppm", type=int)
    parser.add_argument("--data", type=Path, action="append", required=True, help="folder with .d runs; repeatable")
    parser.add_argument("--fasta", action="append", required=True, metavar="NAME=PATH")
    parser.add_argument("--sage", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()

    run = entry(plan(), args.name)
    fasta = Path(dict(item.split("=", 1) for item in args.fasta)[run["fasta"]]).resolve(strict=True)
    files = [find(args.data, name) for name in run["files"]]
    out = args.out.resolve() / f"{args.name}-{args.scale}-{args.fragment_ppm}"
    if out.exists():
        parser.error(f"{out} exists; results are never overwritten")
    work = out.with_name(out.name + ".partial")
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    path = work / "config.json"
    path.write_text(json.dumps(config(run, args.scale, args.fragment_ppm, fasta, files), indent=2) + "\n")
    command = [str(args.sage.resolve(strict=True)), "--overwrite", "--threads", os.environ.get("AJS_CPU", "4"),
               "-o", str(work / "search"), str(path)]
    with (work / "sage.log").open("w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    receipt = {"name": args.name, "scale": args.scale, "fragment_ppm": args.fragment_ppm, "command": command,
               "sage_sha256": sha256(args.sage.resolve()), "fasta_sha256": sha256(fasta),
               "runs_sha256": sha256(HERE / "runs.json")}
    (work / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    work.rename(out)


if __name__ == "__main__":
    main()
