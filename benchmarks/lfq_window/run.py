#!/usr/bin/env python3
"""Search one set of runs.json with one arm of the LFQ m/z window test."""

from __future__ import annotations

import argparse
import hashlib
import json
import os
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent


def data_set(runs: dict, name: str) -> dict:
    return (runs["deciding"] | runs["reported"])[name]


def files_of(data: dict) -> list[str]:
    return data["A"] + data["B"] + data["ecoli"]


def config(data: dict, arm: dict, fasta: Path, entrapment: Path, files: list[Path]) -> dict:
    result = {
        "database": {
            "enzyme": {"cleave_at": "KR", "restrict": "P", "missed_cleavages": 2, "min_len": 7, "max_len": 30,
                       "semi_enzymatic": False},
            "ion_kinds": ["b", "y"], "static_mods": {"C": 57.0215}, "variable_mods": {"M": [15.9949]},
            "max_variable_mods": 2, "decoy_tag": "rev_", "generate_decoys": True, "fasta": str(fasta),
            "entrapment_fasta": str(entrapment),
        },
        "precursor_tol": {"ppm": [-data["precursor_ppm"], data["precursor_ppm"]]},
        "fragment_tol": {"ppm": [-data["fragment_ppm"], data["fragment_ppm"]]},
        "isotope_errors": [-1, 2],
        "deisotope": True,
        "annotate_matches": False,
        "quant": {"lfq": True, "lfq_settings": {"mbr": True} | arm},
        "mzml_paths": [str(path) for path in files],
    }
    if data.get("peak_picking"):
        result["vendor_config"] = {"peak_picking": True}
    return result


def species_fasta(source: Path, species: list[str], target: Path) -> None:
    """The entries of `source` whose entry name ends in one of `species`."""
    keep, counts = False, dict.fromkeys(species, 0)
    with source.open() as lines, target.open("w") as out:
        for line in lines:
            if line.startswith(">"):
                name = line.split(None, 1)[0].rsplit("_", 1)[-1]
                keep = name in counts
                if keep:
                    counts[name] += 1
            if keep:
                out.write(line)
    if not all(counts.values()):
        raise SystemExit(f"{source} lacks a species: {counts}")


def find(roots: list[Path], name: str) -> Path:
    for root in roots:
        path = root / name
        if path.exists():
            if name.endswith(".wiff") and not path.with_name(name + ".scan").exists():
                raise FileNotFoundError(f"{path}.scan")
            return path.resolve()
    raise FileNotFoundError(name)


def sha256(path: Path) -> str:
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name")
    parser.add_argument("arm")
    parser.add_argument("--data", type=Path, action="append", required=True, help="folder with runs; repeatable")
    parser.add_argument("--fasta", type=Path, required=True, help="human, yeast and E. coli")
    parser.add_argument("--entrapment", type=Path, required=True)
    parser.add_argument("--sage", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--suffix", default="", help="names a repeat, for example -r2")
    args = parser.parse_args()

    runs = json.loads((HERE / "runs.json").read_text())
    data, arm = data_set(runs, args.name), runs["arms"][args.arm]
    if arm is None:
        parser.error(f"{args.arm} is not tuned yet")
    if sha256(args.sage.resolve(strict=True)) != runs["sage_sha256"]:
        parser.error(f"{args.sage} is not the binary of runs.json")
    files = [find(args.data, name) for name in files_of(data)]
    out = args.out.resolve() / f"{args.name}-{args.arm}{args.suffix}"
    if out.exists():
        parser.error(f"{out} exists; results are never overwritten")
    work = out.with_name(out.name + ".partial")
    if work.exists():
        shutil.rmtree(work)
    work.mkdir(parents=True)
    fasta = work / "species.fasta"
    species_fasta(args.fasta.resolve(strict=True), data["species"], fasta)
    path = work / "config.json"
    path.write_text(json.dumps(config(data, arm, fasta, args.entrapment.resolve(strict=True), files), indent=2) + "\n")
    command = [str(args.sage.resolve(strict=True)), "--overwrite", "--threads", os.environ.get("AJS_CPU", "4"),
               "--batch-size", "1", "-o", str(work / "search"), str(path)]
    with (work / "sage.log").open("w") as log:
        subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
    receipt = {"name": args.name, "arm": args.arm, "lfq_settings": arm, "command": command,
               "sage_sha256": sha256(args.sage.resolve()), "fasta_sha256": sha256(fasta),
               "entrapment_sha256": sha256(args.entrapment.resolve()), "runs_sha256": sha256(HERE / "runs.json")}
    (work / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    fasta.unlink()
    work.rename(out)


if __name__ == "__main__":
    main()
