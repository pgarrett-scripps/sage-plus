#!/usr/bin/env python3
"""Centroid each dataset with each peak picker and search the result with Sage Plus.

Only the picker differs between arms: same input files, same converter settings
otherwise, same Sage Plus binary, same search configuration.
"""

from __future__ import annotations

import argparse
import hashlib
import itertools
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

HERE = Path(__file__).resolve().parent
PWIZ_IMAGE = "proteowizard/pwiz-skyline-i-agree-to-the-vendor-licenses:3.0.26121-ed8dc8a"


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        while block := handle.read(1 << 20):
            digest.update(block)
    return digest.hexdigest()


def load_protocol(path: Path) -> dict:
    """Read the protocol and expand each parameter grid into arms.

    A grid with a `selected` setting yields that one arm, whose status is then
    the grid's; before that every setting is an arm that can only be tuned.
    """
    protocol = json.loads(path.read_text())
    for name, grid in protocol.get("grids", {}).items():
        keys = list(grid["values"])
        settings = [dict(zip(keys, values)) for values in itertools.product(*grid["values"].values())]
        if grid["selected"] is None:
            if grid["status"] != "tuning":
                raise ValueError(f"grid {name}: select a setting before its status is fixed")
        elif grid["selected"] in settings:
            settings = [grid["selected"]]
        else:
            raise ValueError(f"grid {name}: the selected setting is not in the grid")
        for setting in settings:
            arm = "_".join([name, *(f"{key}{value}" for key, value in setting.items())])
            protocol["arms"][arm] = {"converter": grid["converter"], "picker": grid["picker"].format(**setting),
                                     "status": grid["status"], "note": grid["note"]}
    return protocol


def arms_for(protocol: dict, dataset: str) -> list[str]:
    """Arms that may run on `dataset`.

    An arm whose status is `tuning` still has free parameters, so it runs on
    the tuning dataset only. Set its status to `fixed`, and commit that, before
    it touches held-out data.
    """
    role = protocol["datasets"][dataset]["role"]
    selected = []
    for name, arm in protocol["arms"].items():
        if arm["status"] not in ("fixed", "tuning"):
            raise ValueError(f"arm {name}: status must be fixed or tuning")
        if dataset not in arm.get("datasets", [dataset]):
            continue
        if arm["status"] == "tuning" and role != "tuning":
            continue
        selected.append(name)
    return selected


def search_config(protocol: dict, dataset: str, fasta: Path, mzml: list[Path]) -> dict:
    data = protocol["datasets"][dataset]
    config = json.loads(json.dumps(protocol["search"]))
    config["database"]["fasta"] = str(fasta)
    config["precursor_tol"] = {"ppm": [-data["precursor_ppm"], data["precursor_ppm"]]}
    config["fragment_tol"] = {"ppm": [-data["fragment_ppm"], data["fragment_ppm"]]}
    config["mzml_paths"] = [str(path) for path in mzml]
    return config


def mzml_name(source: Path) -> str:
    return re.sub(r"[^A-Za-z0-9._-]", "_", source.stem) + ".mzML"


def convert_command(arm: dict, filters: list[str], source: Path, out: Path, name: str,
                    msconvert: Path) -> list[str]:
    options = ["--mzML", "--zlib", "--outfile", name]
    for text in [arm["picker"], *filters]:
        options += ["--filter", text]
    if arm["converter"] == "msconvert":
        return [str(msconvert), str(source), "-o", str(out), *options]
    if arm["converter"] == "pwiz":
        return ["docker", "run", "--rm", "--cpus", os.environ.get("AJS_CPU", "4"),
                "-e", "WINEDEBUG=-all", "-w", "/", "-v", f"{source.parent}:/in:ro", "-v", f"{out}:/out",
                PWIZ_IMAGE, "wine", "msconvert", f"/in/{source.name}", "-o", "/out", *options]
    raise ValueError(f"unknown converter {arm['converter']}")


def run(command: list[str], log: Path) -> None:
    with log.open("w") as handle:
        subprocess.run(command, check=True, stdout=handle, stderr=subprocess.STDOUT)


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


def find_source(roots: list[Path], relative: str) -> Path:
    for root in roots:
        if (root / relative).exists():
            return (root / relative).resolve()
    raise FileNotFoundError(f"{relative} not found under {', '.join(map(str, roots))}")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("arm")
    parser.add_argument("--data", type=Path, action="append", required=True, help="root of the raw files; repeatable")
    parser.add_argument("--fasta", action="append", required=True, metavar="NAME=PATH")
    parser.add_argument("--msconvert", type=Path, required=True)
    parser.add_argument("--sage", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--keep-mzml", action="store_true", help="keep the converted files after the search")
    parser.add_argument("--protocol", type=Path, default=HERE / "protocol.json")
    args = parser.parse_args()

    protocol = load_protocol(args.protocol)
    if args.arm not in arms_for(protocol, args.dataset):
        parser.error(f"arm {args.arm} may not run on {args.dataset} (see arms_for)")
    arm, data = protocol["arms"][args.arm], protocol["datasets"][args.dataset]
    fasta = Path(dict(item.split("=", 1) for item in args.fasta)[data["fasta"]]).resolve(strict=True)
    msconvert, sage = args.msconvert.resolve(strict=True), args.sage.resolve(strict=True)

    out = args.out.resolve() / args.dataset / args.arm
    if out.exists():
        parser.error(f"{out} exists; results are never overwritten")
    work = out.with_name(out.name + ".partial")
    if work.exists():
        shutil.rmtree(work)
    (work / "mzml").mkdir(parents=True)

    commands, mzml = [], []
    for relative in data["files"]:
        source = find_source(args.data, relative)
        name = mzml_name(source)
        command = convert_command(arm, protocol["spectrum_filters"], source, work / "mzml", name, msconvert)
        run(command, work / f"{name}.log")
        converted = work / "mzml" / name
        if not converted.is_file():
            raise SystemExit(f"no mzML written for {source}; see {work / (name + '.log')}")
        commands.append(command)
        mzml.append(converted)

    config = work / "config.json"
    config.write_text(json.dumps(search_config(protocol, args.dataset, fasta, mzml), indent=2) + "\n")
    command = [str(sage), "--overwrite", "-o", str(work / "search"), str(config)]
    if "AJS_CPU" in os.environ:
        command[1:1] = ["--threads", os.environ["AJS_CPU"]]
    run(command, work / "sage.log")
    commands.append(command)

    # The summary needs each spectrum's id, precursor and peak count, not the peaks.
    (work / "spectra.json").write_text(json.dumps({path.name: spectra(path) for path in mzml}))
    if not args.keep_mzml:
        shutil.rmtree(work / "mzml")

    receipt = {
        "dataset": args.dataset, "arm": args.arm, "arm_definition": arm, "dataset_definition": data,
        "commands": commands, "protocol_sha256": sha256(args.protocol),
        "msconvert_sha256": sha256(msconvert), "sage_sha256": sha256(sage), "fasta_sha256": sha256(fasta),
        "pwiz_image": PWIZ_IMAGE if arm["converter"] == "pwiz" else None,
    }
    (work / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    work.rename(out)


if __name__ == "__main__":
    main()
