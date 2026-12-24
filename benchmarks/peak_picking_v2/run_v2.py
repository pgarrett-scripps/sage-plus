#!/usr/bin/env python3
"""Round 2: centroid one dataset with one picker arm and search it twice with Sage Plus.

What PROTOCOL.md fixes and round 1 did not do: MS1 and MS2 are picked; an entrapment proteome is
added to every search database; the fragment tolerance of the second search comes from the first
search's fragment errors by a fixed rule; LFQ is on where the dataset has known ratios; a pyOpenMS
reference arm. Converting, receipts and the tuning/held-out guard are round 1's (`run.py`).
"""

from __future__ import annotations

import argparse
import itertools
import json
import math
import os
import shutil
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent / "peak_picking"))
from run import convert_command, find_source, mzml_name, run, sha256, spectra

ENTRAPMENT_PREFIX = "ENTRAP_"
OPENMS = HERE / "openms_hires.py"


def load(protocol_path: Path, datasets_path: Path) -> dict:
    """protocol.json and datasets.json as one dict, each grid expanded into arms (as round 1)."""
    protocol = json.loads(protocol_path.read_text())
    protocol["datasets"] = json.loads(datasets_path.read_text())
    for name, grid in protocol.get("grids", {}).items():
        keys = list(grid["values"])
        settings = [dict(zip(keys, values)) for values in itertools.product(*grid["values"].values())]
        if "selected_by_family" in grid:
            # one fixed setting per family: each arm runs on held-out data of its own family only;
            # every other setting stays a tuning arm
            by_family = grid["selected_by_family"]
            for setting in settings:
                arm = "_".join([name, *(f"{key}{value}" for key, value in setting.items())])
                families = [f for f, chosen in by_family.items() if chosen == setting]
                protocol["arms"][arm] = {key: value for key, value in grid.items()
                                         if key not in ("values", "selected", "selected_by_family", "picker")}
                protocol["arms"][arm]["picker"] = grid["picker"].format(**setting)
                if families:
                    protocol["arms"][arm]["status"] = "fixed"
                    protocol["arms"][arm]["held_out_families"] = families
            for family, chosen in by_family.items():
                if chosen not in settings:
                    raise ValueError(f"grid {name}: the setting selected for {family} is not in the grid")
            continue
        if grid["selected"] is None:
            if grid["status"] != "tuning":
                raise ValueError(f"grid {name}: select a setting before its status is fixed")
        elif grid["selected"] in settings:
            settings = [grid["selected"]]
        else:
            raise ValueError(f"grid {name}: the selected setting is not in the grid")
        for setting in settings:
            arm = "_".join([name, *(f"{key}{value}" for key, value in setting.items())])
            protocol["arms"][arm] = {key: value for key, value in grid.items()
                                     if key not in ("values", "selected", "picker")}
            protocol["arms"][arm]["picker"] = grid["picker"].format(**setting)
    return protocol


def arms_for(protocol: dict, dataset: str) -> list[str]:
    """Arms that may run on `dataset`: a `tuning` arm only on tuning data; `families` limits an arm."""
    data = protocol["datasets"][dataset]
    selected = []
    for name, arm in protocol["arms"].items():
        if arm["status"] not in ("fixed", "tuning"):
            raise ValueError(f"arm {name}: status must be fixed or tuning")
        if "families" in arm and data["family"] not in arm["families"]:
            continue
        if arm["status"] == "tuning" and data["role"] != "tuning":
            continue
        if data["role"] != "tuning" and data["family"] not in arm.get("held_out_families", [data["family"]]):
            continue
        selected.append(name)
    return selected


def database(fastas: dict[str, Path], name: str, out: Path) -> Path:
    """The dataset's FASTA followed by the entrapment proteome, its accessions prefixed."""
    path = out / f"{name}+entrapment.fasta"
    if path.is_file():
        return path
    part = path.with_suffix(f".partial{os.getpid()}")  # jobs sharing an output root build it at once
    with part.open("w") as handle:
        handle.write(fastas[name].read_text())
        for line in fastas["arabidopsis"].read_text().splitlines():
            if line.startswith(">"):
                header = line[1:]
                # UniProt "sp|P12345|NAME_ARATH ...": prefix the accession field Sage reports
                fields = header.split("|")
                if len(fields) >= 3:
                    fields[1] = ENTRAPMENT_PREFIX + fields[1]
                    header = "|".join(fields)
                else:
                    header = ENTRAPMENT_PREFIX + header
                line = ">" + header
            handle.write(line + "\n")
    part.replace(path)  # the same bytes whichever job finishes last
    return path


def search_config(protocol: dict, dataset: str, fasta: Path, mzml: list[Path], fragment_ppm: float,
                  lfq: bool = True) -> dict:
    data = protocol["datasets"][dataset]
    config = json.loads(json.dumps(protocol["search"]))
    config["database"]["fasta"] = str(fasta)
    config["precursor_tol"] = {"ppm": [-data["precursor_ppm"], data["precursor_ppm"]]}
    config["fragment_tol"] = {"ppm": [-fragment_ppm, fragment_ppm]}
    config["mzml_paths"] = [str(path) for path in mzml]
    if "lfq" in data and lfq:
        config["quant"] = {"lfq": True}
    return config


def second_tolerance(search: Path, first_ppm: float, fdr: float) -> dict:
    """PROTOCOL.md: max(5, ceil(4 x 1.4826 x MAD)) of the matched fragment errors of the first
    search's PSMs at `fdr`, capped at the first tolerance."""
    import numpy as np
    from pyarrow import parquet
    psms = parquet.read_table(search / "results.sage.parquet",
                              columns=["psm_id", "rank", "is_decoy", "spectrum_q"]).to_pydict()
    keep = {i for i, r, d, q in zip(psms["psm_id"], psms["rank"], psms["is_decoy"], psms["spectrum_q"])
            if r == 1 and not d and q <= fdr}
    fragments = parquet.read_table(search / "matched_fragments.sage.parquet", columns=[
        "psm_id", "fragment_mz_experimental", "fragment_mz_calculated"]).to_pydict()
    mask = np.isin(np.asarray(fragments["psm_id"]), np.fromiter(keep, dtype=np.int64, count=len(keep)))
    observed = np.asarray(fragments["fragment_mz_experimental"])[mask]
    expected = np.asarray(fragments["fragment_mz_calculated"])[mask]
    error = (observed - expected) / expected * 1e6
    if len(error) < 100:
        return {"fragment_ppm": first_ppm, "fragments": len(error), "mad_ppm": None,
                "note": "fewer than 100 matched fragments: first tolerance kept"}
    mad = float(np.median(np.abs(error - np.median(error))))
    ppm = min(first_ppm, max(5.0, math.ceil(4 * 1.4826 * mad)))
    return {"fragment_ppm": ppm, "fragments": len(error), "mad_ppm": mad}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset")
    parser.add_argument("arm")
    parser.add_argument("--data", type=Path, action="append", required=True)
    parser.add_argument("--fasta", action="append", required=True, metavar="NAME=PATH",
                        help="each dataset's database and arabidopsis=<entrapment proteome>")
    parser.add_argument("--msconvert", type=Path, required=True)
    parser.add_argument("--sage", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--keep-mzml", action="store_true")
    parser.add_argument("--protocol", type=Path, default=HERE / "protocol.json")
    parser.add_argument("--datasets", type=Path, default=HERE / "datasets.json")
    parser.add_argument("--tolerance-grid", metavar="PPM,PPM,...",
                        help="convert once, then one search per fragment tolerance (search_tol<ppm>); "
                             "for tuning each finalist's tolerance on tuning data")
    parser.add_argument("--fragment-ppm", type=float,
                        help="the arm's fixed fragment tolerance (from the tuning grid) for one search")
    parser.add_argument("--precursor-pass", action="store_true",
                        help="local_maximum only: one search at 200 ppm precursor tolerance, to set a "
                             "dataset's precursor tolerance by the protocol's rule")
    parser.add_argument("--exploratory", action="store_true",
                        help="allow --tolerance-grid on held-out data, for checks made after a decision "
                             "(never part of an adoption verdict)")
    args = parser.parse_args()

    protocol = load(args.protocol, args.datasets)
    if args.arm not in arms_for(protocol, args.dataset):
        parser.error(f"arm {args.arm} may not run on {args.dataset} (see arms_for)")
    arm, data = protocol["arms"][args.arm], protocol["datasets"][args.dataset]
    if args.tolerance_grid and data["role"] != "tuning" and not args.exploratory:
        parser.error("--tolerance-grid runs on tuning data only (or with --exploratory)")
    if args.precursor_pass:
        if args.arm != "local_maximum":
            parser.error("--precursor-pass runs local_maximum only")
        data = dict(data, precursor_ppm=200)
        protocol["datasets"][args.dataset] = data
    fastas = {k: Path(v).resolve(strict=True) for k, v in (item.split("=", 1) for item in args.fasta)}
    msconvert, sage = args.msconvert.resolve(strict=True), args.sage.resolve(strict=True)

    out = args.out.resolve() / args.dataset / args.arm
    if out.exists():
        parser.error(f"{out} exists; results are never overwritten")
    work = out.with_name(out.name + ".partial")
    if work.exists():
        shutil.rmtree(work)
    (work / "mzml").mkdir(parents=True)
    fasta = database(fastas, data["fasta"], args.out.resolve())

    commands, mzml = [], []
    for relative in data["files"]:
        source = find_source(args.data, relative)
        name = mzml_name(source)
        if arm["converter"] == "pyopenms":
            profile = work / "mzml" / ("profile_" + name)
            plain = {"converter": "msconvert", "picker": "msLevel 1-"}
            command = convert_command(plain, protocol["spectrum_filters"], source, work / "mzml",
                                      profile.name, msconvert)
            command += data.get("msconvert_options", [])
            run(command, work / f"{name}.convert.log")
            commands.append(command)
            command = ["uv", "run", "-q", "--with", "pyopenms", "python", "-I", str(OPENMS),
                       str(profile), str(work / "mzml" / name)]
            run(command, work / f"{name}.log")
            profile.unlink()
        else:
            command = convert_command(arm, protocol["spectrum_filters"], source, work / "mzml", name, msconvert)
            command += data.get("msconvert_options", [])
            run(command, work / f"{name}.log")
        converted = work / "mzml" / name
        if not converted.is_file():
            raise SystemExit(f"no mzML written for {source}; see {work / (name + '.log')}")
        commands.append(command)
        mzml.append(converted)

    tolerances = {"first": {"fragment_ppm": data["fragment_ppm"]}}
    if args.tolerance_grid:
        grid = [float(v) for v in args.tolerance_grid.split(",")]
        passes = tuple((f"search_tol{v:g}", v) for v in grid)
        tolerances["grid"] = grid
    elif args.fragment_ppm is not None:
        passes = (("search_first", data["fragment_ppm"]), ("search", args.fragment_ppm))
        tolerances["fixed"] = args.fragment_ppm
    elif args.precursor_pass:
        passes = (("search_first", data["fragment_ppm"]),)
    elif data["role"] != "tuning":
        # held-out and report-only data: the arm's tolerance tuned on its family's tuning data
        tuned = protocol.get("fragment_tolerance_tuned", {}).get(data["family"], {})
        if args.arm not in tuned:
            parser.error(f"arm {args.arm} has no tuned fragment tolerance for {data['family']}")
        passes = (("search_first", data["fragment_ppm"]), ("search", float(tuned[args.arm])))
        tolerances["tuned"] = tuned[args.arm]
    else:
        passes = (("search_first", data["fragment_ppm"]), ("search", None))
    for search, ppm in passes:
        if ppm is None:
            tolerances["second"] = second_tolerance(work / "search_first", data["fragment_ppm"], protocol["fdr"])
            ppm = tolerances["second"]["fragment_ppm"]
        config = work / f"{search}.json"
        config.write_text(json.dumps(search_config(protocol, args.dataset, fasta, mzml, ppm,
                                                  lfq=not args.precursor_pass), indent=2) + "\n")
        command = [str(sage), "--overwrite", "-o", str(work / search), str(config)]
        if "AJS_CPU" in os.environ:
            command[1:1] = ["--threads", os.environ["AJS_CPU"]]
        if "SAGE_BATCH_SIZE" in os.environ:
            command[1:1] = ["--batch-size", os.environ["SAGE_BATCH_SIZE"]]
        run(command, work / f"{search}.log")
        commands.append(command)

    (work / "spectra.json").write_text(json.dumps({path.name: spectra(path) for path in mzml}))
    if not args.keep_mzml:
        shutil.rmtree(work / "mzml")
    receipt = {
        "dataset": args.dataset, "arm": args.arm, "arm_definition": arm, "dataset_definition": data,
        "commands": commands, "tolerances": tolerances,
        "protocol_sha256": sha256(args.protocol), "datasets_sha256": sha256(args.datasets),
        "msconvert_sha256": sha256(msconvert), "sage_sha256": sha256(sage), "fasta_sha256": sha256(fasta),
        "entrapment_prefix": ENTRAPMENT_PREFIX, "precursor_pass": args.precursor_pass,
    }
    (work / "receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    work.rename(out)


if __name__ == "__main__":
    main()
