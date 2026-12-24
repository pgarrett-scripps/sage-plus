#!/usr/bin/env python3
"""Time reading of one run on both m/z scales, alternating, from Sage Plus's own log.

Quantification is on, so that MS1 is read too. The FASTA is cut to its first 500 proteins: a file is
read completely before it is searched, so the database does not affect the read time.
"""

from __future__ import annotations

import argparse
import json
import os
import re
import statistics
import subprocess
from pathlib import Path

from run import config, entry, find, plan, sha256

READ = re.compile(r"read (\d+) (ms1|ddaPASEF|diaPASEF window) spectra in ([\d.]+)(ms|s)\b")


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", nargs="+")
    parser.add_argument("--repeats", type=int, default=3)
    parser.add_argument("--data", type=Path, action="append", required=True)
    parser.add_argument("--fasta", type=Path, required=True)
    parser.add_argument("--sage", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True)
    fasta = args.out.resolve() / "first500.fasta"
    fasta.write_text(">" + ">".join(args.fasta.read_text().split(">")[1:501]))

    results = {"sage_sha256": sha256(args.sage), "threads": os.environ.get("AJS_CPU", "4"), "runs": {}}
    for name in args.name:
        run = entry(plan(), name) | {"lfq": True}
        files = [find(args.data, file) for file in run["files"]]
        for path in files[0].iterdir():  # fill the page cache, so the first repeat is not slower
            if path.is_file():
                with path.open("rb") as handle:
                    while handle.read(1 << 24):
                        pass
        reads: dict = {"linear": [], "calibrated": []}
        for repeat in range(args.repeats):
            for scale in ["linear", "calibrated"] if repeat % 2 == 0 else ["calibrated", "linear"]:
                work = args.out.resolve() / f"{name}-{scale}-{repeat + 1}"
                work.mkdir()
                settings = work / "config.json"
                settings.write_text(json.dumps(config(run, scale, 20, fasta, files), indent=2) + "\n")
                command = [str(args.sage.resolve()), "--overwrite", "--threads", results["threads"],
                           "-o", str(work / "search"), str(settings)]
                with (work / "sage.log").open("w") as log:
                    subprocess.run(command, check=True, stdout=log, stderr=subprocess.STDOUT)
                found = READ.findall((work / "sage.log").read_text())
                levels = ["ms1" if kind == "ms1" else "ms2" for _, kind, _, _ in found]
                if sorted(levels) != ["ms1", "ms2"]:
                    raise SystemExit(f"{work}: expected one MS1 and one MS2 read, found {found}")
                read = {level: float(value) / (1000 if unit == "ms" else 1)
                        for level, (_, _, value, unit) in zip(levels, found)}
                reads[scale].append(read | {"total": read["ms1"] + read["ms2"]})
        median = {scale: statistics.median(read["total"] for read in reads[scale]) for scale in reads}
        results["runs"][name] = {"reads_s": reads, "median_s": median,
                                 "ratio": median["calibrated"] / median["linear"]}
        print(name, median, f"ratio {results['runs'][name]['ratio']:.3f}", flush=True)
    (args.out / "read_time.json").write_text(json.dumps(results, indent=2) + "\n")


if __name__ == "__main__":
    main()
