"""Exploratory: PSM and peptide differences with Bonferroni intervals for any pair of searches.

Not part of the adoption rule. Used for the round 2 summary (gaussian against local maximum, stored
centroids against local maximum) and for the Synapt XS shared-tolerance check made after the decision.
Usage: pairs.py DATASET A=ROOT/ARM/SEARCH B=ROOT/ARM/SEARCH [A2=... B2=...] --spectra ROOT/ARM
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "peak_picking"))
from summarize import Arm

from adoption import rank_one
from run_v2 import load

HERE = Path(__file__).resolve().parent


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("spectra", type=Path, help="an arm folder whose spectra.json defines the spectra")
    ap.add_argument("pairs", nargs="+", help="label:SEARCH_A:SEARCH_B (difference is A - B)")
    ap.add_argument("--replicates", type=int)
    a = ap.parse_args()
    protocol = load(HERE / "protocol.json", HERE / "datasets.json")
    z, fdr = protocol["multiplicity"]["z"], protocol["fdr"]
    reps = a.replicates or protocol["bootstrap"]["replicates"]
    files = json.loads((a.spectra / "spectra.json").read_text())
    keys = sorted((f, k) for f, s in files.items() for k in s)
    index = {k: i for i, k in enumerate(keys)}
    fn = np.array([k[0] for k in keys])
    groups = [np.flatnonzero(fn == f) for f in np.unique(fn)]
    rng = np.random.default_rng(protocol["bootstrap"]["seed"])
    weights = []
    for _ in range(reps):
        w = np.zeros(len(keys), dtype=np.int64)
        for g in groups:
            w += np.bincount(g[rng.integers(0, len(g), len(g))], minlength=len(keys))
        weights.append(w)
    cache: dict[str, tuple] = {}

    def arm(path: str):
        if path not in cache:
            t = rank_one(Path(path))
            x = Arm(t, index)
            target = ~np.asarray(t["is_decoy"], dtype=bool)
            psms = int((target & (np.asarray(t["spectrum_q"]) <= fdr)).sum())
            peps = len({p for p, tt, q in zip(t["peptide"], target, t["peptide_q"]) if tt and q <= fdr})
            cache[path] = (psms, peps, np.array([x.counts(w, fdr) for w in weights]))
        return cache[path]

    out = {}
    for spec in a.pairs:
        label, pa, pb = spec.split(":")
        (ma, ea, ba), (mb, eb, bb) = arm(pa), arm(pb)
        se = (ba - bb).std(axis=0, ddof=1)
        out[label] = {"a_psms": ma, "b_psms": mb, "psm_difference": ma - mb,
                      "psm_percent": 100 * (ma - mb) / mb,
                      "psm_interval": [ma - mb - z * se[0], ma - mb + z * se[0]],
                      "peptide_difference": ea - eb,
                      "peptide_interval": [ea - eb - z * se[1], ea - eb + z * se[1]]}
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
