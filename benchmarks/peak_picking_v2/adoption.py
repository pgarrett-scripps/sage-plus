#!/usr/bin/env python3
"""Round 2 held-out decision: the four adoption conditions of PROTOCOL.md for each new picker arm,
against each comparator of its family, at the tuned tolerance and at the common first pass.

1. non-inferior: corrected lower bound of the PSM and peptide differences above -0.5% of the
   comparator's count;
2. better on one of: PSMs (corrected interval above 0), fragment MAD (at least 20% lower and the
   corrected interval below 0), LFQ ratio error (corrected interval below 0);
3. entrapment FDP at most 0.5 percentage points above the comparator's;
4. conversion CPU at most twice local maximum's (from the exclusive timing job, given by --cpu).

usage: adoption.py RESULTS DATASET... [--cpu cpu.json] [--replicates N]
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

from run_v2 import load
from summarize_v2 import entrapment_only, entrapment_ratio, read

SPECIES = {"human": "_HUMAN", "yeast": "_YEAST", "ecoli": "_ECOLI"}
PASSES = {"tuned": "search", "first_pass": "search_first"}


def rank_one(search: Path) -> dict:
    t = read(search / "results.sage.parquet", ["psm_id", "filename", "scannr", "rank", "peptide", "proteins",
                                                "is_decoy", "sage_discriminant_score", "spectrum_q", "peptide_q"])
    keep = [i for i, r in enumerate(t["rank"]) if r == 1]
    return {k: [v[i] for i in keep] for k, v in t.items()}


def psm_fragment_errors(search: Path, ids: np.ndarray) -> list[np.ndarray]:
    """Fragment m/z errors (ppm), one array per passing PSM."""
    f = read(search / "matched_fragments.sage.parquet",
             ["psm_id", "fragment_mz_experimental", "fragment_mz_calculated"])
    pid = np.asarray(f["psm_id"])
    keep = np.isin(pid, ids)
    pid = pid[keep]
    err = (np.asarray(f["fragment_mz_experimental"])[keep] - np.asarray(f["fragment_mz_calculated"])[keep]) \
        / np.asarray(f["fragment_mz_calculated"])[keep] * 1e6
    order = np.argsort(pid, kind="stable")
    pid, err = pid[order], err[order]
    cuts = np.flatnonzero(np.diff(pid)) + 1
    return np.split(err, cuts)


def mad(values: np.ndarray) -> float:
    return float(np.median(np.abs(values - np.median(values))))


def mad_and_se_slow(groups: list[np.ndarray], reps: int, rng) -> tuple[float, float]:
    """Reference form of `mad_and_se` (expands every replicate); kept for the equality test."""
    whole = np.concatenate(groups)
    n = len(groups)
    lengths = np.array([len(g) for g in groups])
    starts = np.concatenate([[0], np.cumsum(lengths)[:-1]])
    boots = np.empty(reps)
    for r in range(reps):
        pick = rng.integers(0, n, n)
        idx = np.concatenate([np.arange(starts[k], starts[k] + lengths[k]) for k in pick])
        boots[r] = mad(whole[idx])
    return mad(whole), float(boots.std(ddof=1))


def _kth(values: np.ndarray, cum: np.ndarray, k: int) -> float:
    """k-th smallest (1-based) of `values` (ascending) repeated by weights with cumulative sum `cum`."""
    return float(values[np.searchsorted(cum, k, side="left")])


def _weighted_median(values: np.ndarray, cum: np.ndarray, total: int) -> float:
    """np.median of the expanded sample: the middle one, or the mean of the two middle ones."""
    if total % 2:
        return _kth(values, cum, (total + 1) // 2)
    return (_kth(values, cum, total // 2) + _kth(values, cum, total // 2 + 1)) / 2


def _weighted_mad(e: np.ndarray, w: np.ndarray) -> float:
    """MAD of `e` (ascending) repeated by integer weights `w`, equal to mad() of the expanded sample."""
    cum = np.cumsum(w)
    total = int(cum[-1])
    med = _weighted_median(e, cum, total)
    p = np.searchsorted(e, med, side="left")
    right, wr = e[p:] - med, w[p:]  # ascending deviations of samples at or above the median
    left, wl = (med - e[:p])[::-1], w[:p][::-1]  # ascending deviations of samples below it
    cr, cl = np.cumsum(wr), np.cumsum(wl)

    def count_le(d: float) -> int:
        a = cr[np.searchsorted(right, d, side="right") - 1] if len(right) and right[0] <= d else 0
        b = cl[np.searchsorted(left, d, side="right") - 1] if len(left) and left[0] <= d else 0
        return int(a + b)

    def kth_dev(k: int) -> float:
        best = np.inf
        for arr in (right, left):
            lo, hi = 0, len(arr) - 1
            if hi < 0 or count_le(arr[hi]) < k:
                continue
            while lo < hi:
                mid = (lo + hi) // 2
                if count_le(arr[mid]) >= k:
                    hi = mid
                else:
                    lo = mid + 1
            best = min(best, float(arr[lo]))
        return best

    if total % 2:
        return kth_dev((total + 1) // 2)
    return (kth_dev(total // 2) + kth_dev(total // 2 + 1)) / 2


def mad_and_se(groups: list[np.ndarray], reps: int, rng) -> tuple[float, float]:
    """MAD of all fragment errors and its SE over PSMs (a PSM's fragments resampled together).

    Same draws and the same numbers as `mad_and_se_slow`: the errors are sorted once; each replicate
    only counts how often each PSM was drawn and weights that PSM's fragments by it.
    """
    whole = np.concatenate(groups)
    owner = np.repeat(np.arange(len(groups)), [len(g) for g in groups])
    order = np.argsort(whole, kind="stable")
    e, owner = whole[order], owner[order]
    n = len(groups)
    boots = np.empty(reps)
    for r in range(reps):
        counts = np.bincount(rng.integers(0, n, n), minlength=n)
        w = counts[owner]
        keep = w > 0
        boots[r] = _weighted_mad(e[keep], w[keep])
    return mad(whole), float(boots.std(ddof=1))


def lfq_table(search: Path, data: dict) -> dict[str, tuple[str, float]] | None:
    """protein -> (species, log2 A/B): mean over each condition's files of the summed intensity of the
    protein's precursors at q <= 0.01 (precursor_across_files), target, one species only."""
    path = search / "lfq.parquet"
    if not path.is_file() or "lfq" not in data:
        return None
    t = read(path, ["proteins", "is_decoy", "q_value", "filename", "intensity"])
    files_a = {f for f in t["filename"] if "Condition_A" in f}
    files_b = {f for f in t["filename"] if "Condition_B" in f}
    sums: dict[str, list[float]] = {}
    for prot, dec, q, fn, inten in zip(t["proteins"], t["is_decoy"], t["q_value"], t["filename"], t["intensity"]):
        if dec or q > 0.01 or not inten or "ENTRAP_" in prot:
            continue
        s = sums.setdefault(prot, [0.0, 0.0])
        if fn in files_a:
            s[0] += inten / len(files_a)
        elif fn in files_b:
            s[1] += inten / len(files_b)
    out = {}
    for prot, (a, b) in sums.items():
        tags = {name for name, tag in SPECIES.items() if tag in prot}
        if len(tags) == 1 and a > 0 and b > 0:
            out[prot] = (tags.pop(), float(np.log2(a / b)))
    return out


def lfq_error(table: dict, expected: dict, idx=None) -> float:
    items = list(table.values()) if idx is None else [list(table.values())[i] for i in idx]
    errors = []
    for name in SPECIES:
        dev = [abs(v - expected[name]) for s, v in items if s == name]
        if dev:
            errors.append(float(np.median(dev)))
    return float(np.mean(errors))


def lfq_and_se(table: dict, expected: dict, reps: int, rng) -> tuple[float, float]:
    n = len(table)
    boots = [lfq_error(table, expected, rng.integers(0, n, n)) for _ in range(reps)]
    return lfq_error(table, expected), float(np.std(boots, ddof=1))


def dataset(root: Path, name: str, protocol: dict, reps: int, cpu: dict, passes=tuple(PASSES)) -> dict:
    data = protocol["datasets"][name]
    family = data["family"]
    comparators = protocol["comparators"][family]
    z = protocol["multiplicity"]["z"]
    margin = protocol["adoption"]["non_inferiority_margin_fraction"]
    ent_max = protocol["adoption"]["entrapment_max_increase_percentage_points"] / 100
    new = [a for a in protocol["arms"] if protocol["arms"][a].get("role") == "new"
           and family in protocol["arms"][a].get("held_out_families", [])]
    names = [a for a in protocol["arms"] if (root / name / a / "receipt.json").is_file()]
    found = {}
    for arm in names:
        files = json.loads((root / name / arm / "spectra.json").read_text())
        found[arm] = {(f, k): v for f, s in files.items() for k, v in s.items()}
    ref = found[comparators[0]]
    for arm in names:
        check_same_spectra(ref, found[arm])
    keys = sorted(ref)
    index = {k: i for i, k in enumerate(keys)}
    files = np.array([k[0] for k in keys])
    groups = [np.flatnonzero(files == f) for f in np.unique(files)]
    fasta = Path(json.loads((root / name / comparators[0] / "search.json").read_text())["database"]["fasta"])
    r = entrapment_ratio(fasta)
    out = {"family": family, "role": data["role"], "spectra": len(keys), "passes": {}}
    for label, search in PASSES.items():
        if label not in passes:
            continue
        rng = np.random.default_rng(protocol["bootstrap"]["seed"])
        weights = []
        for _ in range(reps):
            w = np.zeros(len(keys), dtype=np.int64)
            for g in groups:
                w += np.bincount(g[rng.integers(0, len(g), len(g))], minlength=len(keys))
            weights.append(w)
        arms, rows = {}, {}
        for arm in names:
            t = rank_one(root / name / arm / search)
            arms[arm] = Arm(t, index)
            target = ~np.asarray(t["is_decoy"], dtype=bool)
            passing = target & (np.asarray(t["spectrum_q"]) <= protocol["fdr"])
            ent = np.array([entrapment_only(p) for p in t["proteins"]])
            n_e, n_t = int((passing & ent).sum()), int((passing & ~ent).sum())
            m, m_se = mad_and_se(psm_fragment_errors(root / name / arm / search,
                                                     np.asarray(t["psm_id"])[passing]), reps, rng)
            row = {"psms": int(passing.sum()),
                   "peptides": len({p for p, tt, q in zip(t["peptide"], target, t["peptide_q"])
                                    if tt and q <= protocol["fdr"]}),
                   "entrapment_fdp": n_e * (1 + 1 / r) / max(1, n_t + n_e),
                   "fragment_mad_ppm": m, "fragment_mad_se": m_se,
                   "tolerance_ppm": json.loads((root / name / arm / f"{search}.json").read_text())
                   ["fragment_tol"]["ppm"][1],
                   "boot": np.array([arms[arm].counts(w, protocol["fdr"]) for w in weights])}
            table = lfq_table(root / name / arm / search, data)
            if table:
                row["lfq_error"], row["lfq_se"] = lfq_and_se(table, data["lfq"]["expected_log2_A_over_B"],
                                                             reps, rng)
                row["lfq_proteins"] = len(table)
            rows[arm] = row
        decisions = {}
        for arm in new:
            if arm not in rows:
                continue
            per = {}
            for comp in comparators:
                if comp not in rows:
                    continue
                a, c = rows[arm], rows[comp]
                diff = a["boot"] - c["boot"]
                se = diff.std(axis=0, ddof=1)
                d_psm, d_pep = a["psms"] - c["psms"], a["peptides"] - c["peptides"]
                lo_psm, lo_pep = d_psm - z * se[0], d_pep - z * se[1]
                ni = lo_psm > margin * c["psms"] and lo_pep > margin * c["peptides"]
                psm_better = lo_psm > 0
                d_mad = a["fragment_mad_ppm"] - c["fragment_mad_ppm"]
                se_mad = float(np.hypot(a["fragment_mad_se"], c["fragment_mad_se"]))
                mad_better = d_mad <= -0.2 * c["fragment_mad_ppm"] and d_mad + z * se_mad < 0
                lfq_better = None
                if "lfq_error" in a and "lfq_error" in c:
                    d_lfq = a["lfq_error"] - c["lfq_error"]
                    se_lfq = float(np.hypot(a["lfq_se"], c["lfq_se"]))
                    lfq_better = d_lfq + z * se_lfq < 0
                ent_ok = a["entrapment_fdp"] <= c["entrapment_fdp"] + ent_max
                cpu_ok = cpu.get(family)
                cond = {
                    "1_non_inferior": bool(ni),
                    "psm_difference": d_psm, "psm_interval": [d_psm - z * se[0], d_psm + z * se[0]],
                    "peptide_difference": d_pep, "peptide_interval": [lo_pep, d_pep + z * se[1]],
                    "2_better": bool(psm_better or mad_better or bool(lfq_better)),
                    "psm_better": bool(psm_better),
                    "fragment_mad_difference": d_mad,
                    "fragment_mad_interval": [d_mad - z * se_mad, d_mad + z * se_mad],
                    "mad_better": bool(mad_better), "lfq_better": lfq_better,
                    "3_entrapment_ok": bool(ent_ok),
                    "entrapment_fdp": [a["entrapment_fdp"], c["entrapment_fdp"]],
                    "4_cpu_ok": cpu_ok,
                }
                if lfq_better is not None:
                    cond["lfq_difference"] = d_lfq
                    cond["lfq_interval"] = [d_lfq - z * se_lfq, d_lfq + z * se_lfq]
                cond["all"] = bool(ni and cond["2_better"] and ent_ok and cpu_ok is True)
                per[comp] = cond
            decisions[arm] = per
        for row in rows.values():
            row.pop("boot")
        out["passes"][label] = {"arms": rows, "decisions": decisions}
    return out


def verdicts(result: dict) -> None:
    """adopt only if every condition holds against every comparator in both passes."""
    for d in result.values():
        out = {}
        arms = {arm for p in d["passes"].values() for arm in p["decisions"]}
        for arm in sorted(arms):
            checks = [c.get("all") for p in d["passes"].values() for c in p["decisions"].get(arm, {}).values()]
            complete = len(d["passes"]) == len(PASSES)
            out[arm] = "adopt" if complete and checks and all(checks) else "keep"
        d["verdicts"] = out


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("root", type=Path, nargs="?")
    ap.add_argument("datasets", nargs="*")
    ap.add_argument("--cpu", type=Path, help='JSON {"family": true|false} from the exclusive timing job')
    ap.add_argument("--replicates", type=int)
    ap.add_argument("--passes", default=",".join(PASSES), help="tuned,first_pass (one each to run in parallel)")
    ap.add_argument("--merge", type=Path, nargs="+", help="combine per-pass outputs and decide")
    ap.add_argument("--protocol", type=Path, default=HERE / "protocol.json")
    ap.add_argument("--datasets-file", type=Path, default=HERE / "datasets.json")
    a = ap.parse_args()
    if a.merge:
        result: dict = {}
        cpu = json.loads(a.cpu.read_text()) if a.cpu else None
        for f in a.merge:
            for n, d in json.loads(f.read_text()).items():
                r = result.setdefault(n, {k: v for k, v in d.items() if k != "passes"} | {"passes": {}})
                r["passes"].update(d["passes"])
        if cpu is not None:  # condition 4 from the exclusive timing job
            for d in result.values():
                for p in d["passes"].values():
                    for per in p["decisions"].values():
                        for c in per.values():
                            c["4_cpu_ok"] = cpu.get(d["family"])
                            c["all"] = bool(c["1_non_inferior"] and c["2_better"] and c["3_entrapment_ok"]
                                            and c["4_cpu_ok"] is True)
        verdicts(result)
        print(json.dumps(result, indent=2))
        return
    protocol = load(a.protocol, a.datasets_file)
    cpu = json.loads(a.cpu.read_text()) if a.cpu else {}
    reps = a.replicates or protocol["bootstrap"]["replicates"]
    passes = tuple(a.passes.split(","))
    result = {n: dataset(a.root, n, protocol, reps, cpu, passes) for n in a.datasets}
    verdicts(result)
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
