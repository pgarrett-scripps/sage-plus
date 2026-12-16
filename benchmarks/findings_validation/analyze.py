"""Phase 2 analysis: per-unit check metrics, findings from `sage diagnose`, detection and false alarms.

usage: analyze.py SAGE_BINARY   (writes metrics.tsv, findings.tsv, report.md next to this script)
Units: a file for file-level checks, a run for run-level checks. A unit is planted when plants.tsv
names it (or names the whole run for file-level checks with no planted_files); every unit of a
null run, and the unplanted files of the IO plant runs, are clean.
"""
import csv, io, json, math, os, statistics, subprocess, sys
import pyarrow.parquet as pq

W = os.path.dirname(os.path.abspath(__file__))
B = sys.argv[1]
FILE_CHECKS = {"SP-IO-001", "SP-IO-002", "SP-DIG-001", "SP-MOD-001", "SP-MOD-002", "SP-ID-002"}
RUN_CHECKS = {"SP-MASS-001", "SP-MASS-002", "SP-ID-001", "SP-DB-001", "SP-ID-000", "SP-ID-003", "SP-CON-001"}


def table(path):
    if not os.path.exists(path):
        return []
    return list(csv.DictReader(open(path), delimiter="\t"))


def num(x):
    try:
        v = float(x)
        return v if math.isfinite(v) else None
    except (TypeError, ValueError):
        return None


def robust_z(values):
    good = [v for v in values if v is not None]
    if len(good) < 4:
        return [None] * len(values)
    med = statistics.median(good)
    mad = max(statistics.median(abs(v - med) for v in good) * 1.4826, 0.1 * abs(med))
    return [None if v is None or mad == 0 else (v - med) / mad for v in values]


plants = table(f"{W}/plants.tsv")
runs = sorted(d for d in os.listdir(f"{W}/out") if os.path.exists(f"{W}/out/{d}/run-summary.json") and not d.startswith("x-"))
metrics, findings_rows = [], []
for run in runs:
    o = f"{W}/out/{run}"
    s = json.load(open(f"{o}/run-summary.json"))
    cfg = s["provenance"]["metadata"]["config"]
    # Findings from the current code.
    r = subprocess.run([B, "diagnose", o, "--output", "-"], capture_output=True, text=True)
    f = json.loads(r.stdout)
    for x in f["findings"]:
        findings_rows.append({"run": run, "code": x["code"], "severity": x["severity"],
                              "file": (x["scope"] or {}).get("file", ""),
                              "measured": (x.get("measured") or {}).get("name", ""),
                              "value": (x.get("measured") or {}).get("value", ""), "message": x["message"]})
    qc = table(f"{o}/qc.tsv")
    files = [row["file"] for row in qc]
    ms2 = [num(row["ms2_spectra"]) for row in qc]
    present = [i for i, v in enumerate(ms2) if v and v > 0]
    def zp(col):
        vals = [num(qc[i][col]) for i in present]
        z = robust_z(vals); out = [None] * len(qc)
        for i, v in zip(present, z):
            out[i] = v
        return out
    z_psms, z_tic, z_ms2 = zp("psms"), zp("ms1_tic"), zp("ms2_spectra")
    med_psms = statistics.median([num(qc[i]["psms"]) for i in present]) if present else None
    z_id = zp("ms2_identified_pct")
    dig = {d["file"]: d for d in s["qc"]["digestion"]["files"]}
    z_mc = robust_z([num(dig.get(fn, {}).get("missed_cleavage_pct")) if num(dig.get(fn, {}).get("peptides")) and num(dig[fn]["peptides"]) >= 100 else None for fn in files])
    grad = table(f"{o}/qc.gradient.tsv"); comp = table(f"{o}/qc.composition.tsv")
    for i, fn in enumerate(files):
        row = {"run": run, "unit": "file", "file": fn,
               "ms2_spectra": ms2[i], "psms": num(qc[i]["psms"]),
               "z_psms": z_psms[i], "z_ms1_tic": z_tic[i], "z_ms2": z_ms2[i],
               "psms_over_median": (num(qc[i]["psms"]) / med_psms) if med_psms else None,
               "identified_pct": num(qc[i]["ms2_identified_pct"]), "z_identified": z_id[i],
               "missed_cleavage_pct": num(dig.get(fn, {}).get("missed_cleavage_pct")), "z_missed": z_mc[i]}
        # Gradient: the lowest MS1 TIC (relative to the file median) among interior bins in the MS2 range.
        g = sorted((r for r in grad if r["file"] == fn), key=lambda r: num(r["bin"]))
        acq = [num(r["ms2_acquired"]) or 0 for r in g]; tic = [num(r["ms1_tic"]) or 0 for r in g]
        pos = [a for a in acq if a > 0]
        if pos:
            m2 = statistics.median(pos); rng = [k for k, a in enumerate(acq) if a >= 0.1 * m2]
            first, last = rng[0], rng[-1]; mt = statistics.median(tic) or None
            interior = [k for k in range(first + 1, last) if 0 < k < len(g) - 1]
            row["io002_min_tic_ratio"] = min((tic[k] / mt for k in interior), default=None) if mt else None
            row["io002_no_ms2_bins"] = sum(acq[k] == 0 for k in interior)
            inr = [acq[k] for k in range(first, last + 1)]; mi = statistics.median(inr)
            row["io002_min_ms2_ratio"] = min((acq[k] / mi for k in interior), default=None) if mi else None
        # Composition: C and the lowest other residue, with the count expected among observed residues.
        c = [r for r in comp if r["file"] == fn]
        total = sum(num(r["observed"]) or 0 for r in c)
        for r in c:
            exp_n = (num(r["expected_fraction"]) or 0) * total
            r["_exp_n"] = exp_n
        cys = [r for r in c if r["residue"] == "C"]
        if cys:
            row["C_log2"] = num(cys[0]["log2_ratio"]); row["C_expected_n"] = cys[0]["_exp_n"]
        others = [(num(r["log2_ratio"]), r["residue"], r["_exp_n"]) for r in c if r["residue"] != "C" and num(r["log2_ratio"]) is not None and r["_exp_n"] >= 500]
        if others:
            lo = min(others); row["min_other_log2"], row["min_other_residue"], row["min_other_expected_n"] = lo
            mrow = [o for o in others if o[1] == "M"]
            row["M_log2"] = mrow[0][0] if mrow else None
        metrics.append(row)
    # Run-level metrics.
    rt = s.get("recommended_tolerances") or {}
    row = {"run": run, "unit": "run", "file": ""}
    pt = cfg.get("precursor_tol", {}).get("ppm")
    if rt.get("precursor") and pt:
        row["mass001_ratio"] = rt["precursor"]["required_ppm"] / min(abs(pt[0]), abs(pt[1]))
    for kind in ("precursor", "fragment"):
        if rt.get(kind):
            b, sg = rt[kind]["bias_ppm"], rt[kind]["sigma_ppm"]
            row[f"{kind}_bias"] = b; row[f"{kind}_sigma"] = sg
            row[f"{kind}_bias_ratio"] = abs(b) / max(2.0, 0.5 * sg)
    try:
        t = pq.read_table(f"{o}/results.sage.parquet", columns=["rank", "is_decoy", "spectrum_q"]).to_pydict()
        row["decoy_psms"] = sum(1 for rk, d, q in zip(t["rank"], t["is_decoy"], t["spectrum_q"]) if rk == 1 and d and q <= 0.01)
    except Exception as e:  # noqa: BLE001
        row["decoy_psms"] = None
    row["decoy_peptides"] = s["qc"]["digestion"]["total"].get("decoy_peptides")
    metrics.append(row)

# Units, planted or clean, and whether each check fired on them.
fired = {}
for x in findings_rows:
    unit = x["file"] if x["code"] in FILE_CHECKS and x["file"] else ""
    fired.setdefault((x["run"], unit, x["code"]), []).append(x)
planted = {}  # (run, unit, check) -> plant
for p in plants:
    if not p["check"] or p["run"] not in runs:
        continue
    if p["unit"] == "file":
        names = p["planted_files"].split(",") if p["planted_files"] else [m["file"] for m in metrics if m["run"] == p["run"] and m["unit"] == "file"]
        for n in names:
            planted[(p["run"], n, p["check"])] = p["plant"]
    else:
        planted[(p["run"], "", p["check"])] = p["plant"]
# Problems found real in the null data and verified by a second search (see report):
# Shen is incompletely alkylated (C +57 variable gains 9,700 PSMs; 56% of C sites +57), the
# Arg-C file not alkylated (C unmodified: 4,255 -> 4,645 PSMs); its FASTA (TrEMBL human) has no
# keratin entries and its one-file run has 9 decoy peptides. These are counted as real positives.
REAL = {("n-shenA", "SP-MOD-001"), ("n-shenB", "SP-MOD-001"), ("n-argc", "SP-MOD-001"), ("p-ioA", "SP-MOD-001"), ("p-ioB", "SP-MOD-001"),
        ("n-argc", "SP-DB-001"), ("n-argc", "SP-ID-001")}
plant_runs = {p["run"] for p in plants if p["plant"] != "none" and p["run"] != "n-etd"}

out = io.StringIO()
out.write("| check | planted units | detected | detection | clean units | false alarms | false-alarm rate | precision | real problems found in nulls |\n|---|---:|---:|---:|---:|---:|---:|---:|---:|\n")
summary = {}
for check in sorted(FILE_CHECKS | RUN_CHECKS):
    file_level = check in FILE_CHECKS
    units = [(m["run"], m["file"]) for m in metrics if (m["unit"] == "file") == file_level]
    tp = fn_ = fp = tn = 0; fps = []; real = 0
    for run, unit in units:
        key = (run, unit if file_level else "", check)
        hit = key in fired
        if (run, check) in REAL:
            real += hit
            continue
        if key in planted:
            tp += hit; fn_ += not hit
        elif run in plant_runs and not (run.startswith("p-io") and file_level):
            continue  # another check's plant: neither clean nor planted for this check
        elif any(k[0] == run and k[1] == unit and unit for k in planted):
            continue  # a file planted for another check
        else:
            fp += hit; tn += not hit
            if hit: fps.append(f"{run}:{unit}")
    det = f"{tp/(tp+fn_):.2f}" if tp + fn_ else "-"
    far = f"{fp/(fp+tn):.3f}" if fp + tn else "-"
    prec = f"{tp/(tp+fp):.2f}" if tp + fp else "-"
    summary[check] = {"tp": tp, "fn": fn_, "fp": fp, "tn": tn, "false_alarms": fps, "real_in_nulls": real}
    out.write(f"| {check} | {tp+fn_} | {tp} | {det} | {fp+tn} | {fp} | {far} | {prec} | {real} |\n")

# Null distributions of each metric (clean units only).
clean_runs = [r for r in runs if r.startswith("n-")]
def dist(col, unit, runs_=clean_runs, absval=False):
    v = sorted((abs(m[col]) if absval else m[col]) for m in metrics if m["run"] in runs_ and m["unit"] == unit and m.get(col) is not None)
    if not v:
        return "-"
    q = lambda p: v[min(len(v) - 1, int(round(p * (len(v) - 1))))]
    return f"n={len(v)} min {v[0]:.3g} p1 {q(0.01):.3g} p5 {q(0.05):.3g} p50 {q(0.5):.3g} p95 {q(0.95):.3g} p99 {q(0.99):.3g} max {v[-1]:.3g}"
out.write("\n## Null distributions (clean null runs)\n\n")
for col, unit in [("z_psms", "file"), ("z_ms1_tic", "file"), ("z_ms2", "file"), ("psms_over_median", "file"),
                  ("io002_min_tic_ratio", "file"), ("io002_min_ms2_ratio", "file"), ("io002_no_ms2_bins", "file"), ("identified_pct", "file"),
                  ("z_identified", "file"), ("missed_cleavage_pct", "file"), ("z_missed", "file"), ("C_log2", "file"),
                  ("C_expected_n", "file"), ("min_other_log2", "file"), ("M_log2", "file"), ("mass001_ratio", "run"),
                  ("precursor_bias_ratio", "run"), ("fragment_bias_ratio", "run"), ("decoy_psms", "run"), ("decoy_peptides", "run")]:
    out.write(f"- `{col}`: {dist(col, unit)}\n")
out.write("\n## False alarms\n\n")
for check, v in summary.items():
    if v["false_alarms"]:
        out.write(f"- {check}: {', '.join(v['false_alarms'])}\n")
out.write("\n## Planted units missed\n\n")
for key, plant in planted.items():
    if key not in fired:
        out.write(f"- {key[2]} {key[0]} {key[1]} ({plant})\n")

cols = sorted({k for m in metrics for k in m})
with open(f"{W}/metrics.tsv", "w") as fh:
    w = csv.DictWriter(fh, cols, delimiter="\t"); w.writeheader(); w.writerows(metrics)
with open(f"{W}/findings.tsv", "w") as fh:
    w = csv.DictWriter(fh, ["run", "code", "severity", "file", "measured", "value", "message"], delimiter="\t"); w.writeheader(); w.writerows(findings_rows)
json.dump(summary, open(f"{W}/summary.json", "w"), indent=1)
open(f"{W}/report.md", "w").write(out.getvalue()); print(out.getvalue())
