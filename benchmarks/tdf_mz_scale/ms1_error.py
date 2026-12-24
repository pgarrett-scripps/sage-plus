#!/usr/bin/env -S uv run --quiet --script
# /// script
# requires-python = ">=3.11"
# dependencies = ["numpy", "pandas", "pyarrow", "zstandard"]
# ///
"""MS1 peak error against theoretical m/z on both TOF scales, and the scale difference per file.

ms1_error.py RESULTS diff | ms1_error.py RESULTS ms1 SET...   (RESULTS: the folder run.py wrote)"""

import json
import os
import sqlite3
import struct
import sys
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq
import zstandard

O = os.path.join(sys.argv[1], "")
P = 1.007276466


def scales(p):
    c = sqlite3.connect(f"file:{p}/analysis.tdf?mode=ro", uri=True)
    c.row_factory = sqlite3.Row
    g = dict(tuple(r) for r in c.execute("select Key,Value from GlobalMetadata"))
    lo, hi = float(g["MzAcqRangeLower"]), float(g["MzAcqRangeUpper"])
    if g.get("AcquisitionSoftware") == "Bruker otofControl":
        lo -= 5
        hi += 5
    n = int(g["DigitizerNumSamples"])
    a = lo**0.5
    s = (hi**0.5 - a) / n
    cal = {r["Id"]: dict(r) for r in c.execute("select * from MzCalibration")}
    fr = {
        r[0]: tuple(r[1:])
        for r in c.execute("select Id,MzCalibration,T1,T2,MsMsType,TimsId from Frames")
    }

    def model(f):
        cid, t1, t2 = fr[f][:3]
        m = cal[cid]
        assert m["ModelType"] == 1 and m["C3"] == 0
        c1 = m["C1"] * (
            1 + (m["dC1"] * (m["T1"] - t1) + m["dC2"] * (m["T2"] - t2)) / 1e6
        )
        a1 = 1e6 / c1**0.5
        a2 = m["C2"] * m["C1"] / c1

        def mz(t):
            fl = (
                np.asarray(t, float) * m["DigitizerTimebase"]
                + m["DigitizerDelay"]
                - m["C0"]
            )
            x = 2 * fl / (a1 + np.sqrt(a1 * a1 + 4 * a2 * fl))
            return x * x - m["C4"]

        return mz

    return (
        c,
        fr,
        (lambda t: (a + s * np.asarray(t, float)) ** 2),
        (lambda z: (np.sqrt(z) - a) / s),
        model,
    )


def diff(p):
    _c, fr, lin, inv, model = scales(p)
    fs = [f for f in fr if fr[f][3] == 0]
    pts = np.array([200, 300, 400, 600, 800, 1000, 1200, 1500.0])
    d = np.array(
        [
            (lin(inv(pts)) / model(f)(inv(pts)) - 1) * 1e6
            for f in fs[:: max(1, len(fs) // 50)]
        ]
    )
    return pts, np.median(d, 0), np.ptp(d, 0).max()


def frame(fh, off, dctx):
    fh.seek(off)
    size, ns = struct.unpack("<II", fh.read(8))
    b = dctx.decompress(fh.read(size - 8), max_output_size=1 << 28)
    q = len(b) // 4
    u = np.frombuffer(b, np.uint8).reshape(4, q)
    w = (
        u[0].astype(np.uint32)
        | u[1].astype(np.uint32) << 8
        | u[2].astype(np.uint32) << 16
        | u[3].astype(np.uint32) << 24
    )
    cnt = np.empty(ns, int)
    cnt[:-1] = w[1:ns] // 2
    cnt[-1] = (q - ns) // 2 - cnt[:-1].sum()
    pk = w[ns:]
    dt = pk[0::2].astype(np.int64)
    it = pk[1::2].astype(float)
    st = np.concatenate([[0], np.cumsum(cnt)])
    cs = np.cumsum(dt)
    base = np.where(st[:-1] > 0, cs[np.maximum(st[:-1] - 1, 0)], 0)
    base[st[:-1] == 0] = 0
    return cs - np.repeat(base, cnt) - 1, it, st


def ms1(p, run, n=4000):
    f = p.split("/")[-1]
    t = pq.read_table(
        O + run + "/search/results.sage.parquet",
        columns=[
            "filename",
            "scannr",
            "rank",
            "is_decoy",
            "spectrum_q",
            "calcmass",
            "charge",
        ],
    ).to_pandas()
    t = t[
        (t.filename == f) & (t["rank"] == 1) & ~t.is_decoy & (t.spectrum_q <= 0.001)
    ].drop_duplicates("scannr")
    t = t.sample(min(n, len(t)), random_state=1)
    c, fr, lin, inv, model = scales(p)
    pre = {
        r[0]: tuple(r[1:])
        for r in c.execute("select Id,Parent,ScanNumber,MonoisotopicMz from Precursors")
    }
    rows = sorted(
        (pre[int(s)][0], pre[int(s)][1], pre[int(s)][2], m / z + P)
        for s, m, z in zip(t.scannr, t.calcmass, t.charge)
    )
    d = zstandard.ZstdDecompressor()
    out = []
    last = None
    with open(p + "/analysis.tdf_bin", "rb") as fh:
        for par, sc, rec, mz in rows:
            if par != last:
                tof, it, st = frame(fh, fr[par][4], d)
                last = par
                mod = model(par)
            a, b = st[max(0, int(sc) - 12)], st[min(len(st) - 1, int(sc) + 13)]
            x, y = tof[a:b], it[a:b]
            lo, hi = inv(mz * (1 - 35e-6)), inv(mz * (1 + 35e-6))
            k = (x >= lo) & (x <= hi)
            if not k.any():
                continue
            x, y = x[k], y[k]
            u = np.unique(x)
            h = np.array([y[abs(x - v) <= 2].sum() for v in u])
            v = u[h.argmax()]
            q = abs(x - v) <= 3
            tt = np.average(x[q], weights=y[q])
            out.append(
                (
                    mz,
                    (lin(tt) / mz - 1) * 1e6,
                    (float(mod(tt)) / mz - 1) * 1e6,
                    ((rec / mz - 1) * 1e6 if rec else np.nan),
                    y[q].sum(),
                )
            )
    return np.array(out), len(rows)


def st(v):
    v = v[~np.isnan(v)]
    m = np.median(v)
    return f"{m:+.2f} (MAD {np.median(abs(v - m)):.2f})"


if __name__ == "__main__":
    if sys.argv[2] == "diff":
        for d in sorted(os.listdir(O)):
            if d.endswith("linear-20"):
                for p in json.loads(Path(O + d + "/config.json").read_text())[
                    "mzml_paths"
                ]:
                    pts, m, r = diff(p)
                    print(
                        f"{d[:-10]:22s}",
                        p.split("/")[-1][:44].ljust(45),
                        " ".join(f"{a:+6.1f}" for a in m),
                        f"| median {np.median(m):+.1f} maxabs {abs(m).max():.1f} drift {r:.2f}",
                        flush=True,
                    )
    else:
        for n in sys.argv[3:]:
            for p in json.loads(Path(O + n + "-linear-20/config.json").read_text())[
                "mzml_paths"
            ]:
                r, N = ms1(p, n + "-linear-20")
                print(
                    n,
                    p.split("/")[-1],
                    f"{len(r)}/{N}",
                    "linear",
                    st(r[:, 1]),
                    "calibrated",
                    st(r[:, 2]),
                    "recorded precursor",
                    st(r[:, 3]),
                    f"| within 5 ppm: linear {np.mean(abs(r[:, 1]) <= 5):.1%} calibrated {np.mean(abs(r[:, 2]) <= 5):.1%} recorded {np.nanmean(abs(r[:, 3]) <= 5):.1%}",
                )
                for lo, hi in ((300, 500), (500, 700), (700, 900), (900, 1300)):
                    k = (r[:, 0] >= lo) & (r[:, 0] < hi)
                    print(
                        f"    {lo}-{hi} n={k.sum()}: linear {st(r[k, 1])} calibrated {st(r[k, 2])}",
                        flush=True,
                    )
