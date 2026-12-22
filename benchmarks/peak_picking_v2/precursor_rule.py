#!/usr/bin/env python3
"""PROTOCOL.md precursor rule: max(10, ceil(4 x 1.4826 x MAD)) of the precursor errors (ppm) of the
1% FDR target PSMs of a local_maximum search at 200 ppm.  usage: precursor_rule.py RESULT_DIR"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from pyarrow import parquet

d = Path(sys.argv[1])
t = parquet.read_table(d / "search_first" / "results.sage.parquet",
                       columns=["rank", "is_decoy", "spectrum_q", "precursor_ppm"]).to_pydict()
e = np.array([p for r, dec, q, p in zip(t["rank"], t["is_decoy"], t["spectrum_q"], t["precursor_ppm"])
              if r == 1 and not dec and q <= 0.01])
med = float(np.median(e))
mad = float(np.median(np.abs(e - med)))
print(json.dumps({"psms": int(len(e)), "median_ppm": med, "mad_ppm": mad,
                  "precursor_ppm": max(10, math.ceil(4 * 1.4826 * mad)),
                  "p2_p98": [float(x) for x in np.percentile(e, [2, 98])]}, indent=2))
