#!/usr/bin/env bash
# search.sh NAME...: run each validation search once (skip if its run-summary.json exists).
set -uo pipefail
W=$HOME/Data/scratch/findings_val_2026_12; B=$HOME/Data/scratch/findings_2026_12/bin-head; T=${AJS_CPU:-8}
for name in "$@"; do
  o=$W/out/$name
  if [ -s $o/run-summary.json ]; then echo "$name: done already"; continue; fi
  rm -rf $o; s=$(date +%s)
  RAYON_NUM_THREADS=$T $B $W/cfg/$name.json -o $o --threads $T --disable-telemetry-i-dont-want-to-improve-sage > $W/logs/$name.stdout 2> $W/logs/$name.stderr
  rc=$?; echo "$name exit $rc $(( $(date +%s) - s ))s psms $(python3 -c "import json;print(json.load(open('$o/run-summary.json'))['psms_at_one_percent_fdr'])" 2>/dev/null)"
  rm -f $o/results.sage.pin $o/matched_fragments.sage.parquet
  [ $rc = 0 ] || exit $rc
done
