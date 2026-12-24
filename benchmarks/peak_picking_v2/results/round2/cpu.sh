#!/usr/bin/env bash
# Adoption condition 4: conversion CPU of segment against local maximum, same binary, one thread,
# 300 spectra of a tuning file per family, alternating twice. Writes cpu.tsv and cpu.json.
set -uo pipefail
D=$(cd "$(dirname "$0")" && pwd); bin=$1; out=$D/out; mkdir -p "$out"
printf "family\tarm\trep\twall_s\tuser_s\tsys_s\tmaxrss_kb\n" > "$D/cpu.tsv"
run() { /usr/bin/time -f "%e\t%U\t%S\t%M" -o "$out/t" "$bin" "$2" --mzML --singleThreaded=1 -o "$out" \
  --outfile x.mzML --filter "index [$3]" --filter "$4" >/dev/null 2>&1; printf "%s\t%s\t%s\t%s\n" "$1" "$5" "$6" "$(tail -1 "$out/t")" >> "$D/cpu.tsv"; rm -f "$out/x.mzML"; }
while IFS=$'\t' read -r fam path win seg; do
  for rep in 1 2; do
    run "$fam" "$path" "$win" "peakPicking false 1-" local_maximum $rep
    run "$fam" "$path" "$win" "$seg" segment $rep
  done
done < "$D/files.tsv"
python3 - "$D" <<'PY'
import csv, json, sys
d = sys.argv[1]; rows = list(csv.DictReader(open(f"{d}/cpu.tsv"), delimiter="\t"))
out = {}
for fam in {r["family"] for r in rows}:
    u = lambda a: sum(float(r["user_s"]) + float(r["sys_s"]) for r in rows if r["family"] == fam and r["arm"] == a)
    out[fam] = u("segment") <= 2 * u("local_maximum")
    out[fam + "_ratio"] = u("segment") / u("local_maximum")
json.dump(out, open(f"{d}/cpu.json", "w"), indent=2); print(out)
PY
