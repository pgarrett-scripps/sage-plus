#!/usr/bin/env bash
# usage: arm_v2.sh DATASET ARM MSCONVERT  (run inside ajs; results in ~/Data/scratch/picker/results-v2)
set -euo pipefail
P=$HOME/Data/scratch/picker
cd "$P/bench-v2/benchmarks/peak_picking_v2"
free=$(df --output=avail -BG "$HOME/Data" | tail -1 | tr -dc 0-9)
if [ "$free" -lt "${MIN_FREE_GB:-130}" ]; then echo "only ${free} GB free on ~/Data (need ${MIN_FREE_GB:-130}); not starting" >&2; exit 3; fi
out="${OUT:-$P/results-v2}"
trap 'rm -rf "$out/$1/$2.partial/mzml"' EXIT
uv run -q -p 3.12 --with numpy --with pyarrow python -I run_v2.py "$1" "$2" \
  --data "$HOME/Data/public/rawbridge" --data "$HOME/Data" \
  --fasta human="$HOME/Data/fasta/human_and_contaminants.fasta" \
  --fasta three_species="$HOME/Data/PXD028735/reference/three_species.fasta" \
  --fasta bovine="$HOME/Data/fasta/bos_taurus_UP000009136_reviewed.fasta" \
  --fasta arabidopsis="$HOME/Data/fasta/arabidopsis_UP000006548_reviewed.fasta" \
  --msconvert "$3" --sage "$HOME/Data/scratch/rawbridge_2026_12/bin-16ddd78" --out "${OUT:-$P/results-v2}" ${EXTRA:-}
