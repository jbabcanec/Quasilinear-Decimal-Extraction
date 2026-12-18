#!/bin/bash
# Minimal sum(alpha) per field: <= 4 terms (cap 1.0) and <= 6 terms (cap 0.85); same pools, 240 s limit each.
cd "$(dirname "$0")"
for D in "$@"; do
  extra=""; [ $D = 1 ] && extra="data/quad_D1_r4.jsonl data/quad_D1_r10.jsonl"
  nice -n 10 timeout 240 python3 relsearch.py alpha 1.0 4 0.9 data/relA_D${D}_s4.json pmax=2000 data/lin_D$D.jsonl $extra > data/relA_D${D}_s4.log 2>&1
  nice -n 10 timeout 240 python3 relsearch.py alpha 0.85 6 0.8 data/relA_D${D}_s6.json pmax=2000 data/lin_D$D.jsonl $extra > data/relA_D${D}_s6.log 2>&1
done
