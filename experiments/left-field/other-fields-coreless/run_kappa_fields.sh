#!/bin/bash
# kappa-model relation search (<= 4 terms, R <= 2.5) in every field, same pool parameters.
cd "$(dirname "$0")"
for D in 2 3 7 11 19 43 67 163; do
  nice -n 10 timeout 900 python3 relsearch.py kappa 2.5 4 2.5 data/relK_D${D}_s4.json pmax=2000 data/lin_D$D.jsonl > data/relK_D${D}_s4.log 2>&1
done
