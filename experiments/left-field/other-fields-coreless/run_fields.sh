#!/bin/bash
# Standard linear pools for all class-number-one fields (same parameters).
cd "$(dirname "$0")"
for D in 1 2 3 7 11 19 43 67 163; do
  nice -n 10 python3 candidates.py linear $D 8 0.6 300 10000 1e6 data/lin_D$D.jsonl
done
