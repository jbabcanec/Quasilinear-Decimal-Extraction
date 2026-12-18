#!/bin/bash
# Pool P2: larger factor base (1e5), alpha <= ~0.45, at most 8 split primes.
OUT=${OUT:-/tmp/claude-0/s/048151319241/scratchpad/sv2}
B=100000
mkdir -p $OUT
run() { nice -n 10 ./sieve $1 $2 $B 3 0 8 > $OUT/b$1_D$2.txt 2>> $OUT/log.txt; }
run 1 3; run 2 8; run 3 23; run 4 64; run 5 178; run 6 502; run 7 1413; run 8 3982
for b in 9 10 11 12 13 14; do run $b 10000; done
