#!/bin/bash
# Pool P1: all z = x + iy (y >= 1) with |z - 10^b| <= D_b whose primitive norm is
# 1000-smooth with at most 6 distinct split primes.  Output in $OUT (scratch).
OUT=${OUT:-/tmp/claude-0/s/048151319241/scratchpad/sv}
B=${B:-1000}
mkdir -p $OUT
run() { nice -n 10 ./sieve $1 $2 $B 3 0 6 > $OUT/b$1_D$2.txt 2>> $OUT/log.txt; }
run 1 8       # alpha <= 0.90
run 2 60      # alpha <= 0.89
run 3 400     # alpha <= 0.87
run 4 2500    # alpha <= 0.85
run 5 3200    # alpha <= 0.70
run 6 4000    # alpha <= 0.60
for b in 7 8 9 10 11 12 13 14 15 16; do run $b 10000; done   # alpha <= 4/b
