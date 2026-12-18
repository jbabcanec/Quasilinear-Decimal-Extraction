#!/usr/bin/env python3
"""Baseline: compute pi with arb (Chudnovsky inside FLINT) to N+w digits, then
read the w-digit window at 1-based position N. Prints window and wall time."""
import sys, time
from flint import arb, ctx, fmpz

REF = "/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt"

def window_arb(N, w=12, guard=20):
    t0 = time.perf_counter()
    ctx.prec = int((N + w + guard) * 3.3219280948873626) + 64
    p = arb.pi()
    t1 = time.perf_counter()
    # floor(10^(N-1+w) * pi) mod 10^w
    x = p * arb(fmpz(10) ** (N - 1 + w))
    f = x.floor().unique_fmpz()
    t2 = time.perf_counter()
    return int(f) % 10**w, t1 - t0, t2 - t0

if __name__ == "__main__":
    s = open(REF).read()
    for N in [int(a) for a in sys.argv[1:]] or [1000, 10000, 100000, 1000000]:
        W, tp, tt = window_arb(N)
        ref = s[N + 1:N + 13]
        print(f"N={N:>8} arb window={W:012d} ref={ref} ok={str(W).zfill(12)==ref} t_pi={tp:.4f}s t_total={tt:.4f}s")
