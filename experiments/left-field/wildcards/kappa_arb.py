#!/usr/bin/env python3
"""Per-digit cost of the alpha-game tails vs pi, both in FLINT/arb (C), one quantity per process.
usage: kappa_arb.py pi P            -> time arb.pi at P digits
       kappa_arb.py atan x P        -> time arb(1/x).atan() at P digits
       kappa_arb.py tail N c a e dr di  -> the actual three-term tail via acb 2F1 at the precision it needs
"""
import sys, time, math
from flint import arb, acb, ctx, fmpz

def bits(P): return int(P * 3.3219280948873626) + 64

kind = sys.argv[1]
if kind == "pi":
    P = int(sys.argv[2]); ctx.prec = bits(P)
    t = time.perf_counter(); arb.pi(); print(f"pi P={P} {time.perf_counter()-t:.4f}")
elif kind == "atan":
    x, P = int(sys.argv[2]), int(sys.argv[3]); ctx.prec = bits(P)
    t = time.perf_counter(); (arb(1) / x).atan(); print(f"atan(1/{x}) P={P} {time.perf_counter()-t:.4f}")
elif kind == "tail":
    N, c, a, e, dr, di = map(int, sys.argv[2:8]); n = N - 1
    X = 2 ** a * 5 ** e
    M = min([n // a] if a else [10**18] + []) if not e else min(([n // a] if a else []) + [n // e])
    M1 = M + 1
    u, v = n - a * M1, n - e * M1
    absd = math.hypot(dr, di)
    mag10 = (M1 * math.log2(absd) + u + v * math.log2(5)) * math.log10(2)
    P = int(mag10) + 40
    ctx.prec = bits(P)
    t = time.perf_counter()
    z = acb(dr, di) / X
    S = z.hypgeom_2f1(1, M1, M1 + 1) / M1          # sum_r z^r/(M1+r)
    lead = acb(fmpz(dr), fmpz(di)) ** M1 * arb(2) ** u * arb(5) ** v
    T = -(c * (lead * S)).imag
    f = T - T.floor()
    dt = time.perf_counter() - t
    print(f"tail N={N} X={X} d=({dr},{di}) digits={mag10:.0f} {dt:.4f} frac={f.mid().str(10)} rad={f.rad().str(3)}")
