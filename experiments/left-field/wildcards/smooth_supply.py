#!/usr/bin/env python3
"""Supply of good expansion points for the alpha game (only non-real z: real z have arg 0).
For z = 10^b - d (d Gaussian, 0 < |d| <= RHO) count z whose norm is y-smooth, and report the
smallest alpha = log10|d|/b among them.  Heuristic (S-unit density): for large b only alpha close to
1 - 1/ln(y) is generically available, so alpha -> 0 identities cannot exist; small alpha is sporadic."""
import sys, math, time
import numpy as np
from sympy import primerange

def run(b, y, RHO):
    X = 10 ** b
    r = np.arange(-RHO, RHO + 1, dtype=np.int64)
    dr, di = np.meshgrid(r, r, indexing='ij')
    dr = dr.ravel(); di = di.ravel()
    keep = (dr * dr + di * di <= RHO * RHO) & (di != 0)   # Im z != 0: real z carry no angle
    dr = dr[keep]; di = di[keep]
    zr = X - dr
    N = zr * zr + di * di            # < 9.2e18 for b <= 9
    rem = N.copy()
    for p in primerange(2, y + 1):
        p = np.int64(p)
        m = (rem % p == 0)
        while m.any():
            rem[m] //= p
            m = m & (rem % p == 0)
    hit = rem == 1
    absd = np.sqrt(dr[hit].astype(float) ** 2 + di[hit].astype(float) ** 2)
    alpha = np.log10(absd) / b
    order = np.argsort(alpha)
    best = [(int(dr[hit][k]), int(di[hit][k]), float(alpha[k])) for k in order[:5]]
    return int(hit.sum()), len(N), best, alpha

if __name__ == "__main__":
    y = int(sys.argv[1]) if len(sys.argv) > 1 else 1000
    RHO = int(sys.argv[2]) if len(sys.argv) > 2 else 700
    print(f"y={y} (primes <= y), |d| <= min(RHO={RHO}, 10^b)")
    print(f"heuristic generic floor 1 - 1/ln y = {1 - 1/math.log(y):.3f}")
    for b in range(1, 10):
        rho = min(RHO, 10 ** b - 1)
        t = time.perf_counter()
        nh, nt, best, alpha = run(b, y, rho)
        frac = lambda a: int((alpha <= a).sum())
        print(f"b={b}: candidates={nt:>8} smooth={nh:>6}  #alpha<=0.1:{frac(0.1):>3} <=0.2:{frac(0.2):>4} <=0.3:{frac(0.3):>4}"
              f"  best={[(d0, d1, round(a, 3)) for d0, d1, a in best[:3]]}  ({time.perf_counter()-t:.1f}s)")
