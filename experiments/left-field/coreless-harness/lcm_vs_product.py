#!/usr/bin/env python3
"""log2 lcm versus log2 product of the tail denominators m (5-series: odd m in (n, 1.43n]; 41: m = 1 mod 4 in (0.4n, 0.69n])."""
import math, numpy as np
def lcm_bits(lo, hi, step, start):
    # log2 lcm of {m in (lo, hi], m = start mod step}
    ms = np.arange(start, hi + 1, step, dtype=np.int64); ms = ms[ms > lo]
    prod_bits = np.log2(ms.astype(float)).sum()
    # sieve primes up to hi
    N = hi + 1
    s = np.ones(N, dtype=bool); s[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if s[p]: s[p*p::p] = False
    primes = [int(p) for p in np.nonzero(s)[0]]
    tot = 0.0
    for p in primes:
        # largest power p^k dividing some m in the set
        k = 0; pk = p
        while pk <= hi:
            # does some m in set have p^k | m ? m = start + step*j in (lo,hi]
            # solve start + step j = 0 mod pk
            g = math.gcd(step, pk)
            if (-start) % g == 0:
                # smallest j0 >= 0 with start+step*j0 = 0 mod pk
                st, pkg = step // g, pk // g
                j0 = ((-start) // g * pow(st, -1, pkg)) % pkg if pkg > 1 else 0
                jmin = max(0, -(-(lo + 1 - start) // step))
                # first j >= jmin congruent j0 mod pkg
                j = jmin + ((j0 - jmin) % pkg)
                if start + step * j <= hi:
                    k += 1; pk *= p; continue
            break
        tot += k * math.log2(p)
    return len(ms), prod_bits, tot
for n in (10**5, 10**6):
    # 5-series tail: odd m in (n, 1.43n]
    cnt, pb, lb = lcm_bits(n, int(1.431 * n), 2, 1)
    print(f"n={n} 5-series tail: terms {cnt}, product {pb/n:.2f} n bits, lcm {lb/n:.2f} n bits, ratio {pb/lb:.2f}")
    # 41-series tail, residue class rho: m = 1 mod 4 in (0.4n, 0.69n]
    cnt, pb, lb = lcm_bits(int(0.4 * n), int(0.69 * n), 4, 1)
    print(f"n={n} 41-series one rho: terms {cnt}, product {pb/n:.2f} n bits, lcm {lb/n:.2f} n bits, ratio {pb/lb:.2f}")
