"""Item 3: a nearly balanced base X = 2^a 5^c is an exact power-of-ten candidate in disguise.

If c >= a:  2^(c-a) (X - d) = 10^c - 2^(c-a) d.     If a > c:  5^(a-c) (X - d) = 10^a - 5^(a-c) d.
The positive rational factor does not change the argument, the head length is n/max(a,c) in both
forms (terms m with max(a,c) m <= n), and the tail size at the head boundary is identical, so
alpha_eff(X, d) = log10|d'| / max(a,c) with d' the scaled d.  This script checks the equivalence
on every candidate of the old Gaussian pool (X = 2^a 5^c <= 10^9, d in {-i, -1-i, 1-i}), and
measures alpha_eff directly from the series (size of the first tail term) for a few of them."""
import math
from fractions import Fraction

import mpmath
mpmath.mp.dps = 50


def tail_alpha(X, d, n=2000):
    """measured: log10 |10^n d^M / X^M| / n at the head boundary M = floor(n / max(a,c))."""
    a = c = 0
    x = X
    while x % 2 == 0:
        x //= 2; a += 1
    while x % 5 == 0:
        x //= 5; c += 1
    assert x == 1
    M = n // max(a, c)
    v = n * math.log10(10) + M * (math.log10(abs(complex(*d))) - math.log10(X))
    return v / n, M


rows = []
for a in range(0, 30):
    for c in range(0, 13):
        X = 2 ** a * 5 ** c
        if X < 4 or X > 10 ** 9:
            continue
        for d in [(0, -1), (-1, -1), (1, -1)]:
            if c >= a:
                k = 2 ** (c - a); b = c
            else:
                k = 5 ** (a - c); b = a
            dp = (k * d[0], k * d[1])
            alpha_pow10 = math.log10(math.hypot(*dp)) / b
            alpha_meas, M = tail_alpha(X, d)
            # same argument?
            z = mpmath.mpc(X - d[0], -d[1])
            zp = mpmath.mpc(10 ** b - dp[0], -dp[1])
            assert abs(mpmath.arg(z) - mpmath.arg(zp)) < mpmath.mpf(10) ** -45
            rows.append((alpha_pow10, X, a, c, d, b, dp, alpha_meas))
            assert abs(alpha_meas - alpha_pow10) < 2e-3 + max(a, c) / 2000, (X, d, alpha_meas, alpha_pow10)
rows.sort()
print(f"{len(rows)} unbalanced candidates checked: identical argument, identical head length, "
      f"alpha_eff equal to the power-of-ten form (measured vs formula within rounding)")
print("cheapest 12 (alpha, X=2^a5^c, d  ->  10^b - d'):")
for r in rows[:12]:
    al, X, a, c, d, b, dp, am = r
    print(f"  alpha={al:.4f} (measured {am:.4f})  X={X}=2^{a}5^{c}  d={d}  ->  10^{b} - ({dp[0]}{dp[1]:+d}i)")
print("\npenalty per unit of imbalance at fixed max(a,c)=b:  extra 5 -> +log10(2)/b = 0.301/b ;  extra 2 -> +log10(5)/b = 0.699/b")
for b in (1, 2, 3, 5, 8):
    print(f"  b={b}: one extra 5 costs alpha +{math.log10(2)/b:.3f}  (R +{4.73*math.log10(2)/b/b:.3f} at small alpha);"
          f" one extra 2 costs +{math.log10(5)/b:.3f}")
