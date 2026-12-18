"""Shared utilities for the Gaussian coreless search.

A candidate is a Gaussian integer z = x + i y (y >= 1) near X = 10^b, written
z = X - d.  Its tail precision fraction is alpha = log10|d| / b.  Only the
direction of z matters for an arctangent identity: arg(M z) = arg(z) for any
positive integer M, so non-primitive z are representations of the primitive
direction w = z / gcd(x, y) (this is how unbalanced bases 2^a 5^c enter: they
are rescaled to 10^max(a,c)).

Directions are identified by their exponent vector over split primes:
for every split p fix pi_p = a + b i with a > b > 0, and record
e_p = v_{pi_p}(w) - v_{conj pi_p}(w).  Then
    arg(z) = sum_p e_p * theta_p + k * pi/4,   theta_p = arg(pi_p),
with an integer k (contributions of 1+i and units).  A relation sum_j c_j e_j = 0
gives sum_j c_j arg(z_j) = (sum_j c_j k_j) * pi/4 exactly.
"""
import math
from functools import lru_cache

LOG10N_REF = 6.0      # reference position n = 1e6 for the cost model


@lru_cache(maxsize=None)
def gaussian_generator(p):
    """(a, b) with a^2 + b^2 = p, a > b > 0 (p = 1 mod 4 prime)."""
    # sqrt(-1) mod p, then Cornacchia / Euclid
    for c in range(2, p):
        s = pow(c, (p - 1) // 4, p)
        if s * s % p == p - 1:
            break
    r0, r1 = p, s
    lim = math.isqrt(p)
    while r1 > lim:
        r0, r1 = r1, r0 % r1
    a = r1
    b = math.isqrt(p - a * a)
    assert a * a + b * b == p
    if a < b:
        a, b = b, a
    return a, b


def exponent_vector(xp, yp, normfac):
    """xp + i yp primitive; normfac = {p: e} of its norm (2 allowed).
    Returns dict p -> signed exponent for split p."""
    vec = {}
    for p, e in normfac.items():
        if p == 2:
            continue
        a, b = gaussian_generator(p)
        # pi = a + b i divides w  <=>  w * conj(pi) = (xa + yb) + i(ya - xb) = 0 mod p
        if (xp * a + yp * b) % p == 0 and (yp * a - xp * b) % p == 0:
            vec[p] = e
        else:
            assert (xp * a - yp * b) % p == 0 and (yp * a + xp * b) % p == 0, (xp, yp, p)
            vec[p] = -e
    return vec


def quarter_turns(x, y, vec):
    """k with arg(x+iy) = sum e_p theta_p + k pi/4 (float; checked)."""
    ang = math.atan2(y, x)
    for p, e in vec.items():
        a, b = gaussian_generator(p)
        ang -= e * math.atan2(b, a)
    k = ang / (math.pi / 4)
    kr = round(k)
    assert abs(k - kr) < 1e-6, (x, y, vec, k)
    return kr


def tail_cost(alpha, b, log10n=LOG10N_REF):
    """Tail binary-splitting size per output digit (units of n digits):
    alpha/(1-alpha) * (1 + log10(n)/b)."""
    if alpha <= 0:
        return 0.0
    return alpha / (1.0 - alpha) * (1.0 + log10n / b)


def kappa_cost(alpha, b):
    """Relative tail cost alpha/(b(1-alpha)); times ~4.73 = fraction of one
    Chudnovsky computation (model of the floors-and-loopholes agent)."""
    if alpha <= 0:
        return 0.0
    return alpha / (b * (1.0 - alpha))


def gmul(a, b):
    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def gpow(a, e):
    r = (1, 0)
    while e:
        if e & 1:
            r = gmul(r, a)
        a = gmul(a, a)
        e >>= 1
    return r


def verify_exact(terms, k):
    """terms = [(c_j, (x_j, y_j))]; claim sum c_j arg(z_j) = k pi/4.
    Exact check: P = prod z_j^{c_j} (z_j^{-1} ~ conj z_j) times (1-i)^k must be a
    positive real integer, which proves sum c_j arg z_j = k pi/4 (mod 2 pi);
    the multiple of 2 pi is then fixed by a 50-digit numerical evaluation."""
    import mpmath
    P = (1, 0)
    for c, (x, y) in terms:
        z = (x, y) if c > 0 else (x, -y)
        P = gmul(P, gpow(z, abs(c)))
    kk = k % 8
    P = gmul(P, gpow((1, -1), kk))
    exact_ok = (P[1] == 0 and P[0] > 0)
    with mpmath.workdps(60):
        s = mpmath.fsum(c * mpmath.atan2(y, x) for c, (x, y) in terms)
        ratio = s / (mpmath.pi / 4)
        num_ok = abs(ratio - k) < mpmath.mpf(10) ** -50
    return exact_ok and num_ok


def verify_numeric(terms, k, dps=1100):
    import mpmath
    with mpmath.workdps(dps):
        s = mpmath.fsum(c * mpmath.atan2(y, x) for c, (x, y) in terms)
        err = abs(s - k * mpmath.pi / 4)
        return err < mpmath.mpf(10) ** -(dps - 50), err
