"""Certified direct windows via beta integrals, with no prefix of pi.

This small reference materializes the binomial recurrence as exact integers.
Only modular projections of the coefficients enter the digit accumulator.
See beta_projection_2026-12-14.md for the identity, limits and proof.
"""
import argparse
from fractions import Fraction
from math import comb, isqrt

WIDTH = 12
MIN_SHIFT = 256


def gmul(x, y):
    """Multiply Gaussian integer pairs exactly."""
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def gpow(x, n):
    if n < 0:
        raise ValueError("negative Gaussian exponent")
    z = (1, 0)
    while n:
        if n & 1:
            z = gmul(z, x)
        n >>= 1
        if n:
            x = gmul(x, x)
    return z


def families(n):
    """Return (B, m, V, first_k) for the real and Gaussian sums, in order.

    The first V includes the factor 2. The second V excludes the -4
    applied at imaginary projection. Both families exclude (-1)**n.
    """
    if n < 0:
        raise ValueError("negative shift")
    m, parity = divmod(n, 2)
    real = ((-4, 0), m, (2*(-1)**m * 2**parity, 0), 0)
    q, r = divmod(n, 3)
    unit = ((1, 0), (0, -1), (-1, 0), (0, 1))[q % 4]
    small = ((1, 0), (2, 0), (1, -1))[r]
    V = gmul(gpow((-1, 2), n), gmul(unit, small))
    gaussian = ((2, 2), 2*q + r//2, V, 1)
    return real, gaussian


def tail_bound(n):
    """Rational bound on both omitted tails of 10**n * pi before padding."""
    if n < 0:
        raise ValueError("negative shift")

    def peak(m):
        # Maximum of x**m (1-x)**n on [0,1], with 0**0 interpreted as 1.
        return Fraction(m**m * n**n, (m+n)**(m+n))

    norm = (1, 4, 2)[n % 3] * 5**n
    ceil_abs_v = isqrt(norm-1)+1
    return (2 * 2**(n % 2) * peak(n//2) / 3
            + 4 * ceil_abs_v * peak(2*n//3))


def certify(total, count, tail, guard):
    """Check a sum of count dyadic floors with an additional absolute tail.

    The accumulator may differ by an integer multiple of 2**guard.
    The caller must already have divided the tail by any padding scale.
    """
    if guard < 1 or count < 0 or tail < 0:
        raise ValueError("invalid certificate inputs")
    unit = 1 << guard
    err = count + (tail*unit).__ceil__()
    digit, remainder = divmod((total % unit) * 10**WIDTH, unit)
    if min(remainder, unit-remainder) <= err * 10**WIDTH:
        raise ArithmeticError("interval crosses a decimal boundary")
    return f"{digit:0{WIDTH}d}"


def _weights(B, n, last_s):
    """Yield W_s for s=0..last_s, with W_(-1)=0."""
    x, y = 0, 0
    choose = 1
    for s in range(last_s+1):
        x, y = gmul(B, (x, y))
        x += choose
        yield x, y
        choose = -choose*(n-s)//(s+1) if s < n else 0


def extract(position, guard=96):
    """Return the twelve digits starting at position, one-based, and counters.

    A single fixed-guard pass either certifies the result or raises
    ArithmeticError. This is not an adaptive worst-case algorithm.
    """
    if position < 1 or guard < 1:
        raise ValueError("position and guard must be positive")
    n = max(MIN_SHIFT, position-1)
    padding = n-(position-1)
    scale = 10**padding
    sign = (-1)**n
    total = count = 0
    for B, m, V, first in families(n):
        for s, (x, y) in enumerate(_weights(B, n, m+n-first)):
            k = m+n-s
            if first == 0:
                d = scale*(2*k+1)
                num = sign*V[0]*(x % d)
            else:
                d = scale*k
                num = -4*sign*((V[0] % d)*(y % d) + (V[1] % d)*(x % d))
            total += ((num % d) << guard)//d
            count += 1

    tail = tail_bound(n)/scale
    digits = certify(total, count, tail, guard)
    return digits, dict(position=position, guard=guard, padding=padding,
                        terms=count, tail_units=(tail*(1 << guard)).__ceil__(),
                        certified=True)


def check():
    """Compare the finite triangle with the defining binomial expansion."""
    checked = 0
    for n in range(31):
        for B, m, V, first in families(n):
            full = gmul(gmul(V, gpow(B, m)), gpow((1-B[0], -B[1]), n))
            if full != ((2 if first == 0 else 1)*10**n, 0):
                raise AssertionError(("scale", n, B))
            for s, w in enumerate(_weights(B, n, m+n-first)):
                k = m+n-s
                x, y = 0, 0
                for j in range(max(0, k-m), n+1):
                    a, b = gpow(B, m+j-k)
                    weight = (-1)**j * comb(n, j)
                    x += weight*a
                    y += weight*b
                if gmul(((-1)**n, 0), w) != (x, y):
                    raise AssertionError(("triangle", n, B, s))
                checked += 1
    print(f"PASS {checked} exact coefficients and 62 Gaussian scales")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("position", nargs="?", type=int)
    parser.add_argument("--guard", type=int, default=96)
    parser.add_argument("--check", action="store_true")
    args = parser.parse_args()
    if args.check:
        check()
    if args.position is not None:
        print(extract(args.position, args.guard)[0])
    elif not args.check:
        parser.error("supply a position or --check")
