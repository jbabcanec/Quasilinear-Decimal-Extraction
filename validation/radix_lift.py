"""Small arithmetic check of radix_lift_2026-12-14.md.

Uses explicit integer coefficients and one division per contribution.
The batched prime algorithm in the note is not implemented here.
"""

import argparse
import json
from math import comb
from pathlib import Path


def times_B(x, y):
    """Multiply x+iy by B=1+i."""
    return x-y, x+y


def power_B(k):
    h, odd = divmod(k, 2)
    x, y = ((1, odd), (-odd, 1), (-1, -odd), (odd, -1))[h % 4]
    return x << h, y << h


def setup(position, guard):
    if position < 1 or not 1 <= guard <= 4096:
        raise ValueError("require a positive position and guard in 1..4096")
    # For small positions divide the lifted answer by an integer scale
    # before any modular reduction. This padding is only a finite base case.
    n = max(position-1, 512, 8*(guard+4))
    N = n+1
    L = (N+1).bit_length()
    H = (L+1).bit_length()
    J = max(64, (L+H-1)//H)
    m = (n//8)*8
    s = 8*((max((N+J-1)//J, 2*(guard+L+8))+7)//8)
    d = (m//s).bit_length()-1
    if d < 1:
        raise ValueError("lift requires m >= 2s")
    r = 4*((s+4*d-1)//(4*d))
    W = (5**n) << (n-m//2)
    mask = (1 << (s//2))-1
    chunks = []
    while W:
        chunks.append(W & mask)
        W >>= s//2
    if not (r <= s and r*d >= s and m >= s*(1 << d)):
        raise ArithmeticError("invalid tail estimate")
    return n, m, s, r, chunks


def row(r):
    """[x^h](1-x)^r/(1-Bx) for 0 <= h < r."""
    x = y = 0
    choose = 1
    out = []
    for h in range(r):
        x, y = times_B(x, y)
        x += choose
        out.append((x, y))
        choose = -choose*(r-h)//(h+1)
    return out


def contributions(m, s, r, chunks):
    """Yield denominator index and complex numerator, before projection."""
    low = row(r)
    upper = 0
    for j in reversed(range(len(chunks))):
        upper = (upper << (s//2)) + chunks[j]
        a = m+j*s
        for k in range(m if j == 0 else s):
            x, y = power_B(k)
            yield a-k, upper*x, upper*y
        for k in range(1, r+1):
            x, y = low[r-k]
            yield a+k, chunks[j]*x, chunks[j]*y


def extract(position, guard=96):
    n, m, s, r, chunks = setup(position, guard)
    padding = 10**(n-position+1)
    unit = 1 << guard
    total = count = 0
    for index, _, imag in contributions(m, s, r, chunks):
        den = padding*index
        total += ((-4*imag % den)*unit)//den
        count += 1
    # Error <= 4*len(chunks)*2^(-s/2) / padding before floor rounding.
    scale = padding << (s//2)
    tail = (4*len(chunks)*unit+scale-1)//scale
    digit, rem = divmod((total % unit)*10**12, unit)
    if min(rem, unit-rem) <= (count+tail)*10**12:
        raise ArithmeticError("interval touches a decimal boundary")
    return f"{digit:012d}"


def check():
    if not __debug__:
        raise RuntimeError("run without -O to enable the assertions")
    checked = 0
    for position, guard in ((1, 96), (1099, 96), (2346, 24), (4096, 96)):
        n, m, s, r, chunks = setup(position, guard)
        # Construct the full polynomial independently, then check each
        # coefficient of (P(B)-P(x))/(B-x) by exact synthetic division.
        degree = m + s*(len(chunks)-1) + r
        polynomial = [0]*(degree+1)
        for j, value in enumerate(chunks):
            for k in range(r+1):
                polynomial[m+s*j+k] += (-1)**k * comb(r, k)*value
        observed = [[0, 0] for _ in range(degree+1)]
        for index, x, y in contributions(m, s, r, chunks):
            observed[index][0] += x
            observed[index][1] += y
        x = y = 0
        for k in range(degree, 0, -1):
            x, y = times_B(x, y)
            x += polynomial[k]
            assert observed[k] == [x, y], (position, k)
            checked += 1
        assert times_B(x, y) == (10**n, 0)
        assert (4*len(chunks) << (s//2 + guard)) * m**m * r**r < (m+r)**(m+r)
    report = Path(__file__).with_name("atom_extract_2026-12-14.json")
    cases = [c for c in json.loads(report.read_text(encoding="utf-8"))["cases"]
             if c["position"] <= 10000]
    for case in cases:
        assert extract(case["position"]) == case["digits"], case["position"]
    try:
        extract(1000, guard=8)
    except ArithmeticError as error:
        assert "decimal boundary" in str(error)
    else:
        raise AssertionError("guard 8 should not certify a twelve-digit window")
    print(f"PASS {checked} quotient coefficients, 4 scales and tail bounds, "
          f"{len(cases)} archived windows, 1 low-guard rejection")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("position", type=int, nargs="?")
    parser.add_argument("--check", action="store_true")
    parser.add_argument("--guard", type=int, default=96)
    args = parser.parse_args()
    if args.check:
        check()
    if args.position is not None:
        print(extract(args.position, args.guard))
    elif not args.check:
        parser.error("supply a position or --check")
