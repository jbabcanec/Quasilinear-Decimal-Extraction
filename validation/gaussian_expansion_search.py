"""Search for pi identities among Gaussian integers close to 10-smooth integers.

A Gaussian integer w = X - delta has arg(w) = -Im sum_{m>=1} delta^m / (m X^m).
When X = 2^a 5^b the powers of X cancel against 10^n, and two choices of delta
keep the numerators real powers of two:

    G: delta = -i        w = X + i       the Gregory series, odd m only
    D: delta = -/+1 - i  w = X +/- 1 + i numerators +/-2^floor(m/2), m not 0 mod 4

For every candidate the script estimates the exact big-number work a decimal
extractor would be left with (the "core": the terms whose power of two or
five has gone negative), factors the norm, and looks for integer relations
among the arguments that isolate pi.

The cost in seconds is a two-parameter model fitted to the two cores of the
direct engine at position ten million on FLINT, one thread (1 December 2026):
0.545 s per N bits of leftover prime power and 0.653 s per N bits of the
least common multiple of the core denominators, plus 0.02 s per N word
terms. It ranks candidates; it is not a measurement of any new program.

The relation search is exhaustive, within the candidate pool, for relations
with at most MAX_TERMS arguments and modelled total below CAP seconds: every
odd prime of a relation occurs in at least two of its arguments and its
arguments are connected through shared primes, and the search follows exactly
those two conditions.

Usage: python validation/gaussian_expansion_search.py [LOG10_LIMIT=9] [PIECE_BUDGET=1.6] [MAX_TERMS=6] [CAP=3.4]
"""
import itertools
import math
import sys
from fractions import Fraction

import mpmath
from sympy import factorint, Matrix

mpmath.mp.dps = 60
L10 = math.log2(10)
L5 = math.log2(5)


def theta_bits(lo, hi, odd_only):
    """log2 of lcm of the integers (odd ones if odd_only) in (lo, hi], in units of n.
    Uses theta(x) ~ x: a prime p counts when some admissible multiple lies in (lo, hi]."""
    if hi <= lo:
        return 0.0
    total = 0.0
    width = hi - lo
    # primes up to `width` (or width/2 for odd multiples) always have a multiple
    always = width / (2 if odd_only else 1)
    covered = [(0.0, always)]
    k = 1
    while True:
        a, b = lo / k, hi / k
        if b <= always:
            break
        covered.append((max(a, always), b))
        k += 2 if odd_only else 1
        if k > 4000:
            break
    covered.sort()
    end = 0.0
    for a, b in covered:
        a = max(a, end)
        if b > a:
            total += b - a
            end = b
    return total / math.log(2)


def piece_cost(a, b, family):
    """Returns (seconds at ten million digits by the fitted model, details)."""
    if family == "G":
        rate = a + L5 * b              # bits per unit of m (odd m only, X^2 per two)
        two, five, density, odd = a, b, 0.5, True
    else:
        rate = a - 0.5 + L5 * b
        two, five, density, odd = a - 0.5, b, 0.75, False
    if rate <= 0.6:
        return None
    M = L10 / rate
    start = 1.0 / max(two, five) if max(two, five) > 0 else 0.0
    start = min(start, M)
    res2 = max(0.0, two * M - 1.0)
    res5 = L5 * max(0.0, five * M - 1.0)
    core_terms = density * (M - start)
    lcm = theta_bits(start, M, odd)
    word_terms = density * start
    seconds = 0.545 * (res2 + res5) + 0.653 * lcm + 0.02 * word_terms
    return seconds, dict(M=M, start=start, res2=res2, res5=res5, lcm=lcm,
                         core_terms=core_terms, word_terms=word_terms)


def gaussian_prime(p):
    for u in range(1, int(math.isqrt(p)) + 1):
        v2 = p - u * u
        v = math.isqrt(v2)
        if v * v == v2 and u >= v > 0:
            return u, v
    raise ValueError(p)


def exponent_vector(x, y, factors):
    """Signed exponents: +e if (u+vi) | x+yi, -e if (u-vi) | x+yi."""
    vec = {}
    for p, e in factors.items():
        if p == 2:
            continue
        u, v = gaussian_prime(p)
        # (x+yi)(u-vi) divisible by p  <=>  (u+vi) | (x+yi)
        re, im = x * u + y * v, y * u - x * v
        if re % p == 0 and im % p == 0:
            vec[p] = e
        else:
            re, im = x * u - y * v, y * u + x * v
            assert re % p == 0 and im % p == 0
            vec[p] = -e
    return vec


def quarter_turns(x, y, vec):
    angle = mpmath.atan2(y, x)
    for p, e in vec.items():
        u, v = gaussian_prime(p)
        angle -= e * mpmath.atan2(v, u)
    k = angle / (mpmath.pi / 4)
    kr = int(mpmath.nint(k))
    assert abs(k - kr) < mpmath.mpf(10) ** -40, (x, y, k)
    return kr


def main():
    limit = 10 ** int(sys.argv[1]) if len(sys.argv) > 1 else 10 ** 12
    budget = float(sys.argv[2]) if len(sys.argv) > 2 else 1.6
    candidates = []
    a = 0
    while 2 ** a <= limit:
        b = 0
        while 2 ** a * 5 ** b <= limit:
            X = 2 ** a * 5 ** b
            for family, x in (("G", X), ("D", X - 1), ("D", X + 1)):
                if x < 2 or (family == "D" and X < 4):
                    continue
                if family == "G" and X < 2:
                    continue
                cost = piece_cost(a, b, family)
                if cost is None or cost[0] > budget:
                    continue
                candidates.append((cost[0], x, 1, X, family, cost[1]))
            b += 1
        a += 1
    candidates.sort()
    print(len(candidates), "candidates within", budget, "s each", flush=True)

    rows = []
    for seconds, x, y, X, family, detail in candidates:
        norm = x * x + y * y
        factors = factorint(norm, limit=10 ** 6)
        if any(p > 10 ** 12 for p in factors):      # unfactored cofactor: cannot close
            vec = None
        else:
            vec = exponent_vector(x, y, factors)
        rows.append(dict(seconds=seconds, x=x, X=X, family=family, detail=detail,
                         factors=factors, vec=vec))

    # keep only candidates all of whose odd primes occur in at least two candidates
    alive = [r for r in rows if r["vec"] is not None]
    while True:
        count = {}
        for r in alive:
            for p in r["vec"]:
                count[p] = count.get(p, 0) + 1
        kept = [r for r in alive if all(count[p] >= 2 for p in r["vec"])]
        if len(kept) == len(alive):
            break
        alive = kept
    for r in alive:
        r["k"] = quarter_turns(r["x"], 1, r["vec"])
    print(len(alive), "candidates survive the shared-prime filter:")
    for r in alive:
        print(f"  {r['x']}+i  X={r['X']} {r['family']}  cost {r['seconds']:.2f}s  "
              f"core bits {r['detail']['res2'] + r['detail']['res5']:.2f}N  lcm {r['detail']['lcm']:.2f}N  "
              f"norm {dict(r['factors'])}")

    best = []
    by_prime = {}
    for index, r in enumerate(alive):
        for p in r["vec"]:
            by_prime.setdefault(p, []).append(index)
    max_size = int(sys.argv[3]) if len(sys.argv) > 3 else 6
    cap = float(sys.argv[4]) if len(sys.argv) > 4 else 3.4
    seen_sets = set()

    visited = set()

    def close(subset, cost):
        state = frozenset(subset)
        if state in visited:
            return
        visited.add(state)
        # a prime that occurs once in the subset must be matched by a new member
        count = {}
        for i in subset:
            for p in alive[i]["vec"]:
                count[p] = count.get(p, 0) + 1
        open_primes = [p for p, c in count.items() if c == 1]
        if not open_primes:
            key = tuple(sorted(subset))
            if key in seen_sets:
                return
            seen_sets.add(key)
            used = sorted(count)
            M = Matrix([[alive[i]["vec"].get(p, 0) for i in key] for p in used])
            for null in M.nullspace():
                den = 1
                for value in null:
                    den = den * value.q // math.gcd(den, value.q)
                coeff = [int(value * den) for value in null]
                if any(c == 0 for c in coeff):
                    continue
                turns = sum(c * alive[i]["k"] for c, i in zip(coeff, key))
                if turns:
                    best.append((cost, key, coeff, turns))
            if len(subset) >= max_size:
                return
            # closed without a relation on all members: a larger support must
            # add an argument that shares a prime with this set
            neighbours = sorted({j for p in count for j in by_prime[p]} - set(subset))
            for j in neighbours:
                extra = alive[j]["seconds"]
                if cost + extra <= cap:
                    close(subset + [j], cost + extra)
            return
        if len(subset) >= max_size:
            return
        p = min(open_primes, key=lambda q: len(by_prime[q]))
        for j in by_prime[p]:
            if j in subset:
                continue
            extra = alive[j]["seconds"]
            if cost + extra > cap:
                continue
            close(subset + [j], cost + extra)

    for start in range(len(alive)):
        close([start], alive[start]["seconds"])
    best.sort(key=lambda item: item[0])
    seen = set()
    print("\nrelations that isolate pi, cheapest first (model seconds at ten million for the cores and word terms):")
    for cost, subset, coeff, turns in best[:25]:
        key = tuple(sorted(subset))
        if key in seen:
            continue
        seen.add(key)
        terms = " ".join(f"{c:+d}*arg({alive[i]['x']}+i)" for c, i in zip(coeff, subset))
        # numeric check
        total = sum(c * mpmath.atan2(1, alive[i]["x"]) for c, i in zip(coeff, subset))
        ratio = total / (mpmath.pi / 4)
        print(f"  {cost:5.2f}s  {terms} = {mpmath.nstr(ratio, 12)} * pi/4")


if __name__ == "__main__":
    main()
