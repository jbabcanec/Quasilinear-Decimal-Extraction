"""Exact property checks for the large-prime atoms of weighted blocks.

Run with python -B validation/check_prime_atoms.py [--seed 20261214].
All inputs are finite rational sums. This checks the algebra independently
of the extractor, the Euler correction and the asymptotic cost estimates.
"""

import argparse
from bisect import bisect_right
from collections import Counter, defaultdict
from fractions import Fraction
from math import gcd, isqrt, prod
from random import Random


def primes_up_to(limit):
    sieve = bytearray([1]) * (limit + 1)
    for p in range(2, isqrt(limit) + 1):
        if sieve[p]:
            for k in range(p * p, limit + 1, p):
                sieve[k] = 0
    return [p for p in range(2, limit + 1) if sieve[p]]


def prime_fractions(A, a, length, ratio, primes, U):
    """Ordinary prime fractions with no atom grouping, for control cases."""
    value = Fraction(0)
    for p in primes:
        if p == 2:
            continue
        q = p
        while q * p <= U:
            q *= p
        coeff = 0
        for k in range((-A * pow(a, -1, p)) % p, length, p):
            d, power = A + a * k, 1
            while d % p == 0:
                d //= p
                power *= p
            coeff += (q // power) * pow(ratio, length - 1 - k, q) * pow(d, -1, q)
        value += Fraction(coeff % q, q)
    return value


def direct(A, a, length, ratio):
    return sum(Fraction(ratio ** (length - 1 - k), A + a * k) for k in range(length))


def check_case(A, a, ell, blocks, ratio, counts):
    n = ell * blocks
    U = A + a * (n - 1)
    assert A % 2 and not (a & (a - 1)) and ell * ell > U
    primes = primes_up_to(U)
    small = [p for p in primes if p <= ell]
    totals = [prime_fractions(A + a * j * ell, a, ell, ratio, small, U)
              for j in range(blocks)]

    # At the first integer p >= (A + a*j*ell)/c the hit moves into
    # block j or later. Split also where the integer part of p/ell changes.
    cuts = set(range(ell, U + 1, ell))
    for j in range(blocks + 1):
        boundary = A + a * j * ell
        cuts.update((boundary + c - 1) // c for c in range(1, U // ell + 1))
    cuts = sorted(cuts)
    atoms = defaultdict(list)
    for p in primes:
        if p > ell:
            assert ratio % p
            atoms[bisect_right(cuts, p), p % a].append(p)

    for atom in atoms.values():
        # Infer the schedule using one representative and then check it
        # independently by stepping through actual prime hits for all p.
        p0 = atom[0]
        hits = [((p0 * c - A) // (a * ell), c) for c in range(1, U // ell + 1)
                if A <= p0 * c <= U and (p0 * c - A) % a == 0]
        for p in atom:
            first = (-A * pow(a, -1, p)) % p
            assert [(k // ell, (A + a * k) // p) for k in range(first, n, p)] == hits
        if not hits:
            continue
        counts["atoms"] += 1
        counts["multi_prime"] += len(atom) > 1
        counts["multi_prime_transitions"] += (len(hits) - 1) * (len(atom) > 1)
        P = prod(atom)
        j0, c0 = hits[0]
        V = sum((P // p) * pow(ratio, (j0 + 1) * ell - 1 - (p * c0 - A) // a, p)
                for p in atom) % P
        jumps = set()
        for h, (j, c) in enumerate(hits):
            if h:
                prev_j, prev_c = hits[h - 1]
                jump = j - prev_j
                assert jump >= 1 and c == prev_c + a
                jumps.add(jump)
                V = V * pow(ratio, jump * ell - 1, P) % P
                counts["transitions"] += 1

            # Divide by c on this output only. Keep V for the next hit.
            assert gcd(P, c) == 1
            s = (-V * pow(P, -1, c)) % c if c > 1 else 0
            y, rem = divmod(V + s * P, c)
            assert not rem and y == V * pow(c, -1, P) % P
            counts["cofactor_one" if c == 1 else "cofactor_gt_one"] += 1
            control = Fraction(0)
            for p in atom:
                k = (p * c - A) // a
                weight = pow(ratio, ell - 1 - k % ell, p)
                assert V % p == (P // p) * weight % p
                control += Fraction(weight * pow(c, -1, p) % p, p)
                counts["prime_hits"] += 1
            contribution = Fraction(y, P)
            assert contribution == control % 1
            totals[j] += contribution
        assert jumps <= {p0 // ell, p0 // ell + 1}
        counts["two_jump_sizes"] += len(jumps) == 2

    for j, reconstructed in enumerate(totals):
        exact = direct(A + j * ell * a, a, ell, ratio)
        assert (exact - reconstructed).denominator == 1, (A, a, ell, blocks, ratio, j)
        counts["blocks"] += 1
    counts["cases"] += 1


def global_counterexample():
    """Two blocks, then a negative outside exponent. Losing the integer matters."""
    exact = direct(3, 2, 18, 2)
    grouped = prime_fractions(3, 2, 18, 2, primes_up_to(37), 37)
    assert exact - grouped == 64601
    assert (exact / 2**9 - grouped / 2**9) % 1 == Fraction(89, 512)
    assert (exact / 2**9 - (exact % 1) / 2**9) % 1 == Fraction(93, 512)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable the property checks")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=20261214)
    parser.add_argument("--cases", type=int, default=100, help="additional random cases")
    args = parser.parse_args()
    rng = Random(args.seed)
    counts = Counter()
    global_counterexample()
    for case in [(3, 2, 9, 2, 2), (1, 2, 100, 16, -25),
                 (37, 4, 83, 7, -640000), (13, 4, 51, 6, -25000000),
                 (241, 8, 116, 6, 16), (5001, 2, 109, 15, -25)]:
        check_case(*case, counts)
    for _ in range(args.cases):
        a = rng.choice([2, 4, 8, 16])
        ell = rng.randint(2 * a + 5, 128)
        A = rng.randrange(1, 3 * ell, 2)
        blocks = rng.randint(2, min(12, (ell * ell - A) // (a * ell)))
        bases = [16, 25, 640000, 25000000, rng.randint(2, ell)]
        ratio = rng.choice([-1, 1]) * rng.choice(bases)
        check_case(A, a, ell, blocks, ratio, counts)
    assert counts["multi_prime_transitions"] and counts["two_jump_sizes"]
    print(f"PASS seed={args.seed}", dict(sorted(counts.items())))
    print("Counterexample loses 89/512 modulo one after division by 2^9.")


if __name__ == "__main__":
    main()
