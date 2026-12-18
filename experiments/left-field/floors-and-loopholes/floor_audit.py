#!/usr/bin/env python3
"""floor_audit.py -- audit of the "extraction floor" claim in commit 858ea30.

Claim audited: "Any depth-N decimal extraction applies 10^N to something =
log N squarings at M(N) = N log^2 N."

Checks:
 (1) 10^N mod q for an O(N)-bit modulus q: modular square-and-multiply
     (Theta(log N) products of size N) versus EXACT 10^N (sizes double, O(M(N)))
     followed by ONE division.  Both give the same residue; the second is O(M(N)).
 (2) e: one convergent p/q via binary splitting of sum 1/k! (O(M(N) log N), the log
     is the tree depth), then the O(M(N)) finish.  Verified against mpmath.
 (3) sqrt(2): Pell unit (1+sqrt2)^(2^j) by repeated squaring in Z[sqrt2]
     (sizes double: O(M(N))), then the O(M(N)) finish.  Verified against isqrt.
"""
import math, sys, time, random
import gmpy2
from gmpy2 import mpz

W = 12

def t():
    return time.perf_counter()

# ---------------------------------------------------------------- (1)
def part1(Ns):
    print("(1) 10^N mod q, q random with ~1.66N bits (size of e's convergent denominator)")
    print("    %-9s %-12s %-12s %-12s %-8s %s" % ("N", "q bits", "pow(10,N,q)", "10**N % q", "ratio", "equal"))
    rnd = random.Random(1)
    for N in Ns:
        qb = int(N * math.log2(10) / 2) + 64
        q = mpz(rnd.getrandbits(qb)) | 1 | (mpz(1) << (qb - 1))
        t0 = t(); r1 = gmpy2.powmod(10, N, q); t1 = t()
        r2 = (mpz(10) ** N) % q; t2 = t()
        print("    %-9d %-12d %-12.4f %-12.4f %-8.1f %s" % (N, qb, t1 - t0, t2 - t1, (t1 - t0) / (t2 - t1), r1 == r2))

# ---------------------------------------------------------------- (2)
def e_bs(a, b):
    """sum_{k=a}^{b-1} a!/k! style splitting: returns (P,Q) with
    sum_{k=a+1}^{b} 1/((a+1)...(k)) = P/Q,  Q = (a+1)...(b)."""
    if b - a == 1:
        return mpz(1), mpz(b)
    m = (a + b) // 2
    p1, q1 = e_bs(a, m)
    p2, q2 = e_bs(m, b)
    return p1 * q2 + p2, q1 * q2

def e_extract(N, w=W, guard=20):
    # need K with K! > 10^(N+w+guard)
    target = (N + w + guard) * math.log(10)
    K, s = 1, 0.0
    while s < target:
        K += 1
        s += math.log(K)
    t0 = t()
    P, Q = e_bs(0, K)          # e - 1 = P/Q - (tail < 1/K!) ; e ~ (P+Q)/Q
    t1 = t()
    num = P + Q
    n = N - 1
    # frac(10^n e): r = 10^n*num mod Q  -- exact power + one division (O(M(N)))
    r = (mpz(10) ** n * num) % Q
    win = (r * mpz(10) ** w) // Q
    # certification: frac(10^n e) = r/Q + eps with 0 < eps < 10^n * 2/(K+1)! < 10^-(w+guard)
    # (K! > 10^(N+w+guard)), so the window is certified iff r/Q and r/Q + 10^-(w+guard)
    # fall in the same decimal cell.
    win_hi = (r * mpz(10) ** (w + guard) + Q) // (Q * mpz(10) ** guard)
    t2 = t()
    ok_cert = (win == win_hi)
    return str(win).zfill(w), K, t1 - t0, t2 - t1, ok_cert

def e_reference(N, w=W):
    from mpmath import mp, e as E
    mp.dps = N + w + 40
    s = mp.nstr(+E, N + w + 20, strip_zeros=False).split('.')[1]
    return s[N - 1:N - 1 + w]

def part2(Ns):
    print("\n(2) e: binary splitting (tree depth log K) + exact-power finish")
    print("    %-9s %-9s %-10s %-10s %-14s %-14s %s" % ("N", "K", "BS s", "finish s", "window", "mpmath", "ok"))
    for N in Ns:
        win, K, tb, tf, cert = e_extract(N)
        ref = e_reference(N)
        print("    %-9d %-9d %-10.4f %-10.4f %-14s %-14s %s" % (N, K, tb, tf, win, ref, "OK" if (win == ref and cert) else "MISMATCH"))

# ---------------------------------------------------------------- (3)
def sqrt2_extract(N, w=W, guard=20):
    # (1+sqrt2)^(2^j) = a + b sqrt2 ; a/b -> sqrt2 with |sqrt2 - a/b| < 1/(2 sqrt2 b^2)
    need = (N + w + guard) * math.log2(10) / 2 + 4
    t0 = t()
    a, b = mpz(1), mpz(1)
    while b.bit_length() < need:
        a, b = a * a + 2 * b * b, 2 * a * b         # squaring in Z[sqrt2]: sizes double
    t1 = t()
    n = N - 1
    r = (mpz(10) ** n * a) % b
    win = (r * mpz(10) ** w) // b
    t2 = t()
    return str(win).zfill(w), t1 - t0, t2 - t1

def part3(Ns):
    print("\n(3) sqrt2: Pell unit by repeated squaring (sizes double) + exact-power finish")
    print("    %-9s %-10s %-10s %-14s %-14s %s" % ("N", "Pell s", "finish s", "window", "isqrt", "ok"))
    for N in Ns:
        win, tp, tf = sqrt2_extract(N)
        n = N - 1
        ref = str(gmpy2.isqrt(2 * mpz(10) ** (2 * (n + W))) % mpz(10) ** W).zfill(W)
        print("    %-9d %-10.4f %-10.4f %-14s %-14s %s" % (N, tp, tf, win, ref, "OK" if win == ref else "MISMATCH"))

if __name__ == "__main__":
    big = len(sys.argv) > 1 and sys.argv[1] == "big"
    part1([10**4, 10**5, 10**6, 3 * 10**6] if big else [10**4, 10**5, 10**6])
    part2([100, 1000, 20000, 100000, 300000] if big else [100, 1000, 20000, 100000])
    part3([100, 1000, 20000, 100000, 10**6])
