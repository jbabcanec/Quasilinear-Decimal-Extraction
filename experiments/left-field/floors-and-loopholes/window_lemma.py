#!/usr/bin/env python3
"""window_lemma.py -- (a) the 5^n binary-window lemma and (b) Lemma A
(extraction <= computation + O(M(N)), without forming the decimal prefix).

frac(10^n pi) = frac(5^n * x),  x = frac(2^n pi).

So a method that sees pi only through x (any binary-routed method) must know x to
within 5^-n 10^-w, i.e. L >= n log2 5 + w log2 10 bits of the binary expansion of pi
after binary position n.  This is a ~2.32 n-bit binary window.

Finish used here (Lemma A): A = floor(2^p pi) from MPFR; with L = p - n,
  y = (5^n * (A mod 2^L)) mod 2^L,   frac(10^n pi) ~ y / 2^L,
a LOW-half product modulo 2^L.  The integer floor(10^n pi) is never formed.
"""
import math, sys, time
import gmpy2
from gmpy2 import mpz

W = 12
REF = "/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt"

def ref_window(s, N, w=W):
    return s[N + 1:N + 1 + w]

def pi_fixed(p):
    """A with |A/2^p - pi| < 2^-p (MPFR const_pi, correctly rounded, 8 spare bits)."""
    ctx = gmpy2.get_context()
    old = ctx.precision
    ctx.precision = p + 8
    x = gmpy2.const_pi()
    A = mpz(gmpy2.floor(gmpy2.mul_2exp(x, p)))
    ctx.precision = old
    return A

def window_from_binary(A, p, n, L, w=W):
    """Use only the L bits of pi at binary positions n+1..n+L (x = frac(2^n pi)).
    Returns (window or None if uncertified, window computed from the midpoint)."""
    shift = p - n - L                     # drop bits beyond position n+L
    assert shift >= 0
    xL = (A >> shift) & ((mpz(1) << L) - 1)   # x ~ xL/2^L, error < 2^-L (+2^-L from A)
    f = mpz(5) ** n
    y = (f * xL) & ((mpz(1) << L) - 1)        # frac(5^n x) ~ y/2^L, error < 2*5^n 2^-L
    err = 2 * f
    mod = mpz(1) << L
    lo = ((y - err) % mod) * mpz(10) ** w >> L
    hi = ((y + err) % mod) * mpz(10) ** w >> L
    mid = (y * mpz(10) ** w) >> L
    cert = (lo == hi == mid) and (y - err >= 0) and (y + err < mod)
    return (str(mid).zfill(w) if cert else None), str(mid).zfill(w)

def main():
    s = open(REF).read()
    assert s.startswith("3.14159")
    positions = [1, 2, 50, 1000, 12345, 99999, 100000, 314159, 777777, 1000000, 1999988]
    print("(b) Lemma A: binary pi + low-half product finish, full window L = p - n bits")
    print("    %-9s %-9s %-14s %-14s %s" % ("N", "p bits", "window", "reference", "ok"))
    pmax = int((max(positions) + W + 30) * math.log2(10)) + 64
    t0 = time.perf_counter()
    A = pi_fixed(pmax)
    tpi = time.perf_counter() - t0
    allok = True
    tfin = 0.0
    for N in positions:
        n = N - 1
        L = int(math.ceil(n * math.log2(5) + (W + 10) * math.log2(10))) + 8
        p = n + L
        Ap = A >> (pmax - p)          # floor(2^p pi) up to 1 unit
        t1 = time.perf_counter()
        win, mid = window_from_binary(Ap, p, n, L)
        tfin += time.perf_counter() - t1
        ok = (win == ref_window(s, N))
        allok &= ok
        print("    %-9d %-9d %-14s %-14s %s" % (N, p, str(win), ref_window(s, N), "OK" if ok else "FAIL"))
    print("    MPFR pi at %d bits: %.2f s; all finishes together: %.3f s; all ok: %s" % (pmax, tpi, tfin, allok))

    print("\n(a) threshold: window length L = ceil(n log2 5 + w log2 10) + g bits after position n")
    print("    (certified window requires g >= ~2; g < 0 cannot be certified: the 5^n-fold map")
    print("     spreads any 2^-L interval over 2^-g decimal cells)")
    print("    %-9s %-6s %-10s %-14s %-14s %s" % ("N", "g", "L", "certified", "midpoint", "midpoint correct"))
    for N in [1000, 100000, 1000000]:
        n = N - 1
        base = int(math.ceil(n * math.log2(5) + W * math.log2(10)))
        for g in [-24, -8, -2, 0, 2, 4, 8, 24]:
            L = base + g
            p = n + L
            Ap = A >> (pmax - p)
            win, mid = window_from_binary(Ap, p, n, L)
            print("    %-9d %-6d %-10d %-14s %-14s %s" % (N, g, L, str(win), mid, mid == ref_window(s, N)))
        print("    ratio L/n at g=0: %.4f  (log2 5 = %.4f); binary bits of pi in [n, n+L] vs full p: %.3f"
              % (base / n, math.log2(5), base / (n + base)))

if __name__ == "__main__":
    main()
