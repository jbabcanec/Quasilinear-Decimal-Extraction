#!/usr/bin/env python3
"""bbp_prime_grouped.py -- the binary-BBP loophole, with prime grouping.

frac(16^n pi) from BBP, head computed two ways:
  standard : one modular exponentiation per term (4n modexps, Theta(n log n) word mults)
  grouped  : CRT p-primary components. For each odd prime p, walk the arithmetic
             progression of k with p | (alpha k + beta), multiplying the numerator by
             16^p mod p^E each step and accumulating T/U (one inverse per prime).
             Modexps only per (prime, series): O(n/log n) of them, O(log n) mults each
             -> O(n) word mults; incidences sum_p n/p = O(n log log n) word ops.
Both are checked against MPFR pi (hex digits at position n+1).
"""
import math, sys, time
import gmpy2
from gmpy2 import mpz

B = 96                      # fixed-point fraction bits
ONE = 1 << B
MASK = ONE - 1

# term = coef * 16^(n-k-shift) / (alpha*k+beta),  k = 0..n-1   (all denominators odd)
SERIES = [(4, 8, 1, 0), (-8, 2, 1, 1), (-1, 8, 5, 0), (-8, 4, 3, 1)]

def primes_upto(m):
    s = bytearray([1]) * (m + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(m ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, m + 1, i)))
    return [i for i in range(3, m + 1, 2) if s[i]]

def tail_fixed(n):
    """k >= n part of 16^n pi, fixed point mod 1 (these terms are < 1 and decay 16^-j)."""
    acc = 0
    for k in range(n, n + B // 4 + 4):
        sh = 4 * (k - n)
        for c, d in ((4, 8 * k + 1), (-2, 8 * k + 4), (-1, 8 * k + 5), (-1, 8 * k + 6)):
            acc += (c * ONE >> sh) // d if c > 0 else -((-c * ONE >> sh) // d)
    return acc

def head_standard(n):
    acc, modexps = 0, 0
    for c, a, b, sh in SERIES:
        for k in range(n):
            m = a * k + b
            if m == 1:
                continue
            e = n - k - sh
            if e < 0:
                continue
            r = pow(16, e, m) * (c % m) % m
            modexps += 1
            acc += (r << B) // m
    return acc, modexps

def head_grouped(n, primes):
    acc, modexps, inc = 0, 0, 0
    for c, a, b, sh in SERIES:
        top = a * (n - 1) + b
        for p in primes:
            if p > top:
                break
            if a % p == 0:
                continue
            E = 1
            while p ** (E + 1) <= top:
                E += 1
            q = p ** E
            # k with a k + b = 0 mod p, largest one <= n-1-? (need e = n-k-sh >= 0)
            kmax = n - 1                                      # exponent n-k-sh >= 0 for all k <= n-1
            k0 = (-b * pow(a, -1, p)) % p
            if k0 > kmax:
                continue
            k = kmax - ((kmax - k0) % p)
            num = pow(16, n - k - sh, q) * (c % q) % q       # modexp 1
            step = pow(16, p, q)                              # modexp 2
            modexps += 2
            T, U = 0, 1
            while k >= 0:
                t = a * k + b
                if t > 1:
                    e = 0
                    while t % p == 0:
                        t //= p
                        e += 1
                    # p-component of num/(p^e * t):  num * t^-1 * p^(E-e) / p^E
                    v = num * p ** (E - e) % q
                    T = (T * t + v * U) % q
                    U = (U * t) % q
                    inc += 1
                num = num * step % q
                k -= p
            if inc and T:
                cp = T * pow(U, -1, q) % q                    # one inverse per (prime, series)
                modexps += 1
                acc += (cp << B) // q
    return acc, modexps, inc

def reference_hex(n, nhex=12):
    p = 4 * n + 4 * nhex + 64
    ctx = gmpy2.get_context(); ctx.precision = p + 16
    A = mpz(gmpy2.floor(gmpy2.mul_2exp(gmpy2.const_pi(), p)))
    frac = (A >> (p - 4 * n - 4 * nhex)) & ((mpz(1) << (4 * nhex)) - 1)
    return format(int(frac), "0%dx" % nhex)

def main():
    Ns = [int(a) for a in sys.argv[1:]] or [1000, 10000, 100000]
    print("%-9s %-10s %-12s %-10s %-12s %-12s %-10s %-14s %-14s %s" %
          ("n", "std modexp", "grp modexp", "ratio", "incidences", "inc/n", "lnln(8n)", "grouped hex", "MPFR hex", "ok"))
    for n in Ns:
        primes = primes_upto(8 * n + 8)
        tl = tail_fixed(n)
        t0 = time.perf_counter()
        hg, mg, inc = head_grouped(n, primes)
        t1 = time.perf_counter()
        if n <= 100000:
            hs, ms = head_standard(n)
            agree = ((hs - hg) % ONE) < (1 << 40) or ((hg - hs) % ONE) < (1 << 40)
        else:
            ms, agree = 4 * n, None
        t2 = time.perf_counter()
        frac = (hg + tl) & MASK
        got = format(frac >> (B - 48), "012x")
        ref = reference_hex(n)
        ok = got[:10] == ref[:10]
        print("%-9d %-10d %-12d %-10.3f %-12d %-12.3f %-10.3f %-14s %-14s %s (std agrees: %s; grouped %.1fs)" %
              (n, ms, mg, mg / ms, inc, inc / n, math.log(math.log(8 * n)), got, ref, "OK" if ok else "FAIL", agree, t1 - t0))

if __name__ == "__main__":
    main()
