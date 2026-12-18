"""Coreless decimal extraction of pi from an identity over Gaussian integers

    (k/4) pi = sum_j c_j arg(z_j),   z_j = 10^{b_j} - d_j,
    arg(z_j) = -Im sum_{m>=1} d_j^m / (m 10^{b_j m}).

For the window at 1-based position N we need frac(10^n pi), n = N - 1:

    10^n pi = sum_j (-4 c_j / k) Im sum_m d_j^m 10^{n - b_j m} / m.

Head (b_j m <= n): each term is an integer over k*m, so its fractional part needs
Im(d_j^m) mod k m (Gaussian modexp) and 10^{n - b_j m} mod k m.
Tail (b_j m > n): an exact rational, summed by binary splitting from m = M0 to M1.
Its numbers have about alpha_j n digits (alpha_j = log10|d_j|/b_j) plus the
growth of the 1/m denominators; nothing with n digits is ever formed, except
through the alpha_j n-digit tail itself.

The window is certified: we bound the total absolute error E (head rounding,
truncation of the tail) and require that floor(10^w (S - E)) == floor(10^w (S + E));
otherwise we retry with more guard digits.

usage: python3 extract.py IDENTITY N [w]
IDENTITY names a built-in identity (see IDENTITIES) .
"""
import math
import sys
import time

import gmpy2
from gmpy2 import mpz

sys.set_int_max_str_digits(0)

# (c_j, b_j, (Re d_j, Im d_j)) and k with (k/4) pi = sum c_j arg(10^b_j - d_j)
IDENTITIES = {
    # 2 arg(11+2i) + 3 arg(7+i) = pi/4          (sum alpha = 0.849)
    'hutton': ([(2, 1, (-1, -2)), (3, 1, (3, -1))], 1),
    # 4 arg(10+2i) - arg(10038+42i) = pi/4  (Machin, all bases powers of ten; sum alpha = 0.739, best found)
    'machin10': ([(4, 1, (0, -2)), (-1, 4, (-38, -42))], 1),
    # 2 arg(990+10i) - arg(1025+25i) + 4 arg(10+2i) = pi/4  (repo three-term at powers of ten; best harness cost)
    'three10': ([(2, 3, (10, -10)), (-1, 3, (-25, -25)), (4, 1, (0, -2))], 1),
}


def gmulmod(a, b, M):
    return ((a[0] * b[0] - a[1] * b[1]) % M, (a[0] * b[1] + a[1] * b[0]) % M)


def gpowmod(d, e, M):
    r = (1 % M, 0)
    a = (d[0] % M, d[1] % M)
    while e:
        if e & 1:
            r = gmulmod(r, a, M)
        a = gmulmod(a, a, M)
        e >>= 1
    return r


def head_sum(c, b, d, k, n, P):
    """sum over m with b m <= n of frac((-4c/k) Im(d^m) 10^(n-bm) / m), as an
    integer approximation of 10^P * (that sum mod 1).  Each term is rounded down;
    error < (#terms) * 10^-P."""
    scale = 10 ** P
    acc = 0
    M_last = n // b
    for m in range(1, M_last + 1):
        mod = k * m
        im = gpowmod(d, m, mod)[1]
        t = (-4 * c * im) % mod
        t = t * pow(10, n - b * m, mod) % mod
        acc += (t * scale) // mod
    return acc % scale, M_last


def bsplit(a, c, d, q):
    """Range [a, c): returns (T, B, D) with
    sum_{m=a}^{c-1} d^{m-a} / (m q^{m-a}) = T / (B * q^{c-a-1}),  D = d^{c-a}."""
    if c - a == 1:
        return (mpz(1), mpz(0)), mpz(a), d
    mid = (a + c) // 2
    T1, B1, D1 = bsplit(a, mid, d, q)
    T2, B2, D2 = bsplit(mid, c, d, q)
    qp = q ** (c - mid)
    # T = T1 * B2 * q^(c-mid) + D1 * T2 * B1
    f = B2 * qp
    x = (T1[0] * f, T1[1] * f)
    y0 = D1[0] * T2[0] - D1[1] * T2[1]
    y1 = D1[0] * T2[1] + D1[1] * T2[0]
    T = (x[0] + y0 * B1, x[1] + y1 * B1)
    D = (D1[0] * D2[0] - D1[1] * D2[1], D1[0] * D2[1] + D1[1] * D2[0])
    return T, B1 * B2, D


def gpow(d, e):
    r = (mpz(1), mpz(0))
    a = (mpz(d[0]), mpz(d[1]))
    while e:
        if e & 1:
            r = (r[0] * a[0] - r[1] * a[1], r[0] * a[1] + r[1] * a[0])
        a = (a[0] * a[0] - a[1] * a[1], 2 * a[0] * a[1])
        e >>= 1
    return r


def tail_sum(c, b, d, k, n, P, M0):
    """floor(10^P * frac((-4c/k) Im sum_{m>=M0} d^m 10^(n-bm)/m)) up to error 2,
    plus the number of digits of the largest tail number."""
    absd = math.hypot(*d)
    # terms after M1 are below 10^-(P+5) in total
    rate = b - math.log10(absd)               # digits gained per term
    first = M0 * math.log10(absd) + n - b * M0  # log10 size of first tail term
    M1 = M0 + max(1, int(math.ceil((first + P + 5 + math.log10(4 * abs(c) + 1)) / rate)) + 1)
    q = mpz(10) ** b
    T, B, _ = bsplit(M0, M1, (mpz(d[0]), mpz(d[1])), q)
    DM0 = gpow(d, M0)
    # 10^n sum = 10^n d^M0 / q^M0 * T / (B q^(M1-M0-1))
    #          = d^M0 T / (B * 10^(b M0 - n) * 10^(b (M1-M0-1)))
    im = DM0[0] * T[1] + DM0[1] * T[0]
    num = -4 * c * im * mpz(10) ** P
    den = k * B * mpz(10) ** (b * M0 - n + b * (M1 - M0 - 1))
    val = num // den   # floor
    lead = M0 * math.log10(absd) + n - b * M0      # log10 |d^M0 10^(n-b M0)| = tail precision (digits)
    return int(val % (10 ** P)), M1 - M0, round(lead)


def extract(identity, N, w=12, guard=8, verbose=False):
    terms, k = identity
    n = N - 1
    while True:
        P = w + guard
        S = 0
        err_units = 0
        info = []
        t_head = t_tail = 0.0
        for c, b, d in terms:
            t0 = time.time()
            h, nh = head_sum(c, b, d, k, n, P)
            t1 = time.time()
            t, nt, dig = tail_sum(c, b, d, k, n, P, nh + 1)
            t2 = time.time()
            t_head += t1 - t0
            t_tail += t2 - t1
            S += h + t
            err_units += nh + 3
            info.append(dict(b=b, d=d, head_terms=nh, tail_terms=nt, tail_digits=dig, tail_frac=round(dig / max(n, 1), 4)))
        scale = 10 ** P
        S %= scale
        lo = (S - err_units) % scale
        hi = (S + err_units) % scale
        wlo = lo // 10 ** (P - w)
        whi = hi // 10 ** (P - w)
        if wlo == whi and lo <= hi:
            return str(wlo).zfill(w), info, (t_head, t_tail), guard
        guard += 10                                       # retry: window near a carry


def main():
    name = sys.argv[1]
    N = int(sys.argv[2])
    w = int(sys.argv[3]) if len(sys.argv) > 3 else 12
    t0 = time.time()
    win, info, (th, tt), guard = extract(IDENTITIES[name], N, w)
    el = time.time() - t0
    print(name, N, win, f"{el:.2f}s head {th:.2f}s tail {tt:.2f}s guard {guard}")
    for r in info:
        print("   ", r)


if __name__ == '__main__':
    main()
