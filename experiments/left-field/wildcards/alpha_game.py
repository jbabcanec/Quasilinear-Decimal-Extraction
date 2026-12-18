#!/usr/bin/env python3
"""Gaussian head/tail ('alpha game') extractor, generic in the identity, plus a same-code
Chudnovsky for a fair per-digit cost comparison.

  pi = sum_j c_j * arg(X_j - d_j),   X_j = 2^a_j 5^e_j,  d_j Gaussian,  |d_j| < X_j
  arg(X - d) = -Im sum_{m>=1} d^m / (m X^m)

frac(10^n c arg(X-d)) = -c Im sum_m d^m 2^(n-a m) 5^(n-e m) / m   (mod 1)
  head : both exponents >= 0  -> one Gaussian modexp mod m per term (numpy-vectorised)
  tail : first m where an exponent goes negative onward -> exact binary splitting of
         d^(M+1) 10^n / X^(M+1) * sum_r (d/X)^r/(M+1+r), truncated with a rigorous bound.
The tail's integer part has ~alpha*n digits; that is the whole cost.
"""
import sys, time, math
import numpy as np
import gmpy2
from gmpy2 import mpz

REF = "/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt"
LOG10_2 = math.log10(2)

# ---------------------------------------------------------------- identities
# (c, a, e, (dr, di)) meaning c * arg(2^a 5^e - (dr + di i))
THREE_TERM = [  # pi = 16 atan(1/5) - 4 atan(1/41) + 8 atan(1/99)   (BRIEF / RESEARCH_STATUS)
    (16, 1, 1, (0, -2)),   # 10 + 2i = 2(5+i)          X=10, d=-2i   alpha=log10 2
    (-4, 3, 1, (-1, -1)),  # 41 + i  = 40 - (-1-i)     X=40 (unbalanced) alpha~0.52
    (8, 2, 2, (1, -1)),    # 99 + i  = 100 - (1-i)     X=100, d=1-i  alpha=0.075
]


def check_identity(ident, dps=60):
    import mpmath
    mpmath.mp.dps = dps
    s = mpmath.mpf(0)
    for c, a, e, (dr, di) in ident:
        X = 2 ** a * 5 ** e
        s += c * mpmath.atan2(-di, X - dr)
    return s - mpmath.pi


# ---------------------------------------------------------------- vectorised modular helpers
def vpow(base, exps, m):
    """base^exps mod m elementwise; base, exps, m uint64 arrays (m < 2^32)."""
    r = np.ones_like(m) % m
    b = base % m
    e = exps.copy()
    while np.any(e):
        odd = (e & np.uint64(1)).astype(bool)
        r = np.where(odd, (r * b) % m, r)
        b = (b * b) % m
        e >>= np.uint64(1)
    return r


def vgpow(dr, di, exps, m):
    """(dr + i di)^exps mod m elementwise (Gaussian)."""
    rr = np.ones_like(m) % m
    ri = np.zeros_like(m)
    br = np.full_like(m, dr % 2**63) % m if dr >= 0 else (m - (np.uint64(-dr) % m)) % m
    bi = np.full_like(m, di % 2**63) % m if di >= 0 else (m - (np.uint64(-di) % m)) % m
    e = exps.copy()

    def gmul(a, b, c, d):
        ac = (a * c) % m; bd = (b * d) % m; ad = (a * d) % m; bc = (b * c) % m
        return (ac + m - bd) % m, (ad + bc) % m

    while np.any(e):
        odd = (e & np.uint64(1)).astype(bool)
        nr, ni = gmul(rr, ri, br, bi)
        rr = np.where(odd, nr, rr); ri = np.where(odd, ni, ri)
        br, bi = gmul(br, bi, br, bi)
        e >>= np.uint64(1)
    return rr, ri


def frac96(res, m, sign=None):
    """sum res/m as a 96-bit fixed-point fraction mod 1 (truncating each term)."""
    S = []
    rem = res
    for _ in range(3):
        num = rem << np.uint64(32)
        q = num // m
        rem = num - q * m
        q = q.astype(np.int64)
        S.append(int(np.sum(q if sign is None else q * sign)))
    return ((S[0] << 64) + (S[1] << 32) + S[2]) % (1 << 96)


def head(n, c, a, e, d):
    """frac(-c Im sum_{m<=M} d^m 2^(n-am) 5^(n-em)/m) as 96-bit fraction, and M."""
    lim = []
    if a: lim.append(n // a)
    if e: lim.append(n // e)
    M = min(lim)
    if M <= 0:
        return 0, 0, 0
    m = np.arange(1, M + 1, dtype=np.uint64)
    dr, di = d
    gr, gi = vgpow(dr, di, m, m)
    p2 = vpow(np.full_like(m, 2), (np.uint64(n) - np.uint64(a) * m), m) if a else np.ones_like(m) % m
    p5 = vpow(np.full_like(m, 5), (np.uint64(n) - np.uint64(e) * m), m) if e else np.ones_like(m) % m
    s = (p2 * p5) % m
    im = (gi * s) % m                      # Im(d^m * 2^. 5^.) mod m
    if c > 0:
        cm = (m - (np.uint64(c) % m)) % m      # (-c) mod m
    else:
        cm = np.uint64(-c) % m
    r = (im * cm) % m                      # (-c * Im) mod m
    return frac96(r, m), M, M  # error <= M ulps


# ---------------------------------------------------------------- tail by binary splitting
def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def bsplit(l, r, d, X, M1):
    """Sum_{k=l}^{r-1} d^(k-l) / X^(k-l) / (M1+k) as Gaussian T / (B * Q),
    returns (P=d^(r-l), Q=X^(r-l), B=prod (M1+k), T Gaussian)."""
    if r - l == 1:
        return (d, mpz(X), mpz(M1 + l), (mpz(X), mpz(0)))  # S = T/(B Q) = 1/b
    mid = (l + r) // 2
    P1, Q1, B1, T1 = bsplit(l, mid, d, X, M1)
    P2, Q2, B2, T2 = bsplit(mid, r, d, X, M1)
    # S = T1/(B1 Q1) + (P1/Q1) * T2/(B2 Q2)  -> T = B2 Q2 T1 + B1 P1 T2, B = B1 B2, Q = Q1 Q2
    PT = gmul(P1, T2)
    k = B2 * Q2
    T = (k * T1[0] + B1 * PT[0], k * T1[1] + B1 * PT[1])
    return (gmul(P1, P2), Q1 * Q2, B1 * B2, T)


def tail(n, c, a, e, d, M, Pbits=96):
    """frac(-c Im sum_{m>M} d^m 2^(n-am) 5^(n-em)/m) to 2^-Pbits; returns (fraction, digits of magnitude)."""
    X = 2 ** a * 5 ** e
    dr, di = d
    absd = math.hypot(dr, di)
    M1 = M + 1
    u, v = n - a * M1, n - e * M1                     # 2- and 5-exponents of 10^n / X^(M+1)
    log2_mag = M1 * math.log2(absd) + u + v * math.log2(5) - math.log2(M1) + math.log2(abs(c))
    # truncation: need |lead| * |d/X|^R / (1-|d/X|) < 2^-(Pbits+8)
    q = math.log2(X / absd)
    R = max(1, int(math.ceil((log2_mag + Pbits + 8 + 1) / q)))
    P, Q, B, T = bsplit(0, R, (mpz(dr), mpz(di)), X, M1)
    # value = -c * Im( d^M1 * 2^u 5^v * T / (B Q) )
    dM = (mpz(dr), mpz(di))
    dpow = (mpz(1), mpz(0))
    base, k = dM, M1
    while k:
        if k & 1:
            dpow = gmul(dpow, base)
        base = gmul(base, base)
        k >>= 1
    num = gmul(dpow, T)[1] * (-c)
    den = B * Q
    if u >= 0: num *= mpz(2) ** u
    else: den *= mpz(2) ** (-u)
    if v >= 0: num *= mpz(5) ** v
    else: den *= mpz(5) ** (-v)
    fr = ((num << Pbits) // den) % (1 << Pbits)       # floor => error < 1 ulp + truncation
    return int(fr), log2_mag * LOG10_2, R


def extract(N, ident=THREE_TERM, w=12, verbose=False):
    n = N - 1
    F = 0
    err = 0
    info = []
    for (c, a, e, d) in ident:
        t0 = time.perf_counter()
        hf, M, herr = head(n, c, a, e, d)
        t1 = time.perf_counter()
        tf, digits, R = tail(n, c, a, e, d, M)
        t2 = time.perf_counter()
        F = (F + hf + tf) % (1 << 96)
        err += herr + 3
        info.append(dict(c=c, X=2 ** a * 5 ** e, d=d, M=M, R=R, tail_digits=digits,
                         alpha=digits / n, t_head=t1 - t0, t_tail=t2 - t1))
    scaled = F * 10 ** w
    W = scaled >> 96
    certified = ((scaled - err * 10 ** w) >> 96) == W == ((scaled + err * 10 ** w) >> 96)
    return int(W), certified, info


# ---------------------------------------------------------------- same-code Chudnovsky
def chud_bs(a, b):
    if b - a == 1:
        if a == 0:
            Pab = Qab = mpz(1)
        else:
            Pab = mpz((6 * a - 5) * (2 * a - 1) * (6 * a - 1))
            Qab = mpz(a) * a * a * 10939058860032000
        Tab = Pab * (13591409 + 545140134 * a)
        if a & 1:
            Tab = -Tab
        return Pab, Qab, Tab
    m = (a + b) // 2
    Pam, Qam, Tam = chud_bs(a, m)
    Pmb, Qmb, Tmb = chud_bs(m, b)
    return Pam * Pmb, Qam * Qmb, Qmb * Tam + Pam * Tmb


def chud_window(N, w=12, guard=20):
    """Full computation of pi with same-code binary splitting, then window. Returns (W, seconds)."""
    t0 = time.perf_counter()
    digits = N + w + guard
    terms = int(digits / 14.181647462725477) + 2
    P, Q, T = chud_bs(0, terms)
    one = mpz(10) ** digits
    sqrtC = gmpy2.isqrt(10005 * one * one)
    pi_scaled = (Q * 426880 * sqrtC) // T          # floor(10^digits * pi) up to a few ulps
    W = (pi_scaled // mpz(10) ** (digits - (N - 1) - w)) % mpz(10) ** w
    return int(W), time.perf_counter() - t0


if __name__ == "__main__":
    s = open(REF).read()
    print("identity residual:", check_identity(THREE_TERM))
    Ns = [int(x) for x in sys.argv[1:]] or [1000, 10000, 100000]
    for N in Ns:
        t0 = time.perf_counter()
        W, cert, info = extract(N)
        t = time.perf_counter() - t0
        ref = s[N + 1:N + 13]
        print(f"N={N}: window={W:012d} ref={ref} match={str(W).zfill(12)==ref} certified={cert} total={t:.3f}s")
        for d in info:
            print(f"   c={d['c']:>3} X={d['X']:>4} d={d['d']}: head terms={d['M']} ({d['t_head']:.3f}s) "
                  f"tail terms={d['R']} tail digits={d['tail_digits']:.0f} (alpha={d['alpha']:.3f}) ({d['t_tail']:.3f}s)")
        Wc, tc = chud_window(N)
        print(f"   same-code Chudnovsky full pi: window={Wc:012d} match={str(Wc).zfill(12)==ref} {tc:.3f}s")
