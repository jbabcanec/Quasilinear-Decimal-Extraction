#!/usr/bin/env python3
"""Certified coreless extraction harness (Python reference).

Identity (data, see identities/*.json):

    lhs_pi * pi = sum_j c_j * arg(z_j),   z_j = X_j - d_j,  X_j = 2^a_j 5^e_j,  |d_j| < X_j,

so pi = sum_j C_j arg(z_j) with C_j = c_j / lhs_pi, and

    arg(X - d) = -Im sum_{m>=1} d^m / (m X^m).

For n = N - 1 we need frac(10^n pi).  Term m of series j, times 10^n, is

    -C_j Im(G_m) / m,   G_m = 10^n d^m / X^m.

Write d = (1+i)^s 5^u d'.  G_m is a Gaussian integer as long as
    A(m) = n - a m + floor(s m / 2) >= 0   and   B(m) = n - e m + u m >= 0.
HEAD  (m <= H, H the largest m with both): frac from residues mod K = den(C_j) m.
TAIL  (m > H): -C_j Im(G_H * S),  S = sum_{t>=1} y^t/(H+t), y = d/X, a REAL number
      of size |G_H| ~ 10^(alpha n); evaluated by exact binary splitting of the
      truncated sum and one exact floor division; truncation bounded rigorously.

Everything is accumulated as integers in units of 2^-B with a rigorous interval
[lo, hi]; the window is returned only if floor(lo 10^w / 2^B) == floor(hi 10^w / 2^B)
(carry-proximity check); otherwise B grows by 64 and the whole thing is retried.

Usage:
    python3 harness.py --identity identities/three_term.json --N 100000 --w 12
    python3 harness.py --identity identities/machin.json --check 1,10,1000,54321 --w 12
    python3 harness.py --identity identities/three_term.json --N 1000000 --engine c     (compiled FLINT engine)
"""
import argparse
import json
import math
import os
import sys
import time
from fractions import Fraction

import gmpy2
from gmpy2 import mpz

sys.setrecursionlimit(10000)
REF_PATH = "/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt"


# ---------------------------------------------------------------- Gaussian helpers
def gmul(x, y):
    return (x[0] * y[0] - x[1] * y[1], x[0] * y[1] + x[1] * y[0])


def gmulmod(x, y, K):
    return ((x[0] * y[0] - x[1] * y[1]) % K, (x[0] * y[1] + x[1] * y[0]) % K)


def gpowmod(x, e, K):
    r = (1 % K, 0)
    b = (x[0] % K, x[1] % K)
    while e:
        if e & 1:
            r = gmulmod(r, b, K)
        e >>= 1
        if e:
            b = gmulmod(b, b, K)
    return r


def gpow(x, e):
    r = (mpz(1), mpz(0))
    b = (mpz(x[0]), mpz(x[1]))
    while e:
        if e & 1:
            r = gmul(r, b)
        e >>= 1
        if e:
            b = gmul(b, b)
    return r


def split_d(d):
    """d = (1+i)^s * 5^u * d1 with (1+i) and 5 not dividing d1."""
    re, im = d
    s = 0
    while re != 0 or im != 0:
        if (re + im) % 2:
            break
        re, im = (re + im) // 2, (im - re) // 2       # divide by (1+i)
        s += 1
    u = 0
    while (re != 0 or im != 0) and re % 5 == 0 and im % 5 == 0:
        re, im, u = re // 5, im // 5, u + 1
    return s, u, (re, im)


def factor_X(X):
    a = e = 0
    while X % 2 == 0:
        X, a = X // 2, a + 1
    while X % 5 == 0:
        X, e = X // 5, e + 1
    if X != 1:
        raise ValueError("expansion point must be 2^a 5^e")
    return a, e


def parse_frac(v):
    if isinstance(v, list):
        return Fraction(v[0], v[1])
    return Fraction(str(v))


# ---------------------------------------------------------------- identity
class Series:
    def __init__(self, c, X, d, lhs):
        self.c = Fraction(c)
        self.C = self.c / lhs               # pi = sum C_j arg(z_j)
        self.X = X
        self.a, self.e = factor_X(X)
        self.d = (int(d[0]), int(d[1]))
        self.z = (X - self.d[0], -self.d[1])
        self.d2 = self.d[0] ** 2 + self.d[1] ** 2
        if not self.d2 < X * X:
            raise ValueError(f"|d| >= X for z = {self.z}")
        self.s, self.u, self.d1 = split_d(self.d)
        self.unit = {(1, 0): 0, (0, 1): 1, (-1, 0): 2, (0, -1): 3}.get(self.d1)
        # smallest r with d^r real (r in 1,2,4), else None
        self.r = None
        for r in (1, 2, 4):
            if gpow(self.d, r)[1] == 0:
                self.r = r
                break

    def head_bound(self, n):
        """Largest H with A(m) >= 0 and B(m) >= 0 for all 1 <= m <= H."""
        a_dec = 2 * self.a > self.s
        e_dec = self.e > self.u
        if not a_dec and not e_dec:
            raise ValueError("no decreasing exponent: |d| >= X?")
        H = None
        if a_dec:
            h = (2 * n) // (2 * self.a - self.s) + 2
            while n - self.a * h + (self.s * h) // 2 < 0:
                h -= 1
            H = h
        if e_dec:
            h = n // (self.e - self.u)
            H = h if H is None else min(H, h)
        return max(H, 0)

    def alpha(self):
        """log10 |G_H| / n as n -> infinity."""
        rate = max((self.a - self.s / 2) * math.log10(2) if 2 * self.a > self.s else 0,
                   (self.e - self.u) * math.log10(5) if self.e > self.u else 0)
        # H ~ n / max(a_eff, e_eff) (in exponent units); log10|G_H| = n - H log10(X/|d|)
        a_eff = self.a - self.s / 2
        e_eff = self.e - self.u
        h = 1.0 / max(a_eff, e_eff)
        return 1.0 - h * math.log10(self.X / math.sqrt(self.d2))


def load_identity(path):
    with open(path) as f:
        spec = json.load(f)
    lhs = parse_frac(spec.get("lhs_pi", "1"))
    series = []
    for t in spec["series"]:
        X = int(t["X"])
        if "d" in t:
            d = t["d"]
        else:
            d = (X - int(t["z"][0]), -int(t["z"][1]))
        series.append(Series(parse_frac(t["c"]), X, d, lhs))
    return spec.get("name", path), lhs, series


def check_identity(lhs, series):
    """Exact check mod 2pi (Gaussian product) and numeric check of the multiple."""
    import mpmath
    mpmath.mp.dps = 60
    val = mpmath.mpf(0)
    for S in series:
        val += mpmath.mpf(S.c.numerator) / S.c.denominator * mpmath.atan2(S.z[1], S.z[0])
    err = abs(val - mpmath.mpf(lhs.numerator) / lhs.denominator * mpmath.pi)
    ok_num = err < mpmath.mpf(10) ** -50
    # exact: with L = lcm of denominators of c_j and of 4*lhs, prod z_j^(L c_j) * e^{-i L lhs pi} > 0
    L = 1
    for S in series:
        L = L * S.c.denominator // math.gcd(L, S.c.denominator)
    k4 = 4 * lhs * L
    L = L * k4.denominator
    k4 = int(4 * lhs * L)
    Z = (mpz(1), mpz(0))
    for S in series:
        e = int(S.c * L)
        zz = S.z if e >= 0 else (S.z[0], -S.z[1])
        Z = gmul(Z, gpow(zz, abs(e)))
    # multiply by conj(1+i)^k4  (removes arg k4*pi/4)
    Z = gmul(Z, gpow((1, -1), k4)) if k4 >= 0 else gmul(Z, gpow((1, 1), -k4))
    ok_exact = Z[1] == 0 and Z[0] > 0
    return ok_num and ok_exact, float(err)


# ---------------------------------------------------------------- head
def head(S, n, B):
    """Returns (F, count): sum over head terms of floor(R 2^B / K); true sum in [F, F+count]."""
    H = S.head_bound(n)
    num, den = S.C.numerator, S.C.denominator
    F = 0
    cnt = 0
    a, e, s, u = S.a, S.e, S.s, S.u
    sgnIm0 = (0, 1, 0, -1)       # Im(i^k)
    sgnIm1 = (1, 1, -1, -1)      # Im(i^k (1+i))
    for m in range(1, H + 1):
        K = den * m
        Ae = n - a * m + (s * m) // 2
        Be = n - e * m + u * m
        sm = s * m
        if S.unit is not None:
            k = (S.unit * m + sm // 2) % 4
            sg = sgnIm1[k] if sm & 1 else sgnIm0[k]
            if sg == 0:
                continue
            im = sg * pow(2, Ae, K) * pow(5, Be, K)
        else:
            g = gpowmod(S.d1, m, K)
            k = (sm // 2) % 4
            for _ in range(k):
                g = (-g[1], g[0])
            if sm & 1:
                g = (g[0] - g[1], g[0] + g[1])
            im = g[1] * pow(2, Ae, K) * pow(5, Be, K)
        R = (-num * im) % K
        if R:
            F += (R << B) // K
        cnt += 1
    return F, cnt, H


# ---------------------------------------------------------------- tail
def G_of(S, n, H):
    """G_H = 10^n d^H / X^H, exact Gaussian integer."""
    g = gpow(S.d, H)
    p2 = n - S.a * H
    p5 = n - S.e * H
    re, im = g
    if p2 >= 0:
        re, im = re << p2, im << p2
    else:
        q = mpz(1) << (-p2)
        assert re % q == 0 and im % q == 0
        re, im = re >> (-p2), im >> (-p2)
    if p5 >= 0:
        f = mpz(5) ** p5
        re, im = re * f, im * f
    else:
        q = mpz(5) ** (-p5)
        assert re % q == 0 and im % q == 0
        re, im = re // q, im // q
    return (re, im)


def isqrt_up(x):
    r = gmpy2.isqrt(x)
    return r if r * r == x else r + 1


def bs_complex(p, q, H, l, r, qcache):
    """V(l,r) = sum_{t=l}^{r-1} (p/q)^{t-l+1}/(H+t) = N/(Bm q^(r-l)).  Returns (P=p^(r-l), Bm, N)."""
    if r - l == 1:
        return (mpz(p[0]), mpz(p[1])), mpz(H + l), (mpz(p[0]), mpz(p[1]))
    mid = (l + r) // 2
    P1, B1, N1 = bs_complex(p, q, H, l, mid, qcache)
    P2, B2, N2 = bs_complex(p, q, H, mid, r, qcache)
    len2 = r - mid
    qp = qcache.get(len2)
    if qp is None:
        qp = qcache[len2] = mpz(q) ** len2
    f1 = B2 * qp
    t = gmul(P1, N2)
    N = (N1[0] * f1 + t[0] * B1, N1[1] * f1 + t[1] * B1)
    return gmul(P1, P2), B1 * B2, N


def bs_real(p, q, A, r, l, rr, pcache, qcache):
    """V(l,rr) = sum_{v=l}^{rr-1} (p/q)^(v-l)/(A + r v) = N/(Bm q^(len-1)).  Returns (Bm, N)."""
    if rr - l == 1:
        return mpz(A + r * l), mpz(1)
    mid = (l + rr) // 2
    B1, N1 = bs_real(p, q, A, r, l, mid, pcache, qcache)
    B2, N2 = bs_real(p, q, A, r, mid, rr, pcache, qcache)
    len1, len2 = mid - l, rr - mid
    qp = qcache.get(len2)
    if qp is None:
        qp = qcache[len2] = mpz(q) ** len2
    pp = pcache.get(len1)
    if pp is None:
        pp = pcache[len1] = mpz(p) ** len1
    return B1 * B2, N1 * (B2 * qp) + (pp * B1) * N2


def trunc_ok(Cabs, Gabs_sq_bound, ratio_num_sq, ratio_den_sq, M, T, B, one_minus_num, one_minus_den):
    """Rigorous check  |C| |G| rho^(T) / ((1-rho) M) <= 2^-B with rho^2 = ratio_num_sq/ratio_den_sq,
    1 - rho >= one_minus_num/one_minus_den, M = smallest denominator of an omitted term.
    Squared integer comparison."""
    lhs = (Cabs.numerator ** 2) * Gabs_sq_bound * (mpz(ratio_num_sq) ** T) * (mpz(1) << (2 * B)) * (one_minus_den ** 2)
    rhs = (Cabs.denominator ** 2) * (mpz(ratio_den_sq) ** T) * (one_minus_num ** 2) * (M ** 2)
    return lhs <= rhs


def tail(S, n, H, B, mode="grouped", stats=None):
    """Returns (lo, hi): rigorous bounds for 2^B * tail value (not reduced mod 2^B)."""
    G = G_of(S, n, H)
    Gsq = G[0] ** 2 + G[1] ** 2
    Cabs = abs(S.C)
    num, den = S.C.numerator, S.C.denominator
    X = S.X
    if mode == "grouped" and S.r is not None:
        r = S.r
        dr = gpow(S.d, r)
        g = math.gcd(int(dr[0]), X ** r)
        p, q = int(dr[0]) // g, X ** r // g          # z = y^r = p/q
        rho_num_sq, rho_den_sq = p * p, q * q
        one_minus_num, one_minus_den = mpz(q - abs(p)), mpz(q)
        lo = hi = 0
        dpow = (mpz(1), mpz(0))
        for rho in range(1, r + 1):
            dpow = gmul(dpow, S.d)
            gr = gmul(G, dpow)[1]                   # Im(G d^rho); contribution -C gr S_rho / X^rho
            if gr == 0:
                continue
            A = H + rho
            Xr = mpz(X) ** rho
            # coefficient magnitude |C| |gr| / X^rho ; terms z^v/(A + r v)
            Csq_bound = gr * gr                     # use |gr|^2 exactly, divide X^rho into C
            Ceff = Cabs / Fraction(int(Xr))
            # choose V from a float estimate, then verify rigorously
            lg = float(gmpy2.log2(abs(gr))) if gr else 0.0
            lz = math.log2(q / abs(p))
            V = max(1, int((lg + math.log2(float(Ceff)) + B + 8) / lz) + 1)
            while not trunc_ok(Ceff, Csq_bound, rho_num_sq, rho_den_sq, mpz(A + r * V), V, B,
                               one_minus_num, one_minus_den):
                V += 1
            Bm, N = bs_real(p, q, A, r, 0, V, {}, {})
            Dn = Bm * mpz(q) ** (V - 1) * Xr * den
            Nn = -num * gr * N
            F = (Nn << B) // Dn
            lo += F - 1
            hi += F + 2
            if stats is not None:
                stats.append(dict(rho=rho, terms=V, top_bits=int(Dn.bit_length() + Nn.bit_length()),
                                  G_bits=int(gmpy2.isqrt(Gsq).bit_length())))
        return lo, hi
    # general complex series: S = sum_{t=1}^T y^t/(H+t)
    T0 = None
    lG = 0.5 * float(gmpy2.log2(Gsq)) if Gsq else 0.0
    ly = math.log2(X / math.sqrt(S.d2))
    T = max(1, int((lG + math.log2(float(Cabs) + 1e-300) + B + 8) / ly) + 1)
    rd = isqrt_up(mpz(S.d2))
    # bound: |C||G| |y|^(T+1)/((1-|y|)(H+T+1)) <= 2^-B   (|y|^(T+1) = |y| |y|^T; fold |y|<=1 away)
    while not trunc_ok(Cabs, Gsq + 1, S.d2, X * X, mpz(H + T + 1), T + 1, B, mpz(X) - rd, mpz(X)):
        T += 1
    P, Bm, N = bs_complex(S.d, X, H, 1, T + 1, {})
    Dn = Bm * mpz(X) ** T * den
    Nn = -num * (G[0] * N[1] + G[1] * N[0])        # Im(G N)
    F = (Nn << B) // Dn
    if stats is not None:
        stats.append(dict(rho="all", terms=T, top_bits=int(Dn.bit_length() + Nn.bit_length()),
                          G_bits=int(gmpy2.isqrt(Gsq).bit_length())))
    return F - 1, F + 2


# ---------------------------------------------------------------- extraction
def extract(series, N, w, B=None, mode="grouped", verbose=False, max_tries=6):
    n = N - 1
    if B is None:
        B = int(w * math.log2(10)) + 64 + max(1, (n + 10).bit_length()) + 8
    tries = 0
    timings = {}
    while True:
        tries += 1
        lo = hi = 0
        th = tt = 0.0
        stats = []
        for S in series:
            t0 = time.perf_counter()
            F, cnt, H = head(S, n, B)
            t1 = time.perf_counter()
            tl, thi = tail(S, n, H, B, mode, stats)
            t2 = time.perf_counter()
            th += t1 - t0
            tt += t2 - t1
            lo += F + tl
            hi += F + cnt + thi
        p10 = 10 ** w
        wl = (lo * p10) >> B
        wh = (hi * p10) >> B
        timings = dict(head=th, tail=tt, B=B, tries=tries, stats=stats)
        if wl == wh:
            return f"{int(wl % p10):0{w}d}", timings
        if verbose:
            print(f"  carry-proximity: window not certified at B={B}; retrying", file=sys.stderr)
        if tries >= max_tries:
            raise RuntimeError("could not certify window")
        B += 64


def reference_digits(N, w):
    with open(REF_PATH) as f:
        f.seek(N + 1)
        return f.read(w)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--identity", required=True)
    ap.add_argument("--N", type=int, help="1-based digit position")
    ap.add_argument("--w", type=int, default=12)
    ap.add_argument("--check", help="comma-separated positions to check against the reference file")
    ap.add_argument("--B", type=int, default=None, help="initial working bits (small values force retries)")
    ap.add_argument("--mode", choices=["grouped", "complex"], default="grouped")
    ap.add_argument("--emit-c", action="store_true", help="print the identity in the C harness argument format")
    ap.add_argument("--engine", choices=["python", "c"], default="python",
                    help="c: run the compiled ./coreless (FLINT) on the same identity")
    ap.add_argument("-v", "--verbose", action="store_true")
    args = ap.parse_args()

    name, lhs, series = load_identity(args.identity)
    ok, err = check_identity(lhs, series)
    if not ok:
        print(f"identity check FAILED (numeric error {err:.3g})")
        sys.exit(2)
    if args.emit_c:
        print(" ".join(f"{S.C.numerator}/{S.C.denominator}:{S.X}:{S.d[0]}:{S.d[1]}" for S in series))
        return
    if args.verbose:
        print(f"identity: {name}")
        for S in series:
            print(f"  C={S.C} z={S.z} X={S.X}=2^{S.a}5^{S.e} d={S.d} s={S.s} u={S.u} d1={S.d1} r={S.r} alpha={S.alpha():.4f}")
    positions = [args.N] if args.N else []
    if args.check:
        positions += [int(x) for x in args.check.split(",")]
    bad = 0
    cargs = [f"{S.C.numerator}/{S.C.denominator}:{S.X}:{S.d[0]}:{S.d[1]}" for S in series]
    for N in positions:
        t0 = time.perf_counter()
        if args.engine == "c":
            import subprocess
            exe = os.path.join(os.path.dirname(os.path.abspath(__file__)), "coreless")
            extra = ["--mode", "complex"] if args.mode == "complex" else []
            out = subprocess.run([exe, str(N), str(args.w), *cargs, "--json", *extra], capture_output=True, text=True, check=True)
            r = json.loads(out.stdout.strip().split("\n")[-1])
            win, tm = r["window"], dict(head=r["head"], tail=r["tail"], B=22 * r["limbs"], tries=r["tries"], stats=r["series"])
        else:
            win, tm = extract(series, N, args.w, args.B, args.mode, args.verbose)
        t1 = time.perf_counter()
        line = f"N={N} window={win} head={tm['head']:.3f}s tail={tm['tail']:.3f}s total={t1 - t0:.3f}s B={tm['B']} tries={tm['tries']}"
        if N + args.w <= 2_000_000:
            ref = reference_digits(N, args.w)
            status = "OK" if ref == win else "MISMATCH"
            bad += status != "OK"
            line += f" ref={ref} {status}"
        print(line)
        if args.verbose:
            for st in tm["stats"]:
                print("    tail", st)
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
