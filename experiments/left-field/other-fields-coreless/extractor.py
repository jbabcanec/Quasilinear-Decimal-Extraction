#!/usr/bin/env python3
"""Certified coreless window extractor for identities over O_K with linear or quadratic arguments.

Identity (JSON):  turns * pi/qd = sum_j c_j arg(z_j),   z_j = F_j(10^b_j),  F_j monic over O_K,
    deg 1: F = t - d            (p_m = d^m)
    deg 2: F = t^2 + a t + c    (p_m = rho_1^m + rho_2^m = -a u_m + 2 v_m,  t^m = u_m t + v_m mod F)
and arg(z_j) = -Im sum_m p_m / (m X^m) = -s * sum_m Y(p_m) / (m X^m),
where Y(x + y w) = y and s = Im(w)  (s = 1 for Q(i); s = sqrt(D)/2 or sqrt(D) otherwise).

So the identity gives  TARGET := pi / s = (qd / turns) * sum_j c_j * (-sum_m Y(p_jm) / (m X_j^m)).
For D = 1 the TARGET is pi itself; for D != 1 it is pi/s (e.g. 2 pi/sqrt(3) for D = 3), which is
the obstruction documented in REPORT.md: the method extracts digits of pi/s, never of pi.

frac(10^n TARGET) is assembled from
  HEAD  m <= floor(n/b): residues of -c Y(p_m) 10^(n-bm) modulo turns*m  (O_K powmod mod turns*m);
  TAIL  m >  floor(n/b): fixed-point recurrence on W_m = p_m 2^B / 10^(bm-n) at about alpha n + B bits;
with a rigorous error interval; the window is accepted only if both ends give the same digits.

usage: python3 extractor.py identity.json N w [--ref pi_2M.txt | --mpref]
"""
import json
import math
import sys
import time

import gmpy2
from gmpy2 import mpz

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
from fieldlib import get_field

REF = "/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt"


class Series:
    def __init__(self, F, member, coeff):
        self.F = F
        self.b = member["b"]
        self.c = coeff
        if member["kind"] == "lin":
            self.deg = 1
            self.d = tuple(member["d"])
        else:
            self.deg = 2
            self.a = tuple(member["a"])
            self.cc = tuple(member["c"])
        # upper bound for max |root|
        import mpmath
        mpmath.mp.dps = 30
        if self.deg == 1:
            self.rho = float(abs(F.to_complex(self.d)))
        else:
            A, C = F.to_complex(self.a), F.to_complex(self.cc)
            sq = mpmath.sqrt(A * A - 4 * C)
            self.rho = float(max(abs((-A + sq) / 2), abs((-A - sq) / 2)))
        self.rho_up = self.rho * 1.000001 + 1e-12
        # |omega| for converting coordinate errors to complex magnitudes
        self.wabs = float(abs(F.to_complex((0, 1))))

    # ---------------- p_m modulo M
    def pm_mod(self, m, M):
        F = self.F
        if self.deg == 1:
            return F.powmod(self.d, m, M)
        # t^m mod (t^2 + a t + c) over O_K / M, as (u, v) meaning u t + v
        a, c = self.a, self.cc
        ru, rv = (0, 0), (1 % M, 0)          # result = 1
        bu, bv = (1 % M, 0), (0, 0)          # base = t
        e = m
        while e:
            if e & 1:
                ru, rv = self.polmul(ru, rv, bu, bv, M)
            e >>= 1
            if e:
                bu, bv = self.polmul(bu, bv, bu, bv, M)
        # p_m = -a u + 2 v
        au = F.mulmod(a, ru, M)
        return ((-au[0] + 2 * rv[0]) % M, (-au[1] + 2 * rv[1]) % M)

    def polmul(self, u1, v1, u2, v2, M):
        F = self.F
        uu = F.mulmod(u1, u2, M)
        cross = F.mulmod(u1, v2, M)
        cross2 = F.mulmod(u2, v1, M)
        auu = F.mulmod(self.a, uu, M)
        cuu = F.mulmod(self.cc, uu, M)
        vv = F.mulmod(v1, v2, M)
        u = ((cross[0] + cross2[0] - auu[0]) % M, (cross[1] + cross2[1] - auu[1]) % M)
        v = ((vv[0] - cuu[0]) % M, (vv[1] - cuu[1]) % M)
        return u, v

    # ---------------- exact p_m (big)
    def pm_exact(self, m):
        F = self.F
        if self.deg == 1:
            return F.pow(self.d, m)
        a, c = self.a, self.cc

        def pm(u1, v1, u2, v2):
            uu = F.mul(u1, u2)
            cr = F.mul(u1, v2)
            cr2 = F.mul(u2, v1)
            auu = F.mul(a, uu)
            cuu = F.mul(c, uu)
            vv = F.mul(v1, v2)
            return ((cr[0] + cr2[0] - auu[0], cr[1] + cr2[1] - auu[1]), (vv[0] - cuu[0], vv[1] - cuu[1]))
        ru, rv = (mpz(0), mpz(0)), (mpz(1), mpz(0))
        bu, bv = (mpz(1), mpz(0)), (mpz(0), mpz(0))
        e = m
        while e:
            if e & 1:
                ru, rv = pm(ru, rv, bu, bv)
            e >>= 1
            if e:
                bu, bv = pm(bu, bv, bu, bv)
        au = F.mul(a, ru)
        return (-au[0] + 2 * rv[0], -au[1] + 2 * rv[1])


def extract(ident, N, w, guard_bits=64, verbose=False):
    D = ident["D"]
    F = get_field(D)
    turns, qd = ident["turns"], ident["qd"]
    Q = abs(turns)
    sgn = 1 if turns > 0 else -1
    series = [Series(F, m, c * sgn) for m, c in zip(ident["members"], ident["coeff"])]
    n = N - 1
    # extra bits for the factor qd/Q and the coefficients
    B = guard_bits + int(math.log2(10 ** w)) + 8 + int(math.log2(qd)) + 1
    ONE = mpz(1) << B
    MODQ = mpz(Q) << B            # we accumulate sum_j c_j * 10^n * Yseries  mod Q, in units 2^-B
    acc = mpz(0)
    err = 0                       # error bound in ulps (absolute value)
    stats = []
    for S in series:
        b = S.b
        M0 = n // b
        t0 = time.time()
        # ---------- HEAD: m = 1 .. M0, term = -c * Y(p_m) * 10^(n - b m) / m   (mod Q)
        h = mpz(0)
        for m in range(1, M0 + 1):
            Mod = Q * m
            pmod = S.pm_mod(m, Mod)
            y = pmod[1]
            r = (-S.c * y * pow(10, n - b * m, Mod)) % Mod
            h += (mpz(r) << B) // m
        acc += h
        err += M0                 # each floor: error in [0, 1) ulp (we account |.| < 1)
        t1 = time.time()
        # ---------- TAIL: m > M0. W_m = p_m * 2^B / 10^(b m - n)   (coordinatewise fixed point)
        X = mpz(10) ** b
        sval = float(F.imag_scale())
        m = M0 + 1
        Wx = Wx1 = mpz(0)
        tail = mpz(0)
        tail_err = 0.0
        if S.deg == 1:
            p = S.pm_exact(m)
            sh = b * m - n                      # >= 1
            Wx = (mpz(p[0]) << B) // (mpz(10) ** sh)
            Wy = (mpz(p[1]) << B) // (mpz(10) ** sh)
            e0 = 1.0 + S.wabs                   # |floor error| as complex magnitude
            G = S.rho / float(10 ** b)
            perr = e0 / (1 - G) if G < 1 else float("inf")
            d = S.d
            while True:
                # term = -c * Wy / m
                tail += (-S.c * Wy) // m
                tail_err += (abs(S.c) * perr / sval / m) + 1
                # remainder bound after this m (Y-coordinate = Im / s)
                bl = max(Wx.bit_length(), Wy.bit_length())
                if bl > 900:
                    rem = float("inf")
                else:
                    Wmag = 2.0 ** bl * (1 + S.wabs) + perr
                    rem = Wmag * G / (1 - G) / (m + 1) * abs(S.c) / sval
                if rem < 1.0:
                    tail_err += rem
                    break
                # W_{m+1} = d * W_m / 10^b
                nx = d[0] * Wx - F.n0 * d[1] * Wy
                ny = d[0] * Wy + d[1] * Wx + F.t * d[1] * Wy
                Wx, Wy = nx // X, ny // X
                m += 1
        else:
            p1 = S.pm_exact(m)
            p2 = S.pm_exact(m + 1)
            sh = b * m - n
            P10 = mpz(10) ** sh
            Wx0, Wy0 = (mpz(p1[0]) << B) // P10, (mpz(p1[1]) << B) // P10
            P10b = P10 * X
            Wx1, Wy1 = (mpz(p2[0]) << B) // P10b, (mpz(p2[1]) << B) // P10b
            e0 = 1.0 + S.wabs
            Xf = float(10 ** b)
            Ga = float(abs(F.to_complex(S.a))) / Xf
            Gc = float(abs(F.to_complex(S.cc))) / Xf ** 2
            Gsum = Ga + Gc
            perr = e0 / (1 - Gsum) if Gsum < 1 else float("inf")
            Gr = S.rho_up / Xf
            a, c = S.a, S.cc
            X2 = X * X
            while True:
                tail += (-S.c * Wy0) // m
                tail_err += (abs(S.c) * perr / sval / m) + 1
                # remainder bound: |p_m'| <= 2 rho^m'  ->  |W_m'| <= 2 * 2^B * 10^n (rho/X)^m'
                logW = (B * math.log(2) + n * math.log(10) + (m + 1) * math.log(Gr) + math.log(2))
                rem = math.exp(logW) / (m + 1) / (1 - Gr) * abs(S.c) / sval if logW < 700 else float("inf")
                if rem < 1.0:
                    tail_err += rem
                    break
                # W_{m+2} = (-a W_{m+1}) / X - c W_m / X^2
                ax = a[0] * Wx1 - F.n0 * a[1] * Wy1
                ay = a[0] * Wy1 + a[1] * Wx1 + F.t * a[1] * Wy1
                cx = c[0] * Wx0 - F.n0 * c[1] * Wy0
                cy = c[0] * Wy0 + c[1] * Wx0 + F.t * c[1] * Wy0
                nx = (-ax * X - cx) // X2
                ny = (-ay * X - cy) // X2
                Wx0, Wy0, Wx1, Wy1 = Wx1, Wy1, nx, ny
                m += 1
        acc += tail
        err += int(math.ceil(tail_err)) + 2
        stats.append(dict(b=b, deg=S.deg, head_terms=M0, tail_terms=m - M0,
                          head_s=round(t1 - t0, 3), tail_s=round(time.time() - t1, 3)))
    # acc ~ sum_j c_j 10^n Ycoeff  (mod Q), units 2^-B;  TARGET*10^n = (qd/Q) * that   (mod qd)
    lo = (acc - err) % MODQ
    hi = (acc + err) % MODQ

    def window(v):
        # frac(qd * v / Q / 2^B) * 10^w
        num = (qd * v) % MODQ                 # qd*v mod Q*2^B
        return int((num * 10 ** w) // MODQ)
    wl, wh = window(lo), window(hi)
    ok = (wl == wh) and ((acc + err) - (acc - err) < MODQ)
    if verbose:
        print("  stats:", stats, " err ulps:", err, " B:", B)
    return (str(wl).zfill(w) if ok else None), stats, err, B


def reference_digits(N, w, target_D=1):
    if target_D == 1:
        s = open(REF).read(N + w + 2)
        return s[N + 1:N + 1 + w]
    import mpmath
    mpmath.mp.dps = N + w + 30
    F = get_field(target_D)
    val = mpmath.pi / F.imag_scale()
    st = mpmath.nstr(val, N + w + 20, strip_zeros=False)
    ip, fp = st.split(".")
    return fp[N - 1:N - 1 + w]


def main():
    ident = json.load(open(sys.argv[1]))
    if isinstance(ident, list):
        ident = ident[0]
    N, w = int(sys.argv[2]), int(sys.argv[3])
    g = 64
    t0 = time.time()
    while True:
        dig, stats, err, B = extract(ident, N, w, g, verbose=True)
        if dig is not None:
            break
        print(f"  window too close to a carry at guard {g}: retry", flush=True)
        g += 64
    dt = time.time() - t0
    ref = reference_digits(N, w, ident["D"])
    tgt = "pi" if ident["D"] == 1 else f"pi/Im(w) for D={ident['D']}"
    print(f"N={N} w={w} target {tgt}: extracted {dig}  reference {ref}  {'MATCH' if dig == ref else 'MISMATCH'}  ({dt:.2f} s)")


if __name__ == "__main__":
    main()
