"""Smooth coreless candidates in O_K.

Linear family:     z = 10^b - d,         d in O_K, Im d > 0, |d| <= R_b
Quadratic family:  z = F(10^b),  F = t^2 + a t + c  in O_K[t], irreducible, a != 0,
                   roots rho_1, rho_2 (the series uses power sums p_m = rho_1^m + rho_2^m)

A candidate is kept when N(z) factors over split/ramified/inert primes <= P
with at most one extra split prime <= LP.  For each candidate we store
  vec : {p: v_P(z) - v_Pbar(z)} over split primes (P = ideal with the smaller root)
  r   : integer with arg z = sum_p vec[p] arg(pi_p) + r * pi/quantum_den
  alphas : per-root alpha = log10|rho| / b   (linear: one root d)

usage: python3 candidates.py linear D bmax alpha_max Rcap P LP out.jsonl
       python3 candidates.py quad   D bmax Rroot     -    P LP out.jsonl
"""
import json
import math
import subprocess
import sys
import os

import gmpy2
import mpmath
from sympy import factorint, isprime, primerange

from fieldlib import get_field

HERE = os.path.dirname(os.path.abspath(__file__))
mpmath.mp.dps = 60


def ideal_lines(F, P, QMAX=10 ** 9):
    lines = []
    for p in primerange(2, P + 1):
        roots = F.roots_mod(p)
        lg = math.log2(p)
        if len(roots) == 2:
            for s in roots:
                q, e = p, 1
                while q <= QMAX:
                    se = F.roots_mod_pe(p, e, s)
                    lines.append(f"{q} {se} {lg:.6f} 0")
                    q *= p
                    e += 1
        elif len(roots) == 1:
            lines.append(f"{p} {roots[0]} {lg:.6f} 0")
            q = p
            while q <= QMAX:
                lines.append(f"{q} 0 {2 * lg:.6f} 1")
                q *= p
        else:
            q = p
            while q <= min(QMAX, 10 ** 6):
                lines.append(f"{q} 0 {2 * lg:.6f} 1")
                q *= p
    return lines


def run_sieve(F, ideals, jobs):
    inp = f"{len(ideals)}\n" + "\n".join(ideals) + "\n" + "\n".join(jobs) + "\n"
    out = subprocess.run([os.path.join(HERE, "oksieve"), str(F.t), str(F.n0)],
                         input=inp, capture_output=True, text=True, check=True).stdout
    res = []
    for line in out.split():
        pass
    for line in out.splitlines():
        a, b, c = line.split()
        res.append((a, int(b), int(c)))
    return res


class Factorer:
    def __init__(self, F, P, LP):
        self.F, self.P, self.LP = F, P, LP
        self.primes = list(primerange(2, P + 1))
        self.PP = gmpy2.mpz(1)
        for p in self.primes:
            self.PP *= p
        self.gen_cache = {}

    def smooth_split(self, N):
        """Return (smooth_part, cofactor)."""
        N = gmpy2.mpz(N)
        g = gmpy2.gcd(N, self.PP)
        sm = gmpy2.mpz(1)
        while g > 1:
            while N % g == 0:
                N //= g
                sm *= g
            g = gmpy2.gcd(N, g)
        return sm, N

    def gen(self, p):
        """Generator of the ideal (p, w - s_min) for split p."""
        if p not in self.gen_cache:
            roots = self.F.roots_mod(p)
            s = roots[0]
            self.gen_cache[p] = (s, self.F.generator(p, s))
        return self.gen_cache[p]

    def analyse(self, z):
        """Return (vec, r) or None if not smooth enough / large prime not split."""
        F = self.F
        N = F.norm(z)
        sm, cof = self.smooth_split(N)
        if cof > self.LP:
            return None
        if cof > 1 and not isprime(int(cof)):
            return None
        fac = {int(p): int(e) for p, e in factorint(int(sm)).items()}
        if cof > 1:
            fac[int(cof)] = fac.get(int(cof), 0) + 1
        vec = {}
        zz = z
        for p in sorted(fac):
            roots = F.roots_mod(p)
            if len(roots) != 2:
                continue
            s, pi = self.gen(p)
            pib = F.conj(pi)
            e, zz = F.valuation(zz, pi)
            f, zz = F.valuation(zz, pib)
            if e != f:
                vec[p] = e - f
        ang = F.arg(z)
        for p, v in vec.items():
            ang -= v * F.arg(self.gen(p)[1])
        k = ang / (mpmath.pi / F.quantum_den)
        r = int(mpmath.nint(k))
        assert abs(k - r) < mpmath.mpf(10) ** -30, (z, k)
        return vec, r, fac


def linear(D, bmax, amax, Rcap, P, LP, out):
    F = get_field(D)
    ideals = ideal_lines(F, P)
    jobs = []
    for b in range(1, bmax + 1):
        X = 10 ** b
        R = min(10 ** (amax * b), Rcap, 0.5 * X)
        scale = math.sqrt(-F.disc) / 2           # Im w
        dymax = int(R / scale) + 1
        slack = math.log2(LP) + 2.0
        jobs.append(f"{b} {X} 0 {R * R:.3f} 1 {dymax} {slack:.3f}")
    surv = run_sieve(F, ideals, jobs)
    fa = Factorer(F, P, LP)
    kept = 0
    with open(out, "w") as fh:
        for bs, dx, dy in surv:
            b = int(bs)
            X = 10 ** b
            d = (dx, dy)
            nd = F.norm(d)
            if nd == 0:
                continue
            z = (X - dx, -dy)
            res = fa.analyse(z)
            if res is None:
                continue
            vec, r, fac = res
            alpha = math.log10(math.sqrt(nd)) / b
            rec = dict(field=D, kind="lin", b=b, d=[dx, dy], z=[z[0], z[1]], alphas=[alpha],
                       vec={str(p): v for p, v in vec.items()}, r=r,
                       fac={str(p): e for p, e in fac.items()})
            fh.write(json.dumps(rec) + "\n")
            kept += 1
    print(f"D={D}: {len(surv)} sieve survivors, {kept} smooth candidates -> {out}", flush=True)


def quad(D, bmax, Rroot, P, LP, out, bmin=1):
    """z = X^2 + a X + c, X = 10^b; enumerate a with |a| <= 2 Rroot, c with |c| <= Rroot^2."""
    F = get_field(D)
    ideals = ideal_lines(F, P)
    scale = math.sqrt(-F.disc) / 2
    fa = Factorer(F, P, LP)
    kept = 0
    fh = open(out, "w")
    for b in range(bmin, bmax + 1):
        X = 10 ** b
        if Rroot >= 0.5 * X:
            continue
        jobs = []
        amax = 2 * Rroot
        ay_max = int(amax / scale) + 1
        for ay in range(0, ay_max + 1):
            for ax in range(-int(amax) - 2, int(amax) + 3):
                a = (ax, ay)
                if F.norm(a) > amax * amax or (ax, ay) == (0, 0):
                    continue
                # z = X^2 + a X + c = T - d with T = X^2 + a X, d = -c
                Tx, Ty = X * X + ax * X, ay * X
                cy = int(Rroot * Rroot / scale) + 1
                dymin = -cy if ay > 0 else -cy   # if a real, conj symmetry: keep Im c < 0 i.e. dy > 0 below
                if ay == 0:
                    dymin = 1                    # d = -c with Im d > 0  <=>  Im c < 0 (conjugate class rep)
                jobs.append(f"{ax}_{ay} {Tx} {Ty} {Rroot ** 4:.3f} {dymin} {cy} {math.log2(LP) + 2.0:.3f}")
        surv = run_sieve(F, ideals, jobs)
        for key, dx, dy in surv:
            ax, ay = map(int, key.split("_"))
            a = (ax, ay)
            c = (-dx, -dy)
            if c[1] == 0 and ay == 0:
                continue
            # roots of t^2 + a t + c (numerically)
            A = F.to_complex(a)
            C = F.to_complex(c)
            disc_c = A * A - 4 * C
            sq = mpmath.sqrt(disc_c)
            r1, r2 = (-A + sq) / 2, (-A - sq) / 2
            if max(abs(r1), abs(r2)) > Rroot:
                continue
            # irreducible over K?  discriminant a^2 - 4c must not be a square in O_K
            disc_e = (F.mul(a, a)[0] - 4 * c[0], F.mul(a, a)[1] - 4 * c[1])
            if is_square(F, disc_e):
                continue
            Tx, Ty = X * X + ax * X, ay * X
            z = (Tx - dx, Ty - dy)
            res = fa.analyse(z)
            if res is None:
                continue
            vec, r, fac = res
            alphas = sorted([max(0.0, float(mpmath.log10(abs(r1))) / b) if abs(r1) > 0 else 0.0,
                             max(0.0, float(mpmath.log10(abs(r2))) / b) if abs(r2) > 0 else 0.0], reverse=True)
            rec = dict(field=D, kind="quad", b=b, a=[ax, ay], c=[c[0], c[1]], z=[z[0], z[1]],
                       alphas=alphas, vec={str(p): v for p, v in vec.items()}, r=r,
                       fac={str(p): e for p, e in fac.items()})
            fh.write(json.dumps(rec) + "\n")
            kept += 1
        print(f"  b={b}: {len(jobs)} a-values, {len(surv)} survivors, kept so far {kept}", flush=True)
    fh.close()
    print(f"D={D} quad: {kept} smooth candidates -> {out}", flush=True)


def is_square(F, e):
    """Is e a square in O_K?  (Search via complex sqrt and rounding.)"""
    if e == (0, 0):
        return True
    zc = F.to_complex(e)
    s = mpmath.sqrt(zc)
    scale = F.imag_scale()
    for sg in (1, -1):
        y = int(mpmath.nint(sg * s.imag / scale))
        x = int(mpmath.nint(sg * s.real - y * mpmath.mpf(F.t) / 2))
        if F.mul((x, y), (x, y)) == e:
            return True
    return False


if __name__ == "__main__":
    mode = sys.argv[1]
    D = int(sys.argv[2])
    if mode == "linear":
        linear(D, int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]),
               int(float(sys.argv[7])), sys.argv[8])
    else:
        quad(D, int(sys.argv[3]), float(sys.argv[4]), int(sys.argv[6]), int(float(sys.argv[7])), sys.argv[8],
             bmin=int(sys.argv[5]) if sys.argv[5] != "-" else 1)
