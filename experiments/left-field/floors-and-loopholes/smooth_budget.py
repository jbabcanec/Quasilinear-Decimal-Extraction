#!/usr/bin/env python3
"""smooth_budget.py -- how small can alpha be for coreless arguments z = 10^b - d whose
norm is B-smooth (all Gaussian prime factors of norm <= B)?

alpha(z) = log10|d| / b.  A Machin-type identity among S-units needs about
(#split rational primes <= B) + 1 such arguments.  For each (B, b) we report the number of
non-real S-smooth z = 10^b - d with alpha <= ACAP, and the smallest alpha found.
Ridout/subspace: for fixed S only finitely many z with alpha <= 1 - eps exist, so the
minimum must rise with b.
"""
import math
import numpy as np

ACAP = 0.30

def primes_upto(m):
    return [p for p in range(2, m + 1) if all(p % q for q in range(2, int(p ** 0.5) + 1))]

def smooth_mask(norm, B):
    r = norm.copy()
    for p in primes_upto(B):
        pp = p if (p == 2 or p % 4 == 1) else p * p     # inert primes enter the norm squared
        for _ in range(64):
            m = (r % pp == 0)
            if not m.any():
                break
            r = np.where(m, r // pp, r)
    return r == 1

def main(Bs=(5, 13, 29, 61, 101), bmax=8):
    print("ACAP = %.2f; S = Gaussian primes of norm <= B; split rational primes s = #{p=1 mod 4, p<=B}" % ACAP)
    print("%-5s %-3s " % ("B", "s") + " ".join("b=%-11d" % b for b in range(1, bmax + 1)))
    for B in Bs:
        s = sum(1 for p in primes_upto(B) if p % 4 == 1)
        cells = []
        for b in range(1, bmax + 1):
            X = 10 ** b
            R = int(10 ** (ACAP * b))
            re = np.arange(-R, R + 1, dtype=np.int64)
            dr, di = np.meshgrid(re, re)
            dr, di = dr.ravel(), di.ravel()
            keep = (di != 0) & (dr * dr + di * di <= R * R) & (dr * dr + di * di >= 1)
            dr, di = dr[keep], di[keep]
            norm = (X - dr) ** 2 + di ** 2
            m = smooth_mask(norm, B)
            if m.any():
                a = np.log10(np.sqrt((dr[m] ** 2 + di[m] ** 2).astype(float))) / b
                cells.append("%3d/%.3f" % (m.sum(), a.min()))
            else:
                cells.append("  0/  -  ")
        print("%-5d %-3d " % (B, s) + " ".join("%-13s" % c for c in cells))
    print("(cell = count of smooth z with alpha<=ACAP / min alpha; conjugate pairs counted twice)")

if __name__ == "__main__":
    main()
    print()
    ACAP = 0.40
    main(Bs=(101, 401, 1009), bmax=6)
