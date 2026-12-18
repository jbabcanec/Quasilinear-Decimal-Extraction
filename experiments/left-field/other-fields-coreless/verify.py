#!/usr/bin/env python3
"""Exact and 1000-digit verification of relations  sum_j c_j arg(z_j) = turns * pi / qd  over O_K.

Exact test:  A = prod_{c_j>0} z_j^{c_j} * conj(prod_{c_j<0} z_j^{-c_j})  must satisfy  A = e^{2 i phi} * conj(A)
             with phi = turns*pi/qd, e^{2 i phi} a root of unity of O_K (i^turns, w^turns for D=3, (-1)^turns).
             This fixes the total argument mod pi exactly; the 1000-digit check fixes the multiple.
Also re-derives every z_j from its stored (b, d) or (b, a, c) so the argument really is F(10^b).

usage: python3 verify.py relations.json [k]    (verifies the first k relations, default all)
"""
import json
import sys

import mpmath

from fieldlib import get_field


def z_from_member(F, m):
    X = 10 ** m["b"]
    if m["kind"] == "lin":
        dx, dy = m["d"]
        return (X - dx, -dy)
    a, c = tuple(m["a"]), tuple(m["c"])
    aX = (a[0] * X, a[1] * X)
    return (X * X + aX[0] + c[0], aX[1] + c[1])


def verify(rel, digits=1000):
    D = rel["D"]
    F = get_field(D)
    zs = []
    for m in rel["members"]:
        z = z_from_member(F, m)
        assert list(z) == list(m["z"]), (z, m["z"])
        zs.append(z)
    pos, neg = (1, 0), (1, 0)
    for c, z in zip(rel["coeff"], zs):
        if c > 0:
            pos = F.mul(pos, F.pow(z, c))
        else:
            neg = F.mul(neg, F.pow(z, -c))
    A = F.mul(pos, F.conj(neg))
    turns, qd = rel["turns"], rel["qd"]
    # e^{2 i phi} = e^{2 pi i turns/qd}
    if D == 1:
        root = F.pow((0, 1), turns % 4)                 # i^turns
    elif D == 3:
        root = F.pow((0, 1), turns % 6)                 # w = e^{i pi/3}; e^{2 i turns pi/6} = w^turns
    else:
        root = (1, 0) if turns % 2 == 0 else (-1, 0)
    exact = F.mul(root, F.conj(A)) == A
    mpmath.mp.dps = digits + 30
    tot = mpmath.mpf(0)
    for c, z in zip(rel["coeff"], zs):
        tot += c * F.arg(z)
    diff = abs(tot - turns * mpmath.pi / qd)
    ok_num = diff < mpmath.mpf(10) ** (-digits)
    return exact, ok_num, diff, A


def main():
    rels = json.load(open(sys.argv[1]))
    if isinstance(rels, dict):
        rels = [rels]
    k = int(sys.argv[2]) if len(sys.argv) > 2 else len(rels)
    for rel in rels[:k]:
        exact, ok, diff, A = verify(rel)
        terms = " ".join(f"{c:+d}*arg({m['z'][0]}{m['z'][1]:+d}w)" for c, m in zip(rel["coeff"], rel["members"]))
        print(f"D={rel['D']} {terms} = {rel['turns']}*pi/{rel['qd']}:  exact {'OK' if exact else 'FAIL'}, "
              f"1000 digits {'OK' if ok else 'FAIL'} (|diff| < 1e-{int(-mpmath.log10(diff + mpmath.mpf(10)**-1029))}), "
              f"|A| has {len(str(abs(A[0])))} digits")


if __name__ == "__main__":
    main()
