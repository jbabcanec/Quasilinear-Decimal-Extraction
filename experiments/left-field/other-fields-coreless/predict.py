#!/usr/bin/env python3
"""Predicted time of an identity relative to FLINT pi, with the coreless-harness cost model,
adapted to non-Gaussian members.

* Gaussian linear member (D = 1, F = t - d): costmodel.series_cost (plain / pfaff / cplx form, fitted)
  and the harness head (2.1 ns unit d, 4.7 ns Gaussian d, per nonzero term per exponent bit).
* Quadratic member over Z[i] (F = t^2 + a t + c, roots rho_1, rho_2): each root is a 'cplx' series
  whose numerators live in Z[i][rho] (rank 4 over Z), or equivalently a 2x2 recurrence over Z[i].
  Adaptation: tail = GAMMA_QUAD * sum_roots c_cplx(kappa_i) kappa_i alpha_i with GAMMA_QUAD = 2
  (twice the coordinates per operand), head = 4 x Gaussian head (a degree-2 polynomial powmod step
  costs about four Gaussian modmuls).
* Member over O_K, D != 1: same two-coordinate arithmetic as Z[i], so the Gaussian 'cplx' form and
  Gaussian head apply unchanged -- but the identity then yields pi/Im(w), not pi (see REPORT.md),
  so the prediction is for extracting digits of pi/Im(w).

usage: python3 predict.py relations.json [k] [N ...]
"""
import json
import math
import os
import sys

import mpmath

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "coreless-harness"))
import costmodel  # noqa: E402
import harness    # noqa: E402

from fieldlib import get_field  # noqa: E402

GAMMA_QUAD = 2.0
HEAD_QUAD = 4.0


def cplx_rel(alpha, b, n, B=140):
    if alpha <= 0:
        return 0.0
    X = 10 ** b
    H = n // b
    P = alpha * n * math.log2(10)
    gy = b * math.log2(10) * (1 - alpha)
    T = (P + B) / gy
    top = T * (3 * math.log2(H + T / 2) + 2 * math.log2(X))
    kappa = top / P
    return costmodel.c_form("cplx", kappa) * kappa * alpha


def member_cost(D, m, n):
    """(tail / pi_time, head seconds)"""
    b = m["b"]
    if D == 1 and m["kind"] == "lin":
        S = harness.Series(1, 10 ** b, m["d"], harness.Fraction(1))
        c = costmodel.series_cost(S, n)
        ht, kind = costmodel.head_terms(S, n)
        head = costmodel.H_NS[kind] * 1e-9 * ht * math.log2(n)
        rel = costmodel.c_form(c["form"], c["kappa"]) * c["kappa"] * c["alpha"] if c["form"] != "none" else 0.0
        return rel, head
    if m["kind"] == "quad":
        rel = GAMMA_QUAD * sum(cplx_rel(a, b, n) for a in m["alphas"])
        head = HEAD_QUAD * costmodel.H_NS["gauss"] * 1e-9 * (n / b) * math.log2(n)
        return rel, head
    # D != 1 linear
    rel = cplx_rel(m["alphas"][0], b, n)
    unit = abs(get_field(D).norm(tuple(m["d"]))) == 1
    head = costmodel.H_NS["unit" if unit else "gauss"] * 1e-9 * (n / b) * math.log2(n)
    return rel, head


def predict(rel, N):
    n = N - 1
    tpi = costmodel.pi_time(n)
    tot = 0.0
    parts = []
    for m in rel["members"]:
        r, h = member_cost(rel["D"], m, n)
        tot += r + h / tpi
        parts.append((m["b"], m["kind"], round(r, 3), round(h / tpi, 3)))
    return tot, parts


def main():
    rels = json.load(open(sys.argv[1]))
    if isinstance(rels, dict):
        rels = [rels]
    k = int(sys.argv[2]) if len(sys.argv) > 2 else 5
    Ns = [int(float(x)) for x in sys.argv[3:]] or [10 ** 6, 10 ** 7]
    out = []
    for rel in rels[:k]:
        res = {N: predict(rel, N) for N in Ns}
        out.append((res[Ns[-1]][0], rel, res))
    out.sort(key=lambda x: x[0])
    for _, rel, res in out:
        terms = " ".join(f"{c:+d}*[b={m['b']},{m['kind']},{'d=' + str(tuple(m['d'])) if m['kind'] == 'lin' else 'a=' + str(tuple(m['a'])) + ',c=' + str(tuple(m['c']))}]"
                         for c, m in zip(rel["coeff"], rel["members"]))
        tgt = "pi" if rel["D"] == 1 else f"pi/Im(w) [D={rel['D']}]"
        s = "  ".join(f"N={N:.0e}: {res[N][0]:.2f}x" for N in Ns)
        print(f"{s}  | target {tgt} | sum alpha {rel['asum']:.3f} | {terms} = {rel['turns']}pi/{rel['qd']}")
        print(f"      parts at N={Ns[-1]:.0e} (b, kind, tail/pi, head/pi): {res[Ns[-1]][1]}")


if __name__ == "__main__":
    main()
