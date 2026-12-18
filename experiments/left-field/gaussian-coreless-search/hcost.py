"""Per-series cost from the shared coreless harness model (experiments/left-field/coreless-harness/costmodel.py),
as a fraction of one FLINT 3.0.1 pi computation at position N:

    w_j = c_form(kappa_j) * kappa_j * alpha_j   (tail)  +  head_j / pi_time(N)

where kappa_j depends on the cheapest binary-splitting form (real sub-series when d^r is real
for r in {1, 2, 4}; complex otherwise).  An identity beats FLINT pi iff sum_j w_j < 1.
"""
import math
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'coreless-harness'))
import harness  # noqa: E402
import costmodel  # noqa: E402

N_REF = 10_000_000


def series_weight(X, d, N=N_REF):
    n = N - 1
    S = harness.Series(1, X, d, 1)
    c = costmodel.series_cost(S, n)
    ht, kind = costmodel.head_terms(S, n)
    tpi = costmodel.pi_time(n)
    h = costmodel.H_NS[kind] * 1e-9 * ht * math.log2(max(n, 2))
    rel = costmodel.c_form(c["form"], c["kappa"]) * c["kappa"] * c["alpha"] if c["form"] != "none" else 0.0
    return rel + h / tpi, dict(rel=rel, head=h / tpi, form=c["form"], kappa=c["kappa"], alpha=c["alpha"])


if __name__ == '__main__':
    for X, d in [(10, (0, -2)), (10000, (-38, -42)), (100, (1, -1)), (1000, (1, -1)), (10, (1, -1))]:
        print(X, d, series_weight(X, d))
