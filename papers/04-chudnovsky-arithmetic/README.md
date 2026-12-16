# IV. Denominator products and finite Landen transformations of the Chudnovsky series

Joseph Babčanec · Working draft · 16 December 2026

[Read the paper](main.pdf) · [LaTeX source](main.tex) · [Collection guide](../)

## What changes when the tree is unbalanced?

Theorem 2.2 studies exact denominators in a forest of short intervals. Each internal node multiplies the two child denominators after permitted cancellations. For input lengths $s\le t$, each cost assumption gives a lower bound for every admissible family and a construction attaining that order.

- Under $t\log(1+s)$, halving attains the sharp order $\Theta(K\log^3 K)$ for $K$ terms.
- Under $t+s\log(1+s)$, splitting off about a $1/\log K$ fraction at a time and halving the small subtrees attains $\Theta(K\log^3 K/\log\log K)$.

These are sharp bounds on sums of specified charges. A running-time lower bound requires the corresponding additive cost assumption. Shared or factored products can fall outside the model. [Paper II](../02-sometimes-extraction-is-faster/) treats a different question about reduced local sums and the final product.

## What changes when the argument is transformed?

Theorem 3.2 transports both Chudnovsky weights through finitely many Landen steps. Proposition 4.2 bounds the required precision. Theorem 5.1 certifies a fixed-width decimal window in $O(N\log^2 N)$ bit operations with linear live operand space plus arithmetic workspace. The algorithm evaluates the infinite series to a prescribed error. It retains full-precision auxiliary factors.

The separation in Corollary 5.2 applies to the specified dense denominators. It gives no lower bound on y-cruncher. The order of the transformed route agrees with the classical arithmetic–geometric mean bound. The [recorded Delta comparisons](../../validation/delta.md) all used depth zero. The observed times do not measure the asymptotic result.

## Reproduce the paper

Run these commands in this directory with pdfLaTeX, Latin Modern, the AMS packages, geometry, microtype and hyperref installed. The bibliography is included in the source.

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error main.tex
pdflatex -interaction=nonstopmode -halt-on-error main.tex
~~~

The following Python 3 calculation reproduces the two score comparisons in Section 4.1 using integers only. It does not evaluate π. The score is a choice rule in the proof. Its units are unrelated to seconds.

~~~python
def scores(P):
    ell = (P + 128).bit_length()
    tile = 4711 * 1024
    k0 = 1024 * ((100 * (P + 256 + 2 * ell) + tile - 1) // tile)
    D = max(1, (k0 - 1).bit_length())
    direct = sum((58 + 3*i) * (D + 6 - i) for i in range(1, D + 1))
    def positive(j):
        h = (57 << j) - 11
        k = (P + 128 + 2*ell + h - 1) // h
        return 47 * (D + 6) * (6*j + k), j
    return direct, min(positive(j) for j in range(1, ell + 1))

assert scores(332_193_056) == (33_718, (171_738, 19))
assert scores(1 << 496) == (68_507_266, (68_465_229, 487))
~~~

## Trace the assumptions

- The [denominator note](../../validation/delta_denominators.md) gives the lower-bound argument. The paper adds matching constructions for the two charges.
- The [real AGM derivation](../../validation/chud_agm.md) and [finite transport note](../../validation/delta_landen.md) give the transformations, guard estimates and additional variants.
- The [C++ implementation](../../decimal_delta_landen.hpp) contains the positive-depth recurrence and integer score comparison. The [driver](../../decimal_extract_delta.cpp) uses a finite guard limit, a grid-dependent direct count and a narrow product band. Section 5 gives an unbounded mathematical schedule with a simpler truncated product.
- The [Delta guide](../../algorithms/delta/) identifies the build and checks. The [archived record](../../validation/delta_grid_2026-12-16.json) records the selected depth for every timed request in that comparison.
