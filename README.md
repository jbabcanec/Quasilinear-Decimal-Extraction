# Decimal digit extraction of π

**How much of π must we compute to know twelve digits a billion places out?**

The digits beginning at decimal place **1,000,000,000** are `964388311964`.
Delta obtained them from the position alone. It computed two high-precision
factors and only the part of their product needed to certify the window.
No saved π digits or precomputed transforms entered the request.

[Download the collection](https://github.com/jbabcanec/Quasilinear-Decimal-Extraction/releases/tag/v1.0.0) · [Read *Sometimes Extraction Is Faster*](papers/02-sometimes-extraction-is-faster/sometimes_extraction.pdf) · [Explore the algorithms](algorithms/) · [Check the measurements](benchmarks/) · [Study the Lean proof](formalization/)

## When does extraction win?

At 100 million, Delta returned `221505880957` in **3.036–3.252 seconds**
using **450.4–453.3 MiB** of peak resident RAM. Even the shortest
[y-cruncher π stage](validation/delta_grid_2026-12-16_raw/n100000000-r2-decimal/stdout.txt)
took 3.418 seconds before decimal conversion. Across four rounds at each of
three positions from 10 million to 100 million, the same Delta build used
less computation time and peak resident RAM in [all 24 comparisons](validation/delta.md)
with the two y-cruncher modes.

At [one billion](validation/billion.md), the revised Fold build used
**4,232.4 MiB** against **4,687.7 MiB** for standard y-cruncher.
Fold took 55.874 s and y-cruncher took 55.667 s. Only one Fold round
finished, under memory pressure. The timing difference was 0.207 s.

Both programs answered the same twelve-digit question on a Ryzen 7 5700.
y-cruncher v0.8.7 build 9547 also computed the entire decimal prefix through
the end of the window. Neither program wrote a digit file. All timed Delta
requests used the direct path with a conservative $O(N\log^3 N)$ bit-cost
bound. The results concern this workload and machine.

## Papers

| | Manuscript | Question | Materials |
|:--|:--|:--|:--|
| I | [Weighted block reconstruction for certified decimal extraction of π](papers/01-weighted-reconstruction/decimal_extraction_paper.pdf) | How can a binary BBP formula yield a certified decimal window? | [Source and proof](papers/01-weighted-reconstruction/) |
| II | [Sometimes Extraction Is Faster](papers/02-sometimes-extraction-is-faster/sometimes_extraction.pdf) | How much of the final product can we omit, and when does that save time? | [Source, supplement and data](papers/02-sometimes-extraction-is-faster/) |
| III | [Decimal windows of π in sublinear space](papers/03-gaussian-windows/gaussian_windows.pdf) | What happens if the arithmetic must fit in sublinear space? | [Research draft and code](papers/03-gaussian-windows/) |
| IV | [Denominator products and finite Landen transformations](papers/04-chudnovsky-arithmetic/main.pdf) | Which tree operations drive the cost, and how can a transformation change it? | [Working draft and assumptions](papers/04-chudnovsky-arithmetic/) |

The [reading guide](papers/) distinguishes the theorems, experiments and
implementations. Each manuscript has a self-contained LaTeX source.

## The question in symbols

Count from $N=1$ after the decimal point. For a width $w$, return

$$
\left\lfloor 10^w \left\{10^{N-1}\pi\right\} \right\rfloor
$$

as exactly $w$ decimal digits, including leading zeros. Braces denote the
fractional part. Here *extraction* means that the algorithm avoids assembling
the preceding decimal string or its full prefix integer. Some methods still
construct auxiliary numbers with precision proportional to $N$.
[Paper III](papers/03-gaussian-windows/) addresses the separate space question.

## Explore and reproduce

- [Build the C++ implementations](algorithms/) or go straight to [Delta](algorithms/delta/). The original source locations are preserved for the build scripts and recorded hashes.
- [Inspect the data offline](benchmarks/) without computing π. The [reproduction guide](validation/) documents each experimental build.
- [Follow the experiments](experiments/) through Machin formulas, Gaussian logarithms, wave filters and arithmetic–geometric means.
- [Read the literature review](literature/) and the [open problems](open-problems/).
- [Trace the development history](HISTORY.md) or [cite the collection](CITATION.cff).

Joseph Babčanec · [Third-party notices](THIRD_PARTY.md)
