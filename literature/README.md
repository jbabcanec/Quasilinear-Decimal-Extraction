# Literature on decimal digit extraction

[**Read the comparison with published results**](../validation/decimal_literature_2026-12-16.md) · [Implementation survey](../validation/direct_decimal_competitor_survey_2026-10-25.json) · [Local comparisons](../benchmarks/)

The quickest way to compare two results is to ask which base the answer uses, whether the previous digits are computed, how much auxiliary storage is allowed, and whether the reported time includes all the arithmetic. These distinctions explain why the papers below reach different conclusions about speed.

## From extraction formulas to the cost of a window

1. [Bailey, Borwein and Plouffe, *On the Rapid Computation of Various Polylogarithmic Constants*](https://www.davidhbailey.com/dhbpapers/digits.pdf). The original binary and hexadecimal approach and the stronger polylogarithmic-space question. [Paper I](../papers/01-weighted-reconstruction/) takes a binary identity into a base-ten calculation.
2. [Plouffe, *On the Computation of the n-th Decimal Digit of π and Various Other Constants*](https://arxiv.org/abs/0912.0303), and [Bellard, *Computation of the n'th digit of pi in any base*](https://bellard.org/pi/pi_n2/pi_n2.html). Two starting points for the small-memory decimal problem.
3. [Gourdon, *Computation of the n-th decimal digit of π with low memory*](https://plouffe.fr/simon/articles/nthdecimaldigit.pdf#page=7). Section 4 discusses the linear-memory case. Section 5 times the low-memory implementation. This distinction matters for interpreting the [Delta results](../validation/delta.md).
4. [Plouffe, *A formula for the n-th decimal digit or binary of π*](https://arxiv.org/abs/2201.12601). The cost of obtaining the large Bernoulli or Euler numbers is part of any from-scratch comparison.
5. [Kim, *Folding the Plouffe–Bellard Digit-Extraction Scheme for π*](https://hexagonmath.org/2612.00527v1). In this 2026 preprint, Table 1 measures complete requests and Table 3 measures individual tail sums. The complexity statements count word operations.

## The prefix baseline

[Yee's formula catalogue](https://www.numberworld.org/y-cruncher/internals/formulas.html) states its multiplication assumptions. The companion [binary splitting article](https://www.numberworld.org/y-cruncher/internals/binary-splitting.html) describes the recurrence. [Brent's account of multiple-precision arithmetic](https://arxiv.org/abs/1004.3412) supplies an AGM point of comparison. The [working draft](../papers/04-chudnovsky-arithmetic/) specifies exactly which product charges it analyzes.

An open search for comparable implementations is useful evidence about what has been reported. It cannot rank unpublished programs or establish priority.
