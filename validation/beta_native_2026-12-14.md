# Reusable C++ prime residues for direct decimal windows of π

14 December 2026 · Research implementation

One run of [the live extractor](../decimal_extract_beta_live.cpp) prepares
a table of prime powers and residues. A caller can then choose a position
in its range, in any order, and receive 12 certified decimal digits.
No intervening decimal windows need to be computed. The table contains
information about π in algebraic form. It costs time and memory to build,
and lives only in the current process.

## Measurements

The [raw report](beta_native_2026-12-14.json) compares the new C++17
implementation to the existing fused three-term C++ extractor on a
Ryzen 7 5700, FLINT, 16 threads, 96 guard bits. Each row uses 32 distinct
positions. The first position is the upper benchmark position and the
next 31 are dispersed in nonmonotonic order from about 67% to 97% of it.
The two runs reverse the order of the engines. All 128 paired results
agreed across the two sizes and two runs. Every window passed its
respective integer certificate.

| Top position | Run | Setup (s) | First beta incl. setup (s) | First fused (s) | Beta median, remaining 31 (ms) | Fused median, same 31 (ms) | Beta all 32 (s) | Fused all 32 (s) | First cumulative lead |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1,000,000 | 1 | 0.391 | 0.392 | 0.048 | 0.348 | 51.466 | 0.403 | 1.659 | 9 |
| 1,000,000 | 2 | 0.571 | 0.572 | 0.074 | 0.483 | 46.735 | 0.588 | 1.626 | 13 |
| 10,000,000 | 1 | 7.477 | 7.480 | 0.551 | 2.896 | 421.627 | 7.570 | 13.781 | 18 |
| 10,000,000 | 2 | 6.313 | 6.316 | 0.542 | 3.001 | 440.544 | 6.410 | 14.170 | 15 |

Times are reported inside each engine and exclude process startup. The
beta program handles each batch in one process. The reference CLI accepts
one position per process. It rebuilds its calculation for each request.
This experiment compares the available implementations for sparse queries.
It does not establish an advantage over all possible batched algorithms.
The crossover is the first index in this order where the cumulative beta
time including preparation fell below the cumulative reference time.
It is workload dependent.

For a single cold window, the fused three-term program was much faster.
In the ten-million runs, the median warm beta query was 146–147 times
faster than the median independent fused query for the same positions.
The full 32-query batch, including all setup, was **1.82–2.21 times faster**.
Only these direct extraction programs were benchmarked here. There is
no y-cruncher timing in this comparison.

For the table prepared at 10,000,000, v=13,287,760. The interval of
allowed one-based positions is **6,643,881 through 10,000,001**. The
1,658,246 pairs of 32-bit words occupy 13,265,968 bytes of payload.
Peak working storage is higher, especially during tree construction.
The 26,575,520 original terms give one rounded fraction per prime.
There are 1,132,016 incomplete low coefficients, with the largest
central-binomial index 6,643,870. Computing the low coefficients consumed
98.4% of setup in both ten-million runs. This is the main open
performance problem.

## How the calculation works

1. Use the [single Gaussian beta identity](beta_single_2026-12-14.md)
   with B=1+i and v a multiple of eight. Then the phase is one.
   At shift n=N−1 the retained sum is 5^(v/2) 10^(n−v/2) R_v.
   Each coefficient of R_v is an integer over a denominator k between
   1 and 2v. Only the values of the corresponding prime fractions
   modulo one are needed.
2. For each prime p≤2v use Q=p^floor(log_p(2v)). At k=p^j u with
   j>0 and p not dividing u, the coefficient a at k contributes
   a (Q/p^j) u^(−1) modulo Q. This gives an exact representation
   modulo one by the Chinese remainder theorem. Store the sum of these
   residues times 5^(v/2) modulo Q, together with Q.
3. For p≤√(2v), a [base-p digit calculation](beta_small_2026-12-14.md)
   handles all valuations without inverting p. For larger primes,
   write v=qp+r and 2v=cp+b. The high-digit sums share one pair of
   rational weights per c and Frobenius class. The
   [inverse-binomial derivation](beta_inverse_2026-12-14.md) gives a
   short recurrence for them. With F=1+i, the two weights at c=2j+1
   are (T_j,G_j). At c=2j+2 they are (−T_j/2,i G_j+T_j). Conjugating
   the second component handles F=1−i. This recurrence stops at
   j=O(√v). It never constructs the global G_v.
4. For even b the low coefficient is (−1+i)^(b/2). Odd b requires a
   single central-binomial sequence at j=(b−1)/2. The
   [accumulating remainder tree](../decimal_extract_beta_low.hpp)
   shares the initial steps across all such requests. A transfer has
   integer entries and a common denominator. In each column involving
   products of j and 2j−1, a run of length t contains at least
   floor(t/d) factors divisible by any given odd prime power d.
   A summand of the mixed entry has two such runs of total length at
   least w−1 in a node of width w. It therefore has at least
   max(0,floor(w/d)−1) hits. Removing the corresponding common odd
   factor from all entries is exact. The implementation subtracts
   the exponents already removed by child intervals. Every remaining
   denominator used for a request at j is a unit since p>2j+1.
5. For each requested n, multiply each stored residue by 10^(n−v/2)
   modulo its own Q. Sum the floors of the resulting fractions at
   scale 2^G. No merged rational for the whole series is formed.
   The final error in those units is at most the number of floors
   plus the rounded-up analytic bound. The program prints a window
   only if the interval lies strictly inside one decimal cell.

The ordinary row length is

    v = 8 ceil((332193 (n+1) + 100000 G) / 2000000).

Since 10^100000 < 2^332193, the tail in bound (2) of the single-family
note is then below 2^(−G). For a small position with a large guard,
the program can choose the smaller multiple 8 ceil(3n/16) and use the
uniform 10 (3/4)^n bound. The permitted interval requires v/2≤n
and v at least the smaller of those two schedules. For positions below
257 the padded two-family oracle is the base case. A run whose interval
crosses a decimal boundary exits with an error. This is a single-pass
certificate. It makes no worst-case success promise at a fixed guard.

With AVX2 and FMA, nearest rounding and 2v below 2^25, four lanes
share an exponent. Centred residues have magnitude below 0.51 Q.
Squaring one and multiplying by at most ten gives an exact integer
below 2^52. Reciprocal and multiply rounding give a quotient error
below 2^(−20) before nearest-integer rounding. The fused subtraction
thus returns another exact integer of magnitude below 0.51 Q.
After the final multiplication a negative residue is corrected by
adding Q. The other cases use integer modular arithmetic.

## Scope and asymptotics

At fixed guard with one word per residue, a prepared query takes
O(π(2v) log N) word operations, where π(x) here counts primes.
This is O(N) word operations. It also requires O(N/log N) fraction
floors, with a constant number of word divisions for each fixed guard.
The retained table has O(N) bits when word lengths scale as log N.
In the manuscript bit model the modular powers alone have an
O(N log N log log N) upper bound with fast multiplication and division.
This is a prepared-query estimate. The construction cost, an adaptive
certificate in exceptional cases, and any new table for an out-of-range
position must be accounted for separately. The C++ program uses
fixed-width moduli, in-memory trees and a random-access sieve. No
improved worst-case bound for cold extraction follows from these tests.

The [dual beta derivation](beta_projection_2026-12-14.md) and its
[arithmetic prototype](beta_lucas.py) are independent checks on the
two-family route. The separate [geometric visit reduction](geometric_batches_2026-12-14.md)
applies to the earlier geometric extraction algorithm. None of these
research results changes the manuscript or the Lean theorem.

## Verification

The [native check](check_beta_native.cpp) passed with and without FLINT.
It checked 147,492 modular shifts, 18,184 exact prime projections,
1,040 high-weight pairs, 15 window comparisons including padded inputs,
and rejection at guard eight. The checks include leaf sizes 1 through
4096, nonpowers of two, and both sides of the vector eligibility cutoff.
The [reproduction guide](README.md) lists the build and test commands.

For an independent online check the live program first prepared the
ten-million table. Both endpoints, three fixed requests and four randomly
selected positions after setup matched the separate fused executable.

| Position | Certified digits |
| ---: | :--- |
| 6,643,881 | 049751989497 |
| 10,000,001 | 259151336126 |
| 10,000,000 | 725915133612 |
| 9,000,000 | 920589605508 |
| 7,000,000 | 906394310460 |
| 8,491,787 | 188693317513 |
| 8,841,084 | 157406466957 |
| 9,667,232 | 094248145352 |
| 9,014,558 | 639414184550 |

