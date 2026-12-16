# Research status and dated notes

## Collection, 16 December 2026

The [paper guide](papers/) identifies the current manuscripts.
[Delta at 100 million](validation/delta.md) and [the one-billion comparison](validation/billion.md)
supersede the earlier performance summaries for those builds. The [Gaussian
draft](papers/03-gaussian-windows/) concerns a separate space bound.
See [Paper IV](papers/04-chudnovsky-arithmetic/) for the assumptions in
the denominator and transformed-series analysis.

The dated observations below preserve the scope of earlier results.
Names, theorem numbers and statements about open comparisons refer to
the versions available on those dates.

## Manuscript and follow-on work, 15 December 2026

Rapid evaluates the Chudnovsky series, as y-cruncher does. It is not
the weighted BBP algorithm of the September manuscript. Neither that
manuscript's theorem nor the Lean development covers it.

### Replication of the y-cruncher comparison

A [second series](benchmarks/rapid/replication.json) of six pairs
at each of seven positions ran late on 14 December, after the
14 December section was last edited. With the six 100M pairs of the
[first series](benchmarks/rapid/original.json) it gives
[48 paired records](benchmarks/rapid/observations.csv). The two
programs agreed on all twelve digits in every pair.

| Series | Position | Rapid ms | y-cruncher ms | Rapid MiB | y-cruncher MiB | Rapid faster |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| B | 100,000 | 6.99 to 8.85 | 3 to 4 | 14.9 to 15.4 | 36.4 to 37.4 | 0/6 |
| B | 316,228 | 11.13 to 20.00 | 8 to 12 | 17.9 to 18.6 | 37.6 to 37.8 | 0/6 |
| B | 1,000,000 | 21.59 to 28.21 | 24 to 30 | 32.0 to 34.1 | 67.7 to 68.0 | 6/6 |
| B | 3,162,278 | 64.31 to 85.37 | 66 to 112 | 65.0 to 67.1 | 113.4 to 113.6 | 5/6 |
| B | 10,000,000 | 227.47 to 249.19 | 259 to 306 | 141.6 to 155.4 | 136.3 to 136.5 | 6/6 |
| B | 31,622,777 | 834.39 to 1004.69 | 1047 to 1172 | 361.8 to 405.2 | 201.2 to 201.3 | 6/6 |
| B | 100,000,000 | 3199.66 to 3528.14 | 3900 to 4626 | 880.0 to 967.8 | 513.0 to 513.1 | 6/6 |
| A | 100,000,000 | 3099.50 to 3577.82 | 3899 to 4251 | 878.4 to 989.7 | 513.0 to 513.1 | 6/6 |

Each range covers six pairs. Time is computation time: Rapid's timer
from arithmetic initialization through certification, and y-cruncher's
Total Computation Time through place N+11, which includes decimal
conversion. Memory is the peak working set. At 100M Rapid took less
time in all twelve pairs, by 11.44% to 29.68% within a pair, and more
memory in all twelve. Its whole computation was shorter than
y-cruncher's π stage alone in each of those pairs, by at least 152 ms.
From launch to exit Rapid was quicker in all 48 pairs. At the two
positions below one million it lost every pair on computation time.

The y-cruncher worker was v0.8.7 build 9547, 19-ZN2 Kagari, with 16
tasks in RAM mode. That release has no Zen 3 build, and Kagari is its
newest build that runs without AVX-512, which the Ryzen 7 5700 lacks.
y-cruncher's own launcher was not run to confirm that it selects
Kagari on this machine.

The [criteria note](validation/rapid_criteria_2026-12-15.md) sets this
evidence against y-cruncher's published guidance. It supports one
claim: Rapid answered a particular decimal query faster on the tested
system. The runs were RAM-only timing runs and do not qualify as a
record, and one decimal window neither verifies nor assembles a prefix.
The note asks for a full-prefix build that shares Rapid's tree and
library, to isolate the source of the lead, and for a second machine
and larger positions.

The note also lists a check of the 100M window by an unrelated formula
as outstanding. Such runs are already on file. The three-term
Machin-type engine returned `221505880957` at position 100,000,000 in
six certified runs on 14 December
([record](validation/fused_extraction_2026-12-14.json)), and the BBP
prototype returned it on 2 December
([record](validation/bbp_engine_race_2026-12-02.json)).

### Manuscript

The discussion below refers to the 15 December revision of
[Sometimes Extraction Is Faster](papers/02-sometimes-extraction-is-faster/).
The collection edition adds Delta and the one-billion comparison.
The [implementation supplement](papers/02-sometimes-extraction-is-faster/implementation.pdf)
covers the rounding analysis.

Theorem 4.3 is the main result. Write each local sum of the Chudnovsky
binary splitting tree in lowest terms. On a regular level of width
t ≤ √K the reduced denominators have total length 3K log₂(K/t) + O(K)
bits, and the reduced numerators have (K/t) log₂ K more. One level at
every dyadic width through √K totals (9/8) K (log₂ K)² + O(K log K)
bits for the denominators, and the numerators exceed that by
2K log₂ K + O(K). Theorem 4.4 uses one common shift of the block
boundaries at every dyadic width. For at least half of the shifts
both entries total (3/2) K (log₂ K)² + O(K log K) bits. This sharpens
the 14 December [reduced-tree note](validation/reduced_tree_bound.md):
an algorithm that writes these reduced fractions on these levels
cannot run in O(N log N) bit operations. The count is of explicit
cumulative lengths. It gives no lower bound for peak memory, for
implicit representations or for other ways to compute π.

Theorem 4.2 gives the unbounded algorithm O(N log³ N) bit operations
and O(N) live data bits plus arithmetic workspace. Its retry schedule
uses the irrationality measure bound μ(π) < 8. Section 5 compares two
evaluations of one test. Both use the same factors and the same
adaptive error bound on the unrounded product, and neither converts a
decimal prefix. The direct method computes the product residue modulo
2^(P+G). The band method screens with a bounded number of diagonals in
O(N log log N) bit operations and calls the direct method only when
the screen cannot decide, which the paper calls a fallback. The two
make identical precision decisions. Theorem 5.1 shows that for
N ≥ 2²⁵ the positions N through N + ⌊log₁₀(N+2)⌋ contain at most one
fallback, by a parity argument on the rounded square root.
Corollary 5.2 turns this into cost. If the direct residue costs more
than order N log log N, the band is strictly cheaper over every
sufficiently late pair of consecutive positions, and with a
Θ(N log N) charge the saving per pair is Θ(N log N). Proposition 5.3
extends the spacing to roots with error up to 33/64 or 65/64,
from 2²⁶.

The paper states the limits of this comparison itself. A fallback can
make a single request more expensive. The Θ(N log N) charge is a
hypothesis on a specified routine. Under that charge and the dense
merge hypothesis each total is Θ(N log³ N), so the fraction saved
tends to zero like 1/log² N. A rival can screen with short slices of
one factor at the same O(N log log N) cost, so Corollary 5.2 gives no
separation between the band and an arbitrary algorithm for the test.
With arithmetic-geometric mean factors a certified full prefix costs
O(N log² N), below the bound proved for Rapid. The paper claims no
ordering against y-cruncher or against other extraction methods.

The timed program is narrower than the theory. It uses a fixed 64-bit
band and the symmetric four-unit test of Algorithm 1, starts at a
96-bit guard and accepts positions up to 500 million. The adaptive
tests of Section 5 were checked in exact arithmetic and have no
timings. The [implementation notes](papers/02-sometimes-extraction-is-faster/implementation.pdf)
bound the error of each optimized factor routine by one unit.

### A boundary case for the accelerated square root

An implementation check exposed a rounding difference.
At
N = 178 with P = 788 and G = 108 the timed program's accelerated
square root is one below the nearest integer. The true root exceeds it
by between 0.50008 and 0.50009
([check](benchmarks/rapid/native_result.txt)). The nearest-root
error bound fails on these factors, so a test built on it could not be
used unchanged with the optimized routines. Proposition 5.3 covers the
case, and the timed program's wider four-unit certificate still
returns the correct digits `559644622948`, which a separate Machin
computation confirms.

The five offline checks of the 16:09 supplement, the second report's
check and the five checks of the third revision were rerun on
15 December from the archived files, with `audit.py` in read-only
mode. All passed, and all 56 entries of the third revision's
`SHA256SUMS` verified.

### Sprint

[Sprint](decimal_extract_sprint.cpp) is a follow-on build to Rapid
from shortly after midnight on 15 December. It keeps Rapid's method
and changes arithmetic details. Its [tree](decimal_sprint_split.hpp)
scales each upper numerator by 2^(3 s₂(h)) 3^(s₃(h)) for its right
endpoint h, with s₂ and s₃ the binary and ternary digit sums, which
cancels both endpoint corrections on the left multiplier. It uses 32,
64 or 128 upper tiles according to the term count. Its
[transform units](decimal_sprint_fft.c) keep one operand's spectrum
with the normalization already applied, and a
[residue conversion](decimal_swift_radix.h) folds the scaling constant
into 41-bit chunks.

In a preliminary test of four paired rounds against Rapid, Sprint's
median computation time was 12.31 ms against 13.66 ms at position
316,228, ahead in all four pairs, and 258.20 ms against 261.28 ms at
10,000,000, ahead in three of four with overlapping ranges. All
sixteen runs passed on the first attempt at a 96-bit guard and matched
the windows of the replication series. The record is
`tmp/sp_pair_b.json` and has not been archived under `validation/`.
Sprint has no 100M run, no y-cruncher pairing and no build script. Its
two C units include adapter sources that
[decimal_swift_build.py](decimal_swift_build.py) writes into `tmp/`.

### Dense angle sequences

The [dense angles note](validation/dense_angles.md) extends the
14 December [projection argument](validation/nlogn_reduction_2026-12-14.md)
from about √n coefficients to every index through n plus a logarithmic
guard. Given signed coefficients with |c_k| ≤ 8, it projects
4·10^n Σ c_k atan(10^(−k)) modulo one to a certified interval of
radius 2^(−G), with G = O(log n), in O(n log n) bit work and O(n) data
bits plus workspace in the indexed word model. A recursive rule
chooses such coefficients for π/4 without π as input. One operation is
open: producing the scaled tangent of the partial Gaussian product to
within 0.51, decimal conversion included, in O(h log h) bit work. The
[check program](validation/check_dense_angles.cpp) takes the slow
exact route. It compared 1,084 grouped prime-power sums with direct
enumeration and matched 136 twelve-digit windows up to starting
position 1,001. The note makes no speed claim, and no O(N log N)
extractor follows from it.

The same note sets out what a larger lead would need at 100M. Half the
fastest y-cruncher time is 1.95 s and a tenth is 0.39 s. The tree took
80.7% to 82.0% of Rapid's time. With a free tree and unchanged
durations elsewhere Rapid would still need about 1.60 to 1.95 s,
because the root alone took 1.60 to 1.95 s and the quotient 0.58 to
0.68 s. A tenfold lead therefore needs a different root and quotient
as well as a different tree. These are engineering targets and imply
no lower bound for other algorithms.

## Current target, 14 December 2026

Rank direct decimal extraction starting from N alone by internal
computation time first. Include a same-machine y-cruncher comparison,
peak RAM, private commit and computational complexity. Report launch
through exit separately. Exclude saved-data queries from this ranking.

### Wave filters and rotation

The [wave-filter experiments](validation/orbit_2026-12-14.md) recovered
the same 12 digits as Rapid and y-cruncher at 100K and 1M. At 1M the
fixed filter took 535 ms on median. The growing filter reduced the
positive frequency count to 812 but took 968 ms. It retained Θ(N)
linear factors and added polynomial evaluation. Both have conservative
O(N log³ N) models with fast arithmetic. Rapid remained substantially
faster. A [rotation method](validation/wild_dynamics.md) instead reads
the fractional phase from a direction. Its small checks do not establish
a competitive running time.

### Speed and the open O(N log N) target

In the [100M comparison](validation/rapid_2026-12-14.md)
the Rapid and Next builds were effectively tied at 100M. Their compute
medians were 3.375 and 3.381 seconds. Both finished ahead of y-cruncher
with decimal conversion in all six rounds. Its median was 4.069 seconds.
Rapid peaked at 938.9 MiB on median. The comparison is for the
requested 12-digit answer, with no prepared numerical data.

The [modular transformation](validation/chud_agm.md) costs O(N log² N)
under quasi-linear multiplication, matching the previous AGM exponent.
It took 189.59 ms at 1M versus 25.49 ms for Next and 28 ms for
y-cruncher. The practical series path retains its conservative
O(N log³ N) estimate per pass. The [reduced-tree analysis](validation/reduced_tree_bound.md)
rules out a shortcut based solely on more complete cancellation.
The [weight-one exclusion draft](validation/decimal_rows.md) addresses
arbitrary fixed decimal periods. The separate C++ lattice check rules
out all nonzero integer relations of height at most 10^9, separately
for each pair 1≤a,m≤12 and powers 1 through 4 with 1≤b≤a.
Neither result settles general extraction complexity.

### Lower peak RAM and the trillionth-position goal

The [16-task compact comparison](validation/compact_2026-12-14.md)
measured the same 12-digit window at 100M in six balanced rounds.
Default compact took 3.616 s and 497.6 MiB versus 4.039 s and
513.0 MiB for Kagari. It won all six paired comparisons on both
measures. Its median private commitment was 1.46 MiB higher.
Tight mode took 4.206 s and 362.7 MiB, cutting resident memory
by 29.29% while adding 4.15% to median compute time versus Kagari.
The previous fastest recorded time remains in the separate batch below.

These schedules retain O(N log³ N) conservative bit work per pass.
At 10¹² the two factors alone would need about 773 GiB.
The separate [bounded prime batches](validation/compact_research.md)
give a complete C++ window calculation using Õ(S + √N) bits and
Õ(N + N²/S) bit operations per attempt under the stated arithmetic
model. S limits the prime product in bits. With a single worker the
prototype used 13.50 MiB at 10⁶, taking about 92 times the Kagari
computation time. Reducing repeated prefix transfers across moduli
remains the main open speed problem. No trillion-position result
has been obtained.

### Faster CPU-only window extraction

The [new C++ build](validation/next_2026-12-14.md) took 3.410 s at
100M, down 16.7% from the previous CPU build's 4.093 s in the same
six rounds. y-cruncher took 4.152 s including conversion and 3.838 s
for its π phase. The new extractor won all six comparisons against
both measures. The complete computation time ranges were disjoint.
Medians of peak RAM and private commit were 1,464.5 and 3,639.2 MiB
for the new extractor and 513.0 and 503.7 MiB for y-cruncher.

The [arithmetic changes](validation/next_derivation_2026-12-14.md)
allocate canceled primes to complete intervals, use 41-bit chunks to
convert integers to residues, and reuse transforms within a single
calculation. The conservative one-pass O(N log³ N) estimate remains.
All working data are built on demand from the requested position.

### CPU-only head-to-head

At 100M the [cyclic CPU extractor](validation/cpu_2026-12-14.md)
won 6/6 computation pairs with a 4.101 s median versus 4.169 s for
y-cruncher including decimal conversion. The median gap was 1.62%
and the ranges overlap. Process medians were 4.221 s and 4.970 s.
Median peak working sets were 1,635 and 513 MiB, and private commit
peaks were 3,798 and 504 MiB. At 10M extraction won 5/6 computation
pairs, 261.2 ms versus 282.5 ms. The
[cyclic residuals](validation/cpu_derivation_2026-12-14.md)
save work within the existing O(N log³ N) estimate. A lower
asymptotic bound for this route remains open.

### Earlier comparison with additional GPU hardware

The [C++ extractor using an RTX 3060](validation/gpu_2026-12-14.md)
won all six computation comparisons at 100M, with a median of
**2.576 s against 3.707 s** for y-cruncher. Its slowest run beat
the fastest y-cruncher decimal run by 619 ms. Launch-to-exit medians
were 2.677 s and 4.488 s. Host working set and private commit
medians were 676 and 1,585 MiB for the extractor, plus 448 MiB
of explicit GPU buffers, against 513 and 504 MiB for y-cruncher.
Only the new program used the GPU. The CPU-only equal-halves
extractor took 4.374 s on the same six-round test. The GPU program
won four of six at 10M and zero of six at 1M on computation time.

The [equal-halves construction](validation/halves_derivation_2026-12-14.md)
eliminates the last merge and computes a bounded correction from
the later half. The [GPU pipeline](decimal_pipeline.hpp) overlaps
this work with exact modular products. It still needs Θ(N) terms
and has a conservative one-pass O(N log³ N) bit-work estimate.
The final band alone has an O(N log N) indexed bound.

### A separate series-free route

The [Jacobi root experiment](validation/theta_root_2026-12-14.md)
computes a window using O(N log² N) estimated work per pass and
O(N) live operand bits. In the one-million test it took 796 ms and
22 MiB on one thread against 28 ms and 68 MiB for y-cruncher with
16 tasks. The new [integer reduction](decimal_extract_squares.cpp)
would reach O(N log N) if its single sum of shifted square powers
could be evaluated in O(M(N)) work. Its current implementation is
slower. The [tree volume argument](validation/tree_volume_2026-12-14.md)
explains why a change of representation is needed to reach the same
goal with the faster Chudnovsky code.

### Earlier comparisons on 14 December

The [CPU-only equal-halves batch](validation/halves_2026-12-14.md)
used 4.641 s and 1,736 MiB in the median at 100M, against 5.472 s
and 2,086 MiB for the previous band engine. y-cruncher took
3.821 s and 513 MiB in those three rounds.

The [edge and diagonal extractor](validation/band_2026-12-14.md)
averaged **4.944 s and 2,093 MiB** at 100M in two fresh processes,
against 4.462 s and 513 MiB for y-cruncher. Both runs broke six
seconds. y-cruncher won both computation comparisons. Mean process
time favored the extractor, 5.053 s against 5.334 s, with one win
each. The [proof](validation/band_derivation_2026-12-14.md) gives
O(N log N) for the final projection in an indexed model. The series
still dominates the O(N log³ N) upper estimate for the full method.
The series-free squared-means implementation has a separate
O(N log² N) estimate and took 2.752 s at 10M. The
[angle cost note](validation/angle_cost_research_2026-12-14.md)
relaxes the sufficient approximation condition and identifies a
limitation on dense schedules. No complete O(N log N) construction
has been established.

### Other comparisons on 14 December

The [low-product comparison](validation/windows_native_2026-12-14.md)
gave 6.857 s and 2,692 MiB with Chudnovsky factors at 100M. In this
single run the three-term speed mode used 7.994 s and 1,601 MiB and
y-cruncher used 4.082 s and 513 MiB. The earlier speed median was
6.749 s. The choice between the two extractors is still open. Both
remain behind y-cruncher on internal time. The independent
[AGM construction](validation/low_product_derivation_2026-12-14.md)
has an O(M(N) log N) one-pass bound and took 3.251 s at 10M against
0.583 s for the low-product Chudnovsky path and 0.376 s for
y-cruncher in the same batch. The decimal-indexed cyclotomic
prototype also matched the tested digits, with much higher compute
time per digit. No O(N log N) method for the complete problem has
been established here.

The [native log-squared candidate](validation/atoms_native_2026-12-14.md)
matched all 12 digits at position 100M, taking 279.713 s and
2,416.7 MiB versus 3.645 s and 513.1 MiB for y-cruncher in a
single matched comparison. The slowest 41-series Euler recovery
took 273.140 s. This measures the prime-group implementation.
The asymptotic draft and the separate packed angle proposal remain
research hypotheses. The speed mode was faster than prime grouping.

The [literature synthesis and prime grouping argument](validation/nlogn_reduction_2026-12-14.md)
give a one-pass O(N log N) estimate in an indexed model for the
simple decimal arctangents in the proposed identity. The remaining
angle correction is unresolved. A [sufficient size criterion](validation/short_angle_criterion_2026-12-14.md)
would put that correction in the same budget if an efficient family
of approximations with linear weighted size can be constructed.
Those conditional arguments do not change the measured C++ results.

The [speed comparison](validation/speed_extraction_2026-12-14.md)
measured 6.75 s and 1,734 MiB at 100M with paired 64-bit GMP leaves
and transform scratch retained across tasks in one process. In the
same batch the stream took 7.45 s, and y-cruncher took 3.63 s.
This leaves a factor of 1.86 in internal time. Complexity is unchanged.

The [simultaneous rational approximation](validation/joint_pade_2026-12-14.md)
uses one real denominator for all three 41 integrals and derives an
error budget for that group and the 5 series. The [packed logarithm
proposal](validation/packed_ladder_2026-12-14.md) develops the
[angle construction](validation/decimal_ladder_2026-12-14.md)
with separate radices and direct jumps to late coefficients. Both are
unmeasured. The [earlier power-sum implementation](validation/trace_extraction_2026-12-14.md)
verified the identity but spent most of its time in the polynomial tree.

The [streamed C++ experiment](validation/cold_extraction_2026-12-14.md)
uses a shifted Euler integral, factorial cancellation and depth-first
subtrees. At position 100 million the median fell from 9.00 to
7.29 seconds and from 2,279.6 to 718.5 MiB relative to the previous
fused implementation. The series-in-turn mode used 470.6 MiB and
8.48 seconds. y-cruncher used 513.0 MiB and 3.84 seconds, including
decimal conversion. The streamed algorithm has an O(N log³ N)
one-pass bit estimate with O(N) live bits plus arithmetic workspace,
under the assumptions in the measurement note.

The independent [radix lift](validation/radix_lift_2026-12-14.md)
has an exact coefficient check and a working C++ affine recurrence.
The C++ path lost on both time and RAM at 10 million. The separate
O(N log² N) prime-batching argument remains a candidate.

## Historical prepared-data experiment, 14 December 2026

The [new C++ reader and builder](validation/hot_2026-12-14.md)
separate preparation from requests. The builder streams the low
coefficient tree in tiles, carrying just three exact integers between
them. The reader consumes saved prime residues in blocks and certifies
each requested window. For the ten-million file, peak working sets
were 28.14 MiB in preparation and at most 6.82 MiB in 32 fresh reader
processes. The median query took 3.98 ms internally and 36.40 ms
including launch and exit. The 45.46-second one-time build means this
is useful for reuse. The Windows file cache was left intact.

The [independent real-block implementation](decimal_extract_beta_blocks.cpp)
also works from scratch without a residue file. The
[native report](validation/hot_2026-12-14.json) includes measurements of
both modes. These results apply to the tested ranges and machine.

## Reusable beta extraction, 14 December 2026

The [single-series construction](validation/beta_single_2026-12-14.md)
replaces the shifted rational reconstruction with a binomial sum over
integer denominators. Regrouping the omitted terms gives a beta integral
that bounds their combined contribution. The retained coefficients
depend on a chosen degree v and can be reused over an interval of
positions. A new request multiplies the stored prime residues by a
power of ten and runs a certified fixed-point sum.

All 128 comparisons against the fused three-term program matched.
For the ten-million table, the beta program led after 15 or 18 requests
and was 1.82–2.21 times faster over all 32 windows, including setup.
The first cold request took 6.32–7.48 s versus 0.54–0.55 s for the
three-term program. Around 98% of setup time went to the incomplete
low coefficients in the accumulating remainder tree.
See the [measurement note](validation/beta_native_2026-12-14.md).

A faster single cold extraction and any improvement over the
candidate bound below remain open. The
[geometric batches](validation/geometric_batches_2026-12-14.md) reduce
counted visits in the earlier algorithm. The
[real inverse-binomial recurrence](validation/beta_inverse_2026-12-14.md)
gives another route to the same beta approximation. Its independent
blocks have since been tested in the no-file mode above.

## Candidate log-squared construction, 14 December 2026

The [combined derivation](validation/log_squared_extraction_2026-12-14.md)
proposes O(N log² N) time with O(N) data plus arithmetic workspace for
fixed-width decimal extraction, including the stopping test. It applies
to the paper's BBP identity and to the three-term identity. The
[prime grouping argument](validation/prime_atoms_2026-12-14.md) and
[Euler rows](validation/complexity_three_term_2026-12-14.md) are parts
of that derivation. The combined draft replaces the looser cost estimates
and outer reconstruction of the Euler note.

The main step is to recover the separate block carries while sharing
the large-prime trees. Put X equal to the signed geometric weight and
ℓ equal to the block length. For a prime above ℓ, two consecutive hits
are p indices apart. If the block numbers differ by g, the local weight
changes by X^(gℓ−p). Fermat reduces the exponent to gℓ−1 modulo p−1.
The multiplier is now the same for all primes with that block schedule.
The cofactor at each visit is also shared inside the group. An exact
integer division emits the group's fraction for one block. The Euler
correction restores the missing integer before the outside power is
applied. A single reduction of all blocks modulo one would lose this
information.

In the [arithmetic prototype](validation/atom_extract.py) the BBP run
at position 100,000 built 75,559 large-prime leaves. Building them
separately under the same schedule would require 147,279. The sums of
leaf bit lengths were 1,293,620 and 2,233,631 respectively. These
counters concern only the large-prime trees. Both experimental formulas
and both native FLINT extractors gave `641260024379`. All 24 four-way
checks passed, along with 594 exact block checks and 436 exact Euler sums.
The [report](validation/atom_extract_2026-12-14.json) records the trials.

This is a research draft. Independent mathematical review and a native
implementation of the costed schedule remain outstanding. The Python
prototype uses explicit lists, fixed-size transfer pieces, Python integers
and Fraction arithmetic. The native measurements below concern different
changes. The combined practical objective remains open. No external
speed record or formal extension of the manuscript is claimed.

## Direct extraction, 14 December 2026

The matched controls are the `--classic` paths in the same executables.
Both methods start at 96 guard bits, use the same thread setting and
finish at most eight pieces per group with 16 threads, or one with a
single thread. The table gives median wall seconds on the Ryzen 7 5700,
FLINT, sequential fresh processes, alternating order. It measures only
certified 12-digit extraction. Each pair uses the corresponding method's
block schedule. No historical timing enters the ratios.

| Formula | Position | Threads | Runs per path | Classic (s) | Fused (s) | Less time |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| BBP | 1,000,000 | 1 | 3 | 1.4860 | 1.1371 | 23.5% |
| BBP | 1,000,000 | 16 | 5 | 0.2408 | 0.1657 | 31.2% |
| BBP | 10,000,000 | 16 | 5 | 2.9739 | 2.2736 | 23.5% |
| Three-term | 1,000,000 | 1 | 3 | 0.4093 | 0.2568 | 37.3% |
| Three-term | 1,000,000 | 16 | 5 | 0.1152 | 0.0692 | 39.9% |
| Three-term | 10,000,000 | 16 | 5 | 0.8363 | 0.6419 | 23.2% |
| Three-term | 100,000,000 | 16 | 3 | 10.1175 | 9.2513 | 8.6% |

In the weighted BBP program, all four families still use prime-power
coefficients and exact real corrections. For a common block, align
their outside powers, combine signed coefficients at each prime at
the highest local power, and carry the integral quotient into the
correction. One rational tree replaces four trees and three merges.
The FLINT block cap rises from 16,384 to 65,536.

The three-term engine keeps weighted blocks for the 5 series. At each
index t let a=4t+1, b=2t+1, c=4t+3. After taking out the common powers,
the 41 row is −800/a+20/b−1/c and the 99 row is 5000/a+50/b+1/c.
The engine splits these combined fractions in blocks of 256. For each
odd prime power, the count of multiples in the two odd progressions
determines the exact factor to cancel. No individual real corrections
are needed in those two groups. At 100 million the 41 group's median
block time fell from 1.91 to 0.46 seconds but its merge time rose from
4.19 to 6.69 seconds. Groups overlap, so phase times are not additive.

Both engines reuse worker threads. For moduli below 2^25 with AVX2 and
FMA, centered residues keep the scaled square exactly representable in
binary64. The word kernel falls back to Montgomery arithmetic for larger
moduli. The integer certificate remains decisive. Every timed run passed
on the first attempt and matched the archived window. All four builds
also agreed at 40 further positions. Times varied within the batch,
particularly at one million. The largest position was measured only
for the three-term engine. See the [raw runs](validation/fused_extraction_2026-12-14.json)
and [reproduction guide](validation/README.md#direct-extraction-14-december-2026).

## Practical success criterion

The project requires an analytic improvement to produce a verified runtime
advantage in a corresponding implementation at relevant large positions.
A smaller exponent alone does not satisfy that practical objective.
The new weighted Machin construction meets the measured one-pass objective:
its derived half-log core improvement now beats the earlier Machin program.
The native complete adaptive worst-case bound remains unestablished.
The earlier optimized weighted BBP implementation beats matched Euler
controls but remains slower than both Machin variants. The measured Lucas
prototypes have not met the objective. Earlier
statements implying that their theoretical bounds already established the
fastest program, an observed crossover, or a world record are withdrawn.

For mathematical accuracy, a failed runtime comparison refutes a claimed
measured advantage; it does not alone refute numerical correctness or a
big-O upper bound. Two upper bounds need not describe tight growth rates.
Even tight bounds with different exponents do not locate a finite crossover
without constants and lower-order terms. A complexity claim about a program
also requires that its actual operations implement the analyzed algorithm.
We will not treat an unobserved crossover as a demonstrated benefit.

## The paper's BBP algorithm against Chudnovsky, 2 December 2026

The Chudnovsky comparisons in the next three sections time weighted blocks
on Machin-type arctangent formulas. Those programs are not the manuscript's
algorithm, which uses the BBP formula, and neither the manuscript's theorem
nor the Lean development covers them. This section times the BBP form
against the same references on the same machine.

`decimal_extract_weighted_optimized.cpp`, the October prototype of the
manuscript's algorithm, was rebuilt unchanged with the current compiler. It
runs on one thread with GMP. Minimum seconds, five interleaved runs at the
two smaller positions and one at the largest:

| Position | BBP prototype, 1 thread | GMP Chudnovsky, 1 thread | GMP Chudnovsky, 16 tasks | FLINT pi, 1 thread | FLINT pi, 16 threads |
| --- | --- | --- | --- | --- | --- |
| 10^6 | 1.809 | 0.297 | 0.100 | 0.159 | 0.050 |
| 10^7 | 27.28 | 5.200 | 1.553 | 2.181 | 0.552 |
| 10^8 | 413.1 | 89.27 | 25.40 | 33.65 | 8.669 |

On one thread the prototype takes 6.1, 5.2 and 4.6 times as long as the GMP
Chudnovsky program. The ratio falls as the position grows; three points do
not locate a crossover.

`decimal_extract_weighted_bbp_direct.cpp` keeps the BBP formula and the
weighted blocks and adds the engineering of the 1 December engines: exact
LCM merges with one final reduction modulo d 2^m (the direct finish; the
Lean development uses the same single final reduction), threads, the vector
word kernel and a FLINT build. Only terms with nonnegative exponents need
word residues, so word time at ten million falls from 4.8 s to 0.27 s on
one thread. Minimum seconds of three interleaved runs; the reference is the
GMP Chudnovsky program in the GMP columns and FLINT's `arb_const_pi` in the
FLINT columns:

| Position | Program | GMP, 1 thread | GMP, 16 threads | FLINT, 1 thread | FLINT, 16 threads |
| --- | --- | --- | --- | --- | --- |
| 10^6 | reference | 0.298 | 0.101 | 0.165 | 0.052 |
| 10^6 | BBP prototype | 1.807 | | | |
| 10^6 | BBP direct | 1.587 | 0.224 | 1.271 | 0.185 |
| 10^7 | reference | 5.301 | 1.577 | 2.211 | 0.610 |
| 10^7 | BBP prototype | 27.52 | | | |
| 10^7 | BBP direct | 26.09 | 3.434 | 18.30 | 2.516 |

On one thread the direct engine is barely faster than the prototype on GMP
(1.14 and 1.05 times at one and ten million); its FLINT build is 1.5 times
faster at ten million. With sixteen threads it is 8.0 times faster than the
prototype on GMP and 9.8 to 10.9 times on FLINT. It still trails both
references in every configuration. The GMP Chudnovsky program is 2.2 times
faster with sixteen threads and 4.9 to 5.3 times on one thread; FLINT's pi
is 3.6 and 4.1 times faster with sixteen threads and 7.7 and 8.3 times on
one thread.

Most of the gap comes from the size of the BBP sum. At one million the BBP
core has 2,322,125 terms, while the Chudnovsky program computes every digit
up to that position from 70,517 terms. BBP gives four bits of pi per index
from four fractions, about one fraction per bit; the arctan(1/5) series of
Machin's formula needs 0.22. The core denominators run up to about 6.6N,
so the exact merges carry large LCMs: at ten million on one GMP thread the
merge tree above the blocks takes 15.0 of 26.1 s. The prototype's merges modulo 2^J are
cheaper but it pays for the odd parts of the core in word residues, and in
both programs smaller blocks move work from the block real series into the
merges (the prototype at ten million: 27.7, 28.4 and 29.5 s for block
lengths 16,384, 8,192 and 4,096, single runs).

Both direct builds matched digits computed in Python at 500 positions each
below 30,000, and their self-tests pass: 120 exact blocks and 132 cores
against rational arithmetic, 192,260 LCM checks, 51,200 vector word terms
against the scalar code, and 450 windows. Every timed run printed the same
window as the references.

Scope. One machine; the references are those of the 1 December sections.
No cost or storage bound has been derived for the direct BBP program: its
block lengths are capped at measured values (8,192 on GMP, 16,384 on FLINT)
and with threads it holds all blocks at once. The
[prototype report](validation/bbp_engine_race_2026-12-02.json) and the
[direct report](validation/bbp_direct_2026-12-02.json) hold the runs and
hashes; the [reproduction guide](validation/README.md) has the commands.

## Direct finish and a Chudnovsky comparison, 1 December 2026

`decimal_extract_weighted_machin_direct.cpp` changes how the weighted Machin
engine finishes. The earlier engine assembled the exact rational of the last
terms of each series, inverted its denominator p-adically to obtain the
p-adic part, and computed the parts with denominators 2k+1 a second time
from one modular power per term. The new engine reduces that rational once
modulo d p^m, which yields both parts together. The 239 series then needs
no word residues, and the 5 series keeps them only for the terms with a
nonnegative power of 5. The Lean development uses the same single final
reduction for the BBP form.

The resulting fraction is additive over index ranges. The program can stop
the assembly when K subtrees remain and finish each one separately, and it
can run blocks, merges of one level, subtree finishes and word ranges on
worker threads. Built with `-DUSE_FLINT`, its large products and divisions
go through FLINT 3.6 instead of GMP.

Times in seconds on one workstation (Ryzen 7 5700, 8 cores, 16 threads).
Every program prints the twelve-digit window at the position. The GMP
reference computes all digits up to the position by a plain Chudnovsky
binary splitting written for this test. The FLINT reference is the
library's own `arb_const_pi`; its time excludes cutting out the window.

| Position | Library | Reference, 1 thread | Machin extractor, 1 thread | Reference, 16 threads | Machin extractor, 16 threads |
| --- | --- | --- | --- | --- | --- |
| 10^6 | GMP 6.3.0 | 0.328 | 0.465 | 0.104 | 0.085 |
| 10^7 | GMP 6.3.0 | 5.551 | 6.961 | 1.604 | 1.157 |
| 10^8 | GMP 6.3.0 | 88.54 | 102.18 | 24.96 | 20.66 |
| 10^6 | FLINT 3.6.0 | 0.172 | 0.390 | 0.050 | 0.077 |
| 10^7 | FLINT 3.6.0 | 2.177 | 4.504 | 0.583 | 0.856 |
| 10^8 | FLINT 3.6.0 | 32.43 | 58.64 | 8.01 | 12.74 |

The extractor is faster than it was. At ten million the earlier engine took
10.86 s on one thread and 5.69 s with sixteen; the direct engine takes 6.96 s
and 1.16 s on GMP, and 4.50 s and 0.86 s on FLINT.

It does not beat a full Chudnovsky computation on the better library. On
FLINT the reference is ahead at every position: by factors of 2.27, 2.07
and 1.81 on one thread, and 1.54, 1.47 and 1.59 with sixteen. On GMP the
extractor is behind on one thread (factors 1.42, 1.25, 1.15) and ahead with
sixteen (the reference takes 1.23, 1.39 and 1.21 times as long). That
threaded lead exists because GMP multiplies on one thread: the reference's
final division and top merges are then sequential while the extractor's
subtrees are independent. FLINT threads its large products, and the lead
disappears.

FLINT speeds up the extractor less than it speeds up Chudnovsky. About half
of the extractor's single-thread time on FLINT is work on small numbers:
the word residues and the per-block trees for the real series and the prime
fractions. A faster large multiplication does not touch that half. FLINT's
`arb_const_pi` spends almost all its time in large products.

Scope. y-cruncher was not run; it is expected to be faster than FLINT's
`arb_const_pi`. The GMP reference has none of the prime-factor sharing of
tuned GMP Chudnovsky programs. The measurements come from one machine, with
five interleaved runs at the two smaller positions and one run at the
largest. No cost or storage bound has been derived for the direct variant:
its default block lengths are capped at measured values outside the
schedule of the earlier derivation, and with threads or subtree finishes it
holds all blocks at once.

All timed runs printed the same window as the references. Both builds agree
with digits computed in Python from Machin's formula at 500 positions below
30,000 each. The [report](validation/direct_finish_2026-12-01.json) holds
the raw runs and source hashes; the [reproduction guide](validation/README.md)
has the commands.

## Engine changes, the cost of the 239 series, and a three-term identity, 1 December 2026

Later the same day the direct engine was changed in three ways that leave
every computed value unchanged, and the comparison was repeated.

- The word residues of the 5 series are computed 32 at a time with AVX2.
  At ten million that stage went from 0.62 s to 0.10 s. Its accumulated sums
  equal those of the scalar code bit for bit; the self-test compares the two
  on 51,200 random terms.
- GMP allocations of at most 1024 bytes come from per-thread free lists,
  which removed about 7% of the run. The GMP Chudnovsky reference was given
  the same allocator.
- With FLINT and several threads, the second series starts once the first
  has built its blocks.

Times in seconds, same machine and references as above: the minimum of five
interleaved runs at the two smaller positions and one run at the largest.
The sixteen-thread extractor column uses eight subtree finishes.

| Position | Library | Reference, 1 thread | Machin extractor, 1 thread | Reference, 16 threads | Machin extractor, 16 threads |
| --- | --- | --- | --- | --- | --- |
| 10^6 | GMP 6.3.0 | 0.299 | 0.396 | 0.103 | 0.082 |
| 10^7 | GMP 6.3.0 | 5.181 | 6.156 | 1.569 | 1.119 |
| 10^8 | GMP 6.3.0 | 87.50 | 95.73 | 25.31 | 19.58 |
| 10^6 | FLINT 3.6.0 | 0.163 | 0.297 | 0.054 | 0.065 |
| 10^7 | FLINT 3.6.0 | 2.215 | 3.738 | 0.558 | 0.738 |
| 10^8 | FLINT 3.6.0 | 33.08 | 51.24 | 8.75 | 11.94 |

On FLINT the extractor is 24, 17 and 13 percent faster than in the morning
record on one thread and 16, 14 and 6 percent faster with sixteen. The
conclusion of the previous section stands. FLINT's own pi is ahead at every
position, now by factors of 1.82, 1.69 and 1.55 on one thread and 1.20, 1.32
and 1.37 with sixteen. On GMP the extractor is behind on one thread (factors
1.33, 1.19, 1.09) and ahead with sixteen (the reference takes 1.25, 1.40 and
1.29 times as long). Both builds agree with independent digits at 500
positions below 30,000 each. The
[report](validation/direct_finish_vector_2026-12-01.json) holds the runs,
the source hashes and the profile quoted below.

### Why tuning does not close the gap

FLINT's own binary splitting for arctan(1/239), at the precision N digits
need, takes about as long as its whole pi: 0.156 s against 0.176 s at one
million, 2.31 s against 2.36 s at ten million, and 31.6 s against 33.0 s at
one hundred million
([`arctan_flint_reference.cpp`](validation/baselines/arctan_flint_reference.cpp)).
Its arctan(1/5) at N bits takes 1.7 s at ten million. That routine is a
plain hypergeometric splitting and is not tuned for this job, so the figures
show the size of the task and are not a lower bound.

The cause is in the formula. The powers of 5 in the first series cancel
against 10^n, so half of its terms need only a residue modulo 2k+1. The 239
series has nothing in common with 10. Its exact partial sum carries the
denominator 239^(2K+1), about 3.32 N bits, and the fraction of 10^n times the
sum depends on all of it. Before the three changes the engine spent 2.39 s of
4.55 s on the 239 series at ten million, which is more than FLINT's whole pi.

The same profile (FLINT, one thread, ten million, before the changes) had
0.62 s in word residues, 1.32 s in the block real series, 0.55 s in the
block prime-fraction trees, 0.29 s in coefficients, 0.12 s in the sieve,
1.23 s in merges and 0.37 s in the finish. Within the merges, 0.49 s went to
the common-factor products and exact divisions that produce the cofactors of
the two denominators. FLINT multiplied at 0.5 to 0.6 ns per bit of product
between 1000 and 520,000 limbs, and its division of 2n by n limbs cost about
4.3 such products.

### Expanding at a 10-smooth point

For a positive integer X and a Gaussian integer d with |d| < X,

    arg(X - d) = -Im sum_{m>=1} d^m / (m X^m).

Taking d = 1 - i and d = -1 - i gives

    arctan(1/(X-1)) = sum_{m>=1} c_m / (m X^m),
    arctan(1/(X+1)) = sum_{m>=1} (-1)^(m+1) c_m / (m X^m),
    c_m = Im (1+i)^m = 1, 2, 2, 0, -4, -8, -8, 0, 16, ...

The numerators are plus or minus powers of two, and zero when 4 divides m.
For X = 2^a 5^b the m-th
term times 10^n is 2^(n + floor(m/2) - a m) 5^(n - b m) / m up to sign.
While both exponents are nonnegative the term needs only a residue modulo m.
Exact big numbers are needed only for the later terms, and the leftover
power of 2 or 5 is small when a and b are balanced.

Machin's arctan(1/239) equals arctan(1/41) - 2 arctan(1/99), because
41 + i = (1+i)(5-2i)^2, 99 + i = -(1+i)(3+2i)^2 (2+5i) and
239 + i = -(1-i)(3-2i)^4. Hence

    pi = 16 arctan(1/5) - 4 arctan(1/41) + 8 arctan(1/99).

Expanding 41 + i at X = 40 leaves a 2-adic core for 0.4 n < m < 0.69 n with
modulus 2^(0.73 n). Expanding 99 + i at X = 100 leaves a 5-adic core for
0.5 n < m < 0.54 n with modulus 5^(0.08 n).
[`three_term_identity_check.py`](validation/three_term_identity_check.py)
evaluates the three series with exact rationals. At position 4000 with 80
guard bits it reports:

| Series | Word terms | Core terms | Reduced core denominator |
| --- | --- | --- | --- |
| arctan(1/5), expanded at 5 | 2000 | 876 | 9083 bits, 2.27 N |
| arctan(1/41), expanded at 40 | 1200 | 877 | 6593 bits, 1.65 N |
| arctan(1/99), expanded at 100 | 1500 | 130 | 1662 bits, 0.42 N |
| arctan(1/239), Machin | 0 | 846 | 15772 bits, 3.94 N |

The three-term form carries 4.33 N bits of exact core data where Machin's
two series carry 6.21 N, which is 30 percent less. It has 2.35 times as many
word terms. The windows assembled from the three series agree with
independent digits at positions 400, 1500 and 4000
([output](validation/three_term_identity_check_2026-12-01.txt)).

[`gaussian_expansion_search.py`](validation/gaussian_expansion_search.py)
looked for better identities of this kind. Its pool is every X = 2^a 5^b up
to 10^9 with the three arguments X + i, X - 1 + i and X + 1 + i: 610
candidates within its cost budget, of which 144 share all their odd primes
with another candidate. Within that pool it is exhaustive for relations
with at most six arguments that isolate pi. The three-term identity is the
cheapest. The only others are the same identity with
(99+i)(101-i) = 2(5000+i) or (39+i)(41-i) = 2(800+i) substituted
([output](validation/gaussian_expansion_search_2026-12-01.txt)). No relation
in the pool uses only arguments next to powers of ten, which is the case
that would leave almost no core at all.

Scope. The search ranks candidates with a two-parameter cost model fitted
to the engine's two existing cores. That model put the three cores at 2.6 s
at ten million on FLINT with one thread, against 3.6 s for Machin's two.
The next section reports the implementation: on one thread the model does
not hold, because it leaves out the cost of splitting an expansion into
three real series.
Complex-logarithm expansions of this type are classical, and no priority is
claimed for the identity or for its use here. The earlier negative results
on base-10 formulas in `notes/formula_axis.md` concern series with bounded
numerators and are not affected.

## Three-term engine, 1 December 2026

`decimal_extract_three_term.cpp` implements the identity of the previous
section,

    pi = 16 arctan(1/5) - 4 arctan(1/41) + 8 arctan(1/99),

with arctan(1/41) expanded at 40 and arctan(1/99) at 100. For
z = (-1-i)/40 and w = (1+i)/100 the fourth powers are real, -1/640000 and
-1/25000000. Grouping the terms with m = 4t+r for r = 1, 2, 3 therefore
turns each expansion into three real alternating series (r = 0 contributes
nothing), and all seven series of the identity have the shape of Machin's:

    s 2^(n+c2) 5^(n+c5) sum_t (-1/B)^t / (A + a t),   B = 25, 640000 or 25000000.

The program reuses the weighted blocks, the exact LCM merges and the direct
finish of the Machin engine. A node carries a power of 2 and a power of 5,
so the 41 core is 2-adic and the 5 and 99 cores are 5-adic. The three series
of one argument are built over the same range of t and merged at once, so
the merge tree above the blocks sees one node per range. Word terms use the
AVX2 kernel with its own power of 2 for each term.

The self-test compares 240 blocks and 396 complete cores with exact rational
arithmetic (84,009 LCM invariant checks along the way), the vector word
kernel with the scalar one on 51,200 terms, and 450 windows with digits from
Machin's formula: positions 1 to 300 and 150 random positions below 3,000,
with threads, separate pieces, random block lengths and forced guard
retries. Both builds also agree with digits computed in Python at 500
positions below 30,000 each.

Times in seconds on the same workstation, the minimum of five interleaved
runs at the two smaller positions and one run at the largest. The reference
is the GMP Chudnovsky program in the GMP columns and FLINT's `arb_const_pi`
in the FLINT columns. The sixteen-thread extractor runs finish eight pieces
per argument.

| Position | Program | GMP, 1 thread | GMP, 16 threads | FLINT, 1 thread | FLINT, 16 threads |
| --- | --- | --- | --- | --- | --- |
| 10^6 | reference | 0.316 | 0.112 | 0.167 | 0.057 |
| 10^6 | Machin extractor | 0.415 | 0.094 | 0.316 | 0.072 |
| 10^6 | three-term extractor | 0.383 | 0.064 | 0.328 | 0.059 |
| 10^7 | reference | 6.454 | 1.662 | 2.319 | 0.639 |
| 10^7 | Machin extractor | 7.733 | 1.200 | 4.181 | 0.795 |
| 10^7 | three-term extractor | 7.382 | 0.872 | 4.518 | 0.629 |
| 10^8 | reference | 130.5 | 29.77 | 33.56 | 8.67 |
| 10^8 | Machin extractor | 145.8 | 20.52 | 51.42 | 12.02 |
| 10^8 | three-term extractor | 140.6 | 13.44 | 54.70 | 9.59 |

With sixteen threads the three-term engine is the fastest of the three
programs on GMP at every position: the Chudnovsky reference takes 1.74,
1.91 and 2.22 times as long. On FLINT it is level with the library's own pi
at one million (0.059 against 0.057 s), slightly ahead at ten million
(0.629 against 0.639 s; medians 0.650 and 0.682), and 10 percent behind at
one hundred million (9.59 against 8.67 s). Against the Machin engine it is
1.38 to 1.53 times as fast with sixteen threads on GMP and 1.22 to 1.26
times on FLINT.

On one thread it does not gain. On FLINT it is 4 to 8 percent slower than
the Machin engine and 1.6 to 2.0 times as slow as FLINT's pi (4.52 against
2.32 s at ten million). On GMP it is 4 to 8 percent faster than the Machin
engine and 8 to 21 percent behind the Chudnovsky reference.

### Why one thread does not gain

The cost model of the previous section counted the exact data of each core:
the leftover power of 2 or 5 and the LCM of the denominators. It left out a
cost that the split into three series creates. Each of the three real series
of the 41 expansion has weights 640000^j inside a block, so the integer part
of a block grows by log2 640000 = 19.3 bits per step of t, the weight of the
argument over four values of m. Each series finds those integer parts from
its own real series, so over the core the three need 4.2n bits of precision
against 3.32n for the single 239 series. On one thread at ten million the
block real series of the 41 core took 0.88 s and the whole 41 core 2.22 s,
against 2.35 s for the 239 core of the Machin engine; block lengths from
2,048 to 32,768 changed the 41 core by less than 0.2 s. The 99 core added
0.35 s and the word residues 0.32 s, against 0.12 s for Machin.

Once the three series of a range are merged, a node carries only the
argument's own 1.4n bits, so the merges and the finish of the 41 core (0.54
and 0.11 s) are smaller than those of the 239 core. With threads the blocks
run in parallel, and the merges and finishes near the top of the trees are
the part that does not, which is where the identity pays. One series over all
m in Gaussian integers would carry 1.4n bits throughout, but by my estimate
its complex arithmetic costs about as much as the three real series, so it
would not remove the extra work.

Scope. The runs took place under load from other programs: a process
unrelated to this work kept most of one core busy, Dropbox was syncing, and
other programs held most of the commit limit (7.6 GB of 44.5 GB free before
the runs). All programs ran interleaved under the same conditions, but
absolute times are higher than in the morning record, most of all for the
GMP runs at one hundred million (the Chudnovsky reference took 130.5 s
against 87.5 s then). A first batch of the same script on the same evening
gave the same order at one and ten million and stopped at one hundred
million when the Machin engine could not allocate memory. FLINT's
`arb_const_pi` is not the fastest pi program, and y-cruncher was not run. No
cost bound has been derived for this engine, and its block lengths and piece
counts are measured tuning choices. The
[report](validation/three_term_2026-12-01.json) holds the runs, the earlier
batch, the source hashes and the profile quoted above.

## Lean verification, 1 December 2026

The [formalization](formalization/README.md) now contains a complete
program, `certifiedExtract`, with two kernel-checked theorems. It returns
the requested decimal digits of pi at every position, with no hypothesis.
Its cost is O(N log^(5/2) N) in a bit-cost model, assuming the
exponent-eight approximation bound for pi that follows from the published
irrationality measure. The build and the axiom audit pass with only the
three standard axioms; the record is
[verification-2026-12-01.json](formalization/verification-2026-12-01.json).

Three limits apply. The cost model fixes its charges by definition:
multiplication, division and remainder at b log b, a modular inverse with
one more logarithm, and routing of records at the cost of a sort. Lean does
not prove that a Turing machine attains them. The irrationality measure is
a hypothesis of the cost theorem, not a formal result. The verified program
is a variant of the manuscript's algorithm: it keeps exact rationals in the
assembly tree and does not use the 2-adic core or the exact word
aggregation. That changes storage to about N sqrt(log N) bits, so the
manuscript's O(N) space statement and its no-prefix statement are not
formal theorems.

This does not replace independent human review of the manuscript, says
nothing about the C++ programs, and gives no information at practical
sizes, since the threshold of the cost theorem exceeds 2^1521.

## Lean verification, 27 September 2026 (superseded)

The first [formalization](formalization/README.md) proved finite modular
reconstruction, exact correction rounding, integer certificate soundness,
binary-splitting identities, and the asymptotic balance of the displayed
cost expression. It connects reconstruction to exact returned rational
blocks and the BBP tail to decimal certification, with the remaining
analytic and representation hypotheses explicit. Ordinary irrationality
of pi is taken from mathlib's proof and gives qualitative eventual passing.

This is not a formal proof of the complete extractor or its bit complexity.
Open obligations include the BBP and transformed-series identities,
denominator-size estimates, the published quantitative irrationality bound,
and refinement of an executable into a justified bit-cost model. The native
weighted prototype remains unchanged. Formal checking supplies neither a
new benchmark advantage nor an independent human review of the full proof.

## What is established in the manuscript

The weighted-block manuscript gives a derivation of O(N log^(5/2) N) bit
time for certified fixed-width decimal extraction, with O(N) stored bits
plus arithmetic workspace. Its main theorem uses exact word aggregation
and a stopping argument based on an irrationality bound for pi. The native
weighted prototype implements the exact modular core but retains a
fixed-guard output path. Its timings are not timings of the complete
certified theorem. The proof has not received independent human review.

The numerical section includes the faster Machin comparison separately.
Classical Machin identities, modular fraction decomposition, and binary
splitting are not claimed as new. No first-ever quasi-linear extraction
claim is made; the paper retains Gourdon's earlier linear-memory discussion.

## Current methods

**Weighted blocks.** The manuscript's bound is O(N log^(5/2) N). The original
native prototype was slower than direct splitting and Euler in September.
The separate optimized implementation, added 24 October, is about three
times faster than that original and beats the matched Euler control at the
three tested positions. It certifies successful fixed-guard outputs and
rejects failures; it does not implement the complete adaptive exact-word
procedure. The new weighted Machin transfer, described below, is faster.

**Weighted Machin blocks, added later on 24 October.** The separate
`decimal_extract_weighted_machin.cpp` transfers local CRT reconstruction
and certified real integer correction to the signed base `-p^2`, for
p = 5 and 239. At one million the number of core denominators falls from
2,322,125 in weighted BBP to 425,622, and the real-series count falls from
863,686 to 227,893. The geometric Machin control has the same 425,622
denominators; the weighted transfer reduces its reconstruction work.

The [new derivation](validation/weighted_machin_derivation_2026-10-24.md)
covers denominators near one using an aggregate bound on real-series
lengths. An integer count schedule replaces reliance on floating scheduling
for that bound. The original implementation used local-size modulus checks
and bounded forests. The current LCM assembly, audited in the
[follow-up derivation](validation/weighted_machin_lcm_derivation_2026-10-24.md),
instead keeps exact interval denominators in one streaming balanced tree.
Together these support O(N log^(5/2) N) bit work for the default core and
for a pass with G = O(log N), with O(N) stored data plus arithmetic
workspace, in the manuscript's multiplication model. This is an audited
derivation, not a completed Lean proof or independent human review.

Successful output carries the existing integer interval certificate.
The executable's guard doubling, fixed input limits, and ordinary word
rounding still prevent assigning it the complete adaptive worst-case
theorem. A separately checked exact-word aggregation identity and a
direct jump to linear guard precision are documented as prospective
components; they are not part of the measured executable.

## Weighted Machin LCM follow-up, 24 October 2026

The current implementation replaces repeated denominator products with exact
LCM merges from retained prime-power metadata. One balanced streaming stack
replaces capped forests and their intermediate modular reductions. Every
local integer correction remains present. Balanced Newton targets, reused
prime-power moduli, nested operand residues, and binary multiplier stripping
also improve the ordinary Machin control; those shared fixes are included
in the new control instead of attributing their entire gain to weighted blocks.

The final matched batch uses three repetitions, rotating sequential fresh
processes, identical compiler flags, and initial guard 192:

| Position | Original log-cubed | Improved log-cubed | Previous weighted | LCM weighted |
| ---: | ---: | ---: | ---: | ---: |
| 100,000 | 0.115628 s | 0.101732 s | 0.092878 s | 0.079033 s |
| 1,000,000 | 2.408116 s | 2.307414 s | 2.238210 s | 1.867780 s |
| 10,000,000 | 29.792373 s | 24.749944 s | 23.018332 s | 17.983396 s |

At ten million, the new implementation uses
21.9% less time than the previous weighted implementation and
27.3% less than the faster measured log-cubed control.
Assembly falls from 13.159 s to 8.289 s (separate phase medians).
All 36 outputs match directed MPFR intervals, every certificate succeeds on
the first pass, and source/executable hashes remain unchanged during timing.
Host runtime varied substantially between batches; these ratios use only
this final batch. These finite measurements do not establish an empirical
complexity exponent or a crossover outside the measured positions.

The [pre-change profile](validation/weighted_machin_assembly_profile_2026-10-24.json)
isolated inversion at 5.771 s of 12.914 s assembly in its own ten-million
sample. Generic GCD normalization and direct GMP inversion were rejected
after slower exploratory comparisons. The retained factor metadata avoids
generic GCD work while preserving exact rational addition.

The [source audit and derivation](validation/weighted_machin_lcm_derivation_2026-10-24.md)
establish the same one-pass O(N log^(5/2) N) bound with O(N) stored data
in the stated multiplication model. Nested inversion now has O(M(N)) work.
The stack diagnostic counts retained numerator/denominator bits and factor
vector capacity; it is not peak RSS or an arithmetic-workspace measurement.
Log^2 and a complete adaptive worst-case bound remain open for this program.
The note records the separate, unimplemented Lucas transfer toward a
candidate O(N log^2 N log log N) construction and its unresolved requirements.

See the [36-run report](validation/weighted_machin_lcm_final_2026-10-24.json),
[additional validation](validation/weighted_machin_lcm_checks_2026-10-24.json),
and [reproduction guide](validation/README.md#weighted-machin-24-october-2026).
The previous weighted source is preserved byte-for-byte as
`validation/decimal_extract_weighted_machin_pre_lcm_2026-10-24.cpp`.
The manuscript and Lean files have not been updated to claim this follow-up
as a new verified exponent.

## Weighted Machin measurements, 24 October 2026 (earlier batch)

That earlier batch used five repetitions per method and position, identical
compiler flags and initial G=192, sequential fresh processes, and rotating
order. Both the previous fastest log-cubed control and its general-prime
half-width Newton variant are measured; the comparison uses the faster
control median. That batch's weighted source retained the original
general-prime Newton formula. Median compute times were:

| Position | Previous Machin | Half-width Newton control | Weighted Machin | Less time vs faster control |
| ---: | ---: | ---: | ---: | ---: |
| 100,000 | 0.072690 s | 0.073415 s | 0.063078 s | 13.2% |
| 1,000,000 | 1.823595 s | 1.848537 s | 1.518385 s | 16.7% |
| 10,000,000 | 20.257954 s | 20.574741 s | 16.111973 s | 20.5% |

All 45 timed outputs matched independent directed-rounding MPFR intervals;
all certificates passed on the first attempt, and all measured source and
executable hashes remained unchanged. Absolute runtime varied between
batches; the ratios above use this batch only. At ten million, every weighted
sample was faster than every sample from either control (weighted range
15.651-18.184 s; previous-control range 19.775-24.869 s).

Additional validation checks 612 inverses against GMP, 72 boundary-range
signed blocks, 14 complete position cores through one million, 43 decimal
windows, three insufficient-guard retries, and four partition overrides.
The native selftests and separate prospective exact-word checks also pass.

At that stage, the measured bottleneck was rational assembly: 9.285 s of the
16.112 s median total at ten million, followed by real correction at 2.659 s
and word residues at 2.692 s. Phase medians are taken separately and need
not sum exactly to the median total.

See [the final raw benchmark](validation/weighted_machin_final_2026-10-24.json),
[additional checks](validation/weighted_machin_checks_2026-10-24.json), and
[reproduction instructions](validation/README.md#weighted-machin-24-october-2026).
The earlier four-engine exploration is retained separately, including the
preserved source with half-width Newton inversion. No historical timing is
used to compute the displayed speed ratios.

## Weighted optimization measurements, 24 October 2026

The new batch builds all engines with the same compiler and flags, rotates
method order in sequential fresh processes, uses three repetitions at each
position, and checks every window by independent MPFR intervals outside
timers. The certified Euler and Machin control copies receive applicable
common word-arithmetic, accumulation, and Newton-inversion improvements.
All certified methods start with 192 guard bits and pass on the first
attempt. No historical timings are mixed into the following comparisons.

Median compute times for original weighted, optimized weighted, matched
Euler, and matched Machin respectively:

- Position 100,000: 0.466, 0.130, 0.134, and 0.072 seconds.
- Position 1,000,000: 5.920, 1.832, 1.981, and 1.086 seconds.
- Position 10,000,000: 84.755, 28.186, 31.237, and 17.504 seconds.

Thus weighted has a measured advantage over this Euler control (about 8%
and 11% higher throughput at one and ten million). This does not establish
an asymptotic exponent, an external record, or a win over Machin. The
manuscript, original weighted source, and Lean formalization are unchanged.

The bottlenecks were duplicate modular exponentiation, per-term allocations
and hash lookups, repeated word inversions, and excessive exact real-series
work. Optimizations preserve weighted reconstruction and its default block
schedule. At one million the real-series term count falls from 1,258,432 to
863,686 while retaining the exact integer remainder check. Large real,
rational, and assembly trees now dominate the remaining runtime.

All 36 timed outputs matched independent MPFR intervals. Additional checks
cover 43 decimal windows, the complete 2,322,125-bit residue at one million,
word-range boundary arithmetic, and rejection of an insufficient guard.
See [the raw benchmark](validation/weighted_optimization_2026-10-24.json),
[additional checks](validation/weighted_optimized_checks_2026-10-24.json),
and [reproduction instructions](validation/README.md).

## Other current methods

**Lucas and sparse prime-power batches.** The subsequent proof draft targets
O(N log^2 N log log N), with a later parameter refinement. This is a candidate
analytic result outside the manuscript. A complete correspondence between
the native implementation and the abstract cost model is not established.
The original measured prototype was slower than its controls at one million
and ten million. Repairing two leaf operations did not reverse that result.
The newest parameter schedule has not been implemented and measured.

**Earlier Machin prime-power cores.** This was the fastest program before
the weighted Machin transfer and certifies every returned decimal window. It reduces the leading
number of core terms from approximately 1.29917 N for the compared Euler
construction to 0.42556 N. The conservative time bound for an attempt with
G = O(log N) guard bits is still O(N log^3 N). Stored arithmetic data have
the conservative bound O(N log log N), plus primitive workspace. If adaptive
certification needs a much larger guard, the separate word rounding can
introduce quadratic work. The native program lacks the exact-word fallback
needed to remove that cost; the restricted-guard estimate is not an
unconditional complexity bound for the complete adaptive program.

**Euler controls.** The repository retains both the earlier fixed-guard
implementation and a matched certified mode in the Machin executable.
The latest certified comparison uses the same style of stopping test and
the same initial guard in both methods. Older Euler timings refer to older
source versions and separate batches.

In the 7 September batch at ten million, Machin took a three-run median of 19.086 seconds versus
38.195 seconds for the certified Euler control, using 138.1 versus 75.1 MiB
peak working set. This supports a roughly twofold local speed improvement
with higher memory use. It does not establish an external record or a
smaller logarithmic exponent.

## Evidence and remaining work

The [reproduction guide](validation/README.md) identifies measured source
snapshots, complete samples, and validation. Full-prefix MPFR computations
are independent controls outside the no-prefix decimal-extraction ranking.
Historical external comparisons concern Bellard's original implementation
and the documented Gourdon low-memory reimplementation, not every possible
implementation or Gourdon's linear-memory regime.

The original open question was whether a complete implementation of a
smaller-order algorithm could also win practical comparisons at scale.
The [billion-position report](validation/billion.md) now supplies measured
data at that position. It uses the dense path. The [open problems](open-problems/)
describe the remaining questions.

## Proofs and implementation notes

- [Weighted reconstruction](papers/01-weighted-reconstruction/)
- [Lean formalization](formalization/)
- [Lucas implementation](decimal_extract_lucas.cpp)
- [Machin construction and certificate](algorithms/weighted/)
