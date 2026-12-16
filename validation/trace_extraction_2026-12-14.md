# Direct decimal extraction with Gaussian power sums

14 December 2026 · Ryzen 7 5700 · Windows x64 · 16 threads

**The power-sum identity passed the digit checks but lost the speed
comparison.** In the 10-million run, prime projection took 0.508 s,
the polynomial tree took 57.461 s, and the final projection took
0.811 s. The arithmetic saved on the early terms does not compensate
for carrying 22 coefficients in each remaining tree node.

## Matched timings

Each process starts in an empty temporary directory and receives a
one-based position. The direct binaries calculate 12 decimal digits.
The installed y-cruncher v0.8.7 build 9547 has hexadecimal BBP
extraction. For the decimal comparison the CPU-selected Kagari
worker runs Chudnovsky in RAM through N+11 with file output disabled
and decimal conversion included. Every measured 12-digit result
matched its reference. The [raw report](trace_extraction_2026-12-14.json)
records per-run flags, hashes, CPU profile and order.

Times are medians in milliseconds. Compute is the internal time,
and process includes launch and exit. Peak is the median Windows
peak working set, and commit is the median peak private commit.
The streamed control uses FLINT. The GMP-only control runs its
series in turn. The comparison rotates order and leaves the OS
cache alone. The power-sum probe was limited to one trial at
10 million and omitted at 100 million because of its cost.
OMP_NUM_THREADS=1 constrains the linked OpenBLAS runtime across
runs. The native programs explicitly request 16 threads.

| Position | Method | Runs | Compute ms | Process ms | Peak MiB | Commit MiB |
|---:|:---|---:|---:|---:|---:|---:|
| 100,000 | Streamed | 3 | 9.1 | 48.2 | 14.2 | 156.1 |
| 100,000 | GMP only | 3 | 12.5 | 66.5 | 9.0 | 20.4 |
| 100,000 | Power sums | 3 | 103.5 | 152.5 | 27.8 | 151.9 |
| 100,000 | y-cruncher | 3 | 3.0 | 734.5 | 36.9 | 28.8 |
| 1,000,000 | Streamed | 3 | 55.2 | 93.5 | 34.5 | 175.9 |
| 1,000,000 | GMP only | 3 | 130.1 | 165.3 | 16.9 | 28.0 |
| 1,000,000 | Power sums | 3 | 1041.4 | 1096.5 | 147.2 | 278.4 |
| 1,000,000 | y-cruncher | 3 | 31.0 | 774.6 | 67.8 | 58.0 |
| 10,000,000 | Streamed | 3 | 514.2 | 557.7 | 119.0 | 258.0 |
| 10,000,000 | GMP only | 3 | 1539.7 | 1573.9 | 57.3 | 66.3 |
| 10,000,000 | Power sums | 1 | 58780.5 | 58871.5 | 1149.2 | 1329.7 |
| 10,000,000 | y-cruncher | 3 | 316.0 | 1003.9 | 136.4 | 126.4 |
| 100,000,000 | Streamed | 3 | 7105.3 | 7154.6 | 716.0 | 906.3 |
| 100,000,000 | GMP only | 3 | 22569.2 | 22623.5 | 391.2 | 418.4 |
| 100,000,000 | y-cruncher | 3 | 4021.0 | 4779.6 | 513.0 | 503.7 |

At 100 million, the GMP-only build used less resident RAM and
private commit than y-cruncher at a substantial cost in runtime.
The FLINT streamed build was the fastest direct method in this
batch. The process-time advantage at smaller positions depends
on y-cruncher startup overhead and disappears at 100 million.

## Verification

The C++ self-test checked the integer polynomial value, compared
1,209 contracted prime sums with 12,399 uncontracted terms and
checked five exact polynomial transfers against rational arithmetic.
The [cross-check](check_trace.py) matched 22 other positions against
the independent weighted BBP executable, including non-round offsets
and powers-of-two boundaries. The [family check](formula_ladder.py)
verified nine root-radius bounds and 126 small decimal windows.
See the [reproduction guide](README.md#power-sum-experiment).

## What the alternate identity changes

The [exact integer construction](decimal_ladder_2026-12-14.md) gives
a monic polynomial P over the Gaussian integers. In the C++ instance
its degree is 11 and P(10)=679(1+i)(10−i)^8. For F=P(X)(X+i)^8
let U_m denote the sum of mth powers of its roots with multiplicity.
The identity used by [the extractor](../decimal_extract_trace.cpp) is

    π = −4 Σ_{m≥1} Im(U_m)/(m 10^m).

The coefficients follow from Newton's identities and exact integers.
The program takes only a position and optional worker count. No values
of π, prepared residue tables, previously queried positions or data
files are inputs. A polynomial defining an identity is a fixed part of
the algorithm. The [independent checker](formula_ladder.py) reconstructs
it from Gaussian integer products and verifies the root bound by
repeated squaring, with integer comparisons throughout.

The more general construction supplies polynomials of growing degree.
For a leading gap J, the coefficient of t^m in the logarithm of
1+O(t^J) uses at most floor(m/J) logarithm powers. Consequently the
entire shifted polynomial correction through M has denominator dividing

    10^max(0,M−n) lcm(1,…,floor(M/J)).

Here n=N−1. For the family in the note, allowing the parameter to
grow can shrink this denominator to o(N) bits. This says nothing by
itself about the stored numerator, runtime or working memory. Our
native implementation fixes the degree and processes one term group
at a time. Its memory estimate remains linear.

### Contracting the early terms

Let H = max(0,n−bitlength(n)). For m≤H all factors of 2 and 5
in m cancel against 10^(n−m). For each remaining prime p consider
m=pj and e=1+v_p(j). Write σ_p for the identity if p≡1 mod 4,
complex conjugation if p≡3 mod 4. Then

    U_(pj) ≡ σ_p(U_j) mod p^e,
    10^(n−pj) ≡ 10^(n−j) mod p^e.

For the first identity let f(t) be the reciprocal polynomial of F,
so −log f(t)=Σ U_m t^m/m. The freshman's dream gives
f(t)^p ≡ σ_p(f)(t^p) modulo p. The ratio is 1+pV(t) with integral
coefficients and constant term one. Every coefficient of its logarithm
is divisible by p in the local ring because p^k/k has valuation
at least one for k≥1. Taking the coefficient of t^(pj) gives
(σ_p(U_j)−U_(pj))/j, proving the claim. The second identity follows
from Euler's theorem since p^(e−1) divides j and p is coprime to 10.

For q the largest power of p at most H and d=j/p^(e−1), the contribution
to the p component modulo one is the sum of

    (q/p^e) (−4 Im σ_p(U_j)) 10^(n−j) d^(−1) mod q,

divided by q. The inverse is only required modulo p^e. Summing these
fractions across p reconstructs the rational sum modulo one by the
Chinese remainder theorem. This permits a loop of length floor(H/p)
on small residues instead of jumping a polynomial state by p steps.
The implementation uses Horner evaluation in base 10 and one final
modular power per prime. The only information retained from that
fraction is its 128-bit dyadic floor.

### Evaluating the rest

The correction for (X+i)^8 is periodic and handled separately above H.
For P the real recurrence for the imaginary parts has characteristic
C=P·conjugate(P), of degree 22. A node covering [a,b) represents

    W_(a,b) = Σ_{j=a}^{b−1} 10^(b−1−j) X^(j−a)/j mod C.

A split at c gives 10^(b−c) W_(a,c) + X^(c−a) W_(c,b).
The coefficients share the least common multiple of the interval's
denominators. A prime-power hit in both children identifies a shared
factor to remove at the merge. At the root the program applies the
linear functional X^j ↦ Im S_j to X^(H+1) W_(H+1,M+1), where S_j
is the power sum of P. A short dot product on the two polynomials
avoids building their full product. Multiply by −4, divide by
10^(M−n), and retain only the fractional part at 128 bits.

For the truncation, |U_m|≤19·1.62^m. The code uses
(10/1.62)^8>2^21 and 10^1000<2^3322 to choose M. Thus the entire
shifted tail past M is below one unit of 2^−128. If the periodic
correction stops earlier, beyond n+128, its own omitted tail is
also below one such unit. The error allowance includes both tails,
each prime floor, each direct periodic floor and the polynomial floor.
An interval touching a decimal boundary produces an error. This
prototype has a fixed guard. The existing streamed code supports
automatic guard increases.

## Computational complexity

For fixed degree, fixed worker count, growing word widths and
O(b log b) multiplication and division, the one-pass estimate is
**O(N log³ N) bit operations and O(N) live data bits** plus library
workspace. This is an analytical upper estimate. The executable has
a finite position limit and actual FLINT allocation depends on size.

* There are O(N log log N) prime visits summed over floor(H/p).
  Standard Euclidean inversion on O(log N)-bit integers costs
  O(log² N) bit work. One binary modular power per prime also fits.
* A length-w interval LCM divides lcm(1,…,w) times a binomial
  coefficient with lower argument w. The numerator coefficients
  pick up O(w) extra bits from fixed recurrence powers and shifts.
  Hence node lengths are O(w(1+log(N/w))) bits. Fixed polynomial
  degree costs a large constant number of integer operations per
  merge. Counting prime-power hits and forming their balanced
  products fits O(N log² N) bit work per level.
* There are O(log N) levels. Fixed-count subtrees run depth-first
  and retain geometrically decreasing widths along each branch.
  Their sizes sum to O(N) bits. The sieve and shared jumps also fit.
  The streamed and GMP-only controls have the same order under the
  [earlier assumptions](cold_extraction_2026-12-14.md#complexity-and-limits).
  No conclusion about a smaller exponent follows from the timing data.
