# Direct decimal windows from a Jacobi theta root

14 December 2026 · Mathematical experiment · [C++](../decimal_extract_theta.cpp)
· [Tests](check_theta.cpp) · [Measurements](theta_root_2026-12-14.json)
· [Reproduction](README.md#jacobi-theta-root)

**Result.** A first-order correction lets a half-accurate root
suffice for the final evaluation. A duplication algorithm evaluates
the required values and derivatives with one product and one
square root per inner level. It needs no Chudnovsky coefficients
or saved inputs. The conservative per-pass work is O(M(N) log N)
and live operand space is O(N) bits. These match the earlier
[squared-means bounds](band_derivation_2026-12-14.md#5-a-separate-construction-with-no-chudnovsky-series).
The older squared-means program is faster in these tests.

The [current product tree](tree_volume_2026-12-14.md) has an
independent Ω(N log² N) cumulative size obstruction. Section 5 below
instead gives a sufficient integer problem for O(N log N).
Its fast solution remains open. No priority claim is made for the
identities, algorithms or reduction.

## 1. Find a root without using π

Use normal nome notation and D = q d/dq. Write

    T(q) = θ₃(q) = 1 + 2 ∑_{j≥1} q^(j²)
    W(q) = θ₄(q) = 1 + 2 ∑_{j≥1} (−1)^j q^(j²)
    c = 2^(−1/4),  F = W − c T.

The [Jacobi identities and modular transformations](https://dlmf.nist.gov/20.7)
give θ₂(q⋆)=θ₄(q⋆) at q⋆=exp(−π), and θ₃⁴=θ₂⁴+θ₄⁴.
Hence F(q⋆)=0. The code finds this root from 11/256 without
forming exp(−π). Differentiating

    T(exp(−π t)) = t^(−1/2) T(exp(−π/t))

at t=1 gives 4π DT(q⋆)=T(q⋆). The two factors are

    U = T(q⋆)/2,     V = 1/(2 DT(q⋆)),     U V = π.

We compute two separate rounded integers scaled by 2^P and
2^G 10^(N−1) respectively. Only their [product band](band_derivation_2026-12-14.md)
is projected. No full fixed-point π, decimal prefix or previously
computed coefficients are inputs or intermediates.

The interval I=[1/32,1/16] contains q⋆. On I one has T<1.2,
2≤T′<2.01, |T″|<0.1, |T‴|<4, F′<−3 and |F″|<1.
For example, bound the derivatives through order three by summing
the j=1,2 terms and bounding the j≥3 remainder geometrically.
For derivatives of order at most three, ratios of successive
absolute terms starting with j=3 are at most
(16/7)³·16^(−7) < 1/2. The same upper bounds hold for the absolute
terms of W. In particular the leading term of F′ is −2(1+c).
This proves uniqueness and U<1, V≤8. The sparse implementation
checks the narrower bracket [1/24,1/22].

## 2. One multiplication and one radical per inner level

Write A=θ₃², B=θ₂², u=D log A. The logarithmic derivative is
a ratio, so no logarithm has to be evaluated. In the following
step a,b,u denote the input values at q². By duplication,

    A(q) = a+b,       B(q) = 2√(ab),       W(q)² = a−b.

For the derivative, let R = D log(B/A). Differentiating these
equations, remembering D at q acts as twice D at q², gives

    R(q) = (a−b)/(a+b) · R(q²).

The function (A²−B²)/2 obeys the same recursion. Both tend to
1/2 as q tends to zero. The multiplier lies in [0,1], so iteration
proves equality. Substitution in D log(a+b) now gives

    u(q) = 2u(q²) + ab − b².                               (1)

The next b² is exactly four times the product just computed.
The inner derivative update therefore costs only shifts and additions.
For the second derivative put

    E = D u − u² − B²(A²−B²)/4.

Differentiating (1) and using R=(A²−B²)/2 gives E(q)=4 E(q²).
Since E(q)=O(q) near zero, 4^j E(q^(2^j)) tends to zero.
Thus E vanishes. At the outer step use v=u(q)/2, w=ab, h=a−b.
There is no need to form B(q) itself.

    DT = v T,       D²T = (3v² + w h²/2) T,       DF = v F − w W.

The last identity follows by differentiating W/T=√((a−b)/(a+b)).
All derivatives in this section are local Euler derivatives D,
except for the ordinary derivatives marked with a prime in Section 1.

### Starting at the small end

For p working bits take the smallest depth d≥1 with 4·2^d ≥ p+8.
Set m=2^(d−1), seed s=q^m and t=s²=q^(2^d). The code checks
2^(−5m) ≤ s ≤ 2^(−4m) to certify the implicit q is in I.
At t use the following enclosures, where η=32·2^(−4·2^d).

    A(t) = 1 ± η,   B(t) = 4s(1 ± η),   B(t)² = 0 ± η,   u(t) = 0 ± η.

Indeed the coefficients of A(t) and B(t)/(4√t) are nonnegative
and at degree j at most 4(j+1), by squaring the defining theta
series. At t≤1/256 the deviations from 1 and their first Euler
derivatives are at most 8t/(1−6t)<9t. Also A≥1 and
16t(1+9t)²<32t. Every subsequent operation uses Arb enclosures.

Each new depth requires one squaring of the seed per additional
level. Newton's update for F(s^(1/m)) is

    s ← s(1 − m F/DF).

The power transfer between adjacent precisions avoids constructing
an array of all the q powers. Midpoints of the updates are proposals.
Only the residual at the actual final proposal is used in certification.

## 3. Final correction and the digit certificate

For g=T or DT, |g′|<3 and |g″|<1 on I by Section 1.
Let e=q⋆−q. Taylor's theorem gives

    |e| ≤ |F(q)|/3,       |e + F/F′| ≤ |e|²/6,
    |g(q⋆) − (g(q) − (F/DF) Dg(q))| ≤ |e|².

The final test requires |F|≤2^(−ceil(P/2)−16). It therefore suffices
to widen each corrected value by 2^(−P−30). This uses the unscaled
F/DF even if Newton updated a deep power. It avoids reevaluating
all the functions at the fully corrected argument. The program
rejects nonfinite enclosures or scaled radii greater than 1/2
before rounding each midpoint. This gives at most one unit of
error in either integer factor.

Since P ≥ (N−1) log₂ 10 + G + 16, the total scaled product error
is ≤U + V/65536 + 2^(−P) < 2. The floor and discarded diagonals
cost less than two more units. Reject a window within four units
of a decimal boundary and repeat with doubled G. The CLI fails
explicitly if unresolved at the guard limit. This certificate
does not depend on a Newton convergence heuristic.

## 4. Cost and the remaining logarithm

Write M(p) for the cost of p-bit multiplication, with division and
square root of the same order. The code uses a doubling schedule,
a constant number of starting refinements and at most three extra
iterations at the largest precision. A level uses a fixed number
of p-bit variables with O(log p)-bit exponents. Each evaluation
takes O(M(p) log p) work for O(log p) levels. The geometric sum
over precisions costs O(M(P) log P). Arithmetic storage is O(P)
bits plus workspace. The last factor scaling and projection fit
this bound. Under M(p)=O(p log p), a pass with logarithmic guard
costs **O(N log² N)** bit work. This bounds work up to success or
explicit rejection, without an all-positions guard guarantee.

The optional sparse sum computes T,W and their derivatives by
successively multiplying by q^(2j+1). For j≥J≥2 the omitted
absolute value for any needed function is ≤4J⁴ 2^(−4J²) before
combining into F. The cutoff makes this at most 2^(−p).
It costs O(√P M(P)) work and O(P) live bits. Its purpose is to
check the radical calculation using different arithmetic.

Why not halve precision deep inside a duplication? Set r=B/A.
The update r(q)=2√r(q²)/(1+r(q²)) has logarithmic sensitivity

    d log r(q) / d log r(q^(2^d))
        = 2^(−d) ∏_{j=1}^d (1−r(q^(2^j)))/(1+r(q^(2^j))).

The product stays bounded away from zero on I, since its first
factor is positive uniformly and the later r values decay doubly
exponentially. Losing a relative bit near the seed is attenuated
by only about d bits at the top. With d=O(log P), most levels
still need nearly full relative accuracy in an independent-error
evaluation. This rules out one naive precision schedule. It is
not a lower bound against a different algorithm.

## 5. A sufficient integer operation for O(N log N)

The [second C++ program](../decimal_extract_squares.cpp) uses only
integer arithmetic, including the Newton iteration. It isolates
one operation whose faster evaluation would suffice. This is a
**conditional reduction**. The included implementation of that
operation is too slow.

Given s and 0≤u≤2^(s−4), set J to the smallest positive integer with
4J²≥s+2. Return a signed integer within **2J** of

    H_s(u) = ∑_{j=1}^J floor(u^(j²) / 2^(s (j²−1))).             (2)

No individual summands are requested. For the integer extractor
we need four such calls per precision step. A sufficient result
would be a uniform algorithm for (2) in O(M(s)) work, including
any preprocessing, for arbitrary input u. In particular this
would avoid constructing all the high powers separately.
The integer problem does not take π, a logarithm or an angle
approximation as an input.

### Error of one call

Put L=2^s and Q=u/L. Each requested term is floor(L Q^(j²)).
Dropping the floors costs ≤J units in the sum and its infinite
tail after J is <1 unit. Thus L plus twice an approximate answer
gives L T(Q) within 6J+2 units. A fourth power Q⁴ can be supplied
by two truncated squarings at scale L with error ≤2/L.
On [0,1/16] the bound |T′|<3 holds, so this costs ≤6 more units
in L T(Q⁴). Separate even indices to obtain

    W(Q)=2T(Q⁴)−T(Q),    F(Q)=2T(Q⁴)−(1+c)T(Q).

The constant c is obtained from two integer square roots at scale
L, giving |ĉ−c|<2/L. Including the final product truncation,
the computed scaled F and T each have error at most E=32(J+1)
integer units. For instance 2(6J+8)+2(6J+2)+4 ≤ E.

### Four calls and a certified derivative

At stage p set h=2^(−p), s=2p+64 in the supported range.
The code checks E<2²⁸, giving E/L < 2^(−36) h². For unbounded
p add 2 ceil(log₂(p+2)) to s instead, which implies the same
bound and keeps s=O(p). Evaluate T and F at Q and Q+h.
This requires just four calls of (2), one each at the two
arguments and at their fourth powers. Dyadic arguments are
exact at the chosen scale before the two truncated squarings.

The secant slope for F differs from F′(Q) by at most h/2+2E/(Lh).
The true secant has magnitude >3. The code checks magnitude >2.
Starting with Q=11/256, let p grow from 16 by doubling and clip
at p=P+64. If |Q−q⋆|≤√h, Taylor's theorem bounds the error in
the next grid proposal by

    ((1/2)|Q−q⋆|² + (h/2 + 2E/(Lh)) |Q−q⋆| + E/L)
        / (3−2E/(Lh)) + 1/L  < h/5.

The initial premise follows from q⋆ in [1/24,1/22].
The next step therefore satisfies the premise even when p is
clipped. All probes lie within the wider bracket. At the target
one extra evaluation suffices since |F′|<4.1. In all cases the
actual residual, slope, bracket and final decimal cell are checked.

When |F̂|+E/L≤h for the unscaled estimate, the root lies within
h/3 of Q. T at Q then estimates T(q⋆) within 2h. The estimate

    D̂ = Q (T̂(Q+h)−T̂(Q))/h

is within 2h of DT(q⋆) using the derivative bounds in Section 1.
Here DT(q⋆)≥1/16 and D̂≥1/32. Thus the error in 1/(2D̂) is
at most 512h. With p=P+64, rounding the two scaled factors
still costs less than one unit each, including those errors.
This integer program uses the same four-unit band test.

A constant number of products, divisions, square roots and
binary shifts per step outside (2) costs O(M(p)). The final
5^(N−1) can be formed by binary powering with geometrically
growing operand lengths. Including the final indexed band, this
would give **O(N log N)** work per logarithmic-guard pass if (2)
had an O(s log s) implementation. Space would be O(N) live bits
plus the workspace of that implementation and the arithmetic
library. This is a sufficient target, not an equivalence or a
universal lower bound.

### Current implementation of (2)

The reference advances the odd power Q^(2j−1) by Q², then
multiplies Q^(j²) by the new odd power. Each multiplication
rounds down at scale L. Using Q≤1/16, the odd-power error in
units of 1/L is at most 1+1/16+2/256<2 inductively, starting
with exact Q and a truncation of Q². The square-index power
error is at most 1+2/16+2/16<2 by the same reasoning. Thus
every truncated term differs from its exact floor by at most
two units. Once a truncated term reaches zero all subsequent
computed terms stay zero.

This meets the precision contract in O(√s M(s)) work and O(s)
live bits plus workspace. The [integer test](check_square_sum.cpp)
compared against exact integer powers for 256 inputs through
769 bits and checked 27 guard/window cases. The [independent
test](check_squares.py) checked 15 positions including six retries.
A successful shortcut must keep the error guarantee and charge
for the entire sum. Simply fast-forwarding to the final power
does not return the sum.

## 6. Checked windows and speed

The [C++ check](check_theta.cpp) compared five independent Arb
enclosures at 84 combinations of argument and precision. It also
compared 72 paired windows. The [BBP check](check_theta.py) verified
40 fresh requests across 22 positions with 13 guard retries.
No extractor reads test expectations. The [comparison](compare_theta.ps1)
ran three trials per engine and position on a Ryzen 7 5700.
The two theta modes and squared means each used one thread.
CPU halves and the y-cruncher v0.8.7 build 9547 Kagari worker used
16. These tests measure feasibility with different resources.
The theta program has no GPU dependency. No 100M run was made.

Medians of three fresh processes are below. RAM means peak Windows
working set, commit is peak private commit. y-cruncher's decimal
job ends at N+11 and includes conversion. Its timer is quantized
to milliseconds. The 42 outputs matched at all three positions,
including the windows 856672279661, 641260024379 and 130927562832.

| Position | Method | Compute ms | Process ms | RAM MiB | Commit MiB |
|---:|:---|---:|---:|---:|---:|
| 10,000 | Theta duplication | 3.28 | 40.25 | 8.17 | 130.72 |
| 10,000 | Explicit squares | 6.69 | 42.10 | 8.20 | 130.73 |
| 10,000 | Squared means | 1.57 | 38.28 | 7.98 | 130.66 |
| 10,000 | CPU halves | 3.97 | 40.98 | 11.02 | 150.52 |
| 10,000 | y-cruncher | 1.00 | 644.45 | 37.07 | 28.95 |
| 100,000 | Theta duplication | 59.58 | 94.05 | 9.29 | 132.18 |
| 100,000 | Explicit squares | 276.56 | 310.62 | 9.53 | 132.44 |
| 100,000 | Squared means | 34.38 | 71.61 | 9.21 | 131.70 |
| 100,000 | CPU halves | 8.15 | 43.23 | 14.35 | 155.45 |
| 100,000 | y-cruncher | 3.00 | 655.81 | 37.10 | 28.87 |
| 1,000,000 | Theta duplication | 796.39 | 836.26 | 22.04 | 145.41 |
| 1,000,000 | Squared means | 340.32 | 376.28 | 17.93 | 141.25 |
| 1,000,000 | CPU halves | 29.69 | 66.34 | 41.25 | 181.48 |
| 1,000,000 | y-cruncher | 28.00 | 663.63 | 67.75 | 58.02 |

At one million the final evaluation needed 20 levels and all 21
evaluations together used 229 levels. Duplication took 750.3 ms
of the 796.4 ms median-time run. It remains the critical step.
The [faster GPU program](gpu_2026-12-14.md) still has the older
O(N log³ N) conservative estimate.

A [separate three-pair measurement](squares_2026-12-14.json) of
the GMP-only version at 10,000 gave 254.72 ms compute, 325.14 ms
process, 6.62 MiB working set and 1.39 MiB commit. The y-cruncher
medians were 1 ms, 768.01 ms, 37.42 MiB and 29.30 MiB respectively.
In the median extractor run 52 calls of (2) took 250.38 ms, or
98.3% of compute time. The remaining 4.34 ms alone exceeded
y-cruncher's reported time at this small position. Closing the
asymptotic gap would not by itself establish a wall-clock win.
