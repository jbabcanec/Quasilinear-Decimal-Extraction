# Stopping one merge early in direct decimal extraction

14 December 2026 · [Implementation](../decimal_extract_halves.cpp)
· [Benchmarks](halves_2026-12-14.md) · [Exact tests](check_halves.cpp)

The [previous projection](band_derivation_2026-12-14.md) takes the
high end of a short band of products of two independently rounded
integers. Keep that projection. Here we change how both inputs are
computed and remove the largest series merge. The argument uses
Chudnovsky's formula. It still evaluates many terms. The arithmetic
is on the scale of the position.

Write N for the one-based starting digit, n=N−1 and G for the
binary guard. P is the same precision as in the earlier projection,
with P ≥ n log₂ 10 + G + 16. Write C=426880, D=10005 and

    S_j = Σ_{k=0}^j (−1)^k (13591409+545140134k)
                    (6k)! / ((3k)! (k!)³ 640320^(3k)).

The goal is x within one unit of 2^P C/S_(2l) and y within one
unit of 2^G 10^n √D. Both inputs are positive. The [factor routines](../decimal_halves_factors.hpp)
use integer shifts with signed floors and nearest rounding with
ties toward positive infinity. The interval arithmetic seeds are
rounded only if finite with radius at most 1/2.

## 1. Equal halves

Round the count of nonconstant terms up to

    2l = 128 ceil((P+256)/(47·128)).

For small inputs whose earlier term count is at most 16384, the
program instead uses the [original rational split and interval
division](low_product_derivation_2026-12-14.md). For the paired
case the exact denominator at index j, before any optional gcd, is

    Q_j = 2^(18j−3s₂(j)) D^(3j) / 3^s₃(j),

where s denotes a digit sum. Since s₂(2l)=s₂(l),

    Q_(2l) = q² f,     q = Q_l,
    f = 2^(3s₂(l)) 3^(2s₃(l)−s₃(2l)).

The last exponent is nonnegative by subadditivity of digit sums.
Only q has to be assembled. The [tree](../decimal_halves_split.hpp)
stops with two numerators. Include the constant term in the left
one T. The right numerator and the last remaining multiplier have
product R. The left multiplier at the root is Q_(2l)/q because
there are no hits before the first interval. Thus

    S_l = T/q,        S_(2l) = S_l + δ,        δ = R/(q² f).

Avoid forming T q f + R or the full denominator. The identity

    C/S_(2l) = C q/T − C R/(f T²) + (C/S_(2l)) (δ/S_l)²

makes the surviving correction explicit. In the CLI range the
linear term in the series is below 2^55, the factorial ratio
grows by less than 1728 per step, and 640320³/1728 > 2^47.
By the alternating tail bound,

    |δ| ≤ 2^(55−47(l+1)) ≤ 2^(−P/2−120).

Both sums exceed 10⁷. The quadratic remainder costs much less
than 2^(−200) after multiplying by 2^P. The tail after index
2l is smaller still at the output precision. This supplies
ample slack for one final rounding.

## 2. One reciprocal for both parts

Set b=bit_length(T), m=ceil(P/2)+24, d=b−m−8 and
r⋆ = 2^(b+m)/T. The code checks b≥m+16 and obtains an integer r
within one of r⋆. Put A=C q and compute

    x₀ = floor(floor(A/2^d) r / 2^(m+8))
    u  = floor((2^m A − x₀ T)/2^d)
    v  ≈ C R / (f 2^(2d))
    w  = floor(v r / 2^(m+8))
    x  = 2^(P−m) x₀ + nearest((u−w) r / 2^(3m+8−P)).

Without the floors and reciprocal errors in u,v,w and the final
product, this evaluates 2^P(C q/T − C R/(f T²)) for any x₀.
The truncated estimate x₀ makes the residual small. Its error
from 2^m A/T is below 2 by A/T < 0.043, the eight extra bits
and |r−r⋆| ≤ 1. Therefore |u| ≤ 2^(m+9)+1.

Let v⋆ be the exact expression on the third line. Since
R/f = δ q², q < T/10⁷ and T < 2^b, we have
|v⋆| < 2^(m+8) using the bound on δ. The code discards at most
all but the top m+24 bits of the right numerator before multiplying
by its remaining weight. This changes v⋆ by less than 2^(−14)
even for a negative right numerator, since a signed floor has
relative error less than 2^(−m−23) when any bits are discarded.
Floors before dividing by the integer power of three and then
afterwards give one combined floor. Thus |v−v⋆| < 2.
With |r⋆| ≤ 2^(m+1), w differs by less than 4 from
v⋆ r⋆/2^(m+8). Together the errors in u and w, propagated through
the last product, and the reciprocal error on that product cost
less than 8·2^(P−2m). Adding a half unit of rounding and the
quadratic remainder proves the required one-unit input bound.

## 3. Cubic reciprocal refinement

For requested precision p, let τ=T/2^b in [1/2,1). Up to 16384
bits use an Arb seed. Otherwise take k=ceil(p/3)+16, L=p+16
and an integer a approximating 2^k/τ within one, recursively.
Set z=a/2^k, τ₀=floor(2^L τ)/2^L and ε=1−zτ₀. Replacing τ by
τ₀ changes 2^p/τ by less than 2^(−14). Since |ε|<2^(1−k),
the approximation

    2^p z(1 + ε + ε²)

differs from 2^p/τ₀ by less than 2^(p+4−3k). It suffices to
retain 3k+12 fractional bits of ε in the first correction
and 2k+12 bits for the second factor of ε². Those errors
contribute less than 2^(p+5−3k−12) in total. The first product
used again in the quadratic term is kept to its leading k+24
bits, with relative error below 2^(−k−23) if truncated.
Its output error is below 2^(p+5−3k−23). Floor both corrections
with 12 extra binary places and round once. The total error
is below 1. This establishes the induction for r in section 2.

## 4. Cubic inverse square root

### Inner reciprocal

Here N denotes the local precision in bits. Write D=10005.
The small Arb seed at N<=4096 has absolute error <=1 for
2^N/sqrt(D). Above this use m=ceil(N/3)+16 and assume by induction that
r differs from 2^m/sqrt(D) by at most one. Define

    E=2^(2m)-D r^2, delta=E/2^(2m).

Writing t=r sqrt(D) 2^(-m), we have |t-1|<=101*2^(-m), so
|delta|=|1-t^2|<2^(8-m)<1/2. The exact reciprocal target is

    r 2^(N-m) (1-delta)^(-1/2).

In the binomial series all coefficients are at most one in magnitude.
Keeping 1+delta/2+3delta^2/8 gives an absolute error below
2^(N+25-3m)<=2^(-23). For the two correction terms the numerators
are V=rE and 3VE with respective divisors 2^(3m+1-N), 2^(5m+3-N).
The second uses only the top m+24 bits of V. Since |V|<2^(2m+8),
the drop is at most m-16. The resulting error is strictly below

    3*2^(m-16) * 2^(m+8) * 2^(N-5m-3) = 3*2^(N-3m-11).

Floor the two corrections with eight extra binary places, then round
their sum to nearest. The total error, including both floors and the
rounding, is <2^(-23)+3*2^(-59)+2/256+1/2<1. This establishes the
induction. The leading r 2^(N-m) is already integral.

### Outer decimal scaling

Use m=ceil(P/3)+32, s=m-n-G. For s<8 use the existing shifted_root.
Otherwise obtain the same certified reciprocal r at m, E and delta
as before. With A=D r 5^n the exact auxiliary target is

    2^G 10^n sqrt(D) = (A/2^s) (1-delta)^(-1/2).

Here A/2^s < 2^(P-8), using t close to 1, sqrt(D)<101 and
P>=n log2(10)+G+16. The omitted binomial series therefore costs
less than 2^(P+17-3m)<=2^(-79). Use the top 2m+24 bits of A for both
corrections, leaving the leading A exact. If any bits are dropped, the
relative change is <2^(-2m-23). Since |delta/2+3delta^2/8|<|delta|,
the induced absolute error is below 2^(P-3m-23). Let d be that drop.

    V = floor(A/2^d) E
    first correction to A  = V/2^(2m+1-d)
    second correction to A = 3 V E/2^(4m+3-d).

The second uses the top m+24 bits of V. A signed floor with a positive
drop changes V by less than 2^(-m-23) relative to |V|. The resulting
absolute error in the final target is below 2^(P-3m-15), since
|delta|^2<2^(16-2m). Both correction shifts are nonnegative even
after the drops. Indeed d<=m+s-128 and the second drop is <=2m+8.
Flooring each correction before dividing by 2^s adds <2^(1-s).
The final rounding contributes <=1/2. The total is strictly below
one output unit. The four-unit projection certificate still applies.

## 5. Exact small products and prime intervals

The 128 tiles have the same width. The leaf implementation uses
fixed arrays for power-of-two spans through 64 terms below index
2^23 on 64-bit GMP. It combines adjacent signs first and uses
the fact that all even-length groups starting at the same parity
have the same sign. The numerator product per leaf needs at most
76 bits. The full denominator factor needs at most 123 bits and
the odd cube at most 69. A raw span of w terms has numerator
bounded by 2^(123w+54) using the decreasing geometric bound on
the normalized series. The arrays allow extra limbs for the
multiplication outputs and carries. Other spans use the existing
exact leaf arithmetic when needed.

For a split (l,m,h] and a prime p, let i=floor(m/p). The three
hit positions in this period occur at ceil((6i+j)p/6) for
j in {1,3,5}. Multipliers only need primes above the tile width
at the first power. In particular 2, 3 and 5 do not enter these
ranges. The condition that a hit predates the parent, with its
next multiple in the right interval, is

    m/(i+1) < p ≤ min(h/(i+1), 6l/(6i+j)).

A hit inside the left interval that settles after the parent
instead gives

    max(h/(i+1), 6l/(6i+j)) < p ≤ 6m/(6i+j).

These are contiguous slices of the request's sorted prime list.
Higher prime powers use the earlier exact counting rule. Both
sets of ranges have been compared against the prime-by-prime
calculation. No table survives a request.

## 6. What changed asymptotically

There are still Θ(N) terms and a balanced tree below the fixed
number of tiles. Under quasilinear integer multiplication, fixed
workers, indexed words and logarithmic guard, a conservative
one-pass bound remains O(N log³ N) bit operations and O(N log N)
live operand bits plus arithmetic workspace. The reciprocal and
inverse square root advance geometrically in precision and cost
O(M(N)) each with standard regularity assumptions. The band
projection remains O(N log N) in the indexed model. Neither
the approximation of the top merge nor these arithmetic speedups
establish O(N log N) for the full extractor.
