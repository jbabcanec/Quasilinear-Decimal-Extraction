# Decimal extraction by a short band of product diagonals

14 December 2026 · [C++ implementation](../decimal_extract_window.cpp)
· [Measurements](band_2026-12-14.md)

The [two-factor construction](low_product_derivation_2026-12-14.md)
uses a decimal shift n = N−1, guard G, integer precision P and
C = 10¹². It sets P ≥ n log₂ 10 + G + 16 and rounds two positive
factors separately. Write x ≈ 2^P U and y ≈ 2^G 10ⁿ V, each with
absolute error at most one. The desired intermediate value is
floor(xy / 2^P) modulo 2^G. Only a strip of the multiplication table
can reach that window. We can bound the incoming carry from below.

## 1. Three diagonals at the 100M setting

Let B = 2^64 and let x and y have u and v base-B digits. Put
L = min(u,v), b = bit_length(L). Handle zero inputs separately.
The coefficient before carrying at index k is

    c_k = Σ_{i+j=k} x_i y_j,        0 ≤ c_k ≤ L (B−1)².

Choose a = max(0, floor((P−64−b)/64)) and
e = min(u+v−1, ceil((P+G)/64)). The [band kernel](../decimal_window_band.hpp)
accumulates only c_a through c_(e−1). Terms at k ≥ ceil((P+G)/64)
vanish modulo 2^(P+G). If a > 0, everything omitted below a sums to

    Σ_{k<a} c_k B^k ≤ L(B−1)(B^a−1) < 2^(b+64(a+1)) ≤ 2^P.

If a = 0 the missing sum is zero. The projected floor therefore
undershoots the exact floor by zero or one on the circle modulo 2^G.
This fact is essential near zero. The [synthetic tests](check_window_band.cpp)
include a product for which that one-unit error wraps the whole window.

At N = 100,000,000, P = 332,193,056, G = 96, P mod 64 = 32 and
b = 23. The band is exactly k = 5,190,515 through 5,190,517.
It takes about 15.6 million 64-by-64 products. Two 128-bit accumulators
sum the low and high words separately. A diagonal has at most L words
of each kind, and L is below 2^64. Adding the carry from the low sum
to the high sum also fits because c_k < 2^192. Combining the short
band with GMP propagates carries within the selected diagonals.

For the Chudnovsky factors, two input roundings cost less than one
scaled unit and the series tail costs less than another. For AGM
the two enclosed factors together cost less than two. Flooring costs
less than one unit in either case. Allow one additional unit for the
discarded lower band. If f is the returned residue and r = C f mod 2^G,
require min(r,2^G−r) > 4C before printing floor(C f / 2^G). Otherwise
double the guard and repeat, up to the documented cap. This path never
forms the full product, its high part, or the full low half.

For growing words of w = Θ(log N) bits and G = O(log N) the band has
constant width. It takes O(N/w) word products and additions. Even using
schoolbook O(w²) bit multiplication this part costs O(N log N) in the
indexed model. The two inputs still have Θ(N) bits. The bound describes
the projection alone. It gives no corresponding speedup guarantee for
producing those inputs.

## 2. Halving the initial precision of the square root

For the Chudnovsky path let D = 10005, y* = 2^G 10ⁿ √D and
m = ceil(P/2)+32. If m < n+G+8 use the original interval calculation.
Otherwise obtain an integer r within 1 of 2^m/√D by rounding an Arb
ball whose radius is checked to be at most 1/2. Form

    E = 2^(2m) − D r²,       A = 5ⁿ D r,       s = m−n−G.

One Newton correction followed by decimal scaling gives

    y₁ = (A + A E / 2^(2m+1)) / 2^s.

With t = √D r / 2^m the ratio y₁/y* is t(3−t²)/2 and
1 − t(3−t²)/2 = (1−t)²(t+2)/2. Since |t−1| ≤ 101·2^(−m),
the error is less than 2^(P−16+21−2m) < 2^(−58).

Only the highest m+24 bits of A enter the correction. Replacing A
there by its truncated value costs less than 2^(−m−23) relative to A,
and |E|/2^(2m+1) < 2^(7−m). Since A/2^s < 2^(P−8), the error is less
than 2^(P−24−2m). The code floors the signed correction before the
last shift, adding less than 2^(−s), and rounds once at the end.
With s ≥ 8 the total is below one. This proves the same integer input
bound used in section 1.

## 3. Reusing one reciprocal for the quotient

Let the exact numerator and denominator of the other scaled factor
before multiplication by 2^P be A₀ = 426880 Q and T₀, with
0 < A₀/T₀ < 0.043. Shift both down equally, truncating to integers
A,T so that T has B = P+20 bits. For small inputs without this much
precision the program uses the original Arb division. Truncation costs
at most 2^P·1.043/T < 2^(−18) in the final result.

Take m = ceil(P/2)+24. Round an Arb enclosure to obtain r with
|r − 2^(B+m)/T| ≤ 1. Calculate

    a = floor(A / 2^(B−m−8))
    x₀ = floor(a r / 2^(m+8))
    D = 2^m A − x₀ T
    u = floor(D / 2^(B−m−8))
    x = 2^(P−m) x₀ + nearest(u r / 2^(3m+8−P)).

The first floor on A changes its scaled estimate by less than
2^(−6), and the reciprocal error contributes at most A/2^B < 0.044.
The subsequent floor therefore gives |D| < 2T. The final correction
before rounding differs from 2^(P−m) D/T by at most
(2+2^(−6))·2^(P−2m), using the same reciprocal error and one signed
floor. Adding the final half-unit rounding and the initial truncation
still leaves less than one unit. Both corrections use exact integers
after the small interval reciprocal has been certified.

## 4. Eliminating the large divisions at the top of the series tree

The [edge multipliers](../decimal_window_edges.hpp) change the exact
Chudnovsky construction. Divide the m = K−1 nonconstant terms into
64 tiles, with the remainder added to the leftmost tile. The existing
[prime-power pairing rule](low_product_derivation_2026-12-14.md)
is used inside tiles. The outermost transfer products in each tile
are unnecessary. At the upper six levels retain only the numerator.

For a parent (l,h] with split c, let q = p^j for odd p and r = c mod q.
Let F(r) count the hits at ceil(q/6), ceil(q/2), ceil(5q/6) through
r, retaining only the middle hit for p = 3. Set

    f = F(r)
    g = F(r−(c−l)) if r ≥ c−l, otherwise 0.

If r + h − c ≥ q, the right interval contains the next denominator
multiple. In that case g numerator hits predate the parent. Include
p^g in the multiplier on the left numerator. Otherwise f−g hits in
the left interval remain unmatched and p^(f−g) multiplies the right
numerator. All other paired copies are internal and already cancel.
A coincident hit at q = 5 cancels even when a tile ends in a singleton.
For 3, the two extra denominator valuations are accounted for separately.

The left multiplier also includes

    2^(18(h−c)+3s₂(c)−3s₂(h)) · 10005^(3(h−c)) · 3^(s₃(c)−s₃(h)),

where s denotes digit sum in the indicated base. This is the ratio
of the closed-form denominators at h and c. The tree reconstructs the
global denominator just once. At each upper node perform two products
and an addition with these multipliers. A sieve up to 6m covers all
possible numerator primes. All multipliers are built within the request.
For K ≤ 16384 or fewer than four workers the original split is used.

The six replaced levels improve constants. The lower tree still gives
a conservative O(M(N log N) log N) estimate per pass, hence
O(N log³ N) under quasilinear multiplication. Storage is conservatively
O(N log N) bits plus arithmetic workspace for fixed worker count.
The new exact split was tested against the original multinomial formula.

## 5. A separate construction with no Chudnovsky series

[Squared means](../decimal_extract_means.cpp) starts from
X = a² = 1, Y = b² = 1/2, t = 1/4 in the Gauss–Legendre identity.
For each k define

    A = (X+Y)/2,   Y' = √(XY),   X' = (A+Y')/2,
    t' = t − 2^k (X'−Y').

Indeed X'−Y' = (a−b)²/4. The correction is obtained by subtraction
and the initial reciprocal square root is gone. Put d = X−Y. Then

    d' = d² / (4(√X+√Y)²) ≤ d²/8.

Starting with e = 1 for d ≤ 2^(−e), update e' = 2e+3. If
e' ≥ P+k+16, stop before evaluating the next radical. The limiting
mean squared lies between A−2d' and A−d', and the remaining t
correction is bounded by 2^(k+1) d' by geometric summation. The
program adds these bounds to Arb balls and applies the same radius
check before rounding both auxiliary factors. It uses the original
three-product projection and its three-unit certificate.

There are O(log N) iterations using O(N)-bit numbers. With fast
division and square root this costs O(M(N) log N), hence O(N log² N)
for one logarithmic-guard pass. Live operands use O(N) bits plus
workspace. The cost of the remaining radicals dominates at 10M.

The [angle cost analysis](angle_cost_research_2026-12-14.md) studies a
different possible route to O(N log N). It gives a weaker sufficient
height condition and a limitation for a class of dense polynomial
correction schedules. It supplies neither the required approximation
to π/4 nor a lower bound for general digit extraction.

