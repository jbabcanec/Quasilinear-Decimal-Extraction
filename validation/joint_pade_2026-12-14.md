# A single real denominator for the three 41 tails

14 December 2026 · Theory only. No execution or speed claim.

The 41 part of the direct three-term π identity currently uses three
reciprocal progressions at each geometric index. They have the same
argument. A Jacobi–Piñeiro polynomial lets one real denominator cancel
moments for all three. This note derives the rational approximation,
a bound on its error **after the decimal shift**, and a way to estimate
the arithmetic cost before implementing it. The polynomial family is
classical. No priority claim is intended.

## 1. Shift first, and keep the existing word region

Use n=N−1, B=640000, v=−B, L=floor(n/10), K=10^n/v^L.
Then K=(−1)^L 2^(n−10L) 5^(n−4L) is an integer. The 41 contribution
to π is 4 Im Σ z^j/j with z=(−1−i)/40 and z^4=1/v. Keep the first
4L powers using the existing modular method. For large n all their
nonzero coefficients have nonnegative exponents in 2 and 5 after the
decimal shift. An exact rational fallback covers any small indices.

Set αᵢ=L+i/4 for i=1,2,3, w=(800,−40,1), and define

    Iᵢ(v) = ∫₀¹ t^(αᵢ−1)/(v−t) dt.

The rest of the shifted 41 contribution is exactly

    20 K Σᵢ wᵢ Iᵢ(v).

Indeed 4 Im(z,z²,z³)=(−800,40,−1)/8000, the denominators are
4(L+k)+i, and expanding 1/(v−t) contributes v^(−k−1).
All three integrals are real. This identity leaves the 5 and 99
contributions untouched.

## 2. Simultaneous moment cancellation

Choose r≥1, m=3r. Define the real polynomial

    Q(t) = Σ_{j=0}^m q_j t^j,
    q_j  = (−1)^j binom(m,j) ∏ᵢ binom(αᵢ−1+j+r,r).

Here binom(x,r) is the falling product divided by r!. Set

    Pᵢ(v) = ∫₀¹ t^(αᵢ−1) [Q(v)−Q(t)]/(v−t) dt.

For s≥0, divide the degree-m polynomial in j given by the product
of the three binomials by j+αᵢ+s. The alternating binomial sum kills
the polynomial quotient, of degree at most m−1. The remainder
evaluates the product at j=−αᵢ−s. The remaining reciprocal sum is
the beta integral. This gives the exact moment

    ∫₀¹ t^(αᵢ+s−1) Q(t) dt
      = (−1)^m Beta(αᵢ+s,m+1) ∏λ binom(s+αᵢ−α_λ,r).

The factor with λ=i vanishes for every s<r. Consequently all three
errors start at order |v|^(−m−r−1) after division by Q(v).
Every term of Q(−B) has the same sign.

## 3. One recurrence for the required linear combination

Normalize all coefficients by q_m, so start q_m=S_m=1, P_m=0.
Descend from j=m to 1, using the old right-hand values throughout.

    a_j = −j/(m−j+1) ∏ᵢ (αᵢ+j−1)/(αᵢ+j+r−1)
    d_j = Σᵢ wᵢ/(αᵢ+j−1)
    q_{j−1} = a_j q_j
    S_{j−1} = a_j q_j + v S_j
    P_{j−1} = P_j + d_j S_j

Then S₀=Q(v)/q_m and P₀/S₀=Σᵢ wᵢ Pᵢ(v)/Q(v).
In fact S_j is the normalized sum of coefficients at indices ≥j
with powers starting at zero. The last equation adds the integral
of the corresponding monomial from the divided difference.

For a direct request, form 20 K P₀/S₀, reduce modulo one with signed
integer arithmetic, and round with a certified error allowance. No
decimal prefix of π or prepared approximation enters the calculation.

## 4. Error budget

Let C=∏λ binom(α_λ−1+4r,r). For each i the absolute error before
multiplying by its weight and 20 K is at most

    B^(−4r−1) Beta(αᵢ+r,3r+1) / C
       × ∏λ binom(r+αᵢ−α_λ,r) × (40/39)^(3r+3).          (1)

To see this, expand the residual integral as a series and take
s=r+h. Its beta factor decreases. Each binomial grows relative to
h=0 by at most 2^h binom(r+h,h), since the parameter differences
are at least −1/2. For nonnegative x_h, Σ x_h³ ≤ (Σ x_h)³.
Apply this to x_h=(2/B^(1/3))^h binom(r+h,h), using
2/B^(1/3)<1/40. Finally Q(−B)≥C B^(3r) before normalization.

A sufficient schedule is r=ceil(n/70) for large n. The following
finite bound avoids evaluating generalized binomials. For r≥8,
L≥7r−7, so C≥binom(10r,r)^3 and
1/Beta(αᵢ+r,3r+1)≥binom(10r,3r). The entropy bound
binom(a,b)≥2^(a H₂(b/a))/(a+1) gives a combined lower bound
2^(22r)/(10r+1)^4. Also |K|≤2^9 5^(42r+4) and
5^(26r)/2^(40r)<2^(21r). The three remaining binomials are
each at most r+1, and (40/39)^(3r+3)<2^(r/2) for r≥8.
Since the absolute weights sum to 841, the total shifted error is below

    2^(14−r/2) (r+1)^3 (10r+1)^4.                         (2)

Use the ceiling of each binary logarithm on the polynomial factors
to check the guard without building the full powers. If the inequality
fails use (1) with a larger r, or fall back to the original certified
method. Allow for floors and all other series errors in the final
decimal-cell test. A small series error alone never certifies a digit.

## 5. Where the cost could go

At N=100,000,000 the [measured speed run](speed_extraction_2026-12-14.md)
used 7,223,149 grouped indices. Here r=1,428,572 and m=4,285,716.
That is 40.7% fewer indices. At equal total auxiliary costs the
new recurrence can spend at most 1.685 times the old average work
per index just to break even. A transfer now has three coordinates
and rational coefficients. Counting indices alone gives no speedup.

For a block of consecutive j values an exact common denominator for
the entire transfer divides the following product, after stripping
the constant factor 2 from the second progression. Write

    cᵢ(j)=4L+4j+i−4,  u₁=c₁,  u₂=c₂/2,  u₃=c₃.

Use the product of the LCM of m−j+1, the three separate LCMs of
uᵢ(j+r), and one LCM over all uᵢ(j) in the block. Each triangular
matrix path uses a consecutive product of a_j, an integral power
of v and at most one d_j. For each prime power the counts in j
and m−j+1 differ by at most one on any subinterval. The same holds
for uᵢ(j) and uᵢ(j+r) for odd primes since their steps are units,
and these progressions are odd. This proves the denominator bound
even after summing paths. The LCM for d_j covers all three rows.
The five LCMs are multiplied, so repeated primes across them are safe.

A width-h block therefore needs O(h(1+log(n/h))) denominator bits by
the [short-interval LCM bound](cold_extraction_2026-12-14.md).
The extra numerator cost has the same order. In any path the product
of j/(m−j+1) is bounded by binom(m,k) for its run length k≤h,
the other ratios are at most one, powers cost O(h) bits, and there
are polynomially many paths. This suggests the existing O(N log³ N)
one-pass bit budget with fixed parallelism and O(N) live data plus
arithmetic workspace if the same prime-power cancellation trees are
used. It offers no smaller exponent. The first useful cost comparison
is the total large-product and exact-division sizes of the triangular
merges against the current two-coordinate merges.

## 6. The budget for actually beating y-cruncher

In the median 100M speed sample, the word phase took 0.315 s, the 41
group took 6.420 s and the 5 group took 4.446 s. The latter started
after 1.983 s of 41 block construction. The groups share workers.
These durations overlap and change when work is removed. At frozen
timings, matching a 3.633 s reference leaves only about 3.31 s for
the whole overlapping part. Even a hypothetical proportional reduction
of the 41 group to 59.3% of its duration leaves 3.81 s on that group
alone. The 5 group needs attention too.

The same construction applies to the 5 tail with one weight,
α=floor(n/2)+1/2, v=−25, m=r, and outside multiplier
(8/5) v 10^n/v^floor(n/2). This follows by expanding
16 atan(1/5). For this one weight the last factor of (1) becomes
(25/24)^(r+1) by summing the single binomial series. Replace
4r by 2r and 3r by r in the other factors, with the same change
in C. The scaled exponential cost in bits, with r/n=δ, is

    1 − 2δ log₂25 − 2(1/2+2δ) H₂(δ/(1/2+2δ)) + δ log₂(25/24).

It is negative at δ=1/18. Thus about 5.56 million steps at 100M
are a plausible second target versus 11.95 million Euler terms.
Use the finite one-weight bound for certification. Neither candidate
has been timed. The real question is whether the extra rational
arithmetic fits inside the saved work.
