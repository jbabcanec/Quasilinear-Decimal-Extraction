# A decimal window from sampled waves

14 December 2026 · [C++](../decimal_extract_orbit.cpp) ·
[General filter](orbit_packets.md) · [Benchmarks](orbit_2026-12-14.md)

This approach uses finite sampling on a circle. The integral giving the
mean of an odd cosine power contains 1/π. Ratios of all its Fourier
coefficients are rational. Filtering in angle space lets us recover the
normalization from a sparse set of integer frequencies, then project two
rational contributions directly into the decimal window. The executable
uses integer arithmetic throughout the calculation of the digits.

The [Cauchy lattice note](cauchy_lattice.md) obtains the related
every-second-frequency formula by moving the poles of a rational
quadrature rule. Another [direction-based alternative](wild_dynamics.md)
uses a rotating state. These are experiments with no claim of priority.

## 1. The spectrum

Define F_m(x)=cos(x/2)^(2m−1) **on [−π,π]** and extend periodically with
period 2π. Equivalently take |cos(x/2)|^(2m−1). Write A_k(m) for π
times the complex Fourier coefficient, so that

    A_k(m) = ∫₀^π F_m(x) cos(kx) dx,      A_(−k)=A_k.

Integrating the odd cosine power at k=0 gives

    A₀(m) = 4^m / (m binom(2m,m)).

Integrate the derivative of cos(x/2)^(2m) sin((k−1/2)x) from 0 to π.
Both boundary terms vanish. The product-to-sum identities give

    (2m+2k−1) A_k(m) = (2m−2k+1) A_(k−1)(m).

In particular, an equivalent signed product formula is

    A_k(m) = (−1)^k 2 (2m−1)! / ∏_{r=1}^m ((2r−1)²−4k²).

This follows by checking the same initial value and ratio. For k≥m
the product, or the beta integral, gives

    A_k(m) = (−1)^(k−m) 2^(1−2m) ∫₀¹ t^(k−m−1/2) (1−t)^(2m−1) dt.

These coefficients are absolutely summable. One can interchange the
Fourier expansion with any of the finite averages used below.

## 2. Two exact sampling rules

The mean of exp(ikx) over the f equally spaced angles 2πj/f is one
if f divides k and zero otherwise. In the first rule sample F_M at
three angles. The values are 1 and twice (1/2)^(2M−1). Thus

    π = 3 Σ_{j∈ℤ} A_(3j)(M) / (1+2^(2−2M)).                    (1)

At six angles F_M has two unwanted irrational values. Multiply the
wave by a polynomial that vanishes exactly there. Use

    g(x) = F_(M−1)(x) (4cos²(x/2)−3) = 4 F_M(x) − 3 F_(M−1)(x).

It equals one at zero, vanishes at ±π/3 and π, and takes the value
−2^(4−2M) at ±2π/3. Its average on the six angles is (1−2^(5−2M))/6.
Using the product formula to shift m down by one gives

    4 A_k(M) − 3 A_k(M−1) = A_k(M) U(k) / H,
    U(k)=(2M−1)(2M−5)+12k²,        H=(2M−1)(2M−2).

Consequently

    π = 6 Σ_{j∈ℤ} U(6j) A_(6j)(M) / (H (1−2^(5−2M))).          (2)

No square roots, trigonometric approximations or numerical π constants
are needed to evaluate (1) or (2). The default is (2). The CLI option
`--fold=3` selects (1) with U=H=1.

## 3. A rigorous cutoff

Write n=N−1 for the decimal shift and G for the binary guard. Set

    D = ceil(3321929 n / 1000000) ≥ n log₂ 10,
    E = D + G + (5 for stride 3 or 12 for stride 6),
    J = 4 ceil(5E/152),        M=2J.

The upper approximation to log₂ 10 can be checked by comparing
10^1000000 with 2^3321929. Here J≥4. Retain all selected harmonics
through |k|≤3J. The number of positive retained frequencies is J
for (1) or J/2 for (2).

For i=0 or 1 set T_i=Σ_{k≥3J+1}|A_k(2J−i)|. Summing the geometric
progression inside the beta integral yields

    T_i = 2^(1−4J+2i) ∫₀¹ t^(J+i+1/2) (1−t)^(4J−2i−2) dt.

Remove [t(1−t)^4]^(J−1), bounded by (256/3125)^(J−1) since the
maximum is at 1/5. The two remaining integrals are 16/315 and 2/7.
With R=16/3125 this gives T₀<1.25 R^J and T₁<28 R^J. The error of
(1) is at most 6T₀<8 R^J. For (2) it is bounded by

    12 (4T₀+3T₁) / (1−2^(5−4J)) < 1100 R^J.

Since 16^5·2^38 < 3125^5, R^J<2^(−7.6J). The construction guarantees
7.6J≥E. Both tail errors after multiplication by 10^n are below
2^(−G). Each additional step of the stride-six cutoff thus corresponds
to at least 15.2 bits in the exponential decay bound, apart from
fixed safety margins. This counts selected frequencies, not CPU work.

## 4. Exact interval sums and the decimal certificate

Let w_k=A_k(M)/A₀(M). The interval l<j≤h is represented by (P,Q,T)
with Q>0 such that

    P/Q = w_(fh)/w_(fl),
    T/Q = Σ U(fj) w_(fj) / w_(fl).

Each step has f linear factors in P and Q. Adjacent triples merge as

    (P₁P₂, Q₁Q₂, T₁Q₂+P₁T₂).

One divisibility rule shortens all intermediate products. For s=f(h−l)
let D(s) be the odd part of s! / lcm(1,…,s). Before cancellation every
summand of T has two progressions of odd factors of total length s.
A prime power q=p^a with p odd divides at least floor(u/q) factors
of any such progression of length u. Thus both progressions together
supply at least max(0,floor(s/q)−1) copies for this power. Summing
over a proves divisibility by D(s) for P,Q,T. The same argument works
for the growing filter since the weights are integers.

At a merge of lengths a,b divide by D(a+b)/(D(a)D(b)). For each
odd prime power the exponent increment is 0, 1 or 2 and it vanishes
for q>max(a,b). The two fixed leaf divisors are D(3)=1 and D(6)=3.
The sieve and all required divisors are built during the query.
The `--plain` option disables this cancellation for a control.

Keep two separate upper triples. Write C for the full positive
scale multiplying Σ U(fj) w_(fj) in (1) or (2), including A₀(M).
The retained shifted sum has the following two contributions.

    10^n C (U(0) Q₁ + 2T₁)/Q₁,
    10^n C (2P₁ T₂)/(Q₁ Q₂).

For each signed rational x/y, y>0, compute floor(2^G (x mod y)/y)
with a nonnegative remainder. Add these two integers modulo 2^G
to obtain z. The two floors cost less than two units and the
analytic tail less than one. The circular error is below three
units. With c=10^12 return floor(cz/2^G) padded to 12 digits only
if the remainder of cz modulo 2^G is more than 3c from both ends.
Otherwise retry at double G. No division of the complete sum, full π
value, or decimal prefix is required. The executable rejects unresolved
cells past 4096 guard bits and accepts indices up to 500 million
subject to machine resources.

## 5. Work per pass

With logarithmic guard there are Θ(N) frequency steps for either
fixed stride. A node spanning s linear factors uses O(s log N) bits
before cancellation plus O(log N) for weights. For the normalized
products subtract log₂ D(s)=s log₂ s−O(s), from the factorial estimate
and the Chebyshev bound on the lcm. This leaves O(s log(N/s)+s+log N)
bits in each triple at the relevant widths. The two top denominators
therefore have O(N) bits. This describes intermediate lengths, not
a total running time.

Under a fixed worker count and same-order fast division a conservative
bound is O(M(N log N) log N) work per pass. With M(b)=O(b log b)
this is **O(N log³ N)**. A standard sieve, construction of the divisors
on the O(log N) distinct widths, and the final remainders fit that
budget in the indexed model. A conservative storage bound is O(N log N)
bits plus arithmetic workspace. Stride six halves the number of
noncentral samples relative to stride three for the same J, but doubles
the number of factors per step. The [growing Chebyshev filter](orbit_packets.md)
takes this distinction further.
