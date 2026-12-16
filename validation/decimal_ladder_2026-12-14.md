# A family of decimal logarithm series with root radii tending to one

14 December 2026 · Experimental derivation and exact small checks

The parameter K controls the number of decimal arctangents used to approximate an
angle. They are absorbed into a single integer recurrence. The construction makes the
range of terms with a residual power of ten arbitrarily short relative to the requested
position. Its cost is a growing recurrence degree. This note establishes the identities
and denominator bounds only. The straightforward Python recurrence is expensive. The [C++ measurement note](trace_extraction_2026-12-14.md) covers a faster projection at fixed degree.

## 1. Exact construction

Write alpha_k = atan(10^(-k)). Take c_1 = 8. For k from 2 through K choose the
integer c_k in [-6,6] minimizing the absolute residual angle after subtracting
c_k alpha_k. Start with z = 1+i and at each step multiply z by

    (10^k - sign(c_k) i)^|c_k|.

The product is an exact Gaussian integer x+iy. The choice can use the minimum
of |Im z|/Re z among the trial products, compared as fractions. These products
have positive real part. In fact |pi/4 - 8 alpha_1| < alpha_1/2, which follows
directly from 3.14 < pi < 3.15 and 0.0996 < alpha_1 < 0.1. At later steps
alpha_(k-1) <= 10 alpha_k by concavity of atan on the positive real axis.
Thus the previous residual is at most 5 alpha_k. Every trial is in the right
half-plane, and rounding the quotient by alpha_k leaves at most alpha_k/2.
Consequently

    theta = arg(x+iy) = pi/4 - sum_{k=1}^K c_k alpha_k,
    |theta| <= alpha_K/2,     |y|/x < 10^(-K).

Choose a degree d and a positive integer r. Set A = r x - 10^d and B = r y.
Use signed decimal digits in [-5,4] to represent both A and B in d digits,
padding on the left. If either fails to fit, discard the candidate. Precisely,
take the low digit t = ((a+5) mod 10)-5 and replace a by (a-t)/10 at each step.
Pair the digits at each place into a Gaussian integer a_j with the A digit as
real part, working from most to least significant in the polynomial

    P(X) = X^d + a_1 X^(d-1) + ... + a_d.

By construction P(10) = r(x+iy). In particular sum |a_j|/10^j <= sqrt(50)/9 < 1.
For 0 <= t <= 1/10, the polynomial 1 + sum a_j t^j stays in the open right
half-plane. Its logarithm at 1/10 has imaginary part theta with no branch ambiguity.

Define

    Q(X) = product_k (X^k + sign(c_k)i)^|c_k|,
    F(X) = P(X) Q(X),    D = deg F = d + sum k |c_k|.

Zero-exponent factors are omitted. F(10) is a positive integer times 1+i.
The normalized factors from Q have logarithm imaginary parts summing to
sum c_k alpha_k. Together with theta this gives exactly pi/4, including the
correct branch. Let S_m be the sum of the m-th powers of the d roots of P,
counting multiplicities. The root sum for F is

    U_m = S_m + sum_{k|m} k |c_k| (-sign(c_k)i)^(m/k).

All Q roots have modulus one. If all P roots have modulus below rho < 10,
expanding the logarithms from t=0 proves the single real series

    pi = -4 sum_{m>=1} Im U_m / (m 10^m).

These coefficients are integers. Newton's identities give

    S_m = -sum_{j=1}^{min(m-1,d)} a_j S_(m-j) - [m<=d] m a_m.

Thus one need never represent the algebraic roots to evaluate a window.
For example K=1, d=11 and r=679 give descending coefficients of P

    1, 0, -i, -1-2i, 2+i, -3-4i, -2i, -3+3i, -1, 2-2i, -4, -1-i.

The exact identity P(10)=679(1+i)(10-i)^8 gives Q(X)=(X+i)^8.

## 2. Why rho can tend to one

A guaranteed choice is d = number of decimal digits of x + K + 2, where the
digit count applies to x alone. Take r nearest to 10^d/x. Then

    |A| < 10^(d-K-2)/2,    |B| < (1 + 10^(-K-2)/2) 10^(d-K).

The h = d-K+1 low signed digits cover every integer from
-5(10^h-1)/9 to 4(10^h-1)/9 by the digit recursion. Hence both numbers
fit there, so a_1 through a_(K-1) vanish. The degree is O(K^2), since
log10 |x+iy| <= log10 sqrt(2) + sum |c_k| log10 |10^k+i| = O(K^2).
For any R>1,

    sum_{j=1}^d |a_j| R^(-j) <= sqrt(50) R^(1-K)/(R-1).

When the right side is below one, no root has modulus >= R by the triangle
inequality. Taking R = exp(2 log(K)/K) makes it tend to zero, using natural
logarithms. In particular rho = 1 + O(log(K)/K) is achievable.
This proves an asymptotic statement without any search or numerical root tests.

## 3. Direct window, tail and residual denominator

Set n = position - 1 and choose a guard G. For 1 < rho <= 2, truncate after M
satisfying

    8 D 10^n 2^G (rho/10)^(M+1) < 1.

Since |U_m| <= D rho^m, the shifted omitted tail is below 2^(-G) by a
geometric bound. For every retained m set

    L_m = m 10^max(0,m-n),
    b_m = (-4 Im U_m) 10^max(0,n-m) mod L_m.

Sum floor(2^G b_m/L_m) modulo 2^G. The true fractional value is within
(M+1)/2^G on the circle, so accept only if this entire interval is strictly
inside one decimal cell. The Python check reports an assertion failure upon
rejection. A production implementation should increase G and recompute M.

All m <= n use only the ordinary denominator m in this projection. If M = n+h,
the remaining h terms have a common denominator dividing

    10^h lcm(n+1,...,n+h).

For h>=1 the latter LCM divides binom(n+h,h) lcm(1,...,h). Indeed a prime
power q<=h occurs at least floor(h/q) times in the interval, so after omitting
one entry of maximal valuation at least floor(h/q)-1 occurrences remain.
This accounts for the prime valuations of h!/lcm(1,...,h). The residual
denominator therefore needs O(h log(2+n/h)) bits by the binomial estimate
and the Chebyshev bound. With the least sufficiently large M above,

    h = O(n log(K)/K + G + log(K+2))

for large K. If K grows with n, log K = o(n), and G = o(n), this part has
sublinear bit length. The word terms and the work of computing their coefficients
remain. No time or peak memory bound for a fast implementation follows merely
from this denominator estimate.

## 4. Exact examples and reproducibility

The exploratory search used the greedy c_k. With L the decimal digit count of x,
try d from L+K-1 through L+K+3 and r within four integers of the nearest
integer to 10^d/x. Compare feasible polynomials numerically by maximum root
modulus. The degree-11 example was included separately. No global optimality is
claimed. The reproducible checks in formula_ladder.py use only integer arithmetic
and exact fractions, including the certificates for all selected radius bounds.

| K | d | r | strict upper rho | root squarings |
|---:|---:|---:|---:|---:|
|1|11|679|1.620|10|
|1|12|6797|1.600|9|
|2|14|6797|1.574|10|
|3|22|679481|1.449|9|
|4|24|67948106|1.436|11|
|5|49|67948106|1.339|10|
|6|57|6794810652|1.305|10|
|7|85|6794810652|1.256|10|
|10|156|67948106528155|1.212|10|

The first ten c_k are 8, -1, -2, 0, 5, -1, -4, 1, -1, 5.
For each selected row the checker starts from a_0 = 1 and iterates Graeffe's
root-squaring transform. The new descending coefficient at index k is

    sum_j (-1)^j a_j a_(2k-j)

over legal indices, by multiplying P(sqrt X) and (-1)^d P(-sqrt X).
After e rounds, let T = floor(rho^(2^e)), computed as an exact quotient.
The check demands

    T^d - sum_{j=1}^d (|Re a_j|+|Im a_j|) T^(d-j) > 0

for the transformed coefficients, proving the original radius bound.

Run python -B validation/formula_ladder.py from the repository root. Nine certificates and
126 direct window comparisons passed using the fourteen archived positions up to
504 in validation/atom_extract_2026-12-14.json. Each comparison computes only
the requested residue with G=96. These small examples test the algebra.
They provide no speed comparison.

## 5. A stronger denominator bound for the entire P correction

Separate the unit-radius Q factors, which require only the ordinary decimal
arctangent word sums and a short geometric tail beyond n. Suppose J is the
first index with a_J nonzero. The guaranteed choice in Section 2 has J>=K.
For A(t) = sum_{j=1}^d a_j t^j the formal identity

    sum_{m>=1} (S_m/m) t^m = -log(1+A(t))
                           = sum_{l>=1} (-1)^l A(t)^l/l

shows that S_m vanishes below J. More generally only l<=floor(m/J)
contributes to the coefficient of t^m. Since A has Gaussian integer
coefficients, both components of S_m/m have denominator dividing
lcm(1,...,floor(m/J)), with the empty LCM interpreted as one.
The denominator also divides m because S_m is a Gaussian integer.

This is useful for prime projection. For a prime p dividing m to exponent e,
the component denominators need at most the exponent

    min(e, floor(log_p(floor(m/J))))

when m>=J. In particular no prime above M/J is needed in the P correction
through M. After shifting by 10^n, a common denominator for the whole P
correction, including its early terms, is

    10^h lcm(1,...,floor(M/J)),  h = max(0,M-n).

This takes O(h+M/J) bits, improving Section 3 for the guaranteed construction.
The example polynomials were optimized for radius rather than J, so use their
actual first nonzero coefficient. This argument bounds the output size of
the rational projection and does not bound the cost of producing its numerator.
