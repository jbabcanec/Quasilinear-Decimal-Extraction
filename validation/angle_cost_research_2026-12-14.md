# When can decimal angle corrections have linear total packed length?

14 December 2026 · Mathematical research note, without independent review

Two results narrow the search in the [short-angle criterion](short_angle_criterion_2026-12-14.md).
First, one can replace its input-length budget by a weaker, explicit
cyclotomic budget. This captures **all** cancellation from dividing a
Gaussian product by the gcd of its coordinates. Second, any monotone
[packed ladder](packed_ladder_2026-12-14.md) using the usual dense widths
has only a bounded number of stages if its aggregate width is linear.
There is a quantitative requirement on the accuracy of an exceptional
stage. Neither result constructs the missing approximation to π/4.

## 1. Exact height up to absolute constants

For a finite vector of signed integers c, put

    z = (1+i) ∏_k (10^k − sign(c_k)i)^|c_k|,      k ≥ 1,
    z° = z / gcd(|Re z|, |Im z|),
    χ(q) = (−1)^((q−1)/2) for odd q,
    a_d = Σ_{q odd} χ(q) c_{dq},
    Λ = Σ_d φ(4d) |a_d|.

Here φ is Euler's totient. The transform is invertible by Möbius
inversion on odd multiples,

    c_k = Σ_{q odd} μ(q) χ(q) a_{kq}.

With natural logarithms and the Gaussian norm Nm(w) = |w|², the bound is

    log Nm(z°) = Θ(1 + Λ).                                      (1)

The indices and exponents need no a priori bounds for (1).

**Proof.** Write G_k = 10^k − i. Any odd prime p dividing some
Nm(G_k) = 10^(2k) + 1 satisfies ord_p(10) = 4d for exactly one d,
and occurs precisely at k = dq with q odd. In particular p ≡ 1 mod 4.
Of the two conjugate Gaussian prime factors above p, orient the first
to divide G_d. They cannot both divide G_d since its imaginary part
is −1. Modulo the first prime, 10^(dq) equals i^q, so χ(q) gives the
orientation at k = dq. Conjugating a factor reverses its orientation.
Put v_p = ν_p(10^(2d)+1). Lifting the exponent for odd q gives

    ν_p(10^(2dq)+1) = v_p + ν_p(q).

Removing the real gcd deletes equal numbers of the conjugate primes.
The remaining signed difference of exponents over p is therefore

    v_p a_d + Σ_{e≥1} a_{d p^e}.                                (2)

Indeed χ(p) = 1, and each multiple of p^e in q contributes once.
The factor 1+i contributes exactly log 2 to log Nm(z°).

Let Φ denote the cyclotomic polynomial. The identity

    10^(2k)+1 = ∏_{q|k, q odd} Φ_{4k/q}(10)

and the same valuation formula show that p contributes exponent v_p
to Φ_{4d}(10), exponent one to each Φ_{4dp^e}(10) for e≥1, and
nothing elsewhere. This also follows by odd-divisor Möbius inversion.
Consequently the sum

    T = Σ_k |a_k| log Φ_{4k}(10)

counts all the terms of (2) separately in absolute value, weighted by
log p. The total weight of the e≥1 terms is at most

    Σ_k |a_k| log k,

since a given p contributes to such a k at most once and then divides k.
The triangle and reverse triangle inequalities give

    T − 2 Σ_k |a_k| log k ≤ log Nm(z°) − log 2 ≤ T.             (3)

The divisor formula for Φ gives

    |log Φ_m(10) − φ(m) log 10|
      ≤ Σ_{j≥1} −log(1−10^(−j)) ≤ 10/81 < 1/8.

Also φ(m) ≥ √(m/2), by multiplying the prime-power inequalities
for φ(m)²/m. Only the factor at 2 can be below one. Thus
2 log k ≤ (4/e)√k ≤ (4/(e√2)) φ(4k). Since
log 10 − 1/8 − 4/(e√2) > 0, (3) proves (1).

## 2. A relaxed sufficient criterion

Retain the angular error bound, unwrapped branch test, generation cost
and guard assumptions of the short-angle note. Replace its condition
Σ k|c_k| = O(H) by

    Λ = O(H).                                                   (4)

This still suffices for the single-polynomial correction. To check
the construction costs, use the classical estimate
k/φ(k) = O(log log(k+3)). It follows by splitting the prime factors at
log k, applying Mertens' product estimate below the split, and noting
that at most log k / log log k distinct factors exceed the split.
The crude φ(4d) ≥ √(2d) first gives d = O(H²) on the support of a.
Applying the sharper estimate then gives

    max{k : c_k ≠ 0} = O(H log log(H+3)),
    W = Σ_k k|c_k|
      ≤ Σ_d |a_d| d Σ_{q|d} 1/q
      ≤ Σ_d |a_d| d²/φ(d)
      = O(H (log log(H+3))²).

If a is supplied instead of c, the inverse transform can be evaluated
by scanning multiples up to its largest index. This takes O(K log K)
word additions at index bound K after sieving μ. All partial sums fit
O(log n) bits. With H = Θ(√(n log n log log n)) and the small-prime
threshold D = floor(n^(1/5)) from the short-angle note, K D² = o(n).
The earlier [grouping estimates](nlogn_reduction_2026-12-14.md) still
apply at this K, and the divisor sums are bounded by W.

Build the unreduced z by a balanced product tree and divide by the gcd
of the coordinates once. Both operations together take
O(M(W+1) log(W+2)) bit operations under the fast arithmetic assumptions,
which is o(n log n). The reduced Gaussian integer has O(H) bits by (1)
and the same argument. Use it in place of z in the single-polynomial
construction. The resulting packed width bound is unchanged.

This relaxation can be strict as a height test. Take an odd squarefree
d equal to the product of all odd primes through x, and a_d = 1 with
the rest zero. Then

    W / Λ = (1/2) ∏_{3≤p≤x, p prime} (1+1/p)/(1−1/p)
          = Θ((log x)²).

The equality uses odd Möbius inversion and the estimate follows from
Mertens' product and convergence of Σ_p 1/p². This example concerns
height only. It does not satisfy the required approximation to π/4.

**Counting obstruction.** Even with unrestricted indices and full gcd
cancellation, at most exp(O(√H)) vectors give log Nm(z°) ≤ H. To see
this, first note that the number of d with φ(4d) ≤ y is O(y). In fact

    Σ_{k≤X} (k/φ(k))² = O(X).

Expand (k/φ(k))² as a sum over squarefree divisors, with factor
(1−1/p)^(−2) − 1 = O(1/p) at p. Averaging the divisor sum gives a
convergent product of factors 1+O(1/p²). For d in [2^j y,2^(j+1)y)
with φ(4d) ≤ y, the summand (d/φ(d))² is at least 2^(2j), giving
O(y/2^j) such d. Sum the bands and include d < y.

It follows by partial summation that Σ_d exp(−t φ(4d)) = O(1/t)
for t>0. Thus the logarithm of the partition majorant

    ∏_d (1−exp(−t φ(4d)))^(−2)

is O(1/t) by expanding each logarithm and summing Σ_{j≥1} 1/j².
The two copies allow positive and negative parts. Take t = H^(−1/2),
multiply by exp(O(tH)), and use (1) and invertibility of the transform.
This proves the count. In particular the total length of intervals of
radius 10^(−H) around all these angles tends to zero exponentially.
It says nothing decisive about any one specified target angle.

## 3. A necessary exceptional step in a dense ladder

For a nonzero Gaussian integer w write h(w) = log₁₀|w°|.
Suppose an initial angle θ₀ = arg z has 0 < |θ₀| ≤ 1/10.
Use exact Gaussian angle corrections g₁,…,g_s, with

    θ_j = θ_{j−1} − arg g_j,       |θ_j| ≤ |θ_{j−1}|,
    θ_s = 0,                     H_j = −log₁₀|θ_j|  for j<s.

Stop at the first zero and omit zero corrections. Use the actual small
arguments in these equations. Define a normalized charge

    B = Σ_{j=1}^s h(g_j) / H_{j−1}.

In the dense accounting under consideration a stage uses degree d_j,
radix 10^b_j and a per-entry precision of order n b_j / H_{j−1}.
If the polynomial is monic with coefficient magnitudes ≤10^b_j,
its value at that radix has modulus ≤3·10^(d_j b_j). Its primitive
Gaussian representative is no larger, even if the value includes a
real scale. Therefore this particular packed-width budget is at least
a constant times n B. This argument assumes those dense widths are
charged. It is not a lower bound on algorithms that avoid them.

Each correction has |arg g_j| ≤ 2·10^(−H_{j−1}). Its primitive
imaginary coordinate is a nonzero integer. Hence

    h(g_j) ≥ H_{j−1} − log₁₀ 2 ≥ H_{j−1}/2,    s ≤ 2B.          (5)

The initial primitive height satisfies h(z) ≤ Σ h(g_j), since the
product of the primitive factors is an integer multiple of z°.
In particular h(z) ≤ B max_{j<s} H_j.

If h(z) > B H₀, at least one intermediate step exists. Put

    E = max_{1≤j<s} H_j / h(g_j).

For each such j, H_j / H_{j−1} ≤ E B. The maximum H_j exceeds H₀,
so E B > 1. Multiplying these inequalities and using (5) yields

    E ≥ (h(z)/(B H₀))^(1/(2B)) / B.                            (6)

Consequently, if total dense width is O(n) while h(z)/H₀ diverges,
some intermediate refinement must achieve a number of accurate digits
polynomially larger than the correcting factor's own decimal height.
Any schedule with uniformly bounded H_j / h(g_j) is excluded in that
regime, even if its degrees, radices and relative improvements vary.
Equivalently, such a schedule needs B = Ω(log(h(z)/H₀)) when this
ratio diverges. For the last assertion use log u ≤ u/e and sum
log(H_j/H_{j−1}) ≤ (E/e) h(g_j)/H_{j−1}. This gives
h(z)/H₀ ≤ B exp(E B/e).

If the last residual is dropped by a certified small-angle estimate
instead of exact termination, (5) still applies. If the algorithm
reaches H_s ≥ n, use n/H₀ ≤ (E B)^(2B) when n>H₀, now including the
last refinement in E. No assertion about h(z) is needed in that case.

The alternatives left open include a special short approximation for
π/4, an unexpectedly accurate intermediate correction, or a way to
compute the tail without paying the stated dense width at each stage.
