# A sufficient short-angle criterion for O(N log N) direct extraction

14 December 2026 · Conditional derivation. The required angles are unknown.

The [prime grouping note](nlogn_reduction_2026-12-14.md) covers a
growing sum of arctangents. Here is one precise way to make the
**remaining correction** fit the same time budget. The argument uses
one polynomial, a slightly wider radix than in the [packed proposal](packed_ladder_2026-12-14.md),
and a sharper coefficient bound. It is a target for research, with
no implementation, benchmark, or independent proof review.

## The missing hypothesis

Let n=N−1, L=ceil(log₂(n+2)), b=L ceil(log₂(L+2)),
m=ceil(√(n/b)), H=m b and B=10^b. Work at fixed window width with
guard G=O(L), under the indexed arithmetic model of the grouping note
with fast O(s log(s+2)) multiplication and division on s-bit integers.

Suppose we can generate signed integers c_k, 1≤k≤H, from scratch
in O(n log n) work, with a uniform constant C, such that

    |π/4 − Σ c_k atan(10^(−k))| ≤ 10^(−H)/2,             (A)
    W = Σ k |c_k| ≤ C H.                                  (B)

One may allow k up to a fixed multiple of H with the same analysis.
No saved digits, fitted per-position constants or free angle oracle
are assumed. The algorithm that generates the coefficients must be
charged. Neither condition requires computing π numerically to
certify a candidate. The exact integer z below gives a rational test
for the tangent bound, and the branch must also be checked.

The existing greedy method achieves small error with a quadratic
upper budget W=O(H²). We do **not** have a proof it can meet (B).
The [Borwein–Borwein–Galway exclusion](https://doi.org/10.4153/cjm-2004-041-2)
concerns a fixed exact identity. Approximation with a growing support
and a nonzero correction is different.

## What follows if the hypothesis holds

**1. The simple angles.** Use the prime grouping proof with the
threshold D=floor(n^(1/5)) instead of n^(1/4), and K=H instead
of ceil(√n). Its large-prime estimate holds for any fixed positive
threshold exponent below one. Now K D²=O(n^(9/10)√(log n log log n))=o(n).
The divisor array and all coefficients still fit the same bounds
since |C_s|≤W. Small-prime initialization and the O(K log n)
possible short tail pairs remain within budget. This computes the
fractional contribution of the simple angles in O(n log n) work.

**2. Construct the exact residual.** Form

    z=x+iy=(1+i) ∏ (10^k−sign(c_k)i)^|c_k|.

Its total input bit length, even counting each repeated factor,
is O(W+1)=O(H). A balanced product tree costs O(M(H) log H)
within the target. From (A), x>0 and |y/x|≤10^(−H).
When testing possible identities the Gaussian argument alone is
known only modulo 2π. Use an interval for the unwrapped sum as well.
Bounds on the alternating atan series plus an elementary enclosure
of π suffice to settle which branch it is on.

Let d=ceil((decimal_digits(x)+H+2)/b)=O(m). Choose r nearest
B^d/x. Expand the real and imaginary parts of r z−B^d in signed
base B. Since |rx−B^d|≤x/2 and |ry|≤(B^d+x/2)B^(−m), positions
0 through d−m suffice, allowing a carry at the top. This gives

    P(X)=X^d+Σ_{j=m}^d a_j X^(d−j),   |a_j|≤B,    P(B)=r z.

All large base conversions can use divide and conquer within
O(M(H) log H). Write F(t)=t^d P(1/t)=1+A(t). Its nonconstant
part begins at degree m. At R=B^(4/m) the triangle estimate
Σ |a_j| R^(−j)≤d/B³<1 holds for large n, so every root has modulus
below R. The same bound on [0,1/B] fixes the logarithm branch.

For S_k equal to the sum of the k-th powers of the roots with
multiplicities, the correction is exactly

    4·10^n arg z = −4 Σ_{k≥1} Im S_k · 10^(n−bk)/k.

Set U=floor(n/b), g=O(G+log n) decimal places and
V=floor((n+g)/(b(1−4/m))). Beyond V the shifted absolute error
is at most 4d·10^(−g)/(1−B^(4/m−1)) by geometric summation.
Choose g to cover this and the simple-angle tail separately.
Here U=Θ(m²), V−U=O(m), and all S_k through V have O(H) bits
because |S_k|≤d R^k.

**3. Project the early correction without a second large logarithm.**
For k≤U, work prime by prime with p^E≤U<p^(E+1). For an odd
prime and k=p t,

    S_{pt} ≡ σ_p(S_t) mod p^(1+ν_p(t)),

where σ_p fixes Gaussian integers for p≡1 mod 4 and conjugates
them for p≡3 mod 4. To see this, expand the trace of powers of
a companion matrix into closed walks. A primitive cyclic orbit
of length ℓ dividing pt contributes ℓ times its weight raised to
pt/ℓ. Orbits with ℓ not dividing t already contain the full
required p-power in ℓ. For the rest use a^p≡σ_p(a) mod p and
the binomial theorem, which gains one p-adic digit per additional
raising to p. The factor ℓ supplies the remaining valuation.

Thus only S₁ through S_floor(U/p) modulo p^E are needed for this
prime. They vanish below m because −tF'(t)/F(t) starts at m.
There is no work for p>U/m beyond identifying and skipping it.
For p=2 use one length-U series directly. The projection of a
term at k=p^e u with p∤u has numerator over p^E given by

    −4 p^(E−e) Im S_k · 10^(n−bk) · u^(−1)  mod p^E.

At 2 and 5 compute powers without inversions of 10. Descending k
by p multiplies the power by the fixed factor 10^(bp).
This rule also applies directly to the other primes.

The combined series lengths are O(U log log n). Computing a length-s
series by reciprocal Newton iteration, packing O(L) bits per coefficient
including carry space, costs O(s L²) bit operations. The constant term
of F is one, so inversion works over composite moduli. The scalar
projections also fit O(L²) per visit with elementary inverses and
word operations as in the grouping note. Per-prime powering setup
is harmless since there are only O(m) active primes. Reducing the
d=O(m) input coefficients of O(b) bits separately for each active
prime costs O(m² M(b))=O(n log b). Hence the total is bounded by

    O(U log log n · L² + n log b) = O(n log n).

Choosing b of order log n log log n absorbs the harmonic prime sum.
The largest packed series takes O(U L) bits. Process primes in turn.

**4. Jump directly to the last O(m) coefficients.** Compute
X^(U+1) modulo P by binary powering. The key bound here is sharper
than treating all initial coefficient positions as active. Since
the sum of absolute coefficients of A is ≤d B,

    |[t^u] 1/F| ≤ Σ_{j=0}^{floor(u/m)} (d B)^j.

This follows immediately from the geometric series in −A.
The polynomial quotient in X^e/P is obtained by reversing a prefix
of 1/F. Multiplying that quotient by P shows that the coefficients
of X^e mod P need only O((1+e/m) log(d B)) bits, including sign.
In a binary prefix chain ending at e=U+1 the exponents sum to O(U).
Therefore the sum of required precisions is

    O((log n + U/m) log(d B)) = O(m b) = O(H).

One can precompute the reversed inverse through degree d at the
maximum required precision and truncate it for each reduction.
Use signed exact recovery at each step before increasing precision.
Equivalently use exact reciprocal coefficients with an explicit
width from the displayed geometric sum. The aggregate packed width
over the chain, including O(log d) carry bits per entry at each
step, is O(d H)=O(n). Fast multiplications thus fit O(n log n).

If X^(U+1) mod P=Σ h_i X^i, then S_{U+1+j}=Σ h_i S_{i+j}.
Generate only O(d+V−U) initial Newton sums with −tF'/F and S₀=d,
then reverse the h_i and use one convolution. O(H) bits per entry
again give O(n) packed bits. This also holds for repeated roots.
For the late terms reduce each numerator modulo k·10^(bk−n)
and obtain its fractional contribution individually. There are O(m)
such terms on O(H)-bit operands, fitting O(m M(H))=O(n log n).

**5. Certification and memory.** Count the individual floor errors
and both analytic tails. Add the resulting intervals on the circle
and accept only if the sum fits strictly inside one decimal cell.
Under the stated hypothesis the arithmetic after coefficient selection
would use O(n log n) work and O(n) data bits plus arithmetic workspace
for one logarithmic-guard pass. The selector's own storage must also
be accounted for. This is not an all-position guarantee on retries,
a bound in a sequential tape model, or a timing prediction.

## How restrictive is the hypothesis?

The bound on W is substantial. The number of integer vectors with
Σ k|c_k|≤C H is at most exp(O(√H)) for fixed C, by counting the
positive and negative parts as two integer partitions. For example,
evaluate ∏_{k≥1}(1−e^(−k/√H))^(−2) and multiply by exp(C√H).
Its logarithm is O(√H) by expanding −log(1−x) and using
1/(exp(u)−1)≤1/u. Generic approximation of an arbitrary angle to
10^(−H) would require exponentially more candidates. This counting
argument does not rule out a special identity for π/4.

A useful theoretical target is an explicit infinite construction
with a bounded W/H ratio and certified angular decay, including a
costed way to generate it at each requested scale. A sporadic good
identity at a single size would not prove the asymptotic bound.
