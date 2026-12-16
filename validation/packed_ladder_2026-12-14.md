# Jumping directly to the correction terms in a decimal logarithm series

14 December 2026 · Unimplemented research proposal

The [fixed-degree experiment](trace_extraction_2026-12-14.md) spent
57.46 seconds of a 58.78-second run on its polynomial tree at 10M.
This approach changes the representation and the tail algorithm.
It aims at O(n log² n) bit arithmetic per attempt, a log factor below
the estimate for the current C++ stream. The project has
[another candidate of that order](log_squared_extraction_2026-12-14.md).
There is no measured speed, no claim of superiority to y-cruncher,
and no claim of an improved general bound for π.

## 1. Keep the angle correction shallow

Write n=N−1 and G=O(log n) for binary guard precision. Use
K=ceil(√n) for the following asymptotic estimates. Only sufficiently
large K is relevant. Write b₀=ceil(log₁₀ K), m=floor(K/b₀) and

    b_j=2^j b₀,    B_j=10^b_j,    L_j=m b_j.

Use the [decimal angle construction](decimal_ladder_2026-12-14.md)
through k=K. It gives a Gaussian integer z=x+iy with x>0,
|y/x|≤10^(−K), and

    π/4 = Σ_{k=1}^K c_k atan(10^(−k)) + arg z.

The exact greedy updates on growing z would be too expensive.
One alternative selects c₁=8 exactly. Maintain an approximation
to the tangent of the residual with 3K fixed decimal places.
For k≥2 minimize the absolute updated tangent over −6≤c≤6 by
rational comparisons with this approximation, then round the new
tangent once. The exact tangent map for angular subtraction is
(t−u)/(1+tu), u=tan(c atan(10^(−k))). The u values are rational
by fixed small Gaussian powers. On |t|≤0.1, |u|≤0.061, the derivative
in t is less than 2. Thus through K steps the tangent error is at
most 2^K 10^(−3K). The first residual is below 0.05. If the previous
residual angle has magnitude ≤0.55·10^(1−k), the nearest angular
multiple is in range, with error at most half a step. The tangent
rounding and candidate comparison errors preserve the 0.55 bound
by induction for large K. This proves the weaker ratio bound needed
here. Construct the exact final z once from the selected factors
using a balanced product tree. Its decimal height is at most 4K²
for large K. The selection costs O(K M(K)) and the product tree
O(M(K²) log K), assuming fast integer arithmetic.

Stop at the first T with L_T≥K². For j<T choose

    u_j = nearest integer to B_j^(2m) y/x,
    g_j = B_j^(2m) + i u_j,    z ← z conjugate(g_j).

The old angle equals arg g_j plus the updated angle. If the old
ratio is at most B_j^(−m) in absolute value then |u_j|≤B_j^m.
The new ratio has magnitude at most B_j^(−2m)/2 because the
tangent subtraction denominator is at least one. Each refinement
therefore doubles the accuracy. The sum of the heights of all g_j
is O(K²). Exact products, divisions and signed digit conversion can
use fast integer arithmetic. No decimal digits of π are input or
computed by this angle selection.

## 2. Small polynomial problems at separate radices

Write g_j as P_j(B_j) by using signed base-B_j digits of i u_j
below a monic term of degree 2m. At most m+1 low positions are
needed. The final z has x<10^(12L_T) for large K, by the preceding
height bounds and Σ_{j<T} L_j<L_T. Choose d=16m, r nearest
B_T^d/x. Use the same signed digit construction on r z−B_T^d to
obtain monic P_T with P_T(B_T)=r z. Here the real deviation is
at most x/2 and the imaginary one at most (B_T^d+x/2) B_T^(−m).
Allow one extra digit for signed carries. Thus each polynomial has

    degree d_j≤16m,   P_j(X)=X^(d_j) + Σ_{ℓ≥m} a_ℓ X^(d_j−ℓ),
    |a_ℓ|≤B_j,        R_j=B_j^(4/m).

The triangle bound Σ |a_ℓ| R_j^(−ℓ)≤16m/B_j³<1 puts all roots
inside R_j.
The normalized polynomial stays in the right half-plane on the
real path from infinity down to B_j. For the Newton sums S_{j,k}
of its roots the contribution to π is therefore exactly

    −4 Σ_{k≥1} Im(S_{j,k}) / (k B_j^k).

The simple atan terms are handled separately. In total the
corrections use O(log K) polynomials of degree O(K/log K) each.
This reduces the dimension charged to any one correction from the
O(K²) bound for a single uncompressed polynomial.

## 3. The late coefficients are a short interval

Take a decimal guard g=O(G+log K) and set

    M_j=floor((n+g)/(b_j(1−4/m))),
    a=floor(n/b_j)+1,     h_j=max(0,M_j−a+1).

The first omitted term has b_j(1−4/m)(M_j+1)>n+g.
Since |S_{j,k}|≤d_j R_j^k, the shifted tail error per polynomial
is at most 4 d_j 10^(−g)/(1−B_j^(4/m−1)). Choose g large enough
to pay for the sum of these bounds and the simple atan tails.

The expensive coefficients have indices a through M_j. Their total
count is O(n/K+g/b₀+log K), by summing the geometric progression
of 1/b_j. Their common decimal shift has O(n/m+g) bits.
A uniform signed precision p=O((n+g)/m+log K) suffices for all
these Newton sums. For example require

    2^(p−1) > 16m · 10^(4(n+g)/(m−4)).

## 4. Jump over the prefix, then use one convolution

For a single P=P_j of degree d, set P*(t)=t^d P(1/t). All the
following arithmetic can be done modulo 2^p over Gaussian integers.
P is monic and P*(0)=1, so neither polynomial division uses a
nonunit leading coefficient. Compute

    H(X)=X^a mod P(X)=Σ_{i<d} H_i X^i,
    Σ_{k≥1} S_k t^k = −t (P*)'(t)/P*(t),    S₀=d.

Only the first d+h_j Newton sums on the right are needed. For
0≤u<h_j, evaluation at every root and summation give

    S_{a+u} = Σ_{i<d} H_i S_{i+u}.

Reverse H for one ordinary convolution with that short list.
Decode the requested coefficients as signed integers. This works
also for repeated roots. It avoids forming all exact Newton sums
through a or carrying a degree-sized vector through every node
of the old denominator tree.

Apply the powers of ten and the individual denominators only to
the extracted scalar coefficients. Reduce each term modulo one
before accumulation. For example for k≥a use the signed numerator
−4 Im S_k and modulus k·10^(b_j k−n). Total operand width here
is O(p Σ h_j)=O(n log n). Round each residue down at binary guard
precision and include one unit of floor error per residue.

### Charging the jump

A full p-bit polynomial exponentiation at every binary step could
lose a logarithm. For a prefix exponent e≥d the exact coefficients
of X^e mod P are bounded in bit length by

    O(e log₂ R_j + d log₂(1+e/d) + d).

Indeed the reciprocal coefficients of 1/P* are complete homogeneous
sums bounded by binom(d+t−1,t) R_j^t. Multiply the truncated quotient
by P using |a_i|≤binom(d,i) R_j^i. This proves the bound including
the cost of summation. A conservative finite implementation can
bound every remainder coefficient by
(d+1) 2^d binom(d+e,d) R_j^e for e≥d.

Compute successive binary prefixes by squaring and multiplying by X
when needed. Use the smaller of the exact signed width and p, with
an explicit sign margin. While the precision grows, decode the
previous exact coefficients before extending them. Once capped
at p, remain modular. A reversed polynomial inverse at precision
p can be precomputed and truncated for all these divisions.
For e<d the remainder is a monomial. Summing the precisions over
the doubling exponents costs O((n+g)/m+d log² n)=O(√n log n).
With d=O(√n/log n), this is O(n) packed bits per polynomial.
Use fast convolution by integer packing, including O(log d) carry
bits per coefficient and separate real and imaginary parts.
Newton inversion with successively doubled lengths costs a geometric
sum. Across all jumps and final convolutions the resulting packed
width budget is O(n log n). With M(b)=O(b log b) this suggests
O(n log² n) bit arithmetic for the late stage.

## 5. Early coefficients do not need exact large values

For a correction through A=floor(n/b_j), decompose the early
rational terms into their prime-power fractions. For a prime ℓ≤A
let E=floor(log_ℓ A). At k=ℓ t, e=ν_ℓ(k), the numerator of its
ℓ-component over ℓ^E is, modulo ℓ^E,

    −4 ℓ^(E−e) Im S_k (k/ℓ^e)^(−1) 10^(n−b_j k).

For odd primes use the [trace congruence](trace_extraction_2026-12-14.md)
S_{ℓt} ≡ σ_ℓ S_t mod ℓ^e, where σ_ℓ fixes i or sends i to −i
according to ℓ modulo 4. It is enough to generate Newton sums
through floor(A/ℓ) modulo ℓ^E by the reciprocal series in §4.
If that length is below m the entire contribution is zero. Prime
2 can use one full length-A modular series. No inversion of 10 is
needed at 2 or 5. For all other primes the decimal power advances
by multiplication by one constant residue per prime.

The total polynomial series lengths per correction are
O(A log log A). Packing them at O(log n) bits each and using fast
multiplication fits O(A log² n log log n) bit operations. Reading
all d_j coefficients of b_j digits per active prime costs at most
O(d_j b_j A/m)=O(n) bits per correction. Converting those digits
and reducing them modulo ℓ^E needs its own charge. Convert the
polynomial digits to binary once. Use linear word scans for lengths
b_j≤log n and O(M(b_j)) division otherwise. Summing over
O(log K) polynomials still fits O(n log² n) with random access.
Here Σ A=O(n/log n). Modular inverses of O(log n)-bit integers
can use the elementary quadratic bit bound for the corrections.

For the initial simple angles, the coefficient of 1/(u 10^u)
in 4 Σ c_k atan(10^(−k)) is the integer

    4 Σ_{k|u, u/k odd} k c_k (−1)^((u/k−1)/2).

Fill the coefficients by adding on multiples, O(n log K)
additions on O(log n)-bit words. Project this one array into prime
fractions as above, directly looking up each coefficient. There are
O(n log log n) visits. Batch the inversions of stripped denominators
per prime using prefix products and a single inverse, with
O(log n log log n) bit cost per modular product under the assumed
multiplication model. Maintain the decimal powers by stepping.
At 2 and 5 only the last O(log n) indices can survive the shift.
The O(g) extra decimal indices above n are evaluated separately.

The subsequent [prime grouping derivation](nlogn_reduction_2026-12-14.md)
reduces the cost of this simple-angle sum in an indexed model.
The [short-angle criterion](short_angle_criterion_2026-12-14.md)
describes a conditional way to handle the remaining correction
with a single polynomial. Its required coefficient family is unknown.

## 6. Scope and risks

This is a candidate O(n log² n) **arithmetic** estimate per attempt
at logarithmic guard precision with indexed access to words, fast
polynomial arithmetic by packing and O(n log n) stored data bits
plus library workspace. A conventional sieve with indexed access
fits this budget. The routing cost on sequential tapes has not been
established. The proof is independent of the C++ finite-word limit.
Count all rounded fractions and tail errors and accept only when
the resulting circular interval is contained in one requested decimal
cell. Retry handling beyond logarithmic guard precision is separate.

The construction creates Gaussian integers of linear bit height,
even though no decimal prefix of π is produced. Poor constants in
digit selection, repeated series inversion or polynomial arithmetic
could easily outweigh the gain. The first mathematical check should
compare the jump, including precision changes, against direct power
sums. The existing executable implements the older fixed-degree
algorithm only.
