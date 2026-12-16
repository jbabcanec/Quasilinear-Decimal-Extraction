# Why repeating decimal weights cannot close the weight-one formula for π

14 December 2026 · Research draft · [Exact integer checks](check_decimal_rows.cpp)

## Statement

Consider any **finite** list of sums with positive integers a, b, m,

    R(a,b,m) = Σ_{k≥0} 10^(−mk) / (ak+b).

**Claim.** No rational linear combination of these sums, even with an
algebraic constant added, equals π. The parameters may differ between
rows. The same proof permits coefficients in a fixed cyclotomic field.

This includes a fixed periodic sequence of rational weights, since one
can split k into residue classes. It includes a negative base −10^m by
splitting even and odd k, and a rational function of k with cyclotomic
coefficients and only simple rational poles, provided the series is
defined. In that case use partial
fractions and remove any finite initial segment necessary to make b
positive. Polynomial parts give algebraic sums by differentiating a
geometric series. Equivalently the claim rules out the usual degree-one
BBP expression with any finite period and radix 10^m.

The [Borwein, Borwein and Galway paper](https://doi.org/10.4153/CJM-2004-041-2)
treats a restricted Machin-type class. The argument here addresses
arbitrary periods directly. No priority claim or independent referee
review is implied. The result does not rule out higher denominator
powers, growing constructions with a separate correction, arbitrary
nonperiodic coefficients, or a fast π extractor.

## 1. Which exponents can contribute to π?

We use Baker's linear independence theorem for logarithms of algebraic
numbers, with fixed choices of logarithms. If such logarithms are
linearly independent over Q, then 1 and those logarithms are linearly
independent over the algebraic numbers. See Alan Baker,
*Transcendental Number Theory*, Chapter 2. In particular, choose a
rational basis from a finite list of these logarithms. Express every
logarithm in that basis. An algebraic linear relation, possibly with
a constant, requires the constant and each resulting coefficient to
vanish separately. Thus one can apply automorphisms to **the algebraic
coefficients alone** while leaving all the fixed logarithms unchanged.
We will average these relations. This step does not apply a field
automorphism to the complex logarithm function.

Assume a formula of the stated form. Take an even common multiple D of
the a parameters, let α be the positive real 10^(1/D), and take L a
common multiple of all mD. A term in one row has index

    j = (mD/a)(ak+b) = mD k + r,    r = mD b/a.

Then

    10^(−mk)/(ak+b) = (mD/a) α^r α^(−j)/j.

Complete each progression to all positive j in its residue class,
absorbing finitely many terms in an algebraic constant C. We obtain

    π = C + Σ_{j≥1} c_j α^(−j)/j,     c_(j+L) = c_j.

For each j, c_j lies in α^j E, where E is a cyclotomic field containing
the row weights, the L-th roots of unity, i and √10. Indeed all
contributing r differ from j by a multiple of D. One can include the
40th roots since √10 = (ζ₈+ζ₈⁻¹)(1+2ζ₅+2ζ₅⁻¹) with ζ_s=exp(2πi/s).

Apply the finite Fourier expansion c_j=Σ_{ζ^L=1} h_ζ ζ^j. By absolute
convergence we have the relation

    −i log(−1) = C − Σ_{ζ^L=1} h_ζ log(1−ζ/α).                    (1)

Choose log(−1)=iπ and the branches from the power series for the other
logs. All arguments are nonzero algebraic numbers. Baker's theorem
forces C=0 and allows averaging the coefficients in (1) over the Galois
group of E(α)/E. This extension is Galois since E contains the D-th
roots of unity. The left side survives. Fourier expansion commutes with
the averaging since the Fourier matrix has entries in E.

The average of α^j vanishes unless α^j belongs to E. Indeed each
automorphism multiplies it by a D-th root of unity, and these multipliers
form a character. For q=D/gcd(D,j), Bézout gives

    Q(α^j) = Q(10^(1/q)).

The polynomial X^q−10 is Eisenstein at 2. When q>2 its positive real
root generates a real field missing its nonreal conjugates. Such a field
cannot be a subfield of the abelian Galois extension E/Q, whose subfields
are all Galois over Q. Thus only q=1,2 survive. Equivalently D/2 divides j.

Invert the Fourier expansion **at the original arguments** by expanding
the logs again. Set j=(D/2)u. The averaged relation becomes

    π = Σ_{u≥1} d_u (√10)^(−u)/u,    d_u = (2/D) c_((D/2)u).

Here d_u is periodic with period 2L/D and has algebraic coefficients.
A second Fourier expansion would express −i log(−1) as an algebraic
linear combination of log(1−ζ/√10) for roots of unity ζ. We next show
that even this enlarged family cannot work.

## 2. A prime ideal separating each root at the largest order

Fix a root of unity ζ. Put η=ζ², t=ord(η), γ=√10/ζ and F=Q(γ).
Since γ²=10/η, F contains Q(η). Write f=[F:Q(η)]≤2. The number γ
is an algebraic integer and all its conjugates have modulus √10.
Denote the cyclotomic polynomial by Φ_t and Euler's totient by φ.
The absolute norm in F obeys

    |Norm(γ−1)| ≥ (√10−1)^(f φ(t)) > 2^(f φ(t)),
    |Norm(γ−1)| · |Norm(γ+1)| = Φ_t(10)^f.                       (2)

The second line follows by taking the norm of (10−η)/η. It works even
when √10 already belongs to Q(η). It is important to find a prime
dividing the correct sign of the first norm.

For a prime p dividing Φ_t(10), p is odd and p does not divide 10.
Set e=ord_p(10). Since e divides t, the lifting identity for odd p gives

    v_p(10^(eh)−1) = v_p(10^e−1) + v_p(h).

Taking the divisor sum over cyclotomic factors, or Möbius inversion,
shows that the only indices with p dividing Φ_t(10) are t=e and
t=e p^j for j≥1. In the latter case the valuation is exactly one.
Indeed the valuations on indices e,ep,ep²,… with the specified sizes
sum to the displayed valuation at every multiple eh, and all other
indices outside the multiples of e have valuation zero.

In the latter case e divides p−1, so p must be the largest prime factor
of t. Thus **at most one** prime dividing Φ_t(10) has e<t. Its
contribution to the right side of (2) is p^f. Since p divides t,
φ(t)≥p−1 and 2^(p−1)>p for odd p. This one prime cannot supply the
first norm in (2). If t=1 there is no such exceptional prime.

We have found a rational prime p with ord_p(10)=t and a prime ideal
above it dividing γ−1. Extend the ideal to a common number field
containing √10 and all roots used by choosing a prime above it. In the
residue field γ becomes 1, hence ζ becomes √10. As p does not divide
10, the element 1−ζ/√10 has positive valuation.

Suppose another root ζ′ with ord((ζ′)²)≤t also reduces to √10. Then
(ζ′)² reduces to 10 of order t, forcing ord((ζ′)²)=t. Now ζ′/ζ is
a 2t-th root reducing to 1. Since t divides p−1 and p is odd, p
does not divide 2t. No nontrivial 2t-th root can reduce to 1, as the
sum of its first 2t powers would reduce to the nonzero residue 2t.
Consequently ζ′=ζ. This argument also works when p divides a larger
ambient period.

## 3. Finish the exclusion

Suppose a finite product of distinct (1−ζ/√10) to nonzero integer
powers were a root of unity. Select ζ with maximal ord(ζ²) in this
product. At the ideal from Section 2 only its factor has positive
valuation, while every other factor is a unit. The product has nonzero
valuation, a contradiction. This proves multiplicative independence
modulo torsion.

Clearing denominators and exponentiating any rational linear dependence
among log(−1) and the indicated logs now forces all the latter
coefficients to vanish. The fixed log(−1) is nonzero. Baker's theorem
upgrades this rational independence to linear independence over the
algebraic numbers.
The coefficient −i in the proposed relation cannot vanish. This proves
the claim.

A useful control is the binary case. With √2 and ζ=ζ₈ one gets
γ=1−i, hence γ−1=−i has norm one. The crucial lower bound in (2)
fails. The proof is consistent with the binary BBP formula.

## 4. Why this would have been a fast route

For rational weights these fixed rows would fit a one-pass O(N log N)
indexed bit budget at logarithmic guard, using the [prime grouping
model](nlogn_reduction_2026-12-14.md). Here is the counting argument,
including arbitrary progressions. The additive constant in a hypothetical
rational-row formula would itself be rational because C=0 and the
finite corrections are rational. Absorb fixed coefficient denominators
into a and b. For n=N−1, terms through mk≤n have integer powers of ten
in the numerator. Split the fractional sum by prime powers dividing
ak+b. All denominators are O(n). Take H=floor(n^(1/4)).

* For p>H the step a is invertible for sufficiently large n. Visit
  the indices solving ak+b=0 mod p. Use the full p-part of each
  denominator and accumulate over the largest power of p at most the
  denominator bound. Multiply the decimal weights in descending index
  order by the same 10^(mp) each step. Combine the unit denominators
  before a single inversion. These primes require O(n) word visits
  since the sum of 1/p from H to O(n) is bounded. O(log n) word
  operations for each prime's initial powers and inverse also fit.
* For p≤H process each exact power d=p^e separately. If d≤H,
  group indices modulo d². The denominator modulo d² fixes whether
  its p-part is d and, if so, the unit modulo d. Sum each geometric
  progression modulo d by doubling, without division by 10. Even
  O(log n) setup per residue class fits in O(H³ log n) word operations.
  If d>H, solve ak+b=0 mod d and visit the resulting progression,
  skipping any extra p copies. There are at most gcd(a,d)≤a residue
  classes. Summing n/d along the powers of each p costs O(n/H) per
  prime. O(log n) setup per power and O(1) work per visit suffice
  with the same unit-denominator accumulation.
* The rational part beyond mk=n takes O(log n) further terms for
  logarithmic guard. Round each contribution with room for the sum
  of all its errors, then test the circular interval for a single
  decimal cell. As in the grouping note this bounds one pass.

This explains the attraction of a fixed decimal identity. The theorem
rules out that shortcut to the target. It gives **no lower bound on
the complexity of extracting a digit of π**.

### A remaining target with the same operation count

There is a useful change that escapes the proof. Allow denominators
(ak+b)^s for fixed positive integer s, with at least one s≥2. The
logarithm argument then encounters higher polylogarithms. The cost
analysis survives. For maximum exponent S use H=floor(n^(1/(S+3))).
If the exact p-part of ak+b is d=p^e, the denominator now has p-part
d^s. Its unit is ((ak+b)/d)^s modulo d^s. The small-power classes
therefore need only modulus d^(s+1) on k, costing at most
O(H^(S+2) log n)=o(n) setup operations in total. The two progression
scans above have unchanged visit counts. The larger modular operands
still fit a fixed number of words. This is a sufficient O(N log N)
one-pass route **if** such an identity for π is found. An identity
for π² alone would leave the cost of extracting through a square root
unaccounted for.

## 5. Finite checks

[The C++ checker](check_decimal_rows.cpp) computed Φ_t(10) exactly
for 1≤t≤1024. In 23 orders there was an imprimitive prime part, always
the largest prime dividing t, with exponent one. It also computed
both norms for the 51 multiples of 20 in that range using Ramanujan
sums and Newton identities in Q(ζ_(2t)). When this field is larger
than F the norms are raised to the extension degree. The two norms were unequal
in 26 of those pairs. Both signs passed every check. These finite
tests check the arithmetic ingredients. They cannot validate Baker's
theorem or substitute for review of the proof.

## 6. A rigorous finite search beyond weight one

[C++ source](check_decimal_powers.cpp) · [Build instructions](README.md#rapid-and-modular-extraction)

For **each pair separately**, 1≤a≤12, 1≤m≤12, take the vector

    v = (1, π, R_s(a,b,m) for s=1,…,4 and b=1,…,a),
    R_s(a,b,m) = Σ_{k≥0} 10^(−mk) / (ak+b)^s.

All **144** tests excluded a nonzero integer relation x·v=0 with
every |x_i|≤10^9. This includes the coefficients of 1 and π. A
rational formula has to be cleared of denominators before applying
the bound. The tests allow simultaneous use of all four powers and
all b within a pair. They do not exclude mixing different pairs,
larger coefficients or periods, or higher powers in this finite test.

### Integer enclosures

With d=2+4a take P=13d and compute integers y_i within two units of
10^P v_i. Start at X=10^(P+8). For each row, successively divide
by 10^m until the integer vanishes, and at each k floor the division
by (ak+b)^s using s repeated integer divisions. For positive integers,
flooring the successive divisions gives exactly the floor of division
by their product. There are at most P+9 retained terms. After the
first discarded numerator falls below one the remaining geometric
bound is below two at the X scale.

The validation program obtains π independently from
16 atan(1/5)−4 atan(1/239), with signed floors of the term magnitudes
and an alternating remainder smaller than one unit at scale X per
series. Each series needs at most P+9 terms since 5²>10.
Thus the accumulated error is bounded by 20(P+11) in the fine
scale, far below 10^8. Truncating each total once after division
by 10^8 gives the two-unit bound. The base-16 control uses the
same estimates since its step is also at least ten.

### Exact certificate after lattice reduction

Use the integer row lattice [I | y] with y a column. If the desired
relation existed with maximum coefficient H, the lattice would contain
a nonzero (x,x·y) with squared length at most

    d H² + (2dH)² = C.

FLINT's LLL routine proposes a better basis. Extract the matrix U of
its first d columns. Exact arithmetic checks |det U|=1 and that the
last column equals U y. Thus the lattice is unchanged regardless of
any floating-point decisions during reduction.

Let Δ_j be the leading j-by-j Gram determinant of the new rows,
with Δ₀=1. The squared length of row j projected perpendicular to
its predecessors is Δ_j/Δ_(j−1). Any nonzero integer combination
has a last nonzero coefficient at some j and squared length at least
this large. The code computes all these determinants by fraction-free
elimination, checking the exact divisions. In all 144 tests every
Δ_j exceeded C Δ_(j−1), excluding the required vector.

The program also checks that it cannot certify exclusion for a
deliberately duplicated entry and for the known base-16 BBP relation
with weights 4,0,0,−2,−1,−1,0,0. It checks the scaled residual of
that identity as well. No claim about unbounded higher-weight
formulas follows from this finite search.
