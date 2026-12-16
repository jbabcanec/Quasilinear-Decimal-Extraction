# Aggregating the small prime powers of a weighted binomial row

14 December 2026 · Research draft

The [beta reference](beta_reference.py) uses a real or Gaussian integer
base B and a row

    W_s = [x^s] (1−x)^n / (1−Bx)
        = Σ_{j=0}^{min(s,n)} (−1)^j binom(n,j) B^(s−j).

This note derives an algorithm for the contribution of each small prime
to the rational sum of W_s/(A−a s), without constructing the row. Its
[Python implementation](beta_small.py) checks the formulas on finite sums.

Take integer n≥0, a≥1, 0≤s≤S and 1≤A−a S≤A≤U with n=O(U).
Let L=ceil(log₂(U+2)), H=ceil(log₂(L+2)). Given the primes p≤√U
coprime to a, the proposed algorithm computes all their prime-fraction
coefficients in **O(U H) bit operations** in the
[manuscript model](../decimal_extraction_paper.tex), with
√U times a polynomial in L stored bits plus arithmetic workspace.
The constants B and a are fixed. The calculation excludes generating
the prime list, larger primes, combining the resulting fractions and
certifying a decimal answer. Its bit bound applies to the described
arithmetic and streaming schedule. The Python code uses built-in
integers and direct list access.

For the real beta sum take B=−4, A=2(m+n)+1, a=2 and S=m+n.
Its denominators are odd. For the Gaussian sum use B=2+2i, A=m+n,
a=1 and S=m+n−1. This includes p=2. The scalar or Gaussian factor V,
sign and real or imaginary projection can be applied after the modular
sum at the same modulus. Any additional common scaling of the
denominators requires its own treatment.

## 1. Split by exact valuation

For one prime p put E=floor(log_p U). For each 1≤v≤E set M=p^v and
work over (ℤ/Mℤ)[i] with i²=−1. The target at this precision is

    C_v = Σ W_s ((A−a s)/p^v)^(-1) mod p^v,

where the sum includes exactly those s with v_p(A−a s)=v. Return

    c_p = Σ_{v=1}^E p^(E−v) C_v mod p^E.

Indeed a change by a multiple of p^v in any C_v disappears modulo p^E.
This is the numerator over p^E in the usual partial fraction identity
modulo integers, separately in the two components. Only scalar units
are inverted. In particular, B need not be a unit.

## 2. One base-p digit of a coefficient

For 0≤d<p write Λ_d(Σ f_k x^k)=Σ f_{pj+d} x^j, summing over j≥0.
Represent a coefficient query by a polynomial P of degree at most 2v
and the target

    [x^s] P(x) (1−x)^n / (1−Bx).

Initially P=1. For n=p q+r with 0≤r<p, put h=min(q,v−1) and

    Δ=(1−x)^p−(1−x^p),
    F=(1−x)^r Σ_{j=0}^h binom(q,j) Δ^j (1−x^p)^(h−j),
    G=Σ_{j=0}^{p−1} (Bx)^j,    K=F G.

Every coefficient of Δ is divisible by p, including for p=2. Hence
expanding the q-th power of (1−x^p)+Δ gives

    (1−x)^n ≡ (1−x^p)^(q−h) F  (mod M).

The geometric identity 1/(1−Bx)=G/(1−B^p x^p) holds exactly.
Thus for s=d+p s' the requested coefficient equals

    [x^s'] Λ_d(P K) (1−x)^(q−h) / (1−B^p x)    (mod M).

The transition L_d sends P to Λ_d(P K), with n replaced by q−h and
B by B^p. These latter two parameters are independent of d, so all
branches of a digit position use the same K. In the Gaussian case
B^p is computed by modular powering of the actual pair. The degrees
satisfy

    deg K ≤ p(v+1)−2,
    deg L_d(P) ≤ floor((2v+p(v+1)−2)/p) ≤ 2v.

After all digits of s have been consumed the answer is P(0), since
the remaining rational factor has constant coefficient one.

## 3. Sum all eligible indices at once

The first v digits of any eligible index are fixed. Set

    b = A a^(-1) mod M,  0≤b<M,    c=(A−a b)/M.

Process the v digits of b, least significant first. All candidates
then have the form

    s=b+M(w+p t),     0≤w<p,    t≥0.

At every digit, including those of b, track one borrow for subtracting
s from S. If the current digit of S is z and the incoming borrow is u,
the outgoing borrow is 1 when d+u>z and 0 otherwise. Start with zero.
Process max(v+1, number of base-p digits of S) digits, padding S with
zeros as needed. Accept only final borrow zero. This enumerates
exactly the eligible values up to the inclusive endpoint.

Skip w if p divides c−a w. These are higher-valuation indices. For
every other w the stripped inverse is the polynomial

    (c−a w−a p t)^(-1)
        ≡ Σ_{i=0}^{v−1} (a p)^i (c−a w)^(−i−1) t^i   (mod M).

Multiplication by the denominator proves this identity. The omitted
term contains p^v. For each outgoing borrow, sum over all its w the
product of this polynomial with L_w(P). This gives a vector polynomial
Σ_i P_i(x) t^i, of degree below v in the unprocessed high integer t.

At each remaining digit d substitute t=d+p t'. Apply L_d to every
coefficient in x and add to the vector for the outgoing borrow. In
particular the multiplier from index i to index j≤i is

    binom(i,j) d^(i−j) p^j.

The substitution evaluates the inverse polynomial at the actual
index. Linearity permits all paths with equal borrow to be combined
before processing the next digit. At the end set t'=0 and x=0 in
the vector of borrow zero. The resulting pair is C_v. No loop over
the potentially long list of t occurs.

## 4. Cost of building and applying the transitions

There are at most E+1 digit positions per v. For each digit the
kernel can be constructed without dense polynomial multiplication.
Expand the powers of Δ once to get

    F = Σ_{k=0}^h z_k (1−x)^(p k+r) (1−x^p)^(h−k),
    z_k = Σ_{j=k}^h (−1)^(j−k) binom(q,j) binom(j,k).

Compute the z_k and the short binomial rows with a polynomial in L
bit operations per digit, reducing the factors modulo M before use.
For each longer row of degree u=p k+r use the recurrence for the
coefficients of (1−x)^u. To pass from index i−1 to i multiply by
−(u+1−i)/i, keeping separate the p-valuation and unit of the
coefficient. Strip all p factors from the numerator and denominator
before modular division. A zero residue at one index therefore loses
no unit information needed by later indices. Assemble F by shifts of
p times a small integer. Finally compute K by

    K_j = B K_{j−1} + F_j − B^p F_{j−p},

using zeros outside the coefficient ranges. This follows from
(1−Bx)G=1−B^p x^p.

All unit inversions along a binomial row or across eligible w can be
batched. Form prefix products of the units modulo M, invert the final
product once, then walk backwards to recover each inverse. A polynomial
in L inversions suffices per prime. The other work per prime is
O(p poly(E)) operations on O(L)-bit words. This includes stripping
factors, repeated squaring of p to a valuation of size O(poly(E)),
polynomial substitutions and both borrow states. Initial powers of B,
single congruence solves and other setup add only poly(L) per prime.

For sequential storage, the sparse shifts in F and the delayed terms
in K can use a polynomial in E scans or copies of coefficient tapes.
The entry of L_d in row i and column j is K_{p i+d−j}, with out-of-range
entries zero. For fixed i,j these entries for increasing d form a
consecutive interval. Process one such interval at a time, replaying
the tape of inverse weights when needed, and accumulate into the
two short output vectors. The high-digit weights are generated directly.
Thus a polynomial in E scans suffices and no free random access is
required. A single prime uses O(p poly(L)) stored bits.

For any fixed exponent k, splitting at p=U^(1/4) gives

    Σ_{p≤√U} p E^k = O(√U L^k + √U π(√U)) = O(U/L).

Here E is bounded by a constant in the upper range and the last
estimate uses Chebyshev's bound. With O(LH) bit cost per word
multiplication or division and at most √U poly(L) setup work, the
total is O(U H). This argument counts all valuations of every
small prime. It provides no corresponding estimate for the separate
large-prime problem.

## 5. Combining valuation layers in the C++ kernel

The [C++17 header](../decimal_extract_beta_small.hpp) uses the digit
kernel at full precision p^E throughout. Any layer v gives the same
answer if its calculations are carried out modulo p^E and the result
is multiplied by p^(E−v). The inverse series can still stop at v terms
since higher terms vanish after that multiplication.

Before digit v, a single pending vector follows the unique low digits
b of A/a modulo p^v. It carries c=(A−a b)/p^v, the subtraction borrow
and its current polynomial. The digit w with c−a w divisible by p
continues that vector with c replaced by (c−a w)/p. All other digits
at v≥1 insert the polynomial of Section 3 multiplied by p^(E−v) into
the shared pair of borrow states. At v=0 they contribute nothing.
There can be no valid continuation past v=E since A<p^(E+1).
The previously collected paths undergo the usual high-digit update.
Linearity at the same full precision allows these contributions to
share one pass for the entire prime.

The public function `beta_small::residue` chooses B=−4 or 2+2i.
The separate `beta_small::single(v,p,E)` uses the row n=v, B=1+i,
A=2v, a=1 and S=2v−1. Both return unscaled Gaussian components and
require p^E≤2³¹−1. They are intended for the small primes.

## 6. Checks

Run `python -B validation/beta_small.py` from the project root. On 14 December
2026 the direct recurrence and the digit algorithm agreed on 431
valuation layers, including 275 with v>1, 79 at p=2 and a maximum
v of 10. The test also checked 338 complete prime residues, including
cases where E exceeds floor(log_p A). The control computes the finite
binomial coefficients independently with Python integers. These are
algebraic tests and do not measure the cost estimate.

Separate local C++ checks compared 2,500 small cases of the two original
bases and 1,000 cases of the single family against direct binomial
recurrences. Another 50 cases with n up to 10⁸ used the independent
valuation passes in the Python implementation. All agreed.
