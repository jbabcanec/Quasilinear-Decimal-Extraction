# A single Gaussian series with reusable decimal-window coefficients

14 December 2026 · Research draft

A single logarithm suffices for the
[beta-integral construction](beta_projection_2026-12-14.md).
The binomial degree v can be chosen **once** for every shift n in

    ceil(v/2) ≤ n ≤ floor(2v/3).

The position is N=n+1. After projecting out the finite triangle, all
these queries have the same denominator list and the same coefficients.
Only an integer multiplier changes. One can store prime residues and
ask for isolated windows in any order, with no table of preceding
decimal digits.

This is an identity, a single-pass certificate and a reduction of the
modular queries. The [C++17 reference](beta_single_oracle.hpp) evaluates
the finite triangle with exact integers to check faster implementations.
It makes no timing or improved asymptotic claim.

## 1. Factor the shift

Use B=1+i. Then |B|=√2, 1−B=−i and 1−1/B=(1+i)/2. The principal
logarithm is given by its convergent series at 1/B, so

    π = −4 Im Σ_{k≥1} B^(−k)/k.

Choose a positive integer n and any integer v with 3n/2≤v≤2n. Write
v=2q+r, r∈{0,1}, and e=q+r=ceil(v/2). Define

    V = 10^n / (B^v (1−B)^v) = 10^n / (1−i)^v,
    U_v = (−1)^v i^q (1+i)^r,       M_n = 2^(n−e) 5^n.

The identity (1−i)²=−2i gives (−1)^v V = M_n U_v. These are Gaussian
integers because e≤n. In particular |V|=10^n 2^(−v/2).

## 2. A finite sum with a small discarded tail

Expand the factor (1−B)^v in 10^n = V B^v (1−B)^v. For each
binomial index 0≤j≤v retain 1≤k≤v+j. Reindex the finite part by
s=2v−k and t=v−j, and put

    W_s(v,B) = Σ_{t=0}^{min(s,v)} (−1)^t binom(v,t) B^(s−t),
    a_s = −4 Im(U_v W_s(v,B)),
    R_v = Σ_{s=0}^{2v−1} a_s/(2v−s).

The inner coefficient at k before multiplication by V is (−1)^v W_s.
Thus the finite part of the shifted constant is M_n R_v. For s≥v the
complete binomial sum gives W_s = B^(s−v)(B−1)^v. For the whole range
one can instead start at W_(−1)=0 and use

    W_s = B W_(s−1) + (−1)^s binom(v,s)

with binom(v,s)=0 for s>v. This is the direct reference recurrence.

For the rest set h=k−v−j≥1. The finite binomial expansion and absolutely
convergent geometric tail allow this regrouping. At fixed h we have

    Σ_{j=0}^v (−1)^j binom(v,j)/(v+h+j)
        = ∫₀¹ x^(v+h−1)(1−x)^v dx ≤ 4^(−v),

since x^(h−1)≤1 and x(1−x)≤1/4. This bounds the whole omitted part by

    |10^n π − M_n R_v|
      ≤ 4 |V| 4^(−v) Σ_{h≥1} |B|^(−h)
      = 4(√2+1) 10^n 2^(−5v/2)
      < 10 (3/4)^n.                                           (1)

The last inequality uses v≥3n/2 and 10/2^(15/4)<3/4. For n≥256 the
last quantity is below 2^(−102). An alternative all-integer upper
bound valid even for other positive v≤2n is

    E(n,v) = 10·10^n / 2^floor(5v/2).                         (2)

Only the final uniform simplification in (1) needs v≥3n/2.

## 3. Reusing coefficients and certifying one window

All coefficients a_s depend only on v. They can be preprocessed into
one residue per prime power. For each p≤2v take Q_p=p^floor(log_p(2v)).
At every k=2v−s divisible by p write k=p^j u, p not dividing u.
Accumulate the integer

    c_p = Σ_{p|k} (Q_p/p^j) a_(2v−k) u^(−1)  mod Q_p,

where the inverse is taken modulo Q_p. Multiplying by the product of
all Q_p and reducing modulo each Q_p proves

    R_v ≡ Σ_p c_p/Q_p   modulo one.

Each cleared term agrees at p because only its p-part remains after
clearing the denominators. This calculation also works at p=2 and p=5.
No inverse of M_n is needed. A query on the same v multiplies the stored
c_p by M_n modulo Q_p. The prime powers and their coefficients have
O(v) total bits by the Chebyshev bound for log lcm(1,…,2v). This is a
storage estimate for the resulting table, independent of the work and
temporary space needed to generate it.

For example v=6,000,000,000 permits shifts from 3,000,000,000 through
4,000,000,000, inclusive. There are 1,000,000,001 admissible positions.
This is a mathematical example, beyond the 32-bit input range of the
reference. It gives no estimate of preprocessing time or query speed.
A sparse set of requests can reuse the same table, but each request
still has to evaluate its own modular sum. The table encodes information
about π. In fact R_v approximates 2^e π with an error at most the
right side of (1) divided by M_n. No decimal prefix is an input to
the construction.

For a direct term use numerator M_n a_(2v−k) and denominator k. For a
prime fraction use numerator M_n c_p and denominator Q_p. In either
case, for signed numerator u and positive denominator d accumulate

    floor(2^G · (u mod d)/d),

using the least nonnegative residue. Let A be the total of the floors,
and t their count. If E bounds the analytic error in (1) then, for
some integer z,

    |10^n π − z − A/2^G| ≤ (t + ceil(2^G E)) / 2^G.

Reduce A modulo 2^G. Accept only if this closed interval lies strictly
inside one width-10^(−12) decimal cell. Different ways of collecting
fractions can change A by a few rounding units or by multiples of 2^G,
so compare certified digits or check overlapping intervals on the
circle. A rejected interval requires more precision, a smaller analytic
tail, or another direct method. Arbitrarily increasing G alone does not
reduce the analytic bound.

For the direct recurrence the header exports
`beta_single::sum(n,v,guard)` and returns the sum of the 2v unsigned
floors before reduction. The finite triangle is valid for every
positive n and guard with 0<v≤2n. The caller applies the bound and
cell test. Below 3n/2 use (2) instead of the uniform bound in (1).
The header has no main function and needs C++17 and GMPXX.

## 4. Large primes need only one kind of incomplete low row

For an odd prime p>√(2v), p≤2v, write

    v = q p + r,       2v = T p + b,       0≤r,b<p.

Here q,r are local to this section. We have T=2q+δ with δ=0 or 1,
1≤T<p, and all denominators divisible by p are exactly k=pc with
1≤c≤T. At such a denominator s=(T−c)p+b. The binomial theorem
(1−x)^v ≡ (1−x^p)^q (1−x)^r mod p gives, with h=T−c,

    W_s(v,B) ≡ B^(p+b−r) (B−1)^r W_(h−1)(q,B^p)
               + (−1)^h binom(q,h) W_b(r,B)             mod p. (3)

In the terms indexed by t=ip+j, indices i<h contribute complete
low rows, whose coefficient sum is (B−1)^r. The last row i=h stops
at j=b. As before W_(−1)=0, and B^p is B or its conjugate according
as p≡1 or 3 modulo 4. Everything is evaluated in Gaussian integers
modulo p.

There is one W_b(r,B) for this whole prime. Summing (3) divided by c,
its multiplier, before imaginary projection, is

    Σ_{h=0}^q (−1)^h binom(q,h)/(T−h)
      = (−1)^q ∫₀¹ x^(T−q−1)(1−x)^q dx
      = (−1)^q / ((T−q) binom(T,q)).

The identity is over the rationals and can be reduced modulo p because
q<T<p. The multiplier is nonzero modulo p. The other part of (3)
uses the shorter row q and its prefactor.

Since 2r≡b modulo p, the low coefficient is the reduction of

    w_b = [x^b] (1−x)^(b/2) / (1−B x).                        (4)

Indeed the binomial polynomials through degree b<p have invertible
factorials modulo p. For even b we have r=b/2 and a complete row.
For odd b we have r=(p+b)/2>b and an incomplete row.

### One square root and a two-term recurrence

Set λ=B(B−1)=−1+i. The generating function of (4) is

    Σ_{b≥0} w_b z^b = [1 + (2B−1) z/√(4+z²)] / (1−λ z²).

To derive it, put φ(x)=√(1−x), F(x)=1/(1−B x), and choose Y=z φ(Y)
with Y(0)=0. The formal coefficient identity proved in
[Section 5 of the two-series note](beta_projection_2026-12-14.md)
gives F(Y)/(1−z φ′(Y)). With u=√(1−Y) this becomes
2u²/((1−B+B u²)(1+u²)). Now u²+zu=1 and 2u+z=√(4+z²), with the
square root of constant term 2. Substitution gives the displayed form.

Consequently

    w_(2j)   = λ^j,
    w_(2j+1) = (2B−1)/2 · f_j,
    f_j = Σ_{h=0}^j λ^(j−h) z_h,       z_h = (−1)^h binom(2h,h)/16^h.

Starting at z₀=f₀=1, use z_j=−(2j−1) z_(j−1)/(8j) and
f_j=λ f_(j−1)+z_j. The integer transfer on (z,f) has matrix

    [ −(2j−1)   0   ]
    [ −(2j−1)  8j λ ]

and common scalar denominator 8j. Every such denominator through the
requested j=(b−1)/2 is invertible modulo p. This avoids the general
higher-degree coefficient recurrence. It does not by itself give a fast
simultaneous evaluation at all the required primes.

## 5. How far can the split be moved?

Keep B=1+i but replace m=v and the binomial degree v by independent
nonnegative integers m,t with m≤2n. The shift still factors because
1−B is a unit. The same proof gives the tail bound

    4(√2+1) 10^n 2^(−m/2) · m^m t^t / (m+t)^(m+t).

Write S=m+t. For p>√S the incomplete low row occurs exactly when
(S mod p)<(t mod p). This is precisely a carry when adding m and t
modulo p. The factorial valuation formula shows that it occurs exactly
when p divides binom(S,m), with valuation one. For p≤√S the valuation
is at most floor(log_p S), since each power of p gives at most one
carry. Chebyshev's prime count bounds the total logarithmic contribution
of these smaller primes by O(√S). Thus the sum of log₂ p over the
large incomplete cases is

    log₂ binom(S,m) + O(√S).

For m,t proportional to n this is Θ(n), by Stirling's estimate.
Flexible endpoints alone therefore cannot make all the incomplete
indices disappear. This is a count of potential low-row requests.
Further identities, projection cancellations or faster simultaneous
evaluation are not ruled out by the count.

## 6. Internal checks

The direct header was compared with an independent Gaussian calculation
of the multiplier, using (1+i)^v / 2^v for (1−i)^(−v). All 207 floor sums
agreed. The shifts were 1 through 10, 16, 20, 100, 256 through 261,
500, 999, 1,024 and 2,101, using v equal to ceil(3n/2), ceil(7n/4)
and 2n, with guards 8, 96 and 130. This includes repeated parameter
choices at tiny n. All 60 cases at n≥256 and guard at least 96 certified
and matched the [two-series reference](beta_reference.py).

For 1≤v≤160 an additional check compared the collected expression (3)
with exact W_s values at every odd prime √(2v)<p≤2v, using the even
power and odd recurrence to supply (4). There were 1,645 even and 3,395
odd low indices across 13,783 denominator hits. These are arithmetic
checks on finite examples, with no speed or priority claim.
