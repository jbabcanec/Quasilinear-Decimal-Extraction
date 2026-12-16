# A beta integral removes the negative powers in two direct decimal series

14 December 2026 · Research draft

The [reference implementation](beta_reference.py) extracts a single
twelve-digit decimal window. It expands a power already present in the
decimal shift and sums the negative exponents in a different order.
A beta integral bounds their **combined** contribution exponentially
in the position. The remaining terms have integer numerators and
denominators at most linear in the position, apart from a fixed padding
factor for small inputs.

This is an exact identity with a certified truncation. It gives a way
to avoid reconstructing a large shifted rational on a successful pass.
The new numerators are incomplete binomial sums. The reference forms
them exactly to check the mathematics, which is expensive. There is
no claim here of improved running time, an exponent below two on the
logarithm, or priority.

## 1. Two matched bases

Write i² = −1. The tangent addition formula gives

    π/4 = atan(1/2) + atan(1/3).

Both angles are positive and their sum lies in (0,π/2). Set B₂ = −4
and B₃ = 2+2i. The ordinary arctangent series and the logarithm on its
power-series branch give

    π = 2 Σ_{k≥0} B₂^(−k)/(2k+1) − 4 Im Σ_{k≥1} B₃^(−k)/k.

Indeed 1−1/B₃ = (3+i)/4 and log(1−1/B₃) = −Σ B₃^(−k)/k, so the sign
of the imaginary projection is negative.

For an integer n≥0 we need 10^n π modulo one. The factors multiplying
these two series satisfy

    V₂ B₂^m₂ (1−B₂)^n = 2·10^n,
    V₃ B₃^m₃ (1−B₃)^n =   10^n.

For the real series use m₂ = floor(n/2) and V₂ = 2(−1)^m₂ 2^(n mod 2).
Here 1−B₂ = 5. For the Gaussian series write n = 3q+r, 0≤r<3. Then

    m₃ = floor(2n/3) = 2q + floor(r/2),
    V₃ = (−1+2i)^n (−i)^q v_r,     (v₀,v₁,v₂) = (1,2,1−i).

This follows from (1−B₃)(−1+2i) = 5, B₃² = 8i and 4/B₃ = 1−i.
In particular V₃ is a Gaussian integer with |V₃|² = 5^n |v_r|².
The multiplier −4 belongs to the final imaginary projection.

## 2. The finite triangle

In each series expand (1−B)^n by the binomial theorem. The binomial
index j lies in [0,n] and its term at k has the power B^(m+j−k).
The series are absolutely convergent, so splitting the sum along
k = m+j is valid.

Retain k≤m+j. For s = m+n−k, change variables to t = n−j and define

    W_s(n,B) = Σ_{0≤t≤min(s,n)} (−1)^t binom(n,t) B^(s−t).

Then the coefficient at k, before applying V, is

    Σ_{max(0,k−m)≤j≤n} (−1)^j binom(n,j) B^(m+j−k)
      = (−1)^n W_s(n,B).

All powers in W_s are nonnegative. Write L_n for the retained part of
10^n π. Explicitly, with each W evaluated at s = m+n−k for that family,

    L_n = (−1)^n [
          Σ_{k=0}^{m₂+n} V₂ W_s(n,B₂)/(2k+1)
        − 4 Σ_{k=1}^{m₃+n} Im(V₃ W_s(n,B₃))/k ].

The first numerator is real and integral. In the second one, multiply
by V₃ **before** projecting onto the imaginary part. There are
m₂+m₃+2n+1 terms and every denominator is at most 3n+1 for n≥1.

The reference uses W_(−1) = 0 and the recurrence

    W_s = B W_(s−1) + (−1)^s binom(n,s),

with binom(n,s) = 0 for s>n. These coefficients may have Θ(n) bits.
Neither the coefficients nor their recurrence are decimal digits of π.
The reference reduces each numerator modulo its own denominator before
the fixed-point division. It never forms L_n itself.

## 3. The part beyond the triangle

For the terms with k>m+j put h = k−m−j ≥ 1. The remaining power of B
is B^(−h), independent of j. At fixed h the signed binomial sum of
the reciprocal denominators is exactly

    I₂(h) = Σ_{j=0}^n (−1)^j binom(n,j)/(2(m₂+h+j)+1)
          = ∫₀¹ x^(2(m₂+h)) (1−x²)^n dx,

    I₃(h) = Σ_{j=0}^n (−1)^j binom(n,j)/(m₃+h+j)
          = ∫₀¹ x^(m₃+h−1) (1−x)^n dx.

Both integrals are nonnegative. The discarded contribution is

    10^n π − L_n =
        V₂ Σ_{h≥1} B₂^(−h) I₂(h)
        − 4 Im( V₃ Σ_{h≥1} B₃^(−h) I₃(h) ).

Define M(m,n) = m^m n^n/(m+n)^(m+n), with 0^0 = 1. This is the
maximum of y^m (1−y)^n on [0,1], by differentiation or the endpoint
values. Taking y = x² for the first integrand and y = x for the
second gives I₂(h)≤M(m₂,n), I₃(h)≤M(m₃,n). Summing geometric
majorants, 1/(|B₂|−1) = 1/3 and 1/(|B₃|−1) < 1 yield a rational bound

    |10^n π − L_n| ≤ E_n
      = |V₂| M(m₂,n)/3 + 4 ceil(|V₃|) M(m₃,n).

The ceiling is an integer square root rounded up. This bound uses
cancellation **within each fixed h**. Bounding each original binomial
term separately would lose the effect.

For an explicit rate, m₂≥(n−1)/2 and m₃≥2(n−1)/3. The maxima of
y^(1/2)(1−y) and y^(2/3)(1−y) are respectively

    r₂ = 2/(3√3) < 1/2,
    r₃ = 3·2^(2/3)/5^(5/3),      √5 r₃ < 3/4.

For n≥1, M(m_i,n)≤r_i^(n−1). Since ceil(|V₃|)≤3·5^(n/2),

    E_n ≤ (4/3)·2^(−(n−1)) + 12√5 · (3/4)^(n−1).

In particular E_n < 2^(−100) for n≥256. For the larger summand,
12√5 < 27 and 27·3^255·2^101 < 4^255 suffice. The program uses the
exact rational E_n for its certificate.

## 4. Certifying the requested window

Let N≥1 be the requested position after the decimal point. Set

    n = max(256,N−1),      P = 10^(n−(N−1)).

Thus 10^(N−1) π differs from L_n/P by at most E_n/P. Implement the
division by P by multiplying each denominator by P **before** taking
any residue. For small N this preserves the necessary integer part.
The padding factor is one for N≥257 and bounded by 10^256 in all cases.

For every signed integer numerator u and padded denominator d, accumulate

    floor(2^G · (u mod d)/d),

where the remainder is in [0,d). Denote the sum by A and the number
of floors by t. There is an integer z such that

    |10^(N−1) π − z − A/2^G| ≤ (t + ceil(2^G E_n/P)) / 2^G.

The reference sets G = 96 by default, reduces A modulo 2^G and prints
a cell index only when the entire interval lies strictly between two
successive multiples of 10^(−12). It rejects ambiguous cases. In
particular, increasing G alone cannot shrink the analytic bound E_n/P.
A complete implementation can fall back to the
[other direct algorithm](log_squared_extraction_2026-12-14.md) on
rejection. The reference is a single-pass experiment.

## 5. A reduction of the modular coefficient problem

For an odd prime p dividing a denominator before padding, write
s = hp+b and n = qp+r with 0≤b,r<p. In the Gaussian ring modulo p,
the binomial theorem gives (1−x)^n = (1−x^p)^q (1−x)^r.
Grouping t by its high base-p digit therefore gives

    W_s(n,B) ≡ B^(p+b−r) (B−1)^r W_(h−1)(q,B^p)
                + (−1)^h binom(q,h) W_b(r,B)             mod p.

The first term includes the complete low rows and is zero when h=0.
The last term is zero when h>q. For the Gaussian base, B^p is B or its
conjugate according as p is 1 or 3 modulo 4.

There is additional structure in the one incomplete low row. The
denominator congruence and s = m+n−k imply

    d n ≡ a b + c  (mod p),

where (a,d,c) = (2,3,(n mod 2)−1) for B₂ and (3,5,2n mod 3) for B₃.
For p not dividing d, the binomial polynomials of degree t≤b<p have
invertible t! modulo p. Thus W_b(r,B) is the reduction of the fixed
rational or Gaussian rational coefficient

    w_b = [x^b] (1−x)^((a b+c)/d) / (1−B x).

Only finitely many such sequences are needed as n varies. They have
an algebraic generating function. Let u = u(z) be the formal solution
of u^d + z u^a = 1 with u(0)=1. Then

    Σ_{b≥0} w_b z^b =
      d u^(d+c) / ((1−B+B u^d)(a+(d−a)u^d)).

To verify this, put F(x)=(1−x)^(c/d)/(1−B x) and φ(x)=(1−x)^(a/d).
The coefficient sum is the formal residue of F(x)/(x−z φ(x)),
expanded in z. Substitute x = Y(t) with Y = t φ(Y). The residue
becomes the coefficient of t^(−1) in
F(Y(t)) Y′(t)/(φ(Y(t))(t−z)), hence F(Y(z))/(1−z φ′(Y(z))).
Setting 1−Y = u^d gives the stated expression.

This last reduction is modulo p. Higher powers, the exceptional
primes and the cost of answering many distinct coefficient requests
need separate treatment. The reference avoids these questions by using
the exact recurrence in Section 2.

## 6. Checks and reproduction

Run the standalone algebra check and one extraction from the repository root.

~~~powershell
python validation/beta_reference.py --check
python validation/beta_reference.py 1000
~~~

The check compared 1,486 coefficients against the original finite
binomial triangle and verified 62 scaling identities for n from 0
through 30. The second command returned the twelve-digit window
**938095257201**. At guard 8 the same position was rejected.

All 22 positions through 4,096 in the
[archived direct-window report](atom_extract_2026-12-14.json) matched
at guard 96. The comparison used only the recorded twelve-digit windows.
These are checks of the identity and implementation, with no timing
comparison or independent proof audit.
