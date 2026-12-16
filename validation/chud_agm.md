# Evaluating the Chudnovsky factors by a real AGM

[The existing split](halves_derivation_2026-12-14.md) ·
[Its dense-integer obstruction](reduced_tree_bound.md) ·
[Squared means and decimal projection](band_derivation_2026-12-14.md)

There is a real arithmetic route from the **same infinite Chudnovsky
series** to a rapidly converging arithmetic-geometric mean (AGM). It
gives an O(M(P) log P) one-pass bound for P-bit precision, or
**O(N log² N)** work for a decimal window at N with logarithmic guard
and M(P)=O(P log P). A change of scale simplifies the two final
factors. The proof includes a short final correction and a fixed-point
precision budget.

This route bypasses the exact tree of finite partial sums. It cannot
return those exact tree entries. The order matches the earlier
Gauss–Legendre route in this project. The [C++ implementation](../decimal_extract_modular.cpp)
was [timed separately](rapid_2026-12-14.md) at one million. Section 7
extends the theoretical schedule to cover retries. The transformations
used below are classical. The derivation gives checks by differential
equations so that the branch and all scaling factors are explicit.

## 1. Formulas for implementation

Set

    A = 13591409,      B = 545140134,      J = 53360³,      L = 27J.
    L y = (1−4y)³,      0 < y < 1/L.
    W = 1−4y,          R = √(1−y),         t = (1−R)/2.
    H = A + (12A−2B) W²/L.

Use positive real square roots. Start at

    u₀ = 1,     v₀ = 1−t,     D₀ = t/2.

For j starting at 0 use the following update.

    d_j = u_j−v_j,                    s_j = (u_j+v_j)/2
    v_(j+1) = √(u_j v_j),             u_(j+1) = (s_j+v_(j+1))/2
    d_(j+1) = u_(j+1)−v_(j+1),       D_(j+1) = D_j − 2^j d_(j+1).

Write m for the common limit of u_j and v_j, and D for the limit of D_j.
The two factors for direct projection can be taken as

    U = B m / (64 (B D + R H)),        V = 64/√163,        U V = π.  (1)

At the last step form only a correction

    ρ = d_j²/(16s_j),
    m ≈ s_j − 3ρ/2,                   D ≈ D_j − 2^j ρ.            (2)

Section 4 gives a stop rule and sizes. This uses one product and one
square root per full step. The update of D costs shifts and additions.
Equation (2) uses a shorter square and division. Computing H uses one
square and a fixed 52-bit divisor, which fits a 64-bit GMP limb.
L is larger than a 32-bit unsigned long on Windows.

## 2. Transform the infinite series

Let z=−1/J and use θ=z d/dz. With the usual hypergeometric convention
(the coefficient at k is the product of rising factorials on top
divided by the product below and by k!), set

    F(z) = ₃F₂(1/6,1/2,5/6; 1,1; z),
    S = (A+Bθ) F(z).

The ratio of successive terms of F at this z is

    −(6k−5)(2k−1)(6k−1) / ((640320³/24) k³).

Thus S is exactly the sum in the
[Chudnovsky identity](https://arxiv.org/abs/2003.06668)

    π = 426880 √10005 / S.

We show

    F(−27y/W³) = √W · G(t)²,
    G(t) = ₂F₁(1/2,1/2; 1; t) = 1/AGM(1,√(1−t)).                 (3)

### Square and cubic pullback

Put f(z)=₂F₁(1/12,5/12;1;z). Its power series gives f″+p f′+q f=0
with

    p = (1−3z/2)/(z(1−z)),        q = −5/(144z(1−z)).

Differentiating f² shows that Y=f² satisfies

    Y‴+3pY″+(p′+2p²+4q)Y′+(2q′+4pq)Y=0.

Substitution of p and q gives the equation

    [θ³−z(θ+1/6)(θ+1/2)(θ+5/6)] Y = 0.

Its analytic solution with value 1 at zero is unique by the coefficient
recurrence. Hence Y=F. This is the needed case of Clausen's identity.

Now let z vary as −27y/(1−4y)³. The two helpful factors are

    z′(y) = −27(1+8y)/W⁴,          1−z = (1−y)(1+8y)²/W³.

For X(y)=f(z(y)) the coefficients of X′ and X in its monic
second-order equation are P=p(z)z′−z″/z′ and Q=q(z)(z′)². Write
X=W^(1/4) h. Direct substitution gives

    P−2/W = (1−3y/2)/(y(1−y)),
    Q−P/W−3/W² = −1/(16y(1−y)).

Therefore y(1−y)h″+(1−3y/2)h′−h/16=0. On substituting
y=4t(1−t), the function g(t)=h(4t(1−t)) satisfies

    t(1−t)g″+(1−2t)g′−g/4=0.                                     (4)

Its constant term is 1. The coefficient recurrence is exactly that of
G. This proves the first equality in (3), first analytically near zero
and then throughout the short real segment used here. There are no
singularities on its interior. All roots take the branch equal to 1
at zero.

### Duplication and the derivative

Put b=√(1−t), a=(1+b)/2 and t₁=((1−b)/(1+b))². The Landen identity is

    G(t)=G(t₁)/a.

For a direct verification set r=(1−b)/(1+b), so t=4r/(1+r)² and
a=1/(1+r). Both G(4r/(1+r)²) and (1+r)G(r²) satisfy

    r(1−r)(1+r)² g″ + (1−2r−r²)(1+r) g′ − (1−r) g = 0

by (4), with the same constant term 1. Iteration gives the AGM
equality in (3). Indeed if a_j=√u_j and b_j=√v_j, the update in
Section 1 is a_(j+1)=(a_j+b_j)/2 and b_(j+1)=√(a_j b_j).
The normalized parameter after j updates is t_j=d_j/u_j, which tends
to zero, and G(t)=G(t_j)/a_j. In particular G(t)²=1/m.

Define the derivative quantity

    D(t) = 2t(1−t) G′(t)/G(t).

Logarithmic differentiation of the Landen identity gives

    D(t) = b(1−b) + 2a² D(t₁).

Here t₁′=2(1−b)/(b(1+b)³), and t(1−t)t₁′/(t₁(1−t₁))=2a².
For E(t)=t/2−D(t) this becomes

    E(t) = (1−b)²/4 + 2a² E(t₁).

After j substitutions the remainder is 2^j u_j E(t_j). Since
E(t_j)=O(t_j) near zero and d_j decreases doubly exponentially by
Section 4, this remainder tends to zero. The resulting expression is

    D(t) = t/2 − Σ_{i≥1} 2^(i−1) d_i = D.

## 3. Recover the two decimal factors

Equation (3) gives F=√W/m. Differentiating with respect to z uses

    θ = yW/(1+8y) · d/dy,       dt/dy = 1/(4R),      4t(1−t)=y.

Consequently

    S = (√W/m) [A + B (−2y + W D/R)/(1+8y)].                     (5)

This formula alone permits the original factors 426880/S and √10005.
For the simplified pair in (1), first use

    H = (A+(8A−2B)y)/W
      = A + (12A−2B) W²/L,

where y/W=W²/L. The bracket in (5) is W(H+BD/R)/(1+8y).
The expression for 1−z above now gives

    426880 √10005 / S
      = 426880 √(10005(1−z)) m / (R H+B D).

The remaining radical follows from an exact integer identity

    163 · 10005 · 426880² · (J+1) = B² J.

All constants are positive, proving (1). The use of √163 in the
separate final factor removes the need for a full-precision √W in
the AGM branch.

## 4. Stop early and shorten the last arithmetic

The function L y−(1−4y)³ is strictly increasing from a negative value
to a positive value on [0,1/L]. Since L>2^51 and R>3/4,

    0 < t = y/(2(1+R)) < 2/(7L) < 2^(−53).

Both squared means stay in [1−t,1]. The following identities hold
without approximation.

    d_(j+1) = (a_j−b_j)²/4 = d_j²/(16u_(j+1))
    u_(j+1) = s_j−d_(j+1),          v_(j+1) = s_j−2d_(j+1).

Hence d_(j+1)≤d_j²/8 and

    d_j < 2^(−e_j),                  e_j = 56·2^j−3.

The interval for m is nested between each pair of squared means.
The D tail after step j is bounded by 2^(j+1) d_(j+1), since successive
positive summands have ratio ≤d_i/4<1/2.

For δ=d_(j+1), the exact relation ρ=δ(1−δ/s_j) gives
0≤δ−ρ≤2δ². The next center is s_(j+1)=s_j−3δ/2. Replacing δ by ρ in
that center and in the first omitted term of D gives

    |m−(s_j−3ρ/2)| ≤ 3δ² + 2d_(j+2) ≤ 4δ²,
    |D−(D_j−2^jρ)| ≤ 2^(j+1)δ² + 2^(j+2)d_(j+2) ≤ 3·2^j δ².

For target absolute error 2^(−T), take the least j≥0 satisfying

    2e_(j+1) ≥ T+j+4.                                              (6)

The analytic errors in (2) cost at most a quarter of that budget.
To form the correction, use r=2^e_j d_j, of magnitude at most one.
Then

    ρ = 2^(−2e_j) r²/(16s_j).

Only h=max(8,T+j+8−2e_j) fractional bits are required in the small
square and division. For example at P=332,193,056 and T=P+16, the rule
gives **21 full updates** and **97,312,083 bits** in the correction
(the scaling and one-integer-bit headroom are separate). This is an
operation schedule, with no elapsed-time estimate.

### One conservative rounding schedule

Use P≥128, T=P+16 and H_work=T+2j+24 fractional bits in the main
iteration. Write η=2^(−H_work). Basic fixed-point products and square
roots can be rounded within η by integer arithmetic. The following
bounds show that a guard growing logarithmically suffices.

* Obtain y by Newton steps on f(y)=Ly−W³. On [0,1/L], f′≥L and
  |f″|≤96, so an exact Newton step squares the absolute error with
  multiplier at most 48/L. From the initial zero at 32 fractional bits,
  doubling the precision and rounding to nearest maintains error ≤1
  unit at the new precision. One may clamp the proposals to the bracket.
  A final exact residual bound |f(ŷ)|/L also certifies the error.
  Eight further bits here suffice to obtain W,R,t within η by rounding.
* Throughout [1/2,3/2]² the exact squared-mean map has Lipschitz
  constant at most 2 in maximum norm, by differentiating √(uv) and
  the averages. Each step has local rounding error ≤4η, including
  rounding uv before taking its square root. Indeed uv≥1/4 and
  the error in √(uv) from that single rounding is at most 2η.
  With u₀,v₀ accurate to η, the error at step i is ≤5·2^i η.
  This also keeps the rounded states in the stated box by induction.
* Subtraction on the common grid is exact. The error in d_i is
  ≤10·2^i η. Summing with the specified powers of two bounds the
  error in D_j by 9·4^j η including the initial rounding. The error
  in s_j is ≤6·2^j η.
* Round the computed 2^e_j d_j and s_j to h fractional bits, and
  round their quotient r²/(16s_j) to that precision by a single
  exact integer division with scaling. By the minimality of j in (6),
  e_j≤(T+j+3)/2 for j>0, and e₀=53. The rounded r lies in [−2,2]
  and the rounded center is above 1/2. Each partial derivative of
  r²/(16s) has magnitude ≤1 on that box. The error of ρ after
  multiplication by 2^j is bounded by

      2^(j−2e_j) [10·2^(e_j+j)η + 6·2^jη + 3·2^(−h)]
        ≤ 16·4^j η + 3·2^(−T−8).

  Together with the analytic errors and a final grid rounding this
  leaves each of m,D within 2^(−T), including the factor 3/2 in (2).

For the final quotient in (1) it suffices to evaluate the expression
at these dyadic approximations as an exact rational followed by one
rounding. This uses only a constant number of O(P)-bit operands.
To see the slack write E=D+R(A/B+(12A−2B)W²/(LB)). We have D>0 by
the positive series for G′, A/B>1/41, R>0.99 and
|(12A−2B)/(LB)|<2/L. Thus E>1/50. Perturbing m,D,R,W by at most
ε=2^(−T) keeps the denominator above 1/64 and changes E by at most
2ε. It changes U=m/(64E) by less than 129ε. Rounding the perturbed
2^P U to the nearest integer therefore gives absolute error below one.
An interval implementation can instead check the last rounding directly.

## 5. Projection and cost

For n=N−1 and binary guard G choose P≥n log₂ 10+G+16.
The factors in (1) satisfy 0<U<1 and 0<V<6. Independently obtain

    x ≈ 2^P U,              y_int ≈ 2^(G+6) 10^n/√163,

each to absolute error at most one. For the latter, even the elementary
calculation floor(√floor(2^(2G+12) 10^(2n)/163)) suffices and has
O(M(P)) work with fast roots. Shorter reciprocal-root variants are
possible. The two input errors together contribute less than two units
after division by 2^P. The [diagonal band](band_derivation_2026-12-14.md)
adds less than one unit for the floor and at most one for the discarded
carry. The same four-unit circular test applies. No high-precision
product U V or decimal prefix is needed in this extraction schedule.

There are O(log P) full steps and a bounded number of initial and final
operations costing O(M(P)) altogether outside those steps. Newton
initialization uses geometrically increasing precision. Here M includes
the standard same-order division and root costs and has the usual
geometric-summation regularity. Live operand length is O(P) bits plus
arithmetic workspace. The result is O(M(P) log P) work plus the
projection, under the same indexed model as the band note. This is
O(N log² N) per pass at logarithmic guard. An ambiguous decimal cell
can trigger a retry. There is no all-positions guard guarantee.

The d_j values become small, but the common center still contributes
at full scale to the limit. This calculation does not justify halving
the working precision on every earlier AGM step. A route to O(N log N)
would need further savings across those steps or another representation.

## 6. Small numerical check

A separate mpmath check at 4,096-bit precision used ten Newton steps
starting from 1/L and 100 nonconstant terms of the original series
with the term ratio of Section 2. It formed F and θF independently.
The resulting m=√W/F agreed with the square of mpmath's AGM to absolute
error below 2^(−4000). Both 426880/S and π from the simplified
formulas agreed with the direct reference values within 2^(−4000).
For this check only, the two factors were multiplied to compare with π.

Each accuracy entry gives floor(−log₂ of absolute error). The bound column
applies to the corrected m and D in exact arithmetic. The other columns
are observed values in this small check.

| Full steps j | Bits in 1/d_j on log₂ scale, rounded down | Guaranteed bits for both | Corrected m | Corrected D | Product versus π |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 0 | 53 | 216 | 222 | 223 | 216 |
| 1 | 111 | 439 | 454 | 453 | 446 |
| 2 | 227 | 886 | 917 | 915 | 908 |
| 3 | 458 | 1781 | 1843 | 1840 | 1833 |
| 4 | 921 | 3572 | 3694 | 3691 | 3684 |

The [finite check](check_modular_identity.py) guards against scale, branch
and derivative errors. It provides no evidence of an implementation
speedup at large precision.

## 7. Enclosures and a worst-case version

The measured implementation uses Arb balls at P+160 bits. It computes
W directly by applying Newton's method to f(W)=4W³+L(W−1). Since
f′≥L on the real line, |f(w)|/L bounds the distance from any final
midpoint w to W. Add that error to the ball before using it. With
e=e_j and e′=2e+3 the ordinary stop adds 2^(1−e′) to the radius of
the center and 2^(j+1−e′) to the radius of D_j. The corrected stop
adds 2^(3+j−2e′) to each corrected radius, covering the bounds in
Section 4. The final scaled balls must have radius at most 1/2.
An unresolved enclosure fails closed. The measured CLI has a
4096-bit guard cap and a position cap of 500 million.

There is a separate unbounded algorithm with a worst-case bound.
Use the fixed-point schedule in Section 4, starting with a normal
logarithmic guard. On ambiguity jump immediately to G=32(n+w+2)
for fixed window width w, then double only if needed. For this
large guard use the [three-product projection](low_product_derivation_2026-12-14.md)
with h=(P+G)/2 an integer. The high-high product vanishes modulo
2^(P+G). This costs O(M(P)) even when G is linear and avoids building
the high part of the product. Running the narrow diagonal loop at
that guard would lose the time bound.

By [Zeilberger and Zudilin](https://doi.org/10.2140/moscow.2020.9.407),
the irrationality measure of π is less than 8. For all sufficiently
large n every cell boundary p/10^w is therefore at distance greater
than 10^(−7n−8w) from 10^nπ. This follows by using denominator
10^(n+w) in the irrationality inequality. The chosen guard makes
8·2^(−G) smaller than this distance. The computed point, within four
units, is then more than four units from every boundary. It passes
the same test. For the finitely many smaller n, irrationality ensures
termination on doubling.

Thus at most two passes suffice for all sufficiently large n, with
P=O(N) in both. Under Section 5's arithmetic assumptions the unbounded
version costs **O(N log² N) in the worst case**, including retries.
This argument gives neither a usable threshold for the irrationality
estimate nor a theorem that the finite executable's cap always suffices.
