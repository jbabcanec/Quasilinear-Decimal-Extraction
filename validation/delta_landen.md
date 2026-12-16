# A variable-argument Chudnovsky series for Delta

For every integer \(j\ge0\) the same Chudnovsky sum \(S\) admits an
evaluation

\[
 S=(A_j+B_j\theta)F(z_j),\qquad
 F(z)={}_3F_2(1/6,1/2,5/6\,;\,1,1\,;\,z),\qquad
 \theta=z\,d/dz .
\]

At \(j=0\) all three parameters are the usual rational ones. The
[Delta implementation](../decimal_extract_delta.cpp) can then use its
normalized split and paired quotient. Each additional Landen step
roughly doubles the number of bits gained per term, at the price of
full-precision root arithmetic and a generally irrational argument.
The shifted square root and decimal projection are common to all depths.

The automatic selector below gives a scalable \(O(N\log^2 N)\) bit bound under
the stated arithmetic assumptions. **Every precision in the practical
benchmark range selects depth zero.** The selector accounts for none
of the measured speed of that path. Its first preference for a positive
depth on a power-of-two precision grid occurs at \(2^{496}\) bits.
This is a crossover of a cost model. Neither that number nor the
asymptotic upper bound predicts an elapsed-time crossover with y-cruncher.

## 1. Transport of the linear weight

Use the notation and the real branches in the
[Chudnovsky pullback](chud_agm.md#2-transform-the-infinite-series).
Write

\[
 A=13591409,\quad B=545140134,\quad J=53360^3,\quad L=27J.
\]

Let \(y\) be the unique root in \((0,1/L)\) of \(Ly=(1-4y)^3\).
Set \(W=1-4y,\ R=\sqrt{1-y},\ t=(1-R)/2\). Then
\(z_0=-27y/W^3=-1/J\). Two useful constants are

\[
 V=A-\frac{2By}{1+8y},\qquad C=\frac{BW}{R(1+8y)} .
\]

For \(x=4a(1-a)\), \(r=1-2a>0\), \(w=1-4x>0\) and
\(z=-27x/w^3\), define

\[
 G(a)={}_2F_1(1/2,1/2\,;\,1\,;\,a),\qquad
 D(a)=2a(1-a)G'(a)/G(a).
\]

The pullback and its logarithmic derivative give

\[
 F(z)=\sqrt w\,G(a)^2,\qquad
 \frac{\theta F(z)}{F(z)}
 =\frac{-2x+wD(a)/r}{1+8x}.
 \tag{1}
\]

Indeed \(d\log |z|/d\log x=(1+8x)/w\) and
\(x\,d\log G(a)^2/dx=D(a)/r\). In particular
\(S=\sqrt W\,G(t)^2[V+C D(t)]\).

Start at \(u_0=1,\ v_0=1-t,\ D_0=t/2\). With \(d_j=u_j-v_j\) put

\[
 v_{j+1}=\sqrt{u_jv_j},\qquad
 u_{j+1}=(u_j+v_j+2v_{j+1})/4,\qquad
 D_{j+1}=D_j-2^j d_{j+1}.
\]

Use \(t_j=d_j/u_j\) and \(T_j=D_j-2^{j-1}d_j\), including
\(T_0=0\). The finite Landen identities are

\[
 G(t)^2=G(t_j)^2/u_j,\qquad
 D(t)=T_j+2^j u_jD(t_j).                                      \tag{2}
\]

For the first equality iterate \(G(a)=G(a')/b\), where
\(b=(1+\sqrt{1-a})/2\) and \(a'=((1-\sqrt{1-a})/(1+\sqrt{1-a}))^2\).
Here \(u_{j+1}=u_j b^2\). For the second, differentiation gives
\(E(a)=(1-\sqrt{1-a})^2/4+2b^2E(a')\) with \(E(a)=a/2-D(a)\).
The first term times \(u_j\) is \(d_{j+1}\). Summation gives
\(D(t)=D_j-2^ju_j E(t_j)\), which proves (2). The finite remainder
is essential.

Now set

\[
\begin{aligned}
 y_j&=4t_j(1-t_j), &R_j&=1-2t_j, &W_j&=1-4y_j,\\
 z_j&=-27y_j/W_j^3, &p_j&=\sqrt{W/W_j}/u_j,
 &c_j&=2^ju_jR_j/W_j .
\end{aligned}
\]

Substituting (1) into (2) yields

\[
 \boxed{\displaystyle
 A_j=p_j\{V+C(T_j+2y_jc_j)\},\qquad
 B_j=p_j Cc_j(1+8y_j).}
 \tag{3}
\]

At zero depth \(p_0=1,\ c_0=R/W\), so the two \(2By/(1+8y)\)
terms cancel exactly and \(A_0=A,\ B_0=B\). The derivative in (3)
acts only on \(F\), with the transported coefficients held fixed.
All identities concern the infinite sum. Finite sums at different
depths need not agree exactly.

An independent normalization check follows from
\(1-z_j=R_j^2(1+8y_j)^2/W_j^3\). In particular

\[
 B_j=2^j B\sqrt{\frac{1-z_j}{1-z_0}},\qquad
 \frac{A_j}{B_j}=\frac{(V/C+T_j)/c_j+2y_j}{1+8y_j}.
\]

## 2. Truncation and rounding

Let \(P\ge1\) be the binary precision and
\(\ell=\operatorname{bitlength}(P+128)\). For \(1\le j\le\ell\) use

\[
 h_j=57\cdot 2^j-11,\qquad
 K_j=\left\lceil\frac{P+128+2\ell}{h_j}\right\rceil .
 \tag{4}
\]

Here \(K_j\) counts all terms, including \(k=0\). Since \(R>3/4\),
\(t=y/(2(1+R))<2/(7L)<2^{-53}\). The inequality
\(2/(105L)<2^{-57}\) and the recurrence

\[
 t_{j+1}=\frac{t_j^2}{(1+\sqrt{1-t_j})^4}<t_j^2/15
\]

give \(t_j<15\cdot 2^{-57\cdot2^j}\). In particular
\(2^j t_j\le t_0\). The real states \(u_j,v_j,R_j,W_j\) all lie in
\((0.99,1]\), so \(|z_j|<128t_j<2^{-h_j}\). Also
\(\sum_{i\ge1}2^{i-1}d_i<t_0\) by geometric decrease. Thus
\(|T_j|<1,\ p_j<2,\ 0<C<2B,\ 0<V<A,\ 2y_j c_j<1\).
It follows directly from (3) that \(|A_j|,|B_j|<2^{34+j}\).

Write \(F(z)=\sum_{k\ge0} a_k z^k\). Its coefficients decrease from
\(a_0=1\) by the ratio

\[
 \rho_k=\frac{a_{k+1}}{a_k}
 =\frac{(6k+1)(2k+1)(6k+5)}{72(k+1)^3}<1.
\]

The truncated answer is \(H_0\) from \(H_K=0\) and
\(H_k=A_j+B_j k+z_j\rho_k H_{k+1}\) for \(k=K-1,\ldots,0\).
Bounding the tail by geometric sums gives, for \(K=K_j\),

\[
\begin{aligned}
 |S-H_0|
 &\le 2\big(|A_j|+|B_j|(K+1)\big)|z_j|^K\\
 &<2^{35+j+\ell-h_jK}\le 2^{-P-93}.
\end{aligned}
\]

We used \(K+2\le P+128<2^\ell\). Adding a radius \(2^{-P-90}\)
therefore covers the analytic truncation. Enclose the finite arithmetic
separately, including the initial cubic root. For a midpoint \(w\)
approximating \(W\), a rigorous enclosure follows from
\(|4w^3+L(w-1)|/L\) since the derivative of this cubic is at least
\(L\) on the real axis. Form a ball for \(2^P\,426880/S\) and round
its midpoint to nearest only if the radius is at most \(1/2\).

For a scalable evaluation \(P+O(\log P)\) working bits suffice.
Indeed on a fixed neighborhood of the real states, the two mean
updates have bounded first derivatives, giving at most \(C_1^j\)
amplification of a grid error for some constant \(C_1\). The derivative
accumulator adds the errors with weights \(2^i\). Both losses are
polynomial in \(P\) since \(j\le\ell\). Formula (3) has denominators
bounded away from zero and only polynomially growing factors. The
Horner recursion contracts propagated errors by at least a factor
of two for sufficiently accurate \(z_j\), and its intermediate values
are polynomially bounded. Finally \(S>10^7\) by the first two terms
of the original alternating series. These bounds permit a fixed
sufficiently large multiple of \(\log P\) extra bits. A finite ball
implementation can verify the radius condition directly.

At depth zero use the [direct bound](stride.md#error-bound-for-shortening-the-final-branch)
for the paired split, or the [exact rational bound](low_product_derivation_2026-12-14.md#chudnovsky-factors-and-error)
for a small input. A growing-index version can increase the 256-bit
paired tail allowance by \(2\ell\) to absorb the unbounded linear
weight in both halves. This does not change the order of its term count.

## 3. A data-free work estimate

Let \(K_0\) be the rounded number of nonconstant terms of the direct
split and \(D=\max(1,\operatorname{bitlength}(K_0-1))\), taking the
bit length of zero to be zero. Compare the following integer scores
and choose a minimum, preferring the smaller depth at a tie.

\[
 \mathcal C_0=\sum_{l=1}^D(58+3l)(D+6-l),\qquad
 \mathcal C_j=47(D+6)(6j+K_j),\quad 1\le j\le\ell .
 \tag{5}
\]

The units are approximate multiplication work divided by the direct
term count. At depth \(l\) of the binary tree, two principal products
per parent give about \(2^l\) products of width \(K_0/2^l\) terms.
The denominator scale contributes \(3\log_2 640320\approx58\) bits
per term. A further \(3l\) models unmatched factors using the
[dense size calculation](reduced_tree_bound.md). The logarithmic
factor for multiplying integers of that width is approximated by
\(D+6-l\). For a transformed step, count one full product and budget
five product equivalents for a square root. Each Horner term costs
one general product plus operations with small integers. One
full-precision product has approximate score \(47(D+6)\).
The root budget is a modelling choice. Initialization, memory traffic,
parallel scaling and library thresholds are absent from this estimate.

For \(P=332\,193\,056\), the rounded direct count is \(7\,052\,288\).
The direct score is 33,718. The best positive-depth score is 171,738,
at \(j=19,\ K_j=12\). On the grid \(P=2^q\) the first positive-depth
choice occurs at \(q=496\). At \(q=495\) the direct and best transformed
scores are 68,108,775 and 68,187,600. At \(q=496\) they are 68,507,266
and 68,465,229, with \(j=487,\ K_j=9\). Integer rounding can cause
additional changes between adjacent powers of two. One can reproduce
the large-grid calculation with integer arithmetic alone. In this
range the direct tile multiple is 1024.

For the finite executable through position 500 million, \(D\le26\)
and \(\ell\le31\). For \(P\ge137\), \(K_0\le P/32\). Indeed the small
path has \(K_0\le(P+64)/47\), and the paired path begins above 192,000
bits with \(K_0\le(P+256)/47+1024\). Hence \(P>2^{D+4}\) when
\(D\ge2\). This gives a lower bound on every positive-depth score.
For \(D\le2\), including smaller precisions, \(6j+K_j\ge7\) suffices.
The following calculation checks the finite comparison and the
power-of-two grid separately.

~~~python
for D in range(1, 27):
    direct = sum((58+3*l)*(D+6-l) for l in range(1, D+1))
    lower = 7
    if D > 2:
        numerator = (1 << (D+4)) + 128
        lower = min(6*j + (numerator+(57 << j)-12)//((57 << j)-11)
                    for j in range(1, 32))
    assert direct < 47*(D+6)*lower

def scores(P):
    ell = (P+128).bit_length()
    k0 = 1024*((100*(P+256+2*ell)+4711*1024-1)//(4711*1024))
    D = max(1, (k0-1).bit_length())
    direct = sum((58+3*l)*(D+6-l) for l in range(1, D+1))
    def candidate(j):
        h = 57*(1 << j)-11
        k = (P+128+2*ell+h-1)//h
        return 47*(D+6)*(6*j+k), j, k
    return direct, min(candidate(j) for j in range(1, ell+1))

for q in range(25, 497):
    direct, alternative = scores(1 << q)
    if alternative[0] < direct:
        print(q, direct, alternative)
        break
~~~

The proxy need not predict time accurately for the bit bound to hold.
Assume multiplication, division and square root at \(p\) bits cost
\(O(M(p))\) with \(M(p)=O(p\log p)\). The direct construction has the
conservative \(O(P\log^3 P)=O(P\mathcal C_0)\) estimate. At positive
depth the cost is \(O((1+j+K_j)M(P))=O(P\mathcal C_j)\), including
geometrically increasing precision to solve the initial cubic. Since
\(K_\ell=1\), the chosen score is \(O(\log^2 P)\). Selecting it takes
only a polynomial in \(\log P\) bit operations. This proves an
\(O(P\log^2 P)\) bound for the selected series evaluation, with
\(O(P)\) live arithmetic bits plus workspace at fixed parallelism.
The direct score grows cubically in \(D\), so all sufficiently large
precisions use a positive depth.

Forcing a depth bypasses this minimization. In particular a fixed
positive depth has \(K_j=\Theta(P)\) and need not have the adaptive
bound. In a finite diagnostic at \(N=1{,}000{,}000\), the same executable
returned 130927562832 with 15 terms at depth 12 and 70,529 terms at
depth zero. The former took 0.281 s and the latter 0.027 s. Mean
updates and Horner arithmetic at target precision are expensive even
when very few terms remain.

The exact split still writes the dense intermediate integers analyzed
in the earlier work whenever that split is chosen. The new bound comes
from transforming the argument before forming the long series. It
matches the order of the [full AGM route](chud_agm.md), which also
evaluates the infinite Chudnovsky sum. No faster order than that AGM
bound follows here.

## 4. Common root and extraction

Let \(n=N-1\), let \(w\) be the fixed decimal width, and choose \(P\)
with \(P+G\) even and \(P\ge n\log_2 10+G+16\). At every depth use
the same factorization

\[
 U=426880/S,\qquad V_*=\sqrt{10005},\qquad U V_*=\pi .
\]

Obtain integers \(x,y_*\) approximating \(2^P U\) and
\(2^G 10^n V_*\) within one unit each. For the paired direct path
the separate series-tail allowance in its proof also applies.
The shifted radical can always be obtained by integer square root of
\(10005\,2^{2G}10^{2n}\) at \(O(M(P))\) cost. The optimized radical
can use the same [Delta routine](../decimal_delta_finish.hpp) at all
depths. Factor rounding contributes less than one projected unit,
since \(U<0.043,\ V_*<101\) and

\[
 |xy_*/2^P-2^G10^n\pi|
 \le |U|+2^{-16}|V_*|+2^{-P}.
\]

For a narrow guard the [diagonal projection](band_derivation_2026-12-14.md)
costs less than one more unit from flooring and at most one from the
omitted carry. Including a direct-series allowance gives a four-unit
circular guard. For wide guards use one truncated product
\((xy_*)\bmod 2^{P+G}\). Explicitly, with \(b=2^{(P+G)/2}\) split
\(x=x_0+bx_1,\ y_*=y_0+by_1\) and retain

\[
 x_0 y_0+b\big((x_0y_1+x_1y_0)\bmod b\big)\pmod{b^2}.
\]

These three smaller products suffice in \(O(M(P))\) work. The high
product \(x_1y_1\) is omitted. This projection also works at narrow
guards. The projection requires no decimal prefix. It discards
the high diagonals when they lie beyond the window. At very small
indices the entire product can fit in the retained band.

Let \(f\) be the resulting \(G\)-bit projected integer. Return
\(\lfloor10^w f/2^G\rfloor\) only when the residue of \(10^w f\)
modulo \(2^G\) is more than \(4\cdot10^w\) from either endpoint.
For an unbounded algorithm start with a logarithmic guard. On an
ambiguous cell jump to \(G=32(n+w+2)\), then double if needed.
The [irrationality bound](https://doi.org/10.2140/moscow.2020.9.407)
\(\mu(\pi)<8\) gives distance greater than \(10^{-7n-8w}\) between
\(10^n\pi\) and every decimal boundary \(k/10^w\) for all sufficiently
large \(n\). Thus the second pass suffices eventually. Irrationality
gives termination for the remaining finite cases. With \(P=O(N)\) this
proves the \(O(N\log^2 N)\) bound including retries in the unbounded
model. Finite command-line limits and a clipped guard are separate
implementation restrictions.

## 5. A cubic alternative for the first transformation

There is a second real pullback. For \(x=4a(1-a)\), \(r=1-2a\), set
\(z_+=27x^2/(4-x)^3\), \(w_+=1-x/4\). Then

\[
 F(z_+)=\sqrt{w_+}\,G(a)^2,\qquad
 D(a)=\frac{r}{4-x}\left((8+x)\frac{\theta F(z_+)}{F(z_+)}+x/2\right).
\]

To verify it, put \(f(z)={}_2F_1(1/12,5/12\,;\,1\,;\,z)\), for which
\(f^2=F\). Substitute \(f(z_+)=w_+^{1/4}h(x)\) into its differential
equation \(z(1-z)f''+(1-3z/2)f'-5f/144=0\).
Using \(z_+'=27x(8+x)/(4-x)^4\) and
\(1-z_+=(1-x)(8+x)^2/(4-x)^3\), this gives
\(x(1-x)h''+(1-3x/2)h'-h/16=0\). As for (1), the substitution
\(x=4a(1-a)\) gives \(h=G(a)\) on the analytic branch at zero.
Logarithmic differentiation yields the second formula. Since
\(z_+<8a^2\) on this short segment, using \(a=t_{j-1}\) gives the
same bound (4) with one fewer full update.

At \(a=t\) write \(\tau=1/y\). Define

\[
\begin{aligned}
 \tau^3-(L+12)\tau^2+48\tau-64&=0,\\
 \beta=1728/z_+&=4095\tau^2+(L-3060)\tau+720,\\
 Q&=2(\tau+8)(4\tau-1),\qquad p=\sqrt{4(\tau-4)/(4\tau-1)} .
\end{aligned}
\]

The first equation follows from \((\tau-4)^3=L\tau^2\).
The second follows by expanding \(64(4\tau-1)^3/\tau\) and using
the first. Substitution into the original weight gives

\[
 S=\frac pQ\sum_{k\ge0}
 \big[AQ-15B\tau+2B(\tau-4)(8\tau+1)k\big]
 \frac{(6k)!}{(3k)!(k!)^3\beta^k}.
\]

The monic polynomial of \(\tau\) has no integer root. A root would
divide 64, and none of those candidates satisfies
\((\tau-4)^3=L\tau^2\). Thus the field is cubic, and the nonconstant
quadratic expression for \(\beta\) also has degree three over the
rationals. After extracting the common scalar \(p/Q\), a finite sum
cleared by the final power of \(\beta\) lies in \(\mathbb Z[\tau]\).
This permits a three-coordinate exact split. Its convergence is about
105 bits per term, compared with 47.11 at depth zero. The three
coordinates and their reductions also cost work. This alternative
has no claimed timing advantage and is separate from the selector (5).

### Balancing the exact cubic split

The size of \(\beta\) in the intended real embedding is roughly
\(2^{116}\). One can cut this contribution to the width of each integer
coordinate almost in half. Let \(\xi=\tau/4\). It satisfies

\[
 \xi^3-\frac{L+12}{4}\xi^2+3\xi-1=0,\qquad
 \xi^{-1}=\xi^2-\frac{L+12}{4}\xi+3\in\mathbb Z[\xi].
\]

Hence a transfer for \(v\) terms may be scaled in every entry by
\(\xi^{-\lfloor29v/25\rfloor}\) without introducing a denominator.
The two children already supply all but zero or one factor of
\(\xi^{-1}\) at a merge. The exponent \(29/25\) approximates the
balance point between the real and complex embeddings.

Indeed the other two roots are nonreal. Any real root \(\tau\) must
exceed 4, and \((\tau-4)^3/\tau^2\) increases strictly there.
Write subscripts \(r,c\) for the positive real and either complex
embedding. Since \(L<\tau_r<L+12\) and
\(|\tau_c|^2=64/\tau_r\), one has

\[
 2^{49.5}<\xi_r<2^{50},\quad
 |\xi_c|=\xi_r^{-1/2},\quad
 \beta_r<2^{116},\quad
 1728<|\beta_c|<2^{30}.
\]

The last two inequalities follow from
\(\beta=64(4\tau-1)^3/\tau\). Thus in all three embeddings
\(|\beta|\,|\xi|^{-29/25}<2^{59}\). The actual base-two logarithms
are approximately 57.89 and 57.85 in the real and complex embeddings.
Since the map from the three coordinates in \(1,\xi,\xi^2\) to their
three embeddings has a fixed inverse, each coordinate of the scaled
\(\beta^v\) needs at most \(59v+O(1)\) bits.

This estimate extends to the cleared global numerator. The factorial
coefficient grows by a factor below 1728 per step, while all three
\(|\beta|\) exceed 1728. After division by \(|\beta|^v\) the absolute
values of the terms in each embedding are bounded by a constant times
\((k+1)(1728/|\beta|)^k\), a summable sequence. Local rational
denominators in a split still require their own bit budget. Balancing
controls coefficient growth without removing the dense-tree cost.

As a numerical check, 1,400-decimal-place arithmetic and 121 terms of
the Horner recursion gave absolute differences below \(10^{-1390}\)
from \(426880\sqrt{10005}/\pi\) at depths 0 through 6 of (3) and
depths 1 through 7 of the positive pullback. At the first positive
depth the cubic formula for the two weights and \(1728/\beta\) agreed
with the direct substitution to the same tolerance. These calculations
check the signs and scaling. The truncation inequality supplies the
error bound.
