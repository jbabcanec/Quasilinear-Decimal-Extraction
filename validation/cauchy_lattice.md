# A Cauchy lattice for a decimal window of π

This construction uses a rational quadrature rule on the integers.
Its poles have equally spaced real parts. At every integer Fourier
frequency their phases agree exactly. This gives an explicit error
for replacing the integral by an infinite lattice sum. The extra
poles also make the tails of that sum small.

## 1. The identity

Let \(a>0\) and \(h\ge 0\) be integers, and put

\[
q(t)=t^2+a^2,\qquad F(x)=\prod_{j=-h}^h q(x+j)^{-1},
\qquad
C=\frac{a\prod_{j=1}^{2h}(j^2+4a^2)}{\binom{4h}{2h}}.
\]

Then

\[
C\int_{\mathbb R} F(x)\,dx=\pi,\qquad
C\sum_{k\in\mathbb Z} F(k)=\pi\coth(\pi a).
\tag{1}
\]

To compute the integral, translate the factors so that their indices
are \(0,\dots,m\) with \(m=2h\). At the pole \(-j+ia\) the residue is

\[
\frac{(-1)^j}{j!(m-j)!\,(2ia-j)_{m+1}},
\qquad (s)_d=s(s+1)\cdots(s+d-1).
\]

For \(\Re z>m\) the sum of these expressions with \(2ia\) replaced by
\(z\) is

\[
\begin{aligned}
\frac{1}{(m!)^2}\int_0^1 t^{z-1}(1-t)^m(1-t^{-1})^m\,dt
&=\frac{(-1)^m}{(m!)^2}\int_0^1 t^{z-m-1}(1-t)^{2m}\,dt\\
&=\frac{(-1)^m\binom{2m}{m}}{(z-m)_{2m+1}} .
\end{aligned}
\]

The two rational expressions agree identically, so we can evaluate
at \(z=2ia\). Multiplication by \(2\pi i\) gives the first identity.
For any integer \(r\ge 0\), inserting \(e^{2\pi i r x}\) in the
integral multiplies every upper-half-plane residue by
\(e^{-2\pi ar}\). The upper semicircle contributes zero in the limit
because the exponential is bounded there and \(F(x)=O(|x|^{-2})\).
Negative frequencies give the same answer with \(|r|\) by conjugation.
The translates of \(F\) sum uniformly on \([0,1]\), and their
periodization has absolutely summable Fourier coefficients. Evaluating
its Fourier series at zero gives the second identity in (1).

## 2. Two explicit errors

For a cutoff \(L>h\), write

\[
R=C\sum_{k=-L}^L F(k),\qquad
E=\frac{2\pi}{e^{2\pi a}-1},\qquad
V=2C\sum_{k>L}F(k).
\]

The signs matter. Exactly \(\pi=R-E+V\). Since \(e^{2\pi}>2^9\)
and \(2\pi/(1-2^{-9})<8\),

\[
0<E<8\,2^{-9a}.
\]

Pairing \(j\) and \(-j\) gives
\(q(k-j)q(k+j)\ge (k^2-j^2)^2\). For \(k>L\) this implies

\[
F(k)\le k^{-4h-2}(1-h^2/L^2)^{-2h}.
\]

Integrate the decreasing power from \(L\) to infinity and use
\(\binom{4h}{2h}\ge 16^h/(4h+1)\). For \(h\ge1\) the arithmetic
mean of \(a^2+j^2/4\) over \(j=1,\dots,2h\) is
\(W=a^2+(2h+1)(4h+1)/24\). Bounding the product by \(W^{2h}\)
yields

\[
0<V\le\frac{2a}{L}
\left(\frac{W}{L^2-h^2}\right)^{2h}.
\tag{2}
\]

One simple sufficient choice is \(a\ge3,\ h=2a,\ L=4a\).
Here \(W/(L^2-h^2)=7/36+1/(24a)+1/(288a^2)\le21/100\).
Since \((21/100)^4<2^{-9}\), we have the rational enclosure

\[
R-8\,2^{-9a}<\pi<R+\tfrac12\,2^{-9a}.
\tag{3}
\]

Larger \(L\) preserves this bound. The constants give a convenient
certificate and leave room for tighter cutoffs.

## 3. Evaluate a single fraction

The adjacent lattice values telescope to a ratio of two quadratics.
Define

\[
p_i=q(i-h-1),\quad v_i=q(i+h),\quad
\frac{F(k)}{F(0)}=\prod_{i=1}^k\frac{p_i}{v_i}.
\]

An interval stores \(P=\prod p_i,\ Q=\prod v_i\), and
\(T=Q\sum_k\prod_{i\le k}(p_i/v_i)\), with all indices restricted
to that interval and the sum running over its nonempty prefixes.
One leaf is \((p_i,v_i,p_i)\). Ordered adjacent intervals combine as

\[
(P_1P_2,\ Q_1Q_2,\ T_1Q_2+P_1T_2).
\]

At the root over \(1,\dots,L\) put \(U=Q+2T\).
In \(C F(0)\), the even factors \((2j)^2+4a^2=4q(j)\)
cancel one complete copy of the denominator. Thus

\[
R=\frac{4^h\,U\,\prod_{j=1}^h((2j-1)^2+4a^2)}
{a\,\binom{4h}{2h}\,\bigl(\prod_{j=1}^h q(j)\bigr)\,Q}.
\tag{4}
\]

The last two factors in the denominator equal
\(\prod_{j=1}^{h+L}q(j)\) before any content removal.
For \(L=2h\), the left child's \(P\) is exactly
\(\prod_{j=1}^h q(j)\), so the same product can serve both purposes.
The root's \(P\) is unused. With \(L=2h+1\) the two sequences of
numerator factors on either side of \(q(0)\) are reversals of each
other. Matched subintervals can share numerator products. If triples
are reduced, account for the removed factors before reusing a raw
product in (4).

## 4. Project and certify the window

Write \(R=N/D\) with \(D>0\). Let \(n\) be the number of digits
skipped, \(d\) the requested width and \(B=2^G\) the guard scale.
Choose \(9a\ge n\log_2(10)+G+4\) in (3). An upper bound for
\(\log_2(10)\), such as \(332193/100000\), suffices for this choice.
Compute

\[
r=((N\bmod D)(10^n\bmod D))\bmod D,\qquad
H=\left\lfloor\frac{B r}{D}\right\rfloor .
\]

There is an integer \(J\) with
\(H-1<B(10^n\pi-J)<H+2\). The modular calculation never needs
the value of \(J\). If

\[
\left\lfloor\frac{10^d(H-1)}B\right\rfloor
=
\left\lfloor\frac{10^d(H+2)}B\right\rfloor,
\]

the common integer modulo \(10^d\), padded to \(d\) places, is the
certified window. Otherwise increase \(G\) and the lattice parameters
and retry. Irrationality ensures eventual separation from any fixed
decimal boundary. This argument bounds the work for a given guard
choice. It gives no uniform constant bound on the retries.

## 5. Cost and possible improvements

For \(b=n+G\) the displayed parameters give \(O(b)\) terms. Products
of \(s\) quadratic factors have \(O(s\log b)\) bits. Each prefix
ratio is at most one, so \(T\le sQ\) for the corresponding interval.
The raw root therefore has \(O(b\log b)\) bits. With multiplication
cost \(M\) and nondecreasing \(M(x)/x\), balanced product trees use
\(O(M(b\log b)\log b)\) bit operations. The modular projection fits
that bound with fast division. A depth-first traversal with linear
multiplication workspace uses \(O(b\log b)\) bits. This is a
direct projection, with substantial arithmetic growing with the
digit position.

Two structural opportunities merit separate measurement.

* **Common factors in every triple.** For a prime \(p\equiv1\bmod4\)
  there is a square root of \(-1\) modulo every \(p^e\). Equivalently
  \(q(j)\) splits into two linear factors over the \(p\)-adic integers.
  Each linear factor on \(s\) consecutive inputs contributes at least
  \(\sum_{e\ge1}\lfloor s/p^e\rfloor=\nu_p(s!)\) to the valuation.
  The same holds for descending inputs. A summand of \(T\) has a
  numerator run of length \(k\) and a denominator run of length \(s-k\).
  Since \(\nu_p\binom{s}{k}\le\lfloor\log_p s\rfloor\), every entry of
  the unreduced triple is divisible by

  \[
  \prod_{\substack{p\le s\\p\equiv1\bmod4}}
  p^{2\max(0,\nu_p(s!)-\lfloor\log_p s\rfloor)}.
  \]

  The prime number theorem in arithmetic progressions gives this
  product \((1+o(1))s\log_2 s\) bits. A sieve could assign content
  by interval, subtracting any valuations already removed in children.
  This estimate alone leaves quadratic-factor products of order
  \(s\log b\) bits and does not remove a logarithm from the cost bound.

* **Sharper spatial tail.** For \(k>L\) each pair satisfies
  \(q(k-j)q(k+j)=(k^2+a^2-j^2)^2+4a^2j^2\).
  Retaining these positive corrections can tighten the tail estimate.
  For \(h\ge a\), another simple bound follows from concavity of
  \(\log(1-x)\). With \(\rho=(h+1)(2h+1)/(6h^2)\),
  \(\prod_{j=1}^h(1-j^2/L^2)\ge(1-h^2/L^2)^{h\rho}\).
  Thus (2) stays valid when \(L^2-h^2\) is replaced by
  \(L^2(1-h^2/L^2)^\rho\). At fixed \(a,h\) this can shorten the
  summation while retaining a rigorous enclosure.

## 6. Moving the poles onto the real line

A second version removes both the hyperbolic correction and the
irreducible quadratics. It uses the **sum** identity in (1) at
\(a=i/4\). For fixed \(h\) the series of rational functions converges
locally uniformly away from \(a\in i\mathbb Z\), by comparison with
\(\sum_{k\ne0}|k|^{-4h-2}\) after omitting finitely many terms.
The proof of (1) holds for every real \(a>0\), so the identity theorem
extends the sum formula to \(a=i/4\). The integral in (1) would have
real poles there and is unnecessary.

Now \(\coth(i\pi/4)=-i\), \(q(x)=(4x-1)(4x+1)/16\), and

\[
\frac{1}{4\binom{4h}{2h}}
\prod_{j=1}^{2h}(j^2-1/4)=\frac{(4h+1)!}{2^{8h+2}}.
\]

The factors of \(16^{2h+1}/F(k)\) are the consecutive odd integers
from \(4k-4h-1\) through \(4k+4h+1\). Thus, putting \(m=4h+1\),

\[
\pi=t_0+2\sum_{k=1}^\infty t_k,\qquad
t_k=
\begin{cases}
\displaystyle\frac{4m!}{(4h+1-4k)!!(4h+1+4k)!!},&0\le k\le h,\\[5pt]
\displaystyle-\frac{4m!(4k-4h-3)!!}{(4k+4h+1)!!},&k>h.
\end{cases}
\tag{5}
\]

One recurrence handles both regions, including the sign change.

\[
t_0=\frac{4\cdot16^h}{(4h+1)\binom{4h}{2h}},\qquad
\frac{t_{k+1}}{t_k}
=\frac{(4h-4k-1)(4h-4k+1)}
{(4h+4k+3)(4h+4k+5)}.
\]

For \(d\ge0\) let \(R_{h+d}=t_0+2\sum_{k=1}^{h+d}t_k\).
The beta integral gives

\[
|t_{h+1+j}|=2^{1-m}\int_0^1 x^{2j+1/2}(1-x)^m\,dx.
\]

Sum the positive tail over \(j\ge d\) and use
\(\sqrt{x}/(1+x)\le1/2\). This gives a one-sided certificate

\[
0<R_{h+d}-\pi=
2^{1-4h}\int_0^1\frac{x^{2d+1/2}(1-x)^{4h}}{1+x}\,dx
\le\frac{2^{-4h}}{(4h+2d+1)\binom{4h+2d}{2d}}.
\tag{6}
\]

For instance \(d=0,\ 4h\ge n\log_2(10)+G\) suffices for the
projection in section 4. To choose a faster cutoff, put
\(r=2d/(4h+2d)\) and let \(H_2\) be the binary entropy.
Stirling's formula gives the leading bits per lattice step of the
bound in (6) as

\[
\frac{4(1-r+H_2(r))}{1+r}.
\]

The derivative has the sign of
\(\log_2((1-r)^2/r)-1\), so \(r=2-\sqrt3\), or
\(d/h=\sqrt3-1\), maximizes this estimate at about 5.8 bits per
step. Equation (6) remains the exact test.

At \(d=0\), (6) with \(x=y^2\) and \(u=(1-y^2)/2\) reduces the
finite approximation to

\[
R_h=4\int_0^1\frac{1+y^2u^{4h}}{1+y^2}\,dy
=2\sum_{j=0}^{4h-1}\frac{j!}{(2j+1)!!}
+4\frac{(4h)!}{(8h+1)!!}.
\]

Thus this cutoff regroups a finite Euler transformation of the
Leibniz sum. The lattice recurrence represents \(4h\) transformed
terms with \(h\) steps.

### Linear denominator height

Every \(t_k\) in (5), \(0\le k\le L\), has a reduced denominator
dividing the odd part of \(\operatorname{lcm}(1,\ldots,4h+4L+1)\).
To see this, fix an odd prime power \(b=p^e\). Its contribution
to the valuation of \((4s+1)!!\), for \(s\ge0\), is

\[
D_b(s)=\left\lfloor\frac{4s+1}{b}\right\rfloor-
\left\lfloor\frac{2s}{b}\right\rfloor
=\left\lfloor\frac{2s+(b+1)/2}{b}\right\rfloor .
\]

For \(k\le h\),
\(D_b(h-k)+D_b(h+k)\le\lfloor m/b\rfloor+1\) by adding the
arguments of the floors. For \(k>h\),
\(D_b(k+h)-D_b(k-h-1)\le\lceil(m+1)/b\rceil
=\lfloor m/b\rfloor+1\). In both cases \(m!\) supplies
\(\lfloor m/b\rfloor\) and the deficit is at most one per prime
power. There is no factor of two in a denominator in (5).
This proves the claim, giving \(O(h+L)\) bits for the common
denominator by the Chebyshev bound. The recurrence implies
\(|t_k|\le t_0\le4\), so the corresponding numerators also have
linear bit length. Raw binary splitting can still build intermediate
products with \(O(L\log L)\) bits. The denominator bound by itself
does not accelerate those merges.

### Relation to sampling every third harmonic

Let \(w_k\) equal \(\pi\) times the \(k\)-th complex Fourier coefficient
of the periodic extension of \(\cos(x/2)^{2M-1}\) from \([-\pi,\pi]\).
The integral at zero and integration by parts give
\(w_0=4^M/(M\binom{2M}{M})\) and
\(w_k/w_{k-1}=(2M-2k+1)/(2M+2k-1)\). Formula (5) therefore samples
every **second** harmonic with \(M=2h+1\) and \(t_j=2w_{2j}\).
Sampling at \(0,\pm2\pi/3\) instead gives
\(3\sum_{j\in\mathbb Z}w_{3j}=\pi(1+2^{2-2M})\).
For \(k\ge M\), the same recurrence or the beta integral gives
\(w_k=(-1)^{k-M}2^{1-2M}\int_0^1 x^{k-M-1/2}(1-x)^{2M-1}\,dx\).
Every third term then alternates with decreasing magnitude.
At \(M=2J,\ J\ge1\), the first omitted index \(k=3J+3\) permits
factoring out \([x(1-x)^4]^{J-1}\le(256/3125)^{J-1}\).
The remaining integrand is at most \(x(1-x)^3\), with integral \(1/20\).
After scaling by \(6/(1+2^{2-2M})\), the two-sided error is below
\(8(16/3125)^J\), so \(24(16/3125)^J\) is also safe.
The third-harmonic version gains \(\log_2(3125/16)>7.6\) bits per
step in this bound, with three linear factors per side in the ratio.
