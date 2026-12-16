# A decimal π window from packets of Fourier coefficients

The [packet extractor](../decimal_extract_packets.cpp) groups adjacent
harmonics of one parity. A polynomial
of degree \(s-1\) evaluates each packet at its center. With \(s\) near
\(\sqrt{3J/2}\), both the degree and the number of sampled centers are
of order \(\sqrt J\). Section 6 accounts for the bit sizes and explains
why the work still grows at least linearly in this implementation.

## 1. The starting coefficients

For a positive integer \(m\), extend
\(f_m(x)=\cos^{2m-1}(x/2)\) from \([-\pi,\pi]\) periodically. Write

\[
A_k(m)=\frac12\int_{-\pi}^{\pi}f_m(x)e^{-ikx}\,dx,
\qquad
f_m(x)=\frac1\pi\sum_{k\in\mathbb Z}A_k(m)e^{ikx}.
\]

These are \(\pi\) times the usual complex Fourier coefficients. They
are real and even in \(k\). The periodic function is continuous with
piecewise smooth derivative. Two integrations by parts, including the
possible derivative jump, give absolute convergence of the series.
The cosine power integral and a first-order recurrence give

\[
A_0(m)=\frac{4^m}{m\binom{2m}{m}},\qquad
\frac{A_k(m)}{A_{k-1}(m)}
=\frac{2m-2k+1}{2m+2k-1}\quad(k\ge1).
\tag{1}
\]

Indeed, \(A_0=2\int_0^{\pi/2}\cos^{2m-1}t\,dt\). For the recurrence
integrate the derivative of
\(\cos^{2m}(x/2)e^{-i(k-1/2)x}\) over \([-\pi,\pi]\). Both endpoint
values vanish. Expanding the sine and cosine of \(x/2\) gives (1).
In particular all \(A_k\) are rational and nonzero.

For \(k\ge m\) we also have

\[
A_k(m)=(-1)^{k-m}2^{1-2m}
\int_0^1 t^{k-m-1/2}(1-t)^{2m-1}\,dt .
\tag{2}
\]

At \(k=m\) the beta integral gives
\(2(2m-1)!/(4m-1)!!\), the value obtained by multiplying (1).
Increasing \(k\) gives the same ratio as (1), proving (2).

## 2. A finite orbit and its packets

Let \(B,s\ge1\) be integers, \(M=B+s-1\), and set

\[
g(x)=f_B(x)\,U_{s-1}(\cos x),\qquad
U_{s-1}(\cos x)=\frac{\sin(sx)}{\sin x}
=\sum_{r=0}^{s-1} e^{i(s-1-2r)x}.
\]

The finite sum defines the values at multiples of \(\pi\). At the
\(2s\) points \(x_\ell=\pi\ell/s\), \(0\le\ell<2s\), the only
nonzero contribution is \(g(0)=s\). In particular \(g(\pi)=0\).
The average is exactly \(1/2\). Write \(G_k\) for \(\pi\) times the
complex Fourier coefficients of \(g\). Averaging the Fourier series
kills every frequency except multiples of \(2s\), so

\[
G_k=\sum_{r=0}^{s-1} A_{k-s+1+2r}(B),\qquad
\pi=2G_0+4\sum_{j\ge1}G_{2sj}.
\tag{3}
\]

The packet at \(k\) ends at \(k+s-1\) and the next one starts at
\(k+s+1\). Thus for any number \(C\) of positive centers, the finite
approximation has two exactly equivalent expressions

\[
R_C=2G_0+4\sum_{j=1}^C G_{2sj}
=2\!\!\!\sum_{\substack{|r|\le 2sC+s-1\\r\equiv s-1\pmod2}}
A_r(B).
\tag{4}
\]

The central packet already includes both signs of its nonzero
frequencies. Counting it once in the two-sided sum is essential.
Equation (4) provides an independent check using (1) alone. It also
links the construction to the even-harmonic sum in
[the Cauchy lattice derivation](cauchy_lattice.md). When \(s\) is even
the packets select the odd harmonics instead.

## 3. A uniform error bound

For the one-based position \(n+1\), let \(G\) be the binary guard,
\(H_n=\lceil3321929\,n/1000000\rceil\), and take

\[
J=4\left\lceil\frac{5(H_n+G+5)}{152}\right\rceil,\qquad
B=2J,\qquad s=\left\lfloor\sqrt{3J/2}\right\rfloor,\qquad
C=2\left\lceil\frac{3J}{4s}\right\rceil .
\tag{5}
\]

Here \(3321929/1000000>\log_2 10\). The quantity \(C\) counts positive
centers. Their negative counterparts are incorporated in (4).
The first omitted positive harmonic has index
\(2s(C+1)-s+1=2sC+s+1\ge3J+1\). By (2) all omitted terms have
sign \((-1)^{s-1}\), since \(B\) is even. To bound their magnitude,
enlarge the tail to **both** parities and sum the geometric series
under the integral, using nonnegativity.

\[
\begin{aligned}
|\pi-R_C|
&\le4\sum_{k\ge3J+1}|A_k(2J)|\\
&=4\cdot2^{1-4J}\int_0^1 t^{J+1/2}(1-t)^{4J-2}\,dt\\
&\le4\cdot2^{1-4J}
   \left(\frac{256}{3125}\right)^{J-1}
   \int_0^1 t^{3/2}(1-t)^2\,dt\\
&=\frac{3125}{630}\left(\frac{16}{3125}\right)^J .
\end{aligned}
\]

The maximum of \(t(1-t)^4\) on \([0,1]\) is \(256/3125\) at \(t=1/5\),
and the remaining integral is \(16/315\).
Since \(\log_2(3125/16)>38/5\) and \((38/5)J\ge H_n+G+5\),

\[
0<(-1)^{s-1}(\pi-R_C)<5\left(\frac{16}{3125}\right)^J,\qquad
2^G10^n|\pi-R_C|<5/32 .
\tag{6}
\]

The logarithm inequality can also be checked by raising both sides
of \(3125/16>2^{38/5}\) to the fifth power. The looser constant \(24\)
in place of \(5\) still leaves the scaled error below one unit.

## 4. One polynomial for all centers

Put \(u=\cos^2(x/2)\). Then

\[
U_{s-1}(2u-1)=\sum_{j=0}^{s-1} c_j u^j,\qquad
c_j=(-1)^{s-1-j}4^j\binom{s+j}{2j+1}.
\]

To verify the coefficients, expand the generating function

\[
\sum_{r\ge0}U_r(2u-1)z^r
=\frac{1}{(1+z)^2-4uz}
=\sum_{j\ge0}\frac{(4u)^j z^j}{(1+z)^{2j+2}}
\]

and extract the coefficient of \(z^{s-1}\). Multiplying by \(f_B\)
now gives \(G_k=\sum_j c_j A_k(B+j)\). From (1), or by cancelling
successive factors in the product for \(A_k\), we get

\[
\frac{A_k(B+i)}{A_k(B+i-1)}
=\frac{b_i}{a_i(k^2)},\qquad
b_i=(2(B+i)-1)(2(B+i)-2),\qquad
a_i(X)=(2(B+i)-1)^2-4X .
\]

No \(a_i(k^2)\) vanishes at an integer \(k\). Express each coefficient
relative to \(A_k(M)\), with \(M=B+s-1\), and clear denominators.
Writing \(D_s=\prod_{i=1}^{s-1} b_i\), this yields

\[
\begin{aligned}
P(X)&=\sum_{j=0}^{s-1} c_j
    \left(\prod_{i=1}^{j} b_i\right)
    \left(\prod_{j<i<s} a_i(X)\right),\\
G_k&=A_k(M)\,\frac{P(k^2)}{D_s}.
\end{aligned}
\tag{7}
\]

All products over empty index ranges are one. The leading coefficient
of \(P\) is \(s4^{s-1}\), from \(j=0\). A convenient divide-and-conquer
construction is the ordered product

\[
\prod_{j=0}^{s-1}
\begin{pmatrix} b_j&b_j c_j\\0&a_j(X)\end{pmatrix}
=
\begin{pmatrix}
D_s&P(X)\\0&\prod_{i=1}^{s-1}a_i(X)
\end{pmatrix},
\qquad b_0=a_0=1
\]

where the two endpoint values are conventions for this product only.
The top right entry chooses exactly one \(b_j c_j\) from the product.
An equivalent scalar recursion carries the three nonzero entries.
The coefficients themselves can start at \(c_0=(-1)^{s-1}s\) and use

\[
\frac{c_{j+1}}{c_j}
=-\frac{4(s+j+1)(s-j-1)}{(2j+2)(2j+3)}
\quad(0\le j<s-1).
\]

Evaluate the polynomial at \(x_j=(2sj)^2\), \(0\le j\le C\), by
reducing modulo products of the monic factors \(X-x_j\). Passing
remainders down a product tree ends with the exact integers
\(W_j=P(x_j)\). Monicity permits this operation over the integers.

## 5. Exact rational assembly and the window

One possible assembly uses the products between consecutive centers

\[
p_j=\prod_{i=2s(j-1)+1}^{2sj}(2M-2i+1),\qquad
q_j=\prod_{i=2s(j-1)+1}^{2sj}(2M+2i-1).
\]

By (1), \(p_j/q_j=A_{2sj}(M)/A_{2s(j-1)}(M)\). A leaf for
\(j\ge1\) is the triple \((p_j,q_j,p_j W_j)\). Combine consecutive
triples \((p_L,q_L,T_L)\) and \((p_R,q_R,T_R)\) into

\[
(p_Lp_R,\ q_Lq_R,\ T_Lq_R+p_LT_R).
\]

Inductively the root has \(T/q=\sum_{j=1}^C W_j
\prod_{i=1}^j(p_i/q_i)\). The central weight enters separately.
Equations (4) and (7) give

\[
R_C=\frac{2 A_0(M)}{D_s}\left(W_0+\frac{2T}{q}\right).
\tag{8}
\]

### Removing common factors

For a triple spanning \(v\) centers put \(w=2sv\), and define

\[
D(w)=\operatorname{oddpart}\!\left(
\frac{w!}{\operatorname{lcm}(1,\ldots,w)}\right).
\]

Every summand in the untrimmed \(T\) is a weight times a numerator
progression of length \(u\) and a denominator progression of length
\(w-u\). Each progression has step \(2\) or \(-2\). For an odd
prime power \(b=p^e\) these runs contribute at least
\(\lfloor u/b\rfloor+\lfloor(w-u)/b\rfloor\) multiples of \(b\).
That is at least \(\max(0,\lfloor w/b\rfloor-1)\). The same bound
holds for the \(p_j\) and \(q_j\) products over the entire block.
Summing over powers of each odd prime proves that \(D(w)\) divides
all three entries regardless of the integer packet weights.

The leaves divide by \(D(2s)\). A merge of lengths \(w_L,w_R\)
divides only by \(D(w_L+w_R)/(D(w_L)D(w_R))\), as the children have
already removed the rest. For each prime power its extra exponent
is the difference between the parent and child bounds above, in
\(\{0,1,2\}\) by the floor inequalities. It is zero if
\(b>\max(w_L,w_R)\). These incremental integers can be cached by
block width. Dividing a triple by a common factor preserves both
ratios \(p/q\) and \(T/q\).

### Projecting the two halves

The implementation stops before the final merge. For the left and
right triples in (8), write \(R_C=R_L+R_R\), where

\[
R_L=\frac{2A_0(M)}{D_s}\left(W_0+\frac{2T_L}{q_L}\right),
\qquad
R_R=\frac{2A_0(M)}{D_s}\frac{2p_LT_R}{q_Lq_R}.
\]

For each exact fraction \(R_i=N_i/D_i\), \(D_i>0\), compute the
nonnegative remainder and guard integer

\[
r_i=(10^n N_i)\bmod D_i,\qquad
H_i=\left\lfloor\frac{2^G r_i}{D_i}\right\rfloor .
\]

Set \(H=(H_L+H_R)\bmod 2^G\). Each floor loses less than one unit.
For some integer \(I\), (6) gives
\(H-1<2^G(10^n\pi-I)<H+3\). There is no need to compute \(I\).
For a requested width \(d\) let \(v=(10^dH)\bmod 2^G\).
A sufficient certification test is

\[
\min(v,2^G-v)>3\cdot 10^d .
\]

Indeed, the unknown scaled value then stays strictly between the
same pair of consecutive integer multiples of \(2^G\) as \(10^d H\).
Return \(\lfloor 10^dH/2^G\rfloor\) padded to \(d\) places.
On a failed comparison increase the guard and recompute (5).
Irrationality of \(\pi\) ensures eventual separation with unlimited
precision for any fixed position and width. The executable limits
the guard and can report an unresolved boundary. The cost estimates
below apply to one choice of guard.

## 6. What the sample count saves

The number of centers is small because each contains \(s\) harmonics.
Indeed \(s^2\le3J/2\le s^2+2s\), so (5) gives
\(s\le C\le s+3\). There are \(\Theta(\sqrt J)\) values of \(P\)
to obtain, yet (4) includes \(\Theta(J)\) original frequencies.
The products between centers in (8) still traverse \(2sC=\Theta(J)\)
linear factors per side. The method avoids storing digits before the
window. This grouping alone gives no sublinear work bound.

Here are bit costs for theoretical fast integer and polynomial
arithmetic. Write \(\ell=\log_2(2J)\), and let \(\mathcal M(t)\)
denote the cost of multiplying \(t\)-bit integers with
\(\mathcal M(t)/t\) nondecreasing.

* **Coefficient height.** Each \(b_i\), each coefficient of \(a_i\),
  and every \(x_j\) has \(O(\ell)\) bits. Each \(c_j\) has \(O(s)\)
  bits. Using the product of sums of absolute coefficients to bound
  a polynomial product shows that all entries in the matrix tree
  have coefficients of \(O(s\ell)\) bits. The same bound holds for
  \(D_s\) and each \(W_j\). For example, \(D_s\) itself already has
  \(\Theta(s\ell)\) bits as \(J\) increases.
* **Fast evaluation.** A product over \(v\) evaluation points is
  monic of degree \(v\). The reciprocal of its reversed polynomial
  is \(\prod_i(1-x_i z)^{-1}\). Its coefficient of \(z^t\) has
  magnitude at most
  \(\binom{t+v-1}{t}(\max_i|x_i|)^t\).
  For \(t,v=O(s)\) this is at most \(2^{O(s\ell)}\).
  Reversed monic division of \(P\) by any node polynomial therefore
  yields quotient and remainder coefficients of \(O(s\ell)\) bits.
  Every remainder obtained down the tree is also the direct
  remainder of \(P\), so this bound applies at every depth.
* **Work per level.** Multiplying polynomials of degree \(O(v)\)
  with \(O(s\ell)\)-bit coefficients by Kronecker substitution costs
  \(O(\mathcal M(vs\ell))\), including room for signs and carries.
  Fast monic division fits this bound using a truncated reciprocal
  doubled successively. The sum of the degree bounds at any level
  is \(O(s)\). Thus the matrix product, point product and remainder
  trees together cost
  \(O(\mathcal M(s^2\ell)\log(2s))\), or
  \(O(\mathcal M(J\ell)\ell)\).
* **Remaining arithmetic.** A node covering \(v\) positive centers
  contains \(O(vs\ell)\) bits per integer in (8), including room for
  a weight and the sum of \(v\) products. The balanced integer trees
  and the construction of \(A_0(M)\) fit the same overall bound.
  With fast division, scaling by powers of ten and projection fit
  it too.

These estimates give soft-linear bit complexity, for example
\(O(J\log^3 J)\) with \(\mathcal M(t)=O(t\log t)\). They describe
algorithms that can be used for the operations. They do not predict
which multiplication and division routines a particular library
version chooses or how fast they run on a given machine.

### A smaller denominator exists

There is extra cancellation in (4) that the raw product sizes in
(8) do not capture. Set \(K=2sC+s-1\). The reduced denominator of
\(R_C\) divides the odd part of
\(\operatorname{lcm}(1,\ldots,2B+2K-1)\), which has \(O(J)\) bits
by the Chebyshev bound.

For the proof write \(F(t)=(2t-1)!!\) for \(t\ge0\), with \(F(0)=1\).
From (1), for \(k\ge0\),

\[
|A_k(B)|=2(2B-1)!
\begin{cases}
1/(F(B-k)F(B+k)),& k\le B,\\
F(k-B)/F(k+B),& k\ge B.
\end{cases}
\]

Each odd prime power \(b=p^e\) contributes
\(E_b(t)=\lfloor(t+(b-1)/2)/b\rfloor\) to the valuation of \(F(t)\),
by counting odd multiples of \(b\). For \(k\le B\),
\(E_b(B-k)+E_b(B+k)\le\lfloor(2B-1)/b\rfloor+1\).
For \(k\ge B\),
\(E_b(k+B)-E_b(k-B)\le\lceil 2B/b\rceil
=\lfloor(2B-1)/b\rfloor+1\).
In either case \((2B-1)!\) supplies all but at most one occurrence
per prime power. The same common denominator works for every term
of (4), proving the claim. Exploiting this bound during construction
requires additional cancellation work. A small final denominator
alone does not bound the sizes of the intervening polynomials.
