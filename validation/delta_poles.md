# Recovering a finite Chudnovsky split from shared pole data

Research draft, 16 December 2026. The target is the **exact finite**
Chudnovsky transfer over \(K\) consecutive terms starting at zero. The
construction below keeps the same rational argument at all sizes. It
replaces the dense lower levels by a common family of modular coefficient
queries and shorter real approximations. Under the bit model specified
below the proposed cost is \(O(K\log^2 K\log\log K)\) with \(O(K)\)
live data bits plus arithmetic workspace. This is a theoretical proposal.
The measured Delta executable does not implement it.

## 1. Exact local quantities

Write

\[
 A=13591409,\quad B=545140134,\quad J=53360^3,\quad X=1728J=640320^3,
 \qquad z=-1/J.
\]

Let \(d_i=(6i)!/((3i)!(i!)^3)\),
\(P(v)=(6v-5)(2v-1)(6v-1)\), and put

\[
 c_l(k)=\frac{d_{l+k}}{1728^k d_l}
   =\prod_{i=1}^k\frac{P(l+i)}{72(l+i)^3},\qquad
 H_l(q)=\sum_{k\ge0}c_l(k)q^k .
\]

The product expression defines the same coefficients in a formal
variable \(l\). On a block \([l,l+w)\) write

\[
 S_w(l)=\sum_{k<w}(A+B(l+k))c_l(k)z^k,\qquad
 L_{l,w}=\operatorname{lcm}(l+1,\ldots,l+w).
\]

One may store just the three integers

\[
 L_{l,w},\qquad V_{l,w}=L_{l,w}^3 d_{l+w}/d_l,\qquad
 U_{l,w}=X^w L_{l,w}^3 S_w(l).                              \tag{1}
\]

Indeed for each prime power \(q=p^a\) the contribution to
\(\nu_p(d_i)\) is
\(\lfloor6i/q\rfloor-\lfloor3i/q\rfloor-3\lfloor i/q\rfloor\).
As a function of \(\{i/q\}\) it increases by one at \(1/6,1/2,5/6\).
Its drop between \(l\) and \(l+k\) is at most three and requires
a multiple of \(q\) in \((l,l+k]\). This proves that \(L_{l,w}^3\)
clears every \(d_{l+k}/d_l\) for \(k\le w\). Also
\(c_l(k) z^k=(-1)^k d_{l+k}/(X^k d_l)\).

At an adjacent merge, subscripts 1 and 2 denote the children in
increasing order. With \(g=\gcd(L_1,L_2)\) the parent is

\[
 L=L_1L_2/g,\quad V=V_1V_2/g^3,\quad
 U=\big(U_1 X^{w_2} L_2^3+(-1)^{w_1}V_1 U_2\big)/g^3.          \tag{2}
\]

Substitution proves the identities including exact divisibility.
At the root the desired sum equals \(U/(X^K L^3)\).

## 2. A short real approximation

For each \(a\in\{1/6,1/2,5/6\}\) let \(X_a\) have beta distribution
with parameters \(l+a,1-a\), independently, and set \(Z=\prod_a X_a\).
The beta integral gives \(\mathbb E[Z^k]=c_l(k)\). This is only
an integral representation. All numerical work below is deterministic.
Write

\[
 M_h(l)=\mathbb E[(1-Z)^h]=
 \sum_{k=0}^h(-1)^k\binom hk c_l(k),\qquad
 \tau=(J+1)^{-1},
\]
\[
 a_l=A+Bl-B/(J+1),\qquad b=BJ/(J+1),\qquad
 E_r(l)=\frac{J}{J+1}\sum_{h<r}(a_l+bh)M_h(l)\tau^h .           \tag{3}
\]

The geometric expansion of \(1/(1-zZ)\) around \(Z=1\) gives
\(H_l(z)=(1-z)^{-1}\sum_{h\ge0} M_h(l)(-z/(1-z))^h\).
Applying \(A+Bl+Bz\,d/dz\) then setting \(z=-1/J\) gives exactly
\(E_\infty(l)=S_\infty(l)\). Convergence near this argument justifies
the differentiation.

For \(r\ge1,\ l>0\), convexity and \(1-Z\le\sum_a(1-X_a)\) imply

\[
 M_r(l)\le3^{r-1}\sum_a\frac{(1-a)_r}{(l+1)_r}
          \le (3r/l)^r .
\]

Here \((v)_r\) is the rising factorial. On \(l_{\min}\le l\le K\)
and \(r\le w\le K\) take

\[
 d=\left\lfloor\log_2\frac{(J+1)l_{\min}}{3w}\right\rfloor,\qquad
 C=2(A+B(2K+3)).
\]

Since \(M_h(l)\) decreases with \(h\), summing a geometric tail with
the linear weight gives

\[
 |S_\infty(l)-E_r(l)|\le C\,M_r(l)\tau^r\le C\,2^{-dr}.       \tag{4}
\]

For the original finite block both endpoints enter the identity

\[
 S_w(l)=S_\infty(l)-
   (-1)^w\frac{V_{l,w}}{X^w L_{l,w}^3}S_\infty(l+w).            \tag{5}
\]

The multiplier has magnitude at most \(J^{-w}\). Replacing both
infinite sums by \(E_r\) therefore costs at most \(2C\,2^{-dr}\).
Dropping the second endpoint altogether loses the integer after
scaling by \(X^w\).

## 3. A prime larger than the row

Consider a direct row \(S_r(l)\) or Euler row \(E_r(l)\), with
\(U_*=2K,\ r>\max(163,\sqrt{U_*})\) and \(l+r\le U_*\).
By (1) and (3), valid denominator multiples are

\[
 D_r L_{l,r}^3,\qquad
 D_r=\begin{cases}
 X^r &\text{direct},\\
 1728^r (J+1)^{r+1}&\text{Euler}.
 \end{cases}                                                 \tag{6}
\]

All prime factors of \(1728J(J+1)\) are at most 163. In particular
\(J+1=3^3\,7^2\,11^2\,19^2\,127^2\,163\).
For \(p>r\) dividing \(L_{l,r}\) there is just one \(k\in[1,r]\)
with \(l+k=mp\), and \(1\le m<p\). The prime occurs to the first
power in \(L_{l,r}\). If \(k=r\), the row ends before the pole and
its residue after multiplication by \(p^3\) is zero.

Otherwise use the truncated ring \(Y^3=0\) over coefficients integral
at \(p\). At the end substitute \(Y=mp\) modulo \(p^3\). Define the
factor with unit denominator

\[
 Z_k(Y)=\frac{\prod_{i=0}^{k-1}P(Y-i)}
                   {72^k\prod_{i=1}^{k-1}(Y-i)^3}.
\]

Terms with coefficient index below \(k\) vanish after multiplication
by \(p^3\). For \(0\le i<r-k\),

\[
 p^3c_l(k+i)\equiv m^{-3} Z_k(Y)c_Y(i)\pmod{p^3},           \tag{7}
\]

as follows by isolating the factor \((l+k)^3\). All the other
denominators are units. For the direct row it follows that

\[
 p^3 S_r(l)\equiv m^{-3}Z_k(Y)z^k
 \sum_{i<r-k} (A+B(Y+i))c_Y(i)z^i \pmod{p^3}.               \tag{8}
\]

The sum on the right is a prefix of one sequence, regardless of the
starting index of the block.

## 4. Removing the moving exponent from the Euler residue

Let \(\mathcal M_l(t)=\sum_{h\ge0} M_h(l)t^h\). The binomial transform
gives \(\mathcal M_l(t)=(1-t)^{-1}H_l(-t/(1-t))\).
By (7), through degree \(r-1\),

\[
 p^3\mathcal M_l(t)\equiv
 m^{-3}Z_k(Y)(-t)^k(1-t)^{-k-1}H_Y(-t/(1-t))\pmod{p^3}.
\]

The exponent \(-k-1\) varies with the prime. To handle the entire
weighted prefix, use

\[
 E_r(l)=\frac{J}{J+1}\tau^{r-1}[t^{r-1}]\mathcal M_l(t)
 \left(\frac{a_l+b(r-1)}{1-t/\tau}
       -\frac{b(t/\tau)}{(1-t/\tau)^2}\right).
\]

In the coefficient residue substitute \(t=u/(1+u)\).
The differential \(dt/t^r\) becomes \((1+u)^{r-2}du/u^r\), while
\(t^k(1-t)^{-k-1}=u^k(1+u)\). Both terms in parentheses give another
factor \(1+u\). Thus the exponent of \(1+u\) is **exactly \(r\)**
for every query. Define two common sequences

\[
 B_{r,n}(Y)=[u^n]\frac{(1+u)^r H_Y(-u)}{1-Ju},\qquad
 C_{r,n}(Y)=[u^n]\frac{(J+1)u(1+u)^r H_Y(-u)}{(1-Ju)^2}.
\]

For \(n=r-1-k\) the required answer is

\[
 p^3 E_r(l)\equiv
 \frac{(-1)^k J Z_k(Y)}{m^3(J+1)^r}
 \big((a_l+b(r-1))B_{r,n}(Y)-b C_{r,n}(Y)\big)
 \pmod{p^3}.                                                  \tag{9}
\]

All dependence on the start is now a final word-size calculation.
The two universal indices are \(k\) and \(r-1-k\).

## 5. A bounded-order transfer for all the residues

The reversed factors satisfy \(Z_1=P(Y)/72\) and

\[
 Z_{k+1}=Z_k\frac{P(Y-k)}{72(Y-k)^3}.
\]

The direct prefix in (8) uses the displayed recurrence for \(c_Y(i)\)
and an ordinary running sum. Both give constant-dimensional rational
linear transfers with polynomial entries after clearing denominators.
For the Euler sequence let \(\theta=u\,d/du\). The same ratio gives

\[
 \left[(\theta+Y)^3+u\prod_{a}(\theta+Y+a)\right] H_Y(-u)=Y^3 .
\]

Put \(g_{i,n}=[u^n](1+u)^r(\theta+Y)^iH_Y(-u)\) for \(0\le i\le2\).
Drop \(r\) from the subscripts of \(B_{r,n},C_{r,n}\) in this
paragraph. At \(n=0\) the five entries
\((g_{0,0},g_{1,0},g_{2,0},B_0,C_0)\) are \((1,Y,Y^2,1,0)\).
For \(n\ge1\) set \(v=n-1+Y-r\). The updates in order are

\[
\begin{aligned}
 (n+Y)g_{2,n}
 &=-(v+3/2)g_{2,n-1}-(23/36)g_{1,n-1}-(5/72)g_{0,n-1}
      +Y^3\binom rn,\\
 (n+Y)g_{1,n}&=g_{2,n}+g_{2,n-1}-v g_{1,n-1},\\
 (n+Y)g_{0,n}&=g_{1,n}+g_{1,n-1}-v g_{0,n-1},\\
 B_n&=g_{0,n}+J B_{n-1},\\
 C_n&=(J+1)B_{n-1}+J C_{n-1}.
\end{aligned}                                                   \tag{10}
\]

Indeed \(\prod_a(X+a)=X^3+3X^2/2+23X/36+5/72\).
Apply the product rule to
\((1+u)(\theta+Y)[(1+u)^r(\theta+Y)^i H_Y(-u)]\).
Differentiation of the prefactor supplies \(ru\) times the old
series. For \(i=2\) substitute the differential equation to remove
the third derivative. Coefficient comparison gives the first three
rows of (10), and the last two follow by multiplying the definitions
by \(1-Ju\). In the ring modulo \(Y^3\) the forcing term vanishes,
and \((n+Y)^{-1}=(n^2-nY+Y^2)/n^3\).

Keeping three ordinary coordinates per formal coefficient turns each
transfer into a fixed-size matrix of integers divided by one integer.
Accumulate a common denominator along with the numerator state. All
one-step entries have \(O(\log K)\) bits. Every denominator used up to
the queried indices is a unit modulo each \(p^3\) in that row.
The integer products may contain factorials, but the query moduli
remain \(p^3\) throughout. There is no division by \(Y\).

For the terminal calculation **at the actual integer \(Y=l\)** the
forcing term of (10) must be retained. One extra coordinate suffices,
since \(\binom{r}n/\binom{r}{n-1}=(r+1-n)/n\). Use the ordinary
divisor \(n+l\) in the first three rows and exact rational splitting.
The coefficient identity preceding (9), with \(\mathcal M_l(t)\)
itself, gives

\[
 E_r(l)=\frac{J}{(J+1)^r}
 \big((a_l+b(r-1))B_{r,r-1}(l)-b C_{r,r-1}(l)\big).
\]

Here the two sequences are evaluated without the formal truncation
in \(Y\). This distinction also matters at a zero start.

## 6. Recovering the missing integers

For either type of row of length \(r>\max(163,\sqrt{U_*})\), put

\[
 M=D_r\prod_{p\le r}p^{3\lfloor\log_p U_*\rfloor}.
\]

Write \(R\) for the desired rational and \(b_p\) for the least
residue of \(p^3R\) from (8) or (9). Then

\[
 Y_R=\sum_{\substack{p>r\\p\mid L_{l,r}}}\frac{b_p}{p^3},
 \qquad M(R-Y_R)\in\mathbb Z .
\]

For each large prime the only term in this sum with that prime in
the denominator cancels the local nonintegral part of \(R\).
The multiplier clears the rest by (6). Sum the fractions first,
optionally modulo integers, and multiply by \(M\) once. Given a real
approximation \(R'\) with \(M|R-R'|<1/2\), exact recovery is

\[
 R=Y_R+\frac{\operatorname{round}(M(R'-Y_R))}{M}.                \tag{11}
\]

For a useful elementary size bound put \(L_0(r)=\operatorname{lcm}(1,\ldots,r)\).
For \(p\le r\) one has
\(\lfloor\log_p U_*\rfloor\le 3\lfloor\log_p r\rfloor\).
Moreover \(L_0(2m)\) divides \(L_0(m)\binom{2m}m\), since each new
prime power in \((m,2m]\) gives a carry. Dyadic iteration gives
\(\log_2 L_0(r)<4r\). The product in \(M\) divides \(L_0(r)^9\),
and \(D_r<2^{59r+48}\). Thus \(\log_2 M<95r+48\).

Use the common next length

\[
 r'=\left\lceil\frac{95r+48+\operatorname{bitlength}(C)+5}{d}\right\rceil .
                                                                    \tag{12}
\]

For a direct row take \(R'\) from (5) with both infinite sums replaced
by \(E_{r'}\). For an Euler row take \(R'=E_{r'}(l)\).
Whenever \(r'\le r\), (4) and (5) bound the absolute error in either
case by \(2C\,2^{-dr'}\), more than sufficient for (11).
All starts in a batch can use the same lengths. At the direct level
the right endpoint of one block is the left endpoint of the next.
Thus the Euler recursion needs only one more start than the number
of direct blocks. It does not branch recursively.

In an implementation the actual bit length of \(M\) may replace
\(95r+48\) in (12). A safe alternative is to replace each low-prime
exponent by the largest exponent needed among the starts in the batch.
Both changes reduce the conservatism of the size test.

## 7. Proposed cost accounting

Let \(L=\operatorname{bitlength}(K)\), \(H=\operatorname{bitlength}(L)\),
\(F=\lceil\sqrt L\rceil\) and \(w=\lfloor K/(LF)\rfloor\).
Use the [log-squared draft's arithmetic model](log_squared_extraction_2026-12-14.md)
with multiplication and division at \(O(M(b))\),
\(M(b)=O(b\log(b+2))\), inversion at \(O(M(b)\log(b+2))\), and
sequential sorting charged explicitly. The claims here are asymptotic.

### Widths and storage

Evaluate the initial \(l_{\min}=Fw+(K\bmod w)\) terms by ordinary
exact splitting, retaining (1). Their raw transfer products have
\(O(l_{\min}L)=O(K)\) bits. Their cost is \(O(KL^2)\).
The remaining \(O(LF)\) blocks all have width \(w\). Process batches
of at most \(L\) consecutive blocks. The exponent \(d\) in (4) grows
as \(\Theta(H)\). Stop the Euler recursion at

\[
 r\le \max\bigl(163,\lceil\sqrt{U_*}\rceil,\lceil w/L\rceil\bigr).
\]

Eventually the threshold is \(\lceil w/L\rceil\), and every nonterminal
row in (12) contracts by at least a factor of two. There are \(O(H)\)
lengths and

\[
 \sum_r r=O(w),\qquad
 \sum_r r(1+\log(U_*/r))=O(wH).                                \tag{13}
\]

These sums include the direct length \(w\). The second follows by
comparison with \(w/2^i\) and summing the geometric tail weighted by
\(1+\log(U_*/w)+i\). If the initial parameters fail or a length does
not halve, ordinary exact splitting of the original finite sum is
available for those finite exceptions. This is a large practical
qualification. Formula (12) with its coarse constants is very
conservative and can fail to contract throughout feasible input sizes.

For a nonterminal row,
\(\prod_{p>r,\ p\mid L_{l,r}}p\) divides \(\binom{l+r}r\) because
none of these primes divides \(r!\). The total large-prime modulus
length per start is \(O(r(1+\log(U_*/r)))\). This includes cubes
and a constant number of queries per prime. Each such prime has
\(\Omega(L)\) bits, so fixed-word metadata fits. Together with the
low factors this gives the same estimate for the bits of a rational
returned by (11). Its numerator adds at most \(O(L)\) bits, since
the unscaled sums are \(O(K)\). Terminal rational splitting may
temporarily keep \(O(rL)\) bits per start. Its cost across all starts
is \(O((K/w)(w/L)L^3)=O(KL^2)\).

### Prime streams and transfer queries

Generate the primes through \(6K\) once using the
[segmented prime stream](log_squared_extraction_2026-12-14.md#2-building-the-prime-stream-without-a-sorting-surcharge)
in \(O(KL^2)\) work and \(O(K)\) stored bits. One complete scan per
start and row is sufficient. For \(p>r\), compute the first multiple
strictly above \(l\) and check if it is at most \(l+r\). Negative
tests cost \(O(LH)\). Thus even scanning \(O(K/L)\) primes for
each of \(O(LF H)\) start-row pairs costs \(O(KLF H^2)\), within
\(O(KL^2H)\). For primes up to \(\sqrt{6K}\) the additional
prime-power calculations cost at most \(\sqrt K\) times a polynomial
in \(L\). Building the low part of \(M\) by product trees costs
\(O(rL^2)\) per row per batch. A positive large-prime test can afford
\(O(L^2 H)\) for the word powers, divisions and inversions, since
there are \(O(KH/L)\) such tests over all batches by (13).

For each batch and length let \(m\) be \(rL\) plus the query mass in
bits. The common transitions in Section 5 cost \(O(rL)\) bits of
input, independently of the number of starts. Across the \(O(F)\)
batches their total input length is \(O(F w L)=O(K)\). The query
mass totals \(O(KH)\). The data in a single batch including all
levels total \(O(wL+LwH)=O(K)\) bits.

Use an accumulating remainder tree for each fixed-dimensional transfer.
Order the requests by index, divide the stream into consecutive pieces
of charged mass \(O(m/L)\), and charge the transition entries as
well as the requested moduli. At most \(O(L)\) starts can hit one
index, hence the combined mass there is \(O(L^2)=o(m/L)\).
There are \(O(L)\) pieces. Carry one exact incoming vector of
\(O(rL)\) bits, reduce it modulo the product of the piece's moduli
and advance it by the exact product of the piece. This costs
\(O(mL^2)\) over all pieces. Inside a piece the product and remainder
trees have \(O(L)\) levels each of size \(O(m/L)\) bits, with a
product tree over the moduli sharing an index when needed. Repeated
primes do not require coprimality. Retaining these levels uses \(O(m)\)
bits. The total time remains \(O(mL^2)\), including sorting into
index order and back. Balanced rational trees for the \(Y_R\) and
the exact rounding steps also fit this budget. In (5) the two
endpoint denominators can be multiplied directly for the temporary
approximation and then discarded.

### Endpoint multipliers and upper merges

For a leaf of width \(w\), find \(L_{l,w}\) from prime-power hits.
Compute each exponent of \(V_{l,w}\) by the factorial valuation formula
in Section 1 and the exponent in \(L_{l,w}\). The scan through \(6K\)
covers all possible primes, with the same per-prime costs as above.
Since \(d_{l+w}/d_l\le1728^w\), the bits in both product trees are
\(O(w(1+\log(U_*/w)))\). This covers numerator primes absent from
the pole support. There are \(O(KH/L)\) large-prime records overall
for the two leaf products. Prime records below \(\sqrt{6K}\) can
again be charged separately. For the initial prefix the lcm starts at one,
and the same construction fits \(O(K)\) bits. Conversion from the
recovered rational in (11) to (1) uses exact division.

At a merge of combined width \(v\), **avoid a full gcd of the two
large child lcms**. A prime power dividing both occurs at two distinct
indices whose difference has magnitude at most \(v\). Thus \(g\)
divides \(L_0(v)\). Scan prime powers through \(v\) for hits in both
children and build \(g\) by a product tree using \(O(v)\) factor bits.
The prime-test budget allows even one full list scan per merge.
The product trees cost \(O(KL^2)\) per level, with \(O(H)\) levels.
The other operations of (2) are a constant number of multiplications
and exact divisions per merge. At each level they act on
\(O(KH)\) total bits, hence their aggregate \(O(KLH^2)\) cost fits.

An interval of length \(v\ge w\) has
\(O(v(1+\log(U_*/v)))\) bits in (1), by the same binomial bound
on its large factors and the lcm estimate for small factors. Use a
binary-counter stack for the equal-width blocks. Their occupied
lengths decrease geometrically and the extra logarithmic factors
sum with the geometric weights to \(O(K)\) live bits. The initial
prefix can be merged last.

The resulting proposed bound is **\(O(KL^2H)\) bit operations and
\(O(K)\) live data bits plus arithmetic workspace**. This is for
exact finite series construction alone. The same method can supply
two adjacent transfers if a paired reciprocal needs them. The
[direct dense lower bound](reduced_tree_bound.md) concerns a layout
which materializes intermediate local sums at every binary level.
Here only a polylogarithmic number of direct blocks is assembled,
and the lower trees operate on shared coefficient queries.

## 8. Checks and open issues

An exact rational check of (8) and (9) used lengths \(4,7,12,23\),
every \(1\le k<r\), primes \(31,61,97,229\), and cofactors \(1,3,8\)
with \(l=mp-k\). All 504 pairs agreed with direct evaluation modulo
\(p^3\). These small cases test the pole algebra only. They do not
need the asymptotic size assumptions on unrelated primes.

The [C++ checker](check_delta_poles.cpp) evaluated (8) and (9)
against explicit coefficient products and Pascal rows. It used (10)
for the shared Euler coefficients. All 7,180 direct and 7,180 Euler
residues agreed, including 7,035 nonzero Euler results. This exercises
the modular identities and the recurrence, independently of the
proposed remainder-tree cost.

## 9. Refinements for finite intervals

The [exact recovery checker](check_delta_recovery.cpp) uses a smaller
multiplier and a sharper moment estimate. Both changes are useful when
(12) gives no contraction.

**Prime powers at a single hit.** For each prime \(p\) dividing
\(L_{l,r}\), let \(q=p^e\) be its largest power dividing a denominator
entry, and choose a corresponding index \(k\). Start the multiplier
at \(D_r\). If \(p\mid1728J(J+1)\) or if there is more than one
multiple of \(p\) in the interval, include \(q^3\) in the multiplier.
For every other prime use a modular query. There is only one hit
precisely when \(k\le p\) and \(k+p>r\). This permits some \(p\le r\).

Write \(l+k=mq\) with \(p\nmid m\). In (7)–(9) replace \(p^3\)
by \(q^3\), set \(Y=mq\) and keep \(m^{-3}\). All the factors
\(Y-i\), \(1\le i<k\), and \(Y+i\), \(1\le i\le r-k\), are units
at \(p\) since \(k-1<p\) and \(r-k<p\). This includes \(k=p\).
The relation \(Y^3=0\) holds modulo \(q^3\), so the same three
formal coordinates suffice. In (11) the corresponding fraction is
\(b_p/q^3\). A hit at \(k=r\) still contributes zero. Keeping exact
low-prime powers this way can make \(M\) depend on the start.

**Sharper decay.** Expand the \(j\)-th power of
\(\sum_a(1-X_a)\) before taking expectations. Independence gives

\[
 M_j(l)\le
 \sum_{\sum n_a=j}\binom{j}{(n_a)_a}
       \prod_a\frac{(1-a)_{n_a}}{(l+1)_{n_a}}
 \le \frac{(3/2)_j}{(l+1)^j}.
\]

The last step uses \((l+1)_{n_a}\ge(l+1)^{n_a}\) and the
multinomial Vandermonde identity, since \(\sum_a(1-a)=3/2\).
For a row of length \(r\) at start \(l\), use
\(C_*=2(A+B(2(l+r)+3))\). This bounds the geometric tail coefficient
at either endpoint through any shorter length. Test successive
\(1\le j<r\) using exact integers and accept the first \(j\) satisfying

\[
 4 C_* M\prod_{i=1}^j(2i+1)
    <\big[2(l+1)(J+1)\big]^j.                                \tag{14}
\]

Indeed (4) with the sharper moment estimate bounds each endpoint
error by \(C_* (3/2)_j/[(l+1)(J+1)]^j\). The same bound holds for
the longer Euler truncation because the omitted summands in (3)
are nonnegative. Thus (14) makes twice this error strictly smaller
than \(1/(2M)\), sufficient for both (5) and (11).

**Exact checks.** In each line the two arrows show the Euler length
used at the left and right endpoints and the terminal length used
to recover it. The checker compares each recovered Euler value with
the full exact terminal recurrence. It also compares the recovered
direct value with the original rational sum and checks the strict
rounding margin.

~~~text
start 6500000 direct 164 endpoints 160->156 160->155 PASS
start 6500000 direct 172 endpoints 167->163 167->163 PASS
start 6500000 direct 189 endpoints 183->178 183->179 PASS
start 7000000 direct 164 endpoints 160->157 160->158 PASS
start 7000000 direct 172 endpoints 168->164 168->165 PASS
start 7000000 direct 189 endpoints 184->180 184->180 PASS
~~~

All six direct recoveries and twelve Euler recoveries passed, using
3,615 modular hits of which 15 involved higher prime powers. The
lengths decrease by only a few terms here. These checks establish
finite examples of contraction and exact recovery. They do not
establish a speedup. The checker factors small intervals individually
and evaluates residues directly. It does not implement the batched
remainder trees of Section 7. The proposed asymptotic bound uses the
common lengths and prime threshold there. No complexity improvement
is inferred from the six adaptive examples.
