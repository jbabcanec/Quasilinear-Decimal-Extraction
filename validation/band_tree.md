# Arbitrary binary splits of the local Chudnovsky sums

Use the notation in [the reduced fraction proof](reduced_tree_bound.md),
including its congruence (3). All logarithms below are base two, and
all bounds hold as $K\to\infty$.

## Claim

Partition $1,\ldots,K$ into consecutive nonempty leaves, each of length
at most $(\log K)^b$ for fixed $b\ge 0$. Merge adjacent intervals by any
full binary tree. Define the following local sum on any node $I=(l,h]$
and form it at every internal node.

$$
L_I=\sum_{k=l+1}^h (-1)^k(A+Bk)
     \prod_{i=l+1}^k\frac{(6i-5)(2i-1)(6i-1)}{Ci^3}
     =t_I/d_I,\qquad d_I>0,\quad \gcd(t_I,d_I)=1,
$$

where $A=13591409$, $B=545140134$ and $C=640320^3/24$.
For either $z_I=d_I$ or $z_I=|t_I|$ one has, uniformly in the tree,

$$
\sum_{I\ {\rm internal}}\log z_I
\ \ge\ \tfrac34 K(\log K)^2-O_b(K\log K\log\log K).
$$

The conclusion also holds for a dense integer numerator or denominator
of an unreduced representation of the same local rational. This counts
**cumulative dense lengths** over the specified nodes. It does not bound
peak space, address sparse or factored storage, or constrain methods that
avoid these local rationals. It is not a lower bound for extracting digits
of $\pi$.

## Proof

Write $L=\log K$ and $w_I=h-l$. In the numerator obtained by clearing
$\prod_{i=l+1}^h Ci^3$, every summand except the last is even. The last
is odd since $A$ is odd, $B$ even and the three linear factors odd. As
$v_2(C)=15$, this gives $\log d_I\ge 15w_I$. The alternating estimate
(2) in the linked proof
gives $|L_I|\ge c>0$ uniformly. So $\log |t_I|\ge\log d_I+\log c$.
There are fewer than $K$ internal nodes. It suffices to prove the claim
for reduced denominators, and we may assume

$$
\sum_{I\ {\rm internal}}w_I\le K L^2,
$$

since otherwise the power of two alone suffices.

Fix a dyadic scale $T=2^j$ with $j_0<j\le\lfloor L/2\rfloor$,
where $j_0=\lceil (b+4)\log L\rceil$. Cut the tree into its maximal
subtrees of width at most $T$, which cover every leaf since $T>L^b$.
At most $KL^2/T$ internal nodes are wider than $T$. Contracting each
maximal subtree to a leaf leaves a full binary tree with just these
wider internal nodes, hence at most $1+KL^2/T$ leaves.
Set $s=j-j_0$. In each subtree fewer than $2^s$
leaves have depth less than $s$, by the binary Kraft inequality.
Together these shallow leaves contain at most

$$
(1+KL^2/T)2^s L^b=O(K/L^2)
$$

indices. Every other index $k$ has an $s$-th internal ancestor counting
up from its leaf, the parent being the first. This ancestor has width
at most $T$. As $j$ increases, the chosen ancestors of a fixed $k$
are distinct. This is the only depth estimate needed.

Let $X=24C$. For $r\ge0$ put

$$
H_r=X^r\sum_{u=0}^r(-1)^u(A+Bu)
       \frac{(6u)!}{(3u)!(u!)^3X^u}.
$$

The $H_r$ are positive integers with $\log H_r=O(r+1)$, by integrality
of the multinomial coefficient and the alternating estimate. At scale
$T$ take all primes $p>12T^2$ dividing $k$ and discard those dividing
$X\prod_{r=0}^{T-1}H_r$. Each retained prime contributes at least
$3\log p$ to the denominator of the chosen ancestor $(l,h]$. Indeed,
$k$ is its only multiple of $p$. Subtracting $6k$ or $2k$ from
$6i-5$, $2i-1$, $6i-1$ as appropriate gives nonzero differences
of magnitude below $6T$, so all three factors are units modulo $p$.
For $r=h-k<T$ the
cleared numerator, multiplied by $24^r$, reduces modulo $p$ to

$$
(-1)^k\bigg[\prod_{i=l+1}^k(6i-5)(2i-1)(6i-1)\bigg](r!)^3H_r.
$$

This follows by dropping the terms before $k$ and shifting later
indices by $k$ modulo $p$. All factors are units, so none of the
$p$-part cancels. A node and prime cannot receive two charges, even
at different scales. The smaller scale would force the node width
below $p$, giving a unique $k$, and its chosen ancestors are distinct.

Before discarding shallow indices or exceptional primes, the scale has
total available weight

$$
3\sum_{12T^2<p\le K}\lfloor K/p\rfloor\log p
\ \ge\ 3K(L-2j)-O(K)
$$

by $\sum_{p\le x}(\log p)/p=\log x+O(1)$ and Chebyshev's bound
$\sum_{p\le x}\log p=O(x)$, as in the linked proof.
The inequality remains true when $12T^2>K$. Shallow indices cost at
most $3\log K$ each. Exceptional primes cost at most

$$
\frac{3K}{12T^2}\log\bigg(X\prod_{r=0}^{T-1}H_r\bigg)=O(K).
$$

Thus the scale contributes at least $3K(L-2j)-O(K)$. Summing from
$j_0+1$ through $\lfloor L/2\rfloor$ proves the claim. The argument
requires neither equal child widths nor a common grid of endpoints.

## A conditional cubic logarithm in a product cost model

Take the same arbitrary trees and leaf bound. Suppose each internal
node writes at least one complete dense integer numerator or denominator
of its local rational, reduced or unreduced. Charge at least a positive
constant per bit of these writes. Suppose also that each merge performs
an explicit product with one operand per child. For operand lengths
$u,v$ bits charge at least

$$
c_0\max(u,v)\log(1+\min(u,v)), \quad c_0>0.
$$

Count these charges additively across merges. This models the usual
accounting that splits the longer input into
blocks of the shorter length and prices each block product at size
times logarithm of size. It is an assumption on the accounting, with
no lower bound asserted for unrestricted multiplication.

The following operand condition suffices. For a parent of width at
most $K^{1/4}$ let $J$ run over its two children. Suppose the input
length associated to each $J$ is at least

$$
3\sum_{k\in J\ {\rm good}}\log p_k - O(\log K).
$$

Here $k$ is **good** if it has a prime divisor $p_k>K^{0.54}$ that
does not divide $F=X\prod_{0\le r<\lceil K^{1/4}\rceil}H_r$.
Such a prime, if it exists, is unique. The operand bound is required
only when **both** children contain at least $K^{0.1}$ good indices,
with the constant in $O(\log K)$ uniform over those merges.

Under these assumptions the total charged cost is
$\Omega(K(\log K)^3)$, independent of the split choices.

### Which operands qualify?

Within a parent of width at most $K^{1/4}$ the good primes are
distinct, and each survives to multiplicity three in its own child's
reduced denominator by the congruence above. Hence either child's
dense denominator or dense numerator meets the length condition,
using $|L_J|\ge c$. The denominator estimate survives removal of a
fixed set of small primes. No divisibility of the parent denominator
by the child denominators, or conversely, is required.

In particular the [pair-canceled merge](reduced_tree_bound.md)
at $(l,m]$, $(m,h]$ uses the explicit product

$$
\frac{T(l,m)}{g_{\rm left}}
\cdot
\frac{D(m,h)}{g_{\rm right}g_{\rm cross}}.
$$

Here $T$ denotes the cleared numerator, $D$ the unreduced denominator,
and the $g$ factors cancel matched numerator and denominator factors
within and across children. The left operand is a dense numerator
of the left local sum. No right good prime can divide any of the
factors $6i-5$, $2i-1$, $6i-1$ anywhere in the parent, since $p_k$ exceeds
six times its width for large $K$. Thus none can be removed by these
matches. Making the powers of two and other fixed prime factors
implicit on the right does not affect the length condition. The
hypothesis on writes also holds when the pair-canceled numerators
are written densely.

### Proof of the cost bound

The good indices have positive density. Indeed the sum of $\log p$
over $p>K^{0.54}$ dividing indices up to $K$, counted once per index
and prime, is $0.46KL+O(K)$ by the estimates above. Excluding prime
divisors of $F$ costs at most $K^{0.46}\log F=O(K^{0.96})$. Each
index contributes at most $L$, so at least $(0.46-o(1))K$ are good.

If the sum of internal widths exceeds $KL^3$, the earlier parity and
magnitude argument already gives the claim through dense writes.
Otherwise cut at the maximal subtrees of width at most $K^{1/4}$.
There are at most $1+K^{3/4}L^3$ roots. Write $m(I)$ for the number
of good indices in the **original** node, before any pruning.
In each such subtree stop at the first
nodes with $m(I)\le K^{1/8}$, which exist on every path by the leaf
bound. At each split before stopping, delete any child with less
than $m(I)/L^6$ good indices, together with its descendants.
For large $K$ at most one child is deleted at any split. The total
number of good indices lost is bounded above by

$$
L^{-6}\sum_{I\ {\rm internal}}m(I)
\le L^{-6}\sum_{I\ {\rm internal}}w_I\le K/L^3.
$$

Suppress the resulting unary nodes, including unary roots. No split
loses both children, so the remaining terminals are among the original
stopping nodes, each containing at most $K^{1/8}$ good indices. Their
depths now count the original ancestors below the cut where both
children were retained, even if some intervening paths were arbitrarily
long. With $s=\lfloor L/16\rfloor$, Kraft's inequality bounds the
number of good indices at depth less than $s$ by

$$
(1+K^{3/4}L^3)\,2^s K^{1/8}=o(K).
$$

Consequently $\Omega(K)$ good indices each have $\Omega(L)$ distinct
retained binary ancestors. At any such ancestor $I$ both original
children have at least $K^{1/8}/L^6\ge K^{0.1}$ good indices. The
two input lengths are at least a constant times $L$ times their
respective good counts. Hence $\max(u,v)=\Omega(m(I)L)$ and
$\log(1+\min(u,v))=\Omega(L)$. The price at $I$ is therefore
$\Omega(m(I)L^2)$. Summing $m(I)$ over these ancestors counts at
least $\Omega(KL)$ incidences, proving the claimed bound.
