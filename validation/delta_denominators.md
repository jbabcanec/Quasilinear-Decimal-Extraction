# A lower bound for the denominator products in Chudnovsky splitting

Consider an ordered tree that multiplies out the denominators of
hypergeometric transfer ratios. The following comparison allows the
weighted sums to be approximate throughout. Even the top of the ratio
tree can be discarded. The proof charges only one product on a subset
of the remaining merges.

[Yee's description of CommonP2B3](https://www.numberworld.org/y-cruncher/internals/binary-splitting.html)
identifies this three-variable recurrence with the Chudnovsky computation.
His [formula list](https://www.numberworld.org/y-cruncher/internals/formulas.html)
quotes \(O(N\log^3 N)\) for that calculation under \(O(n\log n)\)
multiplication. An upper bound alone would be insufficient here.
We specify the denominator operation and its cost below. The proof
applies to a recurrence, independently of how a particular executable
implements it.

## Theorem

For \(K\) nonconstant terms define the transfer of an interval by

\[
 Z(l,h)=\prod_{k=l+1}^h
 \frac{-(6k-5)(2k-1)(6k-1)}{C k^3},
 \qquad C=640320^3/24.
\]

Use base-two logarithms and \(L=\log K\). Fix constants
\(0\le\beta<\alpha\le\gamma<1\). It suffices that some part of the
computation consists of a forest with the following properties.

* Its roots are disjoint consecutive intervals partitioning all but
  \(o(K)\) indices. There are \(O(K^{1-\alpha})\) roots, each of
  width at most \(K^\gamma\). Each internal node joins two adjacent
  intervals. Each leaf has width at most \(K^\beta\).
* Inside this forest, form each denominator by a dense product of the
  child denominators of \(Z\), with any exact factor cancellations
  against transfer numerators permitted, including cancellation across
  siblings. Fixed prime powers can be implicit. The argument needs only
  the large prime powers identified below to remain in the operands.
  A merge with none of these primes on one side may be free.
* Work is added over products. For inputs of \(u,v\) bits put
  \(s=\min(u,v)\), \(t=\max(u,v)\). With product charges at least
  \(c t\log(1+s)\) the work is \(\Omega(K L^3)\). Even with
  charges only \(c(t+s\log(1+s))\) it is
  \(\Omega(K L^3/\log L)\). Here \(c>0\) is fixed.

These charges describe two explicit accounting conventions. For example,
splitting the longer operand into blocks of \(s\) bits and charging
\(s\log(1+s)\) per full block gives the first. The second allows the
long part of a rectangular product to cost only a linear scan, plus
one product priced at the shorter length. No general lower bound of
either kind on integer multiplication is assumed outside these models.

### Proof

Fix \(\gamma<\lambda<1\). Call an index good when it is divisible
by a prime \(p>K^\lambda\) outside the fixed set of implicit primes
and the prime factors of \(C\). The total logarithmic weight is

\[
 \sum_{K^\lambda<p\le K}\lfloor K/p\rfloor\log p
   =(1-\lambda)K L+O(K).
\]

This uses \(\sum_{p\le x}(\log p)/p=\log x+O(1)\) and
\(\sum_{p\le x}\log p=O(x)\). Equivalently apply the valuation
formula to \(\lfloor x\rfloor!\), bounding the first-power floor
errors by the second estimate and the higher powers by
\(x\sum_p(\log p)/(p(p-1))\). Each index carries at most \(L\)
weight, so the forest has \(M=\Omega(K)\) good indices. Choose just
one witnessing prime for each.

Inside a given root no two indices can share a witness. For a witness
\(p\mid k\), every numerator at an index \(i\) in this root is a
unit modulo \(p\). Indeed subtract \(6k,2k,6k\), respectively, from
the three linear factors. All three differences are nonzero and of
absolute value at most \(6K^\gamma+5<p\) for sufficiently large \(K\).
Consequently \(p^3\) survives even if all available cancellations
within this root are performed. Each operand associated to a child
containing \(a\) good indices has at least \(3\lambda L a\) bits
from these primes alone. The same prime may be used in *different*
roots. The additive work assumption counts separate products there.

Choose \(\beta<\delta<\alpha\) and stop each tree when its current
good count \(m\) is at most \(K^\delta\). Write \(a\ge b\) for the
child counts of a split above this cut, \(m=a+b\). Set
\(f(m)=m\log m\) and \(f(0)=0\). Define the drop

\[
 E=f(m)-f(a)-f(b)=m H_2(b/m),
\]
where \(H_2\) is binary entropy. This drop is zero when \(b=0\).
By telescoping, convexity over the \(J\) roots and the bound at the
stopping nodes,

\[
 \sum E\ \ge\ M\log(M/J)-M\delta L
      \ \ge\ M\big((\alpha-\delta)L-O(1)\big)
      =\Omega(KL).
\]

It remains to pay for this drop. If \(1\le b<m/L\) then
\(E\le b\log(e m/b)\le m\log(e L)/L\), since this upper bound is
increasing in \(b\). The larger input has length \(\Omega(mL)\)
and the shorter has length \(\Omega(L)\). Thus the first charge is
\(\Omega(E L^2)\), and the second is
\(\Omega(E L^2/\log L)\).

If \(b\ge m/L\), then \(b>K^\delta/L\), so the logarithm of
the shorter length is \(\Omega(L)\). The first charge is
\(\Omega(m L^2)\), sufficient since \(E\le m\). The second
charge is at least \(\Omega(b L^2)\), sufficient since
\(E\le b\log(e L)\). Summation proves both claims. \(\square\)

## Consequence for the extraction comparison

A balanced dense Chudnovsky recurrence down to fixed-size blocks
contains such a forest. For example, cut at maximal nodes of width at
most \(K^{1/3}\). Halving with rounding gives \(O(K^{2/3})\) roots,
and fixed-size leaves satisfy any positive \(\beta<1/3\). The
denominator update \(Q_I=Q_{I_l}Q_{I_r}\) suffices. All work on
weighted numerators, the last divisions and the entire radix
conversion can be priced at zero in this lower bound. The proof allows
all merges above the cut to be rounded or replaced by a different
algorithm. For arbitrary trees that instead store local weighted
rationals see the [separate tree argument](band_tree.md).

For the standard consecutive truncation giving \(N\) decimal places,
\(K=\Theta(N)\). The unweighted term ratio approaches \(1/53360^3\)
in absolute value, the linear factor ratio tends to one, and alternating
tail magnitude is bounded above and below by positive constant multiples
of the first omitted magnitude for large \(K\). Thus the number of
terms needed for the ordinary absolute-precision criterion is linear.

Under the same quasi-linear arithmetic convention,
[adaptive Delta](delta_landen.md) takes \(O(N\log^2 N)\) bit work
for the entire decimal window including retries. Its ratio to these
forest costs is \(O(1/\log N)\) or \(O(\log\log N/\log N)\),
respectively, tending to zero. This comparison uses the eventual
positive-depth evaluation. The depth-zero tree used in the timings
can incur the same dense-product costs as its competitor.

There is also a direct finite-sum comparison. The
[pole construction](delta_poles.md) proposes a cost
\(O(K L^2\log L)\) for the same finite Chudnovsky transfer starting at
zero, with every term retained in the exact rational answer. On that
analysis the ratios are \(O(\log L/L)\) and
\(O((\log L)^2/L)\). No change of analytic argument or final radix
conversion figures in this comparison. The implementation checks
individual recovered blocks. The complexity argument uses a batched
evaluation of the common sequences, which has yet to be timed.

Factored denominators, shared computations that invalidate additive
charges, and algorithms that bypass the indicated products fall outside
this theorem. The published y-cruncher description does not certify
the internal product schedule or a lower bound for every future size.
In particular this theorem gives no machine-specific crossover position.
