# Sharing Gaussian prime fractions across bounded groups of blocks

16 December 2026

This note analyzes the [shared packet algorithm](../decimal_gaussian_packets.hpp)
in the [C++ extractor](../decimal_extract_band.cpp), enabled by
\(\texttt{GAUSSIAN\_SHARED}\). The ungrouped path uses a separate
[rational tree](../decimal_band_fraction.hpp) for each block. The
shared path instead reuses weighted fractions at several block indices.

For a fixed-width window, the growing-word algorithm uses **O(n log² n) work and
O(n / log log n) live data bits plus arithmetic workspace for one
pass**, under the assumptions below. It permits a guard offset of O(n)
and a guard length of O(n / log log n). This does not bound the number
of passes needed to resolve a cell boundary.

## Parameters and arithmetic model

Let w be the output width, N the one-based first position after the point
and n=N−1+w. Define \(L=\operatorname{bitlength}(n+1)\) and
\(H=\operatorname{bitlength}(L)\). Set

\[
 J_0=\max(16,\lceil L^2/16\rceil),\quad
 s=8\lceil n/(8J_0)\rceil,\quad b=\max(128,\lceil 4n/H\rceil),
 \quad c=\lceil b/(sH)\rceil .
\]

The field named J in the C++ plan is \(J_0\). Here J denotes the
actual number of blocks at truncation T=Js=Θ(n). Thus J=Θ(L²) and
s=Θ(n/L²). Use packets of at most c consecutive blocks, with

\[
 t=cs=\Theta(n/H^2),\qquad b=\Theta(n/H),\qquad
 c=\Theta(L^2/H^2).
\]

Here b is the radix width for the power of five. A prime band may
contain up to 4b bits of prime lengths. The early and late packets
start separately, with O(H²) packets altogether. The implementation
falls back to the ungrouped routine if s≤√T or there are fewer than
two early blocks. For fixed w both exceptions disappear eventually.

Use indexed memory. A word occupies Θ(L) bits. Charge O(L) bit work
for one indexed word access, comparison, addition, shift or Boolean
operation, O(LH) for a word multiplication or division, and O(LH²) for
a word inverse. Write M(m)=m log(m+2). On operands of m≥L bits assume
multiplication and division cost O(M(m)), gcd costs O(M(m) log(m+2)), and
streaming m packed bits has linear cost. The space claim is for data.
It includes arithmetic workspace if the primitives use linear extra
space. The proof uses indexed access
for sieving and event lists and supplies no tape-routing bound.
Primes, schedules, powers and all numerical inputs are generated in
the request.

## What is being projected

Put B=1+i and A_j=js for 0≤j<J. The real rational of block j is

\[
 H_j=\operatorname{Im}\sum_{k=1}^s\frac{B^{s-k}}{A_j+k}.
\]

Since \(B^s=2^{s/2}\) and
\(-4\operatorname{Im}\sum_{d\ge1} B^{-d}/d=\pi\), its weight in
\(10^n\pi\) is \(-4\cdot5^n 2^{n-(j+1)s/2}\).
At binary offset g≥0 with G guard bits use scale \(2^{g+G}\) and
modulus \(M_0=2^G10^w\) at g=0, or \(M_0=2^G\) otherwise.
Assume g=O(n) and G=O(b). The choice
\(T=s\lceil(7n+2(g+G+4))/s\rceil\) bounds the scaled omitted tail
by one unit. Indeed its integral remainder is bounded by
\(4\cdot10^n 2^{g+G-T/2}/(T+1)<1\).
For \((j+1)s/2\le n-w\) the scaled weight is an integer multiple
of \(M_0\). In these early blocks one can drop any integer part.
For late blocks the integer will be recovered.

For a denominator d and numerator u, its component at \(p^e\Vert d\)
is \(u(d/p^e)^{-1}\bmod p^e\), divided by \(p^e\). The sum of
components agrees with u/d modulo one, by clearing d. Partition the
primes into three ranges. For each block we construct

\[
 H_j=I_j+Y_j+Z_j,\qquad I_j\in\mathbb Z,
\]

where \(Y_j\in[0,1)\) represents all components at p≤t modulo one,
and \(Z_j\) is an ordinary sum of fractions in [0,1) at p>t. In
particular **do not reduce the sum \(Z_j\) modulo one**. Its chosen
representatives enter the integer recovery. The two ranges will be
processed separately.

## A shared fraction for primes above s

The construction adapts the [prime grouping argument](prime_atoms_2026-12-14.md)
to a Gaussian weight. For p>s we have p²>T. A hit is d=pm for an
integer \(1\le m\le T/s\), in a unique block j satisfying
\(js<pm\le(j+1)s\). There is at most one hit per block for each p.

For any contiguous range of blocks, split the prime range by p modulo
four, by \(\lfloor p/s\rfloor\), and by the breakpoints

\[
 \left\lfloor\frac{js}{m}\right\rfloor+1,
 \quad 0\le j\le J,\quad 1\le m\le\lfloor T/s\rfloor .
\]

Use intervals closed on the left and open on the right. Every class
has the same list of consecutive cofactors m and the same block j(m)
of each hit in the range. Successive block gaps d are either
\(\lfloor p/s\rfloor\) or \(\lfloor p/s\rfloor+1\), since
\(j(m)=\lfloor(pm-1)/s\rfloor\). This gives polynomially many classes
and events in L, including the additional cuts used below. The
[event scheduler](../decimal_gaussian_events.hpp) computes the
relevant right endpoints while scanning primes. For a hit at block j
and cofactor m it retains the upper bound
\(\lfloor(j+1)s/m\rfloor\) on primes with that same hit. Intersect
these bounds with the limits from the two endpoint quotients and
\(\lfloor p/s\rfloor\). This gives the same hit schedule without
enumerating every breakpoint.

Let Q be the product of primes in a class. At the first hit form a
Gaussian residue U modulo Q by two ordinary rational trees with common
denominators, keeping every prime even when its coefficient vanishes.
At every hit its invariant is

\[
 U\equiv(Q/p) B^{(j(m)+1)s-pm}\pmod p
 \quad\text{for each }p\mid Q.
\]

The first weights are obtained by word modular powering. For the next
hit the exponent changes by ds−p. Since \(B^p\equiv1+i^p\pmod p\)
and all class members have the same residue modulo four, update by

\[
 U\ \longleftarrow\ U B^{ds}(1+i^p)^{-1}\pmod Q.
\]

The inverse uses conjugation and division by two modulo odd Q. The
[class implementation](../decimal_gaussian_class.hpp) stores the
two possible real scalars \(2^{ds/2-1}\bmod Q\) and multiplies by
\(1-i^p\) using additions and subtractions. Only **two multipliers**
need be prepared per class. They cost
\(O(L M(\operatorname{bits} Q))\) by binary powering. This step does
not invert a large arbitrary residue.

At the current hit let v be the representative of Im U in [0,Q).
Use the fraction y/Q with

\[
 z=-v Q^{-1}\bmod m,\qquad y=(v+zQ)/m,
\]

taking z=0 for m=1. Each prime in Q exceeds m, so the small inverse
exists. The division is exact and 0≤y<Q. Modulo each p the numerator
is \((Q/p)\operatorname{Im}(B^{(j(m)+1)s-pm})m^{-1}\), as required.
Keep U itself for the next update. The cofactor correction is for this
output only.

## Separate passes over large and local primes

**Large primes p>t.** Stream these primes in increasing order, cutting
the stream into bands of at most 4b bits of prime lengths. A greedy
cut suffices. The sum of prime lengths through T is O(n) by Chebyshev,
each length is O(L)=o(b), and there are O(H) bands. Within one band
make classes over the entire range of blocks. Build their initial
trees once, then advance through all packets. Release the band before
the next one.

In one packet of width at most t, each such p occurs at most once.
The product of the denominators of all emitted fractions for this band
and packet therefore has at most 4b bits of prime lengths. For each
band a and block j, first sum its outputs y/Q as an **ordinary**
rational \(Z_{a,j}\), including its integer part. Then
\(Z_j=\sum_a Z_{a,j}\). Only for late blocks form
\[
 \widehat Z_j=2^{-D}\sum_a\left\lfloor2^D Z_{a,j}\right\rfloor,
 \qquad D=\operatorname{bitlength}(T)+4 .
\]
This charges one floor per nonempty band in that block. A block has
at most T hits and hence at most T nonzero summands, so the error is
less than 1/16. The integer accumulator fits in O(L) bits.

Also combine **the exact fractions** \(Z_{a,j}\) within the packet
and project them immediately, as described below. This is the only use
of their exact values after the estimates are formed. No large-prime
state from an earlier band is needed.

**Local primes p≤t.** Process one packet at a time. For p≤s use
ordinary per-block prime-power sums as in the C++ block routine.
For each \(q=p^e\), step through denominators mq in descending order,
skipping multiples with p dividing m. The exponent advances by q.
Initialize the power and jump once, and accumulate the fractions
modulo q by a running numerator and unit denominator with a single
final inverse. Combine the layers into one component per prime. For
s<p≤t make shared classes in this packet only, using the same 4b
prime-length budget. The initial prime mass for all such classes
together is O(t), independently of where the packet begins. In each
block combine their outputs and the small prime sum to obtain \(Y_j\)
modulo one. No factor two is required for s divisible by eight.
If \(4\mid A_j+k\) the imaginary weight vanishes. If
\(A_j+k\equiv2\bmod4\) the numerator cancels that single factor two.

**Restoring the integer.** For a late packet beginning at A, put
\(d=\lfloor\log_2(A/s)\rfloor\), \(r=4\lceil s/(8d)\rceil\).
Here A=Θ(n), d=Θ(H) and r=Θ(s/H) for large n. Use the exact row

\[
 E_j=2^{s/2}\operatorname{Im}\int_0^1
  x^{A_j}\frac{1-(1-x)^r}{B-x}\,dx.
\]

Polynomial division gives
\(H_j=\operatorname{Im}\int_0^1 x^{A_j}(B^s-x^s)/(B-x)\,dx\).
Since \(|B-x|\ge1\), the beta integral yields

\[
 |H_j-E_j|
 \le\frac{2^{s/2}}{A_j+1}(r/A_j)^r
     +\frac1{A_j+s+1}
 \le\frac2{A_j+1}<\frac18
\]

because r≤s, dr≥s/2 and A≥2s≥16 on the shared path. Consequently

\[
 I_j=\operatorname{round}(E_j-Y_j-\widehat Z_j)
\]

is exact. The combined uncertainty is below 3/16. Project the
packet with \(I_j+Y_j\) at each block, or just \(Y_j\) in early
blocks. The exact large-prime projections already supply \(Z_j\).
Only this integer decision ever uses the dyadic estimates.

## Combining and projecting one packet

For blocks \([u,v)\) combine values \(X_j\) as

\[
 V=\sum_{u\le j<v}2^{(v-1-j)s/2}X_j .
\]

A balanced tree adds the right child's sum to the left child's sum
shifted by half the right width. Ordinary multiplication of the two
denominators suffices. Include empty blocks as zeros so that gaps
are counted. Each packet's scaled contribution is

\[
 -5^n 2^{n+2+g+G-vs/2} V \pmod {M_0}.
\]

This linear expression applies separately to each large band and to
the local terms. When all blocks are early, the integer part at a
packet merge may be dropped because its scaled weight is a multiple
of \(M_0\). In the local terms, the size of an integer \(I_j\) is
O(s+L) bits by the geometric weights and the number of fractions.
For either kind of packet every level of the balanced sum tree has
aggregate bit length bounded by its leaf denominator mass plus
O(t+cL) bits, since the horizontal shifts of disjoint nodes add to
at most t/2 per level. Leaf fractions in one block can first be
combined by a separate tree of height O(H), from the polynomial
number of classes in L.

The [C++ projection](../decimal_extract_band.cpp) uses radix coefficients.
Write V=a/q, and stream the b-bit digits of \(5^n\) from high to low.
For digits with nonnegative combined shift, accumulate the integer
numerator by Horner reduction modulo \(qM_0\), retaining the last
nonnegative shift for a final left shift in steps of at most b bits.
For each negative shift add the separately floored signed numerator
term to a second accumulator. Divide the combined numerator by q with
a final floor, then reduce modulo \(M_0\). Each negative-shift floor
loses less than one scaled unit after division by q, and the final
floor loses less than one. This also holds for negative numerators.
Add all these error allowances and the analytic tail before testing
the cell. With O(H) bands and O(H²) packets there are at most O(H³)
projections and O(H) digits per projection. A logarithmic guard can
cover their accumulated floor errors. Proximity to a decimal boundary
can still force a later pass.

When the power fits in at most four chunks, the native code squares
the two chunks of \(5^{\lfloor n/2\rfloor}\) and includes the final
factor of five for odd n. Its three convolution coefficients may
overlap. The projection stays valid because it uses the exact radix
sum and each signed floor is charged separately.

The [power digit routine](../decimal_band_power.hpp) uses O(b) data
bits and \(O(M(b)\operatorname{poly}(H))\) work per digit in this
regime. For an unbounded-index version, put R=2^b and use
\(k=1+\lceil 3n/b\rceil=O(H)\) moduli. This avoids any need to
determine a logarithm exactly. Leading zero digits are harmless.
Use offsets
\(a_i=(2i+1)\prod_{3\le p\le k,\ p\ {\rm prime}}p\) for \(0\le i<k\).
The odd moduli \(R-a_i\) are pairwise coprime since a common prime
would divide the difference of offsets and hence both offsets.
Their product exceeds \(5^n\) for sufficiently large n. With
\(P(X)=\prod_i(X-a_i)\), the CRT weights are
\(u_i=5^n/P'(a_i)\bmod(R-a_i)\) in the interval starting at zero.
The exact value is

\[
 5^n=\sum_i u_i P(R)/(R-a_i)-q_0P(R),
 \qquad q_0=\left\lfloor\sum_i u_i/(R-a_i)\right\rfloor .
\]

The fractional part \(5^n/P(R)\) is less than 1/4 eventually.
Truncating \(u_i/R\) to \(\lceil\log_2 k\rceil+4\) fractional bits
and summing underestimates the quotient before the floor by at most
\(1/16+\sum_i a_i/R<1/8\). Nearest rounding therefore recovers
\(q_0\). All offsets and polynomial coefficients have poly(H) bits.
The division by \(P'(a_i)\) can be performed by adding a suitable
multiple of \(R-a_i\) before exact division, finding that multiplier
modulo the small absolute derivative. Powering grows geometrically
up to b bits, followed by O(1+log H) full-size squarings. To read a
digit one may stream the signed polynomial coefficients of the CRT
expression from low to high, recomputing weights and propagating the
carry, retaining only a constant number of b-bit values. Even this
full carry sweep uses polynomially many operations in H on O(b)-bit
operands. No table of power digits or π digits is assumed.

## Accounting for the work and memory

For any block, the interval least common multiple divides
\(\binom{A_j+s}{s}\operatorname{lcm}(1,\ldots,s)\).
Indeed remove the entry with maximal valuation at a given prime.
Among the remaining entries, each power q of that prime still has
at least \(\max(0,\lfloor s/q\rfloor-1)\) multiples. Equivalently the
valuation of the removed entry is at most that of the binomial times
the short least common multiple. Hence the block denominator mass
is \(O(s(1+\log(T/s)))=O(sH)\).

* The large-prime sieve scans through T once with segments of length
  at most 4b and base primes through √T. The sieve for s<p≤t runs
  once per local packet with length at most t. Its cumulative length
  is O(n). Primes through s are retained as a packed list of O(s)
  bits. Marking and scanning cost \(O(n L H)\) work, plus
  \(O(\sqrt T\,\operatorname{poly}(L))\) for setup and base primes.
  The code also counts the bits of each prime by O(L) shifts and
  comparisons, costing O(n L) in total over O(n/L) primes. Event
  metadata require only polynomially many words in L.
* For p≤s, the block leaves have O(s) bits in total by Chebyshev,
  including \(O(\sqrt T L)\) bits for higher powers. Each block uses
  \(O(s/L+\sqrt T L)\) initializations and \(O(sH+\sqrt T L+s/L)\)
  visits by the reciprocal-prime bound and the sum over higher powers.
  Each initialization costs O(L²H), each ordinary visit O(LH) with
  one inverse per layer. Over all blocks this is O(n L²). The per-block
  initial rational trees also cost O(n L²) in total by summing O(s)
  bits per block per level at O(L) levels.
* For p>s, **initial** prime lengths sum to O(n). This holds globally
  for p>t and once per packet with O(t) bits for s<p≤t. Thus the first
  CRT trees and the two modular powers per class cost O(n L²) together.
  The O(n/L) individual word powers cost O(n L H).
* For the **updates**, sort one event per class visit by block within
  each band. Each event refers to the current class state.
  Empty visits do not copy, read or update that state. In any block
  the product of all active Q divides its interval least common
  multiple, since every active prime divides a denominator and these
  prime sets are disjoint. More explicitly, summed across all blocks,
  \[
     \sum_{\text{events}}\operatorname{bits}(Q)
       =\Theta\left(\sum_{s<p\le T}\lfloor T/p\rfloor\log p\right)
       =O(nH).
  \]
  The first bound counts precisely the multiples visited, up to
  rounding of lengths. The second follows by the block bound above
  or by summing Chebyshev's estimate on dyadic prime ranges. Each
  update and cofactor division costs
  \(O(L\operatorname{bits}(Q))\), since \(\operatorname{bits}(Q)=
  \Omega(L)\). This gives O(n L H) work without a full class-state
  sweep for each of J blocks.
* A local packet has at most O(csH)=O(b) bits of block denominators
  before its final merge. One large band in one packet has O(b).
  Each packet's final merges, dyadic approximations and projection
  cost \(O(M(b)\operatorname{poly}(H))\) including the power digits.
  Indeed all class fractions and all block shifts have aggregate
  length O(b) per level, there are O(H) levels, and the final
  projection shifts at most O(n/b+1)=O(H) times. Their sum over all
  O(H³) projections is O(n L²), since any fixed
  power of H is o(L). The live data are O(b) bits. Initial prime
  trees are streamed by levels or a balanced stack. Event lists,
  dyadic estimates, sieve, current class states and outputs fit the
  same bound. The algorithm never retains all large bands at once.

### Compatibility with the Euler rows

The outer algorithm needs the [exact Euler rows](../decimal_band_euler.hpp)
only for local late packets. At their first length r=Θ(s/H), the
[shared transfer](../decimal_band_row.hpp) uses O(rL) input bits.
A row of length u≤r has requests only for primes above u, whose product
per block divides the corresponding interval least common multiple.
For the nonterminal lengths before the cutoff \(\lceil r/L\rceil\),
\(\log(T/u)=O(H)\). Thus the request mass over the packet is O(cuH)
bits. Call the combined mass \(D_u=O(uL+cuH)\). Initially this is
O(t), since \(rL=O(n/(LH))\) and \(crH=O(t)\).

At these lengths u>√T eventually. Let U≤T be the endpoint of the
current packet. The multiplier C containing the highest power
through U of each prime at most u has O(u) bits,
by Chebyshev and the O(√T L) extra bits. Hence the next row length
in the C++ recurrence is \(O(u/\log(A/u)+1)\). Lengths decrease
geometrically for large n. To check the recovery, write
\(R_u=2^{-s/2}E_j\) with u in place of r in the integral. The
numerator \(1-(1-x)^u\) vanishes at B because u is divisible by
four. Thus \(R_u\) integrates a polynomial with Gaussian integer
coefficients after multiplication by \(x^{A_j}\) and taking imaginary
parts. If Y contains the prime fractions at p>u, then
\(C(R_u-Y)\) is an integer. For the next length v≤u the same beta
estimate gives
\[
 |C(R_u-R_v)|\le 2C(u/A)^v/(A+1)<1/2
\]
when \(v\lfloor\log_2(A/u)\rfloor\ge\operatorname{bits}(C)+3\).
Rounding \(C(R_v-Y)\) recovers the missing integer. Each p>u
occurs at most once in the interval, and the shared row supplies
the polynomial coefficient modulo p for every such request. The
rational trees assembling Y have O(cuH) total leaf bits and hence
cost O(cuH L²) for the packet at this row length.

For the shared row, put \(e(x)=[1-(1-x)^u]/(B-x)\). Reversal gives
\[
 x^{u-1}e(1/x)=\frac{(1-x)^u-x^u}{1-Bx}.
\]
Thus coefficient h is \(W_{u-1-h}\) where
\(W_j=[x^j](1-x)^u/(1-Bx)\). The state
\(j!((-1)^j\binom uj,W_j,1)\) starts at (1,1,1). The transition
to index j maps
\((X,Y,Z)\) to \(((j-1-u)X,(j-1-u)X+jBY,jZ)\).
Every queried prime exceeds u, so the denominator \(j!\) is
invertible. Composition uses a constant number of integer products
and sums, and a transfer for \(\ell\) steps has \(O(\ell L)\) bits.

The row input and query masses therefore
sum to O(t) bits per packet. The balanced transfer and accumulating
remainder tree costs \(O(D_u L^2)\) at a length u. To see the space
bound, split the ordered sweep into O(L) pieces with combined step
and request count \(O((u+\#\mathrm{requests})/L+1)\) per piece.
All levels of one piece fit \(O(D_u)\) bits, with at most one exact
incoming prefix of O(uL) bits. Each level has bit mass bounded by
the piece mass plus the cost of the incoming prefix at its root.
Reduce the prefix at the root before descending. Charge \(O(M(D_u))\)
per piece for processing this prefix, and O(L) work per bit per
tree level for the interior. The resulting bound is \(O(D_u L^2)\)
including the exact updates between pieces.

The interval sieves and word arithmetic for the requests fit the
same total bound. Stripping factors up to √T needs
\(O(uH+\sqrt T L)\) word operations per block by the reciprocal-prime
estimate, each costing O(LH). A temporary array of u words can be
reused block by block. The terminal direct splits operate on
\(O((r/L+1)L)=O(r)\) bits per block, including the subsequent gcd
reduction at cost \(O(M(r)L)\). The reduced rows for a packet and
all retained multipliers fit O(t) bits. Summing over the packets
gives O(n L²) work for the Euler part as well.

## Checks and scope

The [small exact control](check_gaussian_groups.cpp) compares
the class updates with direct Gaussian powers and checks the resulting
block sums against full rational arithmetic. Its four schedules covered
148 blocks, 140 integer recoveries, 11,725 prime hits, 636 classes
containing several primes, and 5,020 updates with both possible block
gaps represented. It deliberately uses smaller bands and additional
roundings to exercise the splitting argument. The
[component checks](check_band_components.cpp) test the prime-power
sums and reversed polynomial coefficients separately.

The asymptotic estimates describe a growing-word version under the
specified primitive costs. The C++ interface has finite limits, and
the estimates give no wall-time comparison or lower bound for any
competing algorithm. They cover one pass only.
