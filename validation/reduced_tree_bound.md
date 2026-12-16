# How much survives even after full gcd reduction?

[Independent integer checks](check_reduced_tree.cpp) ·
[Earlier raw-denominator bound](tree_volume_2026-12-14.md) ·
[Paired split](halves_derivation_2026-12-14.md) ·
[Cell-based split](next_derivation_2026-12-14.md)

The earlier bound counted large factors in the tree's stored odd denominator.
A candidate shortcut would divide each local sum by **every** available gcd,
or store only its exact numerator. At middle levels both reduced integers
still have the following cumulative length **per level**, for K nonconstant
terms and interval length w.

    3K log₂(K/w) + O(K) bits each.

The leading term holds on the range and grids below. A congruence explains
the loss to extra gcds and gives a finite check for each exceptional prime.
The result also identifies many balanced products in the existing split.

This is an obstruction for a particular representation. It gives no general
lower bound on π extraction or integer multiplication.

## 1. Grid and normalization

Take K tending to infinity, with K proportional to the digit position.
Use dyadic widths w with

    K^α ≤ w ≤ K^β,       0 < α < β ≤ 1/2.

All constants below can depend on α, β and the fixed tree layout.
The full intervals (l,h] of width w are disjoint. Their right endpoints
belong to a bounded number of residue classes modulo w. Allow O(w) indices
in total to be missed at this level. For the product count use complete
sibling pairs, discarding unpaired fringes under the same allowance.

These conditions permit right alignment, a fixed number of outer tiles,
and a bounded number of omitted spines or ragged cells in each. For
the growing-index generalization in the [next split note](next_derivation_2026-12-14.md),
the number of top cells is bounded and the usual lower tree grows inside
each cell. The proof also applies to any full regular levels carrying the
same local sums above fixed-size cells. It does not automatically cover
arbitrary regrouping into increasingly many unrelated alignments.

Put

    A = 13591409,       B = 545140134,
    X = 640320³,        C = X/24 = 2^15 · 10005³ / 3,
    P_i = (6i−5)(2i−1)(6i−1),       D_i = C i³.

Write P(l,k) and D(l,k) for products over l<i≤k, with empty product one.
The exact local sum at this node, *before* adding any constant term, is

    L(l,h) = Σ_{k=l+1}^h (−1)^k (A+Bk) P(l,k) / D(l,k)
           = T(l,h) / D(l,h) = t(l,h) / d(l,h),

where the last fraction is fully reduced and d>0. Thus

    T(l,h) = Σ_{k=l+1}^h (−1)^k (A+Bk) P(l,k) D(k,h).            (1)

The linear weight and the sign use the absolute index k. The product
starts at l+1 even when l>0. The left and right multipliers before
cancellation at a split m are D(m,h) and P(l,m), respectively.
The constant term A enters once outside these local sums.

For every i≥1,

    5/C ≤ P_i/D_i < 72/C.

Successive linear weights starting at index 1 have ratio at most two.
The alternating sum has the first term's sign and satisfies

    (5/C)(A+B)(1−144/C) ≤ |L(l,h)| ≤ (72/C)(A+BK).              (2)

In particular, log₂|t| differs from log₂ d by at most O(log K) bits
per interval, with a constant lower bound on the difference.

## 2. The prime test for a true gcd

Fix a prime p>12w with p∤X, and suppose p divides k in (l,h].
The test itself only needs p>6w. The larger cutoff lets us use the
same primes across a sibling pair in Section 5. The index k is unique.
No numerator P_i in this interval is divisible by p. Subtract 6k
from 6i−5 or 6i−1 and 2k from 2i−1. Each difference is nonzero
with absolute value less than 6w. Thus

    ord_p D(l,h) = 3 ord_p k.

Set r=h−k. Consider the ordinary Chudnovsky prefix, this time **including**
its constant term, and its cleared integer H_r.

    S_r = Σ_{j=0}^r (−1)^j (A+Bj) (6j)! / ((3j)! (j!)³ X^j),
    H_r = X^r S_r.

The factorial ratio is a multinomial coefficient. The successive ratio
of the factorial part including X^(−j) is P_j/D_j. The alternating part
after the constant has absolute value at most 5(A+B)/C < 1. Consequently
H_r is a positive integer with log₂ H_r = O(r+1).

The useful congruence is

    24^r T(l,h) ≡ (−1)^k P(l,k) (r!)³ H_r       (mod p).         (3)

Indeed every term before k in (1) contains D_k and vanishes. At k+j,
the linear weight reduces to A+Bj. The later factors P_(k+i), D_(k+i)
reduce to P_i, D_i. Factoring out (−1)^k P(l,k) leaves D(0,r) S_r,
where D(0,r)=C^r(r!)³. Multiplication by 24^r proves (3).
All factors outside T and H_r in (3) are units at p. Therefore

    ord_p d(l,h) < 3 ord_p k    exactly when    p divides H_r.  (4)

If p divides H_r at least one copy cancels. Equation (4) makes no
assertion about how many more copies cancel. A prime power p^e dividing k
causes no problem. One application of (4) certifies all 3e surviving
copies whenever p∤H_r.

## 3. Counting the exceptional hits

Give an interval a score of 3 log₂ p for each hit as above with
p∤H_(h−k). Score a higher power only once. The score is at most log₂ d.
Before omitting any indices and testing H_r, the sum of these weights is

    3 Σ_{12w<p≤K, p∤X} floor(K/p) log₂ p
       = 3K log₂(K/w) + O(K).                                  (5)

Here the Chebyshev bound Σ_{p≤x} log p = O(x) absorbs the floor
errors. The estimate Σ_{p≤x} (log p)/p = log x + O(1) follows by
expanding log(floor(x)!) over prime powers, bounding the first-power
floor errors the same way and using Σ_p (log p)/(p(p−1)) < ∞.
Omitting the fixed prime factors of X costs O(K). Missing fringes and
spines cost at most O(w log K) because the sum of the logs of distinct
prime divisors of k is at most log₂ k.

For a fixed r<w and a fixed p dividing H_r, the possible k=h−r are in
a bounded number of residue classes modulo w. Since p>w, each class
meets the multiples of p at most K/(pw)+1 times. The total score lost
to genuine gcd reductions is thus at most

    O( Σ_{r<w} Σ_{p>12w, p|H_r} (K/(pw)+1) log₂ p )
       ≤ O( (K/w²+1) Σ_{r<w} log₂ H_r )
       = O(K+w²) = O(K).                                       (6)

This is why the prefix in (3) must be independent of the original tile
and of k. A separate potential exception list per interval would give
a much weaker estimate. Equations (5) and (6) already prove the lower
bound, without assuming any randomness of prime divisors.

## 4. Matching upper bound and the 2 and 3 corrections

For an odd power q=p^e, p>3, the three numerator hits in a period
are at offsets ceil(q/6), ceil(q/2), ceil(5q/6). This lists the three
hits as a set. Which of the two factors with coefficient 6 hits first
depends on q modulo 6. For p=3 only 2i−1 hits, at ceil(q/2).
Match each hit to one denominator copy at the end of that period.
A simultaneous hit at the endpoint is allowed.

Let g be the product of the matched p copies with **both** endpoints
inside (l,h], using all powers q. In each summand of (1) at least one
endpoint of every internal pair occurs in its product. This proves
that g divides T, P(l,h) and D(l,h). In particular d divides D(l,h)/g.
If s=floor(h/q)−floor(l/q)>0, the match count at q is

    a s − number of hit offsets ≤ l mod q,
    a=3 for p>3,       a=1 for p=3.

With s=0 there are no internal matches. For p>3 at most three copies
per power remain in the denominator. At p=3 two additional copies
remain per settlement, besides at most one missing match from the
left boundary. Prime 2 has no numerator hit.

For clarity, let O be the product of the odd parts of i³ over l<i≤h,
and write s_b for base-b digit sum. Set

    b = 18w + 3s₂(l) − 3s₂(h),
    e = w + s₃(l) − s₃(h) = 2 ord₃(h!/l!).

The [lower split](../decimal_window_split.hpp) and the
[edge split](../decimal_window_edges.hpp) use the equivalent identities

    D(l,h)/g = 2^b (10005³/3)^w · O/g
             = 2^b 10005^(3w) 3^(s₃(l)−s₃(h)) · O/(g·3^e).

Indeed b=15w+3 ord₂(h!/l!). The unmatched copies at 3 ensure the last
quotient is integral. At l>0 the quotient can still contain further
copies of 3 from the left boundary. For the multiplier of the left
child the binary shift and ternary correction are evaluated on the
**right** interval (m,h], using m in place of l. Removing a cross pair
at 3 only consumes a matchable copy. This preserves the two extra copies
per settlement.

Summed across the level, C^w and the extra powers at 2 and 3 cost O(K)
bits, by the factorial valuation formula. All q≤12w contribute O(w)
further bits per interval by the Chebyshev bound for prime powers.
All proper powers q=p^e>12w with e≥2 contribute O(K) bits across the
level, even without cancellation, since their sum is bounded by

    3K Σ_p (log₂ p)/(p(p−1)).

The remaining first powers have exactly the upper bound (5). Thus the
reduced denominators, and even the pair-canceled denominators, have
aggregate length 3K log₂(K/w)+O(K). By (2) the same is true of their
corresponding numerators, since (K/w) log K = O(K) on the chosen range.
Rounding logarithms to binary lengths also fits the error term.

Even some alternative scales satisfy the same lower estimate. Suppose
a node computes an integer Z=(a/b)L, with a,b coprime, preserving the
relative weights and making each scaled summand integral. Then d divides
a, and b divides the reduced numerator of the first local term. The
latter has magnitude at most (A+BK)·72K³. Hence (2) gives

    log₂|Z| ≥ log₂ d − O(log K).

This covers an integer sum formed by redistributing common factors
across complete subintervals when those conditions are preserved.
The statement about a fully reduced t above does not require individual
summands to remain integral after the final gcd.

## 5. Balanced products and the meaning of a cost estimate

The cumulative dense length over these levels is Θ(K log² K) for
the t entries alone. A representation writing all of them already
exceeds O(K log K) bit work, even if its products were linear-time.
Live space need not equal cumulative length.

There is a stronger statement about the usual multiplication accounting.
Restrict now to 0<α<β<1/4. Give each child of width w the score from
Section 3. Its absolute cap is M=3w log₂ K. Across all children the
average score divided by M is at least 1−β−o(1), by (5) and (6).
In a parent with either child below M/2, the sum of the two scores
is at most 3M/2. All other parents have sum at most 2M. Thus at least
a fraction 1−4β−o(1) of the parents have **both** scores at least M/2.

For the conventional pair-canceled merge, let g_L,g_R be the internal
pair products of the children and let g_cross=g_parent/(g_L g_R).
Its left product is

    (T(l,m)/g_L) · (D(m,h)/(g_R g_cross)).

Only powers of two and some fixed-base factors may be implicit.
The first input has at least the left score minus O(1) bits by (2).
Every prime contributing to the right score exceeds 12w. There is
no numerator hit anywhere in the parent, so every such denominator
copy is present in the second input, including its explicit odd part.
None is a factor of X. A cube-root representation used in transit
still has a constant fraction of those bits, and the ordinary product
uses the cubed factor.

This also describes the left multiplier on a full sibling pair of
the [cell tree](../decimal_tile_next.hpp) when w is at least the cell
width. A numerator paired to the right-hand settlement must lie before
the whole parent. The complete left child is covered, while the parent
cannot be covered since it contains the settlement cell. The maximal
dyadic gap cover therefore assigns a copy to that child. If the three
hits predate the entire tile, the right-hand cube accumulator supplies
the three copies instead. For the left integer the scaled-summand
argument applies when the node uses that allocation. Within a cell the
endpoint contributions are integral after internal pair cancellation.
Across cells the merges multiply and add integer contributions with the
same relative weights as the original terms. Pair allocation retains a
factor exactly between the two endpoints. Any factors applied above
a node multiply all its terms alike.

Accordingly a positive fraction of the conventional merges at each of
Θ(log K) levels multiply two operands of length Θ(w log K). At these
levels log(w log K)=Θ(log K). A model **charging** b log b for every
such balanced b-bit product assigns Ω(K log³ K) total cost just to
these merges. This matches the previous O(K log³ K) estimate in that
accounting for the bounded-top layout. Merely having an *upper bound*
M(b)=O(b log b) does not prove a bit-operation lower bound of this
order. The unconditional obstruction here is the dense output volume.

## 6. Practical scope and checks

A full gcd pass cannot remove the middle-level length term. Changing
only the last merge, the reciprocal, the FFT implementation, or a fixed
number of tile levels cannot remove it either. Those changes can still
improve real timings. The asymptotic error terms are large at practical
K, and the proof makes no prediction of a speed ratio.

A different representation that avoids writing local rational numerators
could evade the volume result. An algorithm with shared work across
many products or a different multiplication cost can evade the stronger
accounting statement. Neither conclusion requires storing or computing
a decimal prefix.

The standalone [C++17 checker](check_reduced_tree.cpp) uses GMP and no
extractor headers. From the repository root run

    g++ -O2 -std=c++17 validation/check_reduced_tree.cpp -o check_reduced_tree -lgmpxx -lgmp
    ./check_reduced_tree

For K=4096 it checks widths from 1 through 128 for siblings, several
alignments and their merged intervals. It builds the H_r independently
using three ordinary binomial coefficients, verifies (3), takes actual
gcds to check (4), and checks both local scale formulas, the exact
cross-canceled merge and the right multiplier. The run passed 36,672
interval checks, 36,656 at nonzero offsets. Among 109,286 tested
large-prime hits it found 2,214 cases of genuine reduction and 1,017
hits with ord_p k>1. These are counts over the test cases including
overlapping intervals. They check finite identities, not the asymptotic
bounds or the timing of an extractor.
