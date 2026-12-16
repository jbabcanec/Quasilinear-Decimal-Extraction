# Where the current product tree spends its bits

14 December 2026 · [GPU implementation](../decimal_pipeline.hpp) · [Alternative](theta_root_2026-12-14.md)

## A limit on the current representation

Let K denote the number of nonconstant Chudnovsky terms, proportional
to the requested position N. The [lower split](../decimal_halves_split.hpp)
keeps the odd part of the denominator product Q at interior nodes.
It removes powers of two and cancels odd numerator hits against
denominator hits in the same interval. The fixed 128 outer tiles and
the last split into equal halves affect only a constant number of
levels in the asymptotic model.

Consider the generalization of this code to growing index sizes.
At a middle level, take a power-of-two width w with

    K^α ≤ w ≤ K^β,    0 < α < β < 1.

Every full interval (l,l+w] contains denominator factors k³ after
removing powers of two. A prime p > 6w dividing any such k cannot
divide any of the three numerator factors

    6j−5,  2j−1,  6j−1   for l < j ≤ l+w.

Indeed subtract 6k or 2k. Each difference is a nonzero integer
of absolute value less than 6w. All three denominator copies of p
survive the local cancellations. This statement concerns the
stored Q before the parent consumes it. It does not assume Q and
the partial sum numerator are in lowest terms.

Sum the log sizes just from these large primes, counting each at
least once per hit. Before removing the boundary intervals the
lower bound in bits is

    3 ∑_{6w<p≤K} floor(K/p) log₂ p
        = 3K log₂(K/(6w)) + O(K).

The error from dropping the floors is O(K) by the Chebyshev bound.
For the main term, ∑_{p≤x} (log p)/p = log x + O(1) follows by
expanding log(floor(x)!) over prime powers, again bounding the
floor errors by the Chebyshev estimate and using the convergence
of ∑_p (log p)/(p(p−1)) for higher powers.

Each tile has at most one incomplete fringe of width below w and
at most one leftmost interval at that width where Q is omitted.
These exclusions cost O(128 w log K) bits, which is o(K) uniformly
on the stated range. The surviving amount is Ω(K log K) per level.
The matching upper bound follows from counting at most K raw cubes.
There are Θ(log K) such dyadic levels, all above the fixed leaf
cutoff for sufficiently large K.

**Consequence.** The lower tree writes Θ(N log² N) bits of dense
Q results across these levels. This is cumulative volume, not peak
RAM. Even a perfect linear-time multiplier cannot reach O(N log N)
bit work while materializing all these dense outputs. Replacing
only the upper levels, the final quotient or the decimal projection
leaves the obstruction in place. A model assigning unit cost to
an entire growing word would need its own accounting.

There is no general lower bound here on π extraction, on the number
of bit operations required by multiplication, or on schedules that
avoid storing these intermediates altogether. The previous
[O(N log³ N) upper estimate](halves_derivation_2026-12-14.md#6-what-changed-asymptotically)
still applies under the stated multiplication assumption.
