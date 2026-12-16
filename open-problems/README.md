# What would make extraction faster?

Fix the width $w$ and count decimal places from one. A successful query
must certify

$$
W(N,w)=\lfloor 10^{N-1+w}\pi\rfloor\bmod 10^w.
$$

Start with $N$, $w$ and mathematical constants. Charge the query for
building any tables it uses. Avoid forming the prefix integer or its
decimal expansion. A large intermediate approximation to a multiple of
π is allowed. Report its size.

## Can one query take $O(N\log N)$ bit operations?

Assume multiplication, division and square root on $m$ bits cost
$O(m\log(m+2))$ with linear scratch space. Count work across all
threads, including any retries. The target must hold for every
sufficiently large position, including those close to a carry.

[Weighted reconstruction](../papers/01-weighted-reconstruction/)
gives $O(N\log^{5/2}N)$ work. The scalable
[Landen method](../papers/04-chudnovsky-arithmetic/) gives
$O(N\log^2 N)$. Transforming the series reduces its term count, but
the [parameter updates](../validation/delta_landen.md) still include
order $\log N$ steps at high precision. A cheaper final product alone
leaves that cost in place. Can the updates share work or use a
provably smaller precision schedule?

## Can the Gaussian algorithm keep its one-pass bound?

Put $H=\lceil\log_2\log_2(N+4)\rceil$. The default schedule in
[Paper 3](../papers/03-gaussian-windows/) uses $O(N/H)$ live bits.
One pass costs $O(N\log^2 N)$. Deciding which side of a decimal
boundary contains the answer can cost a further factor of $H$.

One sufficient number-theoretic result would be a constant $c>0$
such that, for all sufficiently large $N$,

$$
\operatorname{dist}(10^{N-1+w}\pi,\mathbb Z)>2^{-cN/H}.
$$

That would limit the number of magnifications with guard length
$\Theta(N/H)$ to a constant. A finite irrationality measure alone
gives a lower bound of the form $2^{-O(N)}$. Can successive passes
reuse enough arithmetic to achieve the target without a stronger
bound on this distance?

## Can we keep the rational series argument fixed?

Consider just the exact Chudnovsky sum of the first $K$ terms.
Can one recover it in $O(K\log^2 K)$ work and $O(K)$ live bits?
The [shared pole construction](../validation/delta_poles.md) proposes
an upper bound with an extra $\log\log K$ factor. It relies on
batching modular coefficient queries. A full implementation would
also let us measure where the batching pays for itself.

The [tree bound](../validation/band_tree.md) explains why rearranging
binary splits has limits. Suppose leaves have at most $(\log K)^b$
terms for fixed $b$, merges join adjacent intervals and every internal
node forms its local weighted rational sum. Even after full reduction,
the cumulative denominator length is at least

$$
\tfrac34 K(\log_2 K)^2-O_b(K\log K\log\log K).
$$

The same estimate holds for the numerators. This counts data across
nodes. Peak storage and multiplication work require separate arguments.
Can a different representation avoid those local sums altogether?

## What advantage survives a stronger comparator?

The [product comparison](../papers/02-sometimes-extraction-is-faster/)
starts from common factors. A direct residue routine pays the assumed
full cost on every query. A routine that first checks a shorter band
can often decide the digits earlier. A competing routine can adopt
the same check. What saving can be proved when both sides can screen,
and the cost of forming their factors is included?

The [experiments](../experiments/) raise a related practical question.
Does Fold save time as well as resident memory at one billion on a
machine with ample free physical RAM? The existing record has one
complete round. Reversing the order, retaining both worker modes and
reporting private commit alongside resident memory would make the
comparison easier to interpret.
