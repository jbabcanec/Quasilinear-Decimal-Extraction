# Reducing direct decimal π extraction to one angle correction

14 December 2026 · Theory only, with no new machine runs

**Partial result.** The growing sum of simple decimal arctangents in
the [packed angle construction](packed_ladder_2026-12-14.md) admits a
one-pass O(N log N) bound in the random-access model below. This includes
all its terms, prime generation, the analytic tail and producing an
interval for its fractional contribution. The proof avoids an N-entry
divisor sum and the harmonic scan over the small primes.

The remaining angle is essential. Its evaluation, including the cost of
constructing its argument, is **not** covered by the bound. This note
does not establish O(N log N) for π. It also does not convert a
random-access argument into a sequential Turing-machine bound.

## 1. What transfers from the literature

| Source | Useful result | Limit for this project |
|---|---|---|
| [Bailey, Borwein and Plouffe, 1997](https://doi.org/10.1090/S0025-5718-97-00856-9) | Shift first and retain the fractional contribution of earlier terms. | The classic π formula matches a binary radix. A decimal shift leaves unmatched powers. |
| [Plouffe](https://arxiv.org/abs/0912.0303) and [Bellard, 1997](https://bellard.org/pi/pi_n2/pi_n2.html) | Split a rational into fractions over prime powers to support arbitrary bases. | Their published operation counts do not yield the target. Below, the same prime is shared by many geometric rows. |
| [Borwein, Borwein and Galway, 2004](https://doi.org/10.4153/cjm-2004-041-2) | Their exclusion theorem covers finite rational combinations of arctan(10^−k) for π. | It excludes deleting the correction by finding a fixed identity of that particular form. It does not exclude other decimal identities or extraction algorithms. |
| [Gries and Misra, 1978](https://doi.org/10.1145/359657.359660) | A linear sieve generates primes in O(N) elementary operations. | Requires indexed access for the bound used here. |
| [Harvey and van der Hoeven, 2021](https://annals.math.princeton.edu/2021/193-2/p04) | Integer multiplication can be done in M(b)=O(b log b) bit operations on multitape machines. | This pays for one product. Doing linear aggregate width of large products at each of log N levels still costs an additional logarithm in that accounting. |
| [Brent, 1976](https://maths-people.anu.edu.au/~brent/pub/pub034.html) | Elementary functions and π to b bits in O(M(b) log b) operations. | Gives a useful precision benchmark. It leaves the extra logarithm and computes a high-precision value. |
| [Bostan and Mori, 2021](https://arxiv.org/abs/2008.08822) | Compute a distant term of an order-d recurrence in O(M_poly(d) log N) ring operations. | Ring operations can involve growing precision. The cost of the coefficient bits and number of separate polynomials still matter. |
| [Johansson, 2022](https://arxiv.org/abs/2207.02501) | Multi-prime argument reduction can accelerate elementary functions in practice. | The reported speedup includes a precomputation regime. A standalone extractor has to pay for all input-dependent preparation. |

This is a targeted synthesis. The grouping argument below is a project
derivation, with no claim that it is in those papers, new to the literature,
or independently verified.

## 2. Exact target and model

Set n=N−1, K=ceil(√n), L=ceil(log₂(n+2)), fixed output width w and
binary guard G=O(L). Let c₁=8 and |c_k|≤6 for 2≤k≤K. For the angle
selection of the [packed proposal](packed_ladder_2026-12-14.md#1-keep-the-angle-correction-shallow),

    z=(1+i) ∏_{k=1}^K (10^k − sign(c_k)i)^|c_k| = x+iy,
    x>0,  |y/x|≤10^(−K),
    10^n π = A + R,
    A=4·10^n Σ_{k=1}^K c_k atan(10^(−k)),
    R=4·10^n arg z.

There is no branch ambiguity with the small residual selection. The
bound on A below also works for any bounded coefficients. The coefficients
can be selected by K fixed-precision tangent updates with O(K) decimal
places as in the linked note, costing O(K M(K))=O(n log n) with fast
division. This selects the c_k without constructing the large product z.

Charge O(L) for a read, write, shift, comparison or addition on an
O(L)-bit word with an O(L)-bit address. Allow a constant number of words
per operand. A model with word multiplication at this cost suffices.
Alternatively, split into chunks of floor(L/8) bits and fill a table of
all chunk products during this request, in O(n^(1/4) poly(L)) work and
O(n^(1/4) L) bits. A fixed number of indexed reads and additions then
suffices for any of the required word products. This is optional arithmetic
scratch with no saved digits, primes, residues or tables between requests.
Fixed-modulus reduction uses a precomputed reciprocal and a correction,
with O(L²) setup by long division. Modular powering uses O(L) products.
A unit inverse modulo p^e is available by powering with exponent
p^(e−1)(p−1)−1. Large-integer operations retain their actual bit costs.

A linear sieve needs O(n) word operations and O(n) bits for a packed
composite array plus O(n/log n) primes. For the usual linear sieve,
process primes in order for each index i, mark i p and stop at the
first p dividing i or when i p>n. Each composite is marked exactly
once by its smallest prime. Store reciprocals for small word division
by each prime as it appears. The O(L²) setup per prime fits O(n L).

## 3. Split by the prime in the original arctangent denominator

Let χ(t)=0 for t even, +1 for t≡1 mod 4 and −1 for t≡3 mod 4.
It is completely multiplicative. The part through decimal exponent n is

    A₀ = 4 Σ_{k≤K} c_k Σ_{t≤n/k} χ(t) 10^(n−kt) / t.

For each prime p, let [F]_p be the p-primary component of a rational
F modulo one. For a term a/t with t=p^e u, p∤u and e≥1, this is

    (a u^(−1) mod p^e) / p^e.

It is zero when e=0. Summing these components over primes gives F
modulo one by the Chinese remainder theorem. In particular one may
discard terms whose denominator t is prime to p **before** summing
for that p. There are no factors of 2 in the surviving denominators.

Take D=floor(n^(1/4)). Handle sufficiently small n separately so D≥5.

### Large primes p>D

Write t=p j, without restricting j to be coprime to p. Collect all
pairs k,j with the same s=k j. Define

    C_s=Σ_{k|s, k≤K} k c_k χ(s/k).

Then the identity for the whole p-component is

    [A₀]_p = [ (4 χ(p)/p) Σ_{s≤n/p} C_s 10^(n−ps)/s ]_p.       (1)

Indeed χ(p j)=χ(p)χ(j) and 1/j=k/s. This identity still holds
when p divides k or j. In particular higher powers of p are retained
by stripping p from s after the regrouping. Restricting j to units
or reducing C_s only modulo p would lose information.

Compute C_s only up to floor(n/D) using additions on multiples of k.
This costs O((n/D) log K)=o(n) word operations. Each C_s fits a word
since it is bounded by O(K²). The array takes O((n/D)L)=o(n) bits.

For a given p use modulus p^E with E=floor(log_p n). Write s=p^a u.
Accumulate the numerator over p^E as the sum modulo p^E of

    4 χ(p) C_s 10^(n−ps) p^(E−1−a) / u.

Here u is a unit, a≤E−1 and E is bounded by a constant. Accumulate
fractions by updating (T,U) to (u T+v U,u U) for each v/u, starting
at (0,1), and invert U just once. Walk s downwards so each decimal
power update is multiplication by 10^p. Two initial powers, reciprocal
setup and one final inverse cost O(L) word operations per prime.

The visit count is at most n Σ_{D<p≤n} 1/p=O(n), because the
reciprocal-prime sum between n^(1/4) and n is bounded. For example,
partial summation of π(x)=O(x/log x) bounds it by a constant times
1/log n + log(log n/log D). The prime setups cost O(n) word
operations in total as well.

As a small symbolic check at s=p with p≤K, C_p=c₁χ(p)+p c_p.
The factor 4χ(p)C_p/p² therefore contains both 4c₁/p² from
(k,t)=(1,p²) and 4χ(p)c_p/p from (k,t)=(p,p), as required.

### Small primes p≤D

Work separately for every k and exact power d=p^e dividing t,
so t=d j and p∤j. The inner sum for this d has numerator modulo d

    4 c_k χ(d) Σ_{j≤J, p∤j} χ(j) 10^(n−kdj) / j,
    J=floor(n/(k d)).

For d≤D, group j modulo 4d. The unit denominator and χ are fixed in
each class. Starting at the largest member and descending by 4d, the
powers form a geometric sum with ratio 10^(4k d²) modulo d. All class
lengths are either floor(J/(4d)) or one more. Compute both sums once by
doubling the pair (r^h,Σ_{u<h} r^u), without dividing by r−1.
Walk backwards over the last min(J,4d) indices to obtain each class
start by multiplication by 10^(k d). Use the same single-inversion
accumulator. This order also works at p=5, where 10 is not a unit.

The classes require O(K Σ_{d≤D} d)=O(KD²)=O(n) word operations.
Initial powers, inversions and division setups are within
O(K D poly(L))=o(n) word operations. All d here are prime powers.

For p≤D but d=p^e>D visit the j directly. The total visits are at most

    n (1+log K) Σ_{p≤D} Σ_{e:p^e>D} p^(−e).

For p≤√D the geometric sum for each p is at most 2/D.
For √D<p≤D it starts no earlier than e=2 and is at most 2/p².
Thus the double sum is O(1/√D), and total visits are o(n).
Even looping over every such p,e,k for initialization takes only
O(K D poly(L)) word operations. Each prime receives the contributions
of its smaller powers by rescaling their numerators to p^E.

**Together these cases cost O(n) word operations, or O(n log n)
in this indexed model, and O(n) data bits for A₀.** All choices
are internal to the request. No earlier π digits are produced.

## 4. Tail and certification

Keep exponents through n+g with g=O(G+log K). The omitted absolute
shifted error is at most

    4 Σ |c_k| · 10^(−g−1)/(1−10^(−1)).

Choose g to put this below 2^(−G). For n<kt≤n+g there are at most
O(K(g+1)) pairs, each involving O(L)-bit operands including 10^(kt−n).
Even direct long division for every pair fits the budget. Round each
prime fraction and each short tail contribution down at scale 2^G.
For q rounded quantities the circular error is below (q+1)2^(−G).
Combine this interval with the interval for R **before** testing the
requested decimal cell. A request near a boundary may need more guard.
The estimate covers a pass with G=O(log n), without a worst-case claim
for arbitrary guard retries.

## 5. The unresolved step, in a form that can be falsified

Given only n and the selected O(√n) small integers c_k, return

    frac(4·10^n arg((1+i) ∏ (10^k−sign(c_k)i)^|c_k|))

with a certified circular error at most 2^(−G), in O(n log n)
work in the same model. Include any construction of the product.
This is a sufficient remaining subproblem for a one-pass result.
It does not assume that a full-precision z is available for free.

The angle itself may be as small as 10^(−K), but its shifted error
budget is of order 10^(−n) 2^(−G) before multiplication. Smallness
alone saves only K of n decimal positions. A straightforward exact
product tree for z has O(n) total leaf bits in the worst case and
O(log n) levels. Charging M(b)=O(b log b) in the usual way gives
O(n log² n) just to form that product. The bound is an accounting
obstacle for this method, not a lower bound for all algorithms.

There is also a specific problem with regrouping the packed corrections.
Suppose a refinement increases angle accuracy from H to cH digits,
using radix 10^b. The current dense representation budgets about
cH/b coefficients at precision proportional to n b/H bits. Their
packed width is proportional to c n, independently of b. Moving from
K to K² accuracy needs ∏ c_j≥K. Since c≥e ln c for c>1,
Σ c_j≥e ln K. Thus this dense precision budget already allocates
order n log K aggregate width even with optimally spaced stages.
A new projection should avoid materializing a full recurrence state
at each refinement. Changing the radix alone cannot deliver the
desired saving within this accounting.

The [short-angle criterion](short_angle_criterion_2026-12-14.md)
gives a conditional way around the repeated stages. It requires a
family of angle approximations that has yet to be constructed.

## 6. Speed relevance

These are different algorithms from the [timed C++ implementation](speed_extraction_2026-12-14.md).
Its 100M median was 6.749 s and 1,734 MiB versus 3.633 s and 513 MiB
for y-cruncher with decimal conversion. The early word phase took
0.315 s. Removing it for free while keeping all other timings fixed
would leave about 6.434 s. The current C++ large-integer stages and
the proposed angle correction are therefore the meaningful targets.
There is no measured time or peak RAM for this proposal.
