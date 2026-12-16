# Direct decimal windows with bounded batches of primes

14 December 2026 · Experimental C++ implementation

**The [batched extractor](../decimal_extract_batch.cpp) returned the
correct window at one million using a median 13.50 MiB of peak RAM.
It took 6.867 seconds to compute, about 92 times the one-worker
y-cruncher time. Feasibility at 10¹² on a 32 GiB computer remains
unproved.** The main obstacle is repeated evaluation of the
same long recurrence. A 64 MiB budget for each batch's prime product
would imply roughly 4,950 batches at that position. This budget excludes
the other live objects. Section 5 estimates the resulting work.
Reflecting each incomplete binomial sum when its complementary tail is
shorter reduces the leading replay estimate by about a third. Even with
that change, the estimate exceeds 800 trillion recurrence steps.

The goal is one certified 12-digit window starting at the one-based
decimal position N. Generate the primes and coefficients during that
query and discard each batch after use. There is no saved table, digit
file or scratch file in the design. This is a separate implementation from
the Chudnovsky-based CPU programs. Their timings do not apply here.

## 1. Finite sum and error bound

Use the [single Gaussian beta expansion](beta_single_2026-12-14.md).
Write n = N−1, B = 1+i and λ = B(B−1) = −1+i. For G guard bits take

    v = 8 ceil((332193 N + 100000 G)/2000000)
    U = 2v
    M = 5^(v/2) 10^(n−v/2).

Require n ≥ v/2. This holds at large N for G = O(log N). The multiple
of eight makes (1−i)^v = 2^(v/2), so M = 10^n/(1−i)^v is integral.
For B as above set

    W_s = [x^s] (1−x)^v/(1−Bx)
    a_s = −4 Im W_s.

Then for some real ε,

    10^n π = M Σ_{k=1}^U a_(U−k)/k + ε
    |ε| ≤ 4(√2+1) 10^n 2^(−5v/2) < 2^(−G).

Indeed, expand (1−B)^v in 10^n = M B^v (1−B)^v and use
π = −4 Im Σ_{k≥1} B^(−k)/k. Retain k ≤ v+j for binomial index j.
Replacing j by v−t gives the stated W. At fixed omitted offset
h = k−v−j ≥ 1 the signed binomial sum of reciprocal denominators is
the integral of x^(v+h−1)(1−x)^v on [0,1], at most 4^(−v). Summing
|B|^(−h) gives √2+1. The choice of v uses 10^100000 < 2^332193.

For each prime p ≤ U let Q_p be the largest power of p at most U.
Accumulate a residue

    z_p = Σ_{k=p^e u ≤ U, e≥1, p∤u} (Q_p/p^e) W_(U−k) u^(−1) mod Q_p
    y_p = (−4 Im z_p) (M mod Q_p) mod Q_p,     0 ≤ y_p < Q_p.

The sum of y_p/Q_p agrees with the finite shifted sum modulo one.
To see this, clear denominators by the product of all Q_p. Modulo each
Q_p, the matching p-term gives the same residue and every other prime
term vanishes. This product is used only in the proof. Compute M modulo
each Q_p by powering, including at 2 and 5. No division by M occurs.

## 2. A single low coefficient for each large prime

For p ≤ √U use the [small-prime digit recurrence](beta_small_2026-12-14.md)
one prime at a time with row v, denominator U−s and 0 ≤ s < U.
It incorporates all valuations in z_p. For p > √U assume p odd, as it
is at the target sizes. Put

    v = qp+r,   U = cp+b,   0 ≤ r,b < p
    D = B^p mod p = 1+i if p ≡ 1 mod 4, else 1−i
    w_b = [x^b] (1−x)^r/(1−Bx)
    Z = B^(b+p−r) (B−1)^r.

Only k = (c−h)p with 0 ≤ h < c occurs and c < p. Modulo p we have
(1−x)^v = (1−x^p)^q (1−x)^r. For t ≥ 1, the coefficient of degree
b+tp in (1−x)^r/(1−Bx) is D^(t−1) Z by the full binomial expansion.
Consequently the following short recurrence suffices in the ring
(ℤ/pℤ)[i] with i² = −1.

    u_0 = 1,    J_0 = 0
    u_(h+1) = u_h (h−q)/(h+1)
    J_(h+1) = D J_h + u_h
    z_p = Σ_{h=0}^{c−1} (u_h w_b + J_h Z)/(c−h) mod p.

Here u_h = (−1)^h binom(q,h). The two denominators are units even
when q < h. This costs O(c) word operations apart from powers and
inversions. The sum of c over these primes is at most U since an
integer k ≤ U has at most one prime divisor above √U. Thus one can
recompute these weights at each leaf without a global high-row table.

For even c, b = 2r and w_b = λ^r. For odd c, b = 2r−p = 2j+1 with
j = (U−cp−1)/2 and 2j+1 < p. Here r ≡ j+1/2 modulo p. Binomial
coefficients through b have unit factorial denominators, so w_b equals
the reduction of

    A_j = [x^(2j+1)] (1−x)^(j+1/2)/(1−Bx).

Define C_j = (−1)^j binom(2j,j)/16^j. The identity
1−x−λx² = (1−Bx)(1+(B−1)x) gives, for j ≥ 1,

    A_j − λ A_(j−1) = [x^(2j+1)] (1+(B−1)x)(1−x)^(j−1/2)
                     = (B−1/2) C_j.

The coefficients at 2j and 2j+1 of the last binomial factor are C_j
and C_j/2 respectively. Since A_0 = B−1/2, use exactly

    C_0 = R_0 = 1
    C_j = (1−2j) C_(j−1)/(8j)
    R_j = λ R_(j−1) + C_j
    w_b = (1+2i) R_j/2 mod p.

This agrees with the [folded transfer](../decimal_extract_beta_low.hpp)
and the initial carry in the [tile builder](../decimal_extract_hot_build.cpp).
In the scaled notation H_j = 16^j C_j and F_j = 16^j R_j,
both H_0 and F_0 must be **one**. The older [builder note](hot_2026-12-14.md)
prints F_0 = 0. That would already fail at j = 0.

### Use the nearer endpoint

Let t = (p−1)/2, a = t−j−1, g = 1+2i and z = (4λ)^(−1).
Here 0 ≤ j < t, so a is nonnegative. Use the forward recurrence when
j ≤ a, equivalently 4j+3 ≤ p. Otherwise use the reflected recurrence
through a. Both recurrences start at index zero.

For 0 ≤ k ≤ t, reduction of the binomial polynomial at t ≡ −1/2 gives
binom(t,k) ≡ 4^k C_k modulo p. In the expression for R_j we can
therefore subtract the complementary terms of the complete binomial
sum, using binom(t,t−k) = binom(t,k). In (ℤ/pℤ)[i] this gives

    R_j = λ^j Σ_{k=0}^j binom(t,k) z^k
        = λ^j [(1+z)^t − z^t Σ_{k=0}^a C_k (16λ)^k].

To keep the same Gaussian multiplier λ in both transfers, use

    D_0 = V_0 = 1
    D_k = 32^k C_k = 4(1−2k) D_(k−1)/k
    V_k = λ V_(k−1) + D_k.

Write μ = conjugate(λ) = −1−i. Since λμ = 2, the complementary sum
equals μ^(−a) conjugate(V_a). Also 1+z = g²/(4λ) and 4^t = 1 modulo p.
Substituting into w_b = g R_j/2 and using j−t = −a−1 gives

    w_b = μ [μ^a g^p − g conjugate(V_a)] / 2^(a+2) mod p.

Frobenius gives g^p = 1+2i or 1−2i according to p modulo 4.
The formula never divides by g, which is a zero divisor at p = 5.
At a reflected leaf the remaining scale uses μ² = 2i and a single
modular power of two with exponent floor(a/2). Its square also
supplies the power of two in the denominator up to a factor of 4 or 8.

## 3. Replace the growing carry with modular batches

Enumerate primes with a segmented sieve. Emit small powers and even-c
answers immediately. Pack odd-c requests (p,j) into separate forward
and reflected batches, each with Σ bitlength(p) ≤ S. One can keep two
pending buffers or sieve twice to use one. Process one batch at a time.
Sort each batch by its chosen index I = j or a. A node of the following
recursion holds exactly its own requests and modulus Q = ∏p over them.

1. Start the batch at index zero with (h,z,d) = (1,1,1) representing
   (C,R) or (D,V) as (h/d,z/d). Here h,d are integers and z is Gaussian.
2. Advance to the smallest requested index in the node. For step k,
   let (A_k,B_k) be (1−2k,8k) in the forward direction or
   (4(1−2k),k) in the reflected direction. Evaluate the right side
   before replacement and use

       h' = A_k h
       z' = A_k h + B_k λ z
       d' = B_k d.

   Multiply the corresponding triangular matrices in chronological
   application order by binary splitting within short intervals. After
   each interval reduce all four real integer coordinates modulo Q.
   Every active prime satisfies 2k+1 ≤ 2I+1 < p. Thus d remains a
   unit for every descendant, even though Q itself is composite.
3. At an internal node split the sorted requests at their count median.
   Pass the state reduced modulo each child's prime product, and recurse
   depth first from the current index. Advancing a child uses only that
   child's modulus. Advancing to the largest I with the parent modulus
   would invalidate the argument about units.
4. At a leaf recover R_j or V_a by dividing z by d modulo p. Use the
   appropriate formula in Section 2, scale the residue, add its directed
   floor and discard the request.
   Discard the entire batch before starting the next one at index zero.

This never stores 5^n, all primes, a growing exact H_j or F_j, or a
value of π to N-digit precision. Replaying an auxiliary recurrence
prefix does not produce any preceding decimal digits of π.

## 4. Cost model and certificate

Let L = ceil(log₂(U+2)) and 2L ≤ S ≤ U, with room for at least two
prime words. Tildes below suppress powers of log U. Assume
quasi-linear multiplication and division with quasi-linear scratch,
and charge for sieving, sorting and routing records. Use a single
depth-first traversal at a time.

At a node with s bits of prime records counted by prime bit lengths,
use chunks of max(1, floor(s/(L+5))) steps. Each step's matrix has
row-sum norm at most 16U. Thus an exact chunk and its denominator
have O(s+L) bits per entry. A node advancing Δ steps costs
Õ(Δ L + s) bit operations, including applying each chunk and reducing
the state. Rebuilding child products from their records fits Õ(s).
At a given depth the index intervals traversed by siblings and other
nodes are disjoint apart from endpoints, since requests are sorted.
The sum of advances is O(U) and the sum of s is ≤ S. The recursion
has O(L) levels. Each p lies between √U and U, so splitting by count
also makes live product sizes along a path geometrically summable up
to a constant factor. The batch costs Õ(U+S) work and Õ(S) bits.

The sum of prime bit lengths is O(U) by the Chebyshev bound. Greedy
packing in the two directions still uses O(1+U/S) batches. The reflected
leaf powers cost only poly(L) per prime. The segmented sieve and the
small-prime schedule use Õ(√U) additional bits and Õ(U) work. With
G = O(log N) and fixed output width, a **single attempt** therefore
has the proposed bounds

    bit work       Õ(N + N²/S)
    stored bits    Õ(S + √N).

For example S = N^0.9 gives Õ(N^1.1) work and Õ(N^0.9) space. These
estimates depend on the arithmetic and memory schedules just described.
They do not imply a particular working set for GMP, FLINT or a parallel
implementation.

For each of t prime fractions add floor(2^G y_p/Q_p) into an accumulator
modulo 2^G. If its final value is a, the circular distance between
a/2^G and the required fraction is at most (t+1)/2^G by Section 1.
Let (m,r) = divmod(10^12 a, 2^G). Return m padded to 12 places only if

    10^12 (t+1) < r < 2^G − 10^12 (t+1).

Otherwise report an inconclusive attempt or increase G and recompute
v and the residues, checking n ≥ v/2 again. No bound here guarantees
acceptance at a fixed guard or controls every possible retry.

## 5. What a trillion would involve

At N = 10¹² and G = 96 these formulas give v = 1,328,772,000,040
and U = 2,657,544,000,080. The largest word modulus needs 42 bits.
The [small-prime kernel](../decimal_batch_small.hpp) and
[high rows](../decimal_batch_high.hpp) now support this index width,
using 64-bit indices with 128-bit intermediate arithmetic. The
[low rows](../decimal_batch_low.hpp) use GMP. The program generates
primes with a segmented sieve and alternates complete transfers with
modular reductions. It accepts positions 128 through 1.5 × 10¹²
subject to the guard range. The largest end-to-end test was 10⁶.
An accepted argument alone says nothing about a practical runtime.

For scale, S = 2²⁹ bits gives a prime product of at most 64 MiB. Each
request here consumes at least 21 bits of that budget. Even a full
batch of 16-byte (p,j) pairs would occupy less than 391 MiB. This
leaves substantial room in 32 GiB for sequential processing in principle.
It does not count every transfer, live child state, allocation, sieve
buffer or multiplication workspace. No peak-RAM guarantee follows.

The prime number theorem gives a useful estimate of the replay count.
For each fixed odd c, U/(c+1) < p ≤ U/c contributes asymptotically
U/(c(c+1) ln 2) prime bits. The tail beyond c = C is O(U/C) by the
Chebyshev bound. Summing over odd c gives asymptotically U bits, since
Σ_{odd c} 1/(c(c+1)) = ln 2. Rounding individual bit lengths changes
this by o(U). At the example budget U/S is about 4,950.

Each batch must traverse at least its maximum I in leaf steps if every
matrix product is built from scratch. Summed over batches this is at
least Σ I log₂(p)/S. For c = 1 and U/2 < p ≤ U the forward index is
j = (U−p−1)/2 and the reflected index is a = p−U/2−1. The maximum of
min(j,a) is about U/6, down from U/4 for j alone. Partial summation
against the prime number theorem gives a weighted sum asymptotic to
U²/(24 ln 2) for these primes, compared with U²/(16 ln 2) forward only.
At the example size these leading terms divided by S are respectively
**7.91 × 10¹⁴** and **1.19 × 10¹⁵** recurrence steps.

For any fixed odd c, ignoring additive O(1) terms, I is the smaller of
(U−cp)/2 and ((c+1)p−U)/2. On the interval U/(c+1) < p ≤ U/c this
forms a triangle of width U/(c(c+1)) and height U/(2(2c+1)).
Its area divided by ln 2 gives the leading prime-weighted sum.
The tail beyond c = C contributes O(U²/C²) since I ≤ p/2 and the
remaining primes are at most U/C. Thus the leading term for the
replay bound over all odd c is

    U²/(4 S ln 2) Σ_{odd c} 1/(c(c+1)(2c+1))
      = U²/(4 S ln 2) (π/2 − 2 ln 2).

Indeed the summand is 1/c + 1/(c+1) − 4/(2c+1). Summing the first m
odd indices gives 2(H_(2m)−H_(4m)) + 2 Σ_{k=0}^{2m−1} (−1)^k/(2k+1)
with H here denoting harmonic numbers. Taking the limit gives the
displayed constant. The example yields about **8.75 × 10¹⁴ steps**.
This estimates the scale of a lower bound for this replay schedule.
Actual batches can traverse more steps. This gives neither a finite-size
timing nor a lower bound for other algorithms. Sharing transfers between
batches without retaining linear data would change the analysis.

## 6. Earlier measurements and ingredient tests

Earlier Ryzen 7 5700 experiments at N = 10,000,000 give context only.

| Existing method | Time | Memory or qualification |
| --- | ---: | --- |
| [Live beta](beta_native_2026-12-14.md), first call including setup | 6.316 and 7.480 s | Internal timings. Low coefficients consumed 98.4% of setup. |
| [Independent inverse-binomial blocks](hot_2026-12-14.md), one cold call | 13.00 s | 56.55 MiB peak resident. Includes a growing endpoint and 5^n. |
| [Tiled builder](hot_2026-12-14.md), one file build | 45.46 s | 28.14 MiB peak resident. Retains an exact growing carry. |
| [Reader](hot_2026-12-14.md), median internal query | 3.98 ms | Requires the prepared 12.69 MiB file. |

These measurements cover different work and cannot be extrapolated to
the proposed algorithm.

The [low-row test](check_batched_prime.cpp) checks the odd-c
low rows only. It sorts by the chosen endpoint distance and sizes
chunks from each node's actual product bit length. The test generator
uses fixed request counts per batch and trial division. It does not
exercise a trillion-scale replay or certify a complete window.

| Selected direction | Rows | Batches | Primes above 2³² | Index zero |
| --- | ---: | ---: | ---: | ---: |
| Forward | 1,182 | 39 | 68 | 2 |
| Reflected | 709 | 24 | 34 | 4 |

Both coordinates agreed on all 1,891 requests. Independent references
iterate the unfurled binomial recurrence from W_0 = 1 or undo it from
W_r = i^r. The wide cases use short distances from the respective
endpoints. For 1,779 small requests the test also forced the longer
direction and compared with both references. Another 147 small cases
exhausted the admissible j for selected primes and cofactors in both
directions, including 11 ties, eight adjacent switches on each side
and p = 5.

The [small-prime tests](check_batch_small.cpp) passed 336 comparisons
with the previous kernel, 54 exact rows, six cases with endpoints and
moduli above 2³², a separate endpoint at 2⁴², 50,400 wide reductions
and six rejected inputs. The [high-row tests](check_batch_high.cpp)
matched 4,523 direct and 214 wide cases. Wide-index component checks
do not exercise a complete trillion-position computation.

## 7. End-to-end runs

[Reproduction](README.md#bounded-prime-batches) ·
[All samples](batch_2026-12-14.json) ·
[Harness](compare_batch.ps1) · [Checks](check_batch.py)

The executable uses one thread. Its default product budget in bits
is S = min(2²⁹, 1024 floor(√U)). Up to the cap, substituting this
choice in Section 4 gives Õ(N^1.5) work and Õ(√N) bits of space.
With a fixed product budget the replay term scales quadratically
up to logarithms. S controls one prime product, excluding the two
request vectors, temporary transfers and arithmetic workspace.
The small-prime calculations run one at a time. The accumulator may
retain an extra O(log U) bits until its single final reduction.

All 41 comparisons with an independent BBP extractor passed, including
19 forced retries with a 40-bit initial guard and narrow batches down
to 128 bits. Ten invalid or out-of-domain requests were rejected.
When a retry is needed the prime counters count all passes, while
the reported endpoint corresponds to the final guard.

The following are medians of four fresh runs per engine and position
with one worker requested in each. Each order ran twice with one
second of rest before each launch. The 16 logical processors remained
available to both programs. Kagari ran in RAM with its parallel
framework disabled, decimal conversion through N+11 and no digit file.
All processes ran in new empty directories. These short single-worker
measurements are exploratory. A separate single-file test compilation
may have overlapped part of this batch. Every trial is included.
The 16-task comparison at 100 million is [separate](compact_2026-12-14.md).

| Position | Program | Compute s | Process s | Peak RAM MiB | Commit MiB |
| ---: | --- | ---: | ---: | ---: | ---: |
| 100,000 | Batch | 0.4073 | 0.4449 | 7.75 | 2.86 |
| 100,000 | Kagari | 0.0045 | 0.6137 | 36.67 | 28.62 |
| 1,000,000 | Batch | 6.8673 | 6.9004 | 13.50 | 10.09 |
| 1,000,000 | Kagari | 0.0750 | 0.7001 | 36.87 | 28.37 |

At 100,000 the programs agreed on **641260024379**. At 1,000,000
they agreed on **130927562832**. The latter batch calculation used
193,793 primes, two forward packets and one reflected packet.
It included the generation of all primes and all residues in its
internal timer. No prepared digits or checkpoint were read.

The unresolved step is eliminating repeated transfers. With the 64 MiB
prime-product cap, the leading estimate in Section 5 would require
about 10 billion recurrence steps per second to finish in a day, before
the other work. That is a throughput target for this particular approach.
There is no demonstrated trillion-position time or memory figure.
