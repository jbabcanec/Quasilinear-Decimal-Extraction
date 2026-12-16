# A candidate log-squared bound for direct decimal extraction of π

14 December 2026 · Research draft

**Claim under review.** In the [manuscript's bit model](../decimal_extraction_paper.tex),
a fixed-width decimal window starting at position N can be extracted in
O(N log² N) deterministic bit operations with O(N) stored bits plus
arithmetic workspace. This draft applies to both the paper's BBP series
and the three-term arctangent identity. It assumes the same published
irrationality bound as the manuscript. It has no external review, Lean
verification or priority claim.

The two supporting arguments are part of this derivation.

* [Prime groups, including the word sum](prime_atoms_2026-12-14.md)
  supplies the outer fraction algorithm, its congruence proof and cost.
* [Euler rows, §§3–5](complexity_three_term_2026-12-14.md)
  supplies the exact recursive reconstruction, polynomial low digits,
  factorial precision and accumulating remainder trees. Use the refinements
  below in place of its looser charges, outer algorithm and final assembly.

The [Python experiment](atom_extract.py) checks the arithmetic end to end.
Its in-memory data structures and arithmetic library differ from the costed
algorithm. The [native timings](fused_extraction_2026-12-14.json) measure
other algorithms. Neither constitutes a timing demonstration for the bound.

## What changes

The old obstacle was an integer carry. The residue of an entire weighted
sum modulo one does not determine its residue **after** division by a
large power. A global collection of prime fractions loses that integer.
Conversely, reconstructing a separate rational tree for every block can
charge O(N log log N) denominator bits at every level.

Group the large primes according to the blocks they visit and the cofactor
they encounter at each visit. Within one such group every prime advances
by the same modular multiplier, even though the indices are different.
The initial prime trees now contain each large prime only once per family.
Their outputs can be reused to recover the separate rational of **each**
block. A short real approximation then fixes that block's missing integer
before any outside division. The same partition describes the support of
the assembled fractions, which avoids recomputing large common factors.

## 1. Parameters and target

Let n=N−1, w be fixed, L=ceil(log₂(N+2)), H=ceil(log₂(L+2)),
J=max(64,ceil(L/H)) and ℓ=ceil(N/J). All big-O statements concern N
tending to infinity. A word has O(L) bits. Charge multiplication and
division at M(b)=O(b log₂(b+2)), general inversion at O(M(b) log₂(b+2))
and sequential record movement at its bit length. The number of families
is fixed. Each family of the shifted identity is

    σ ε^t 2^(n+c₂−b₂t) 5^(n+c₅−b₅t) / (A₀+a t),      t≥0,
    X = ε 2^b₂ 5^b₅,      D = −X,      C = 1+D.

The [reference code](atom_extract.py) lists the constants in BBP and
THREE. The four BBP rows use X=16, and the three-term rows use X=−25,
−640000 or −25000000. Here a is a fixed power of two and A₀ is odd.
Terms with both exponents nonnegative form the word region. Retain an
exact residue modulo one for its sum by the prime scan of the first
supporting note. From that cutoff on, all denominators are Θ(N) for
G=O(N). Stop when the absolute numerator of the next term is below
2^(−G−4), then append actual terms to fill the last block. The sum of
absolute tails is less than 2^−G since there are at most seven rows
and |X|≥16. One can find a sufficient cutoff by doubling and binary
search using exact powers. Each comparison costs O(M(N)) by geometric
squaring, so the searches fit O(NL²).

For each pass choose U equal to the largest retained denominator plus
16ℓ. This covers the auxiliary rows below. For G=O(N), U=Θ(N), there
are O(J) blocks per family, and eventually ℓ>√U. If the finite-input
conditions fail, direct exact rational splitting of the retained core
works. It still discards the word-region integer. The prototype instead
increases ℓ to exceed √U and can use a purely geometric Euler tail
estimate at small positions.

## 2. Building the prime stream without a sorting surcharge

Use a sequential list of base primes up to √U. Even trial division up
to the square root of each candidate costs O(U^(3/4) poly(L)) bit
operations here. Generate the primes through U in consecutive segments
of at most ceil(U/L²) integers. Scan the base list for each segment.
At p mark multiples beginning at max(p², the first multiple in the
segment). For one p the marks are already sorted. The first-multiple
overhead over all segments is O(√U poly(L)).

Keep the runs for 2^j≤p<2^(j+1) together. Merge these sorted runs in
at most j+1 sequential passes, using run boundaries and a constant
number of tapes. A comparison and movement cost O(L). Across the
segments that band has O(U/j) marks, by the Chebyshev prime count.
The band therefore costs O(UL), and summing O(L) bands costs O(UL²).
Merge the distinct marked values into a running sorted union separately
for each band. At most one segment's length of distinct values is live,
so even rescanning the union for every band costs O(UL²) in total.
Emit the unmarked integers above one in increasing order.

Before deduplication a segment of length m has O(mH+√U) records,
by the sum of reciprocal primes and one boundary term per prime.
Their O(L)-bit records fit O(N) bits. The final ordered prime list
has O(U/L) entries and fits O(N) bits. This construction charges
routing without a random-access marking array.

## 3. Recovering each block exactly

For a block of length ℓ beginning at A let

    S = Σ_{0≤k<ℓ} X^(ℓ−1−k)/(A+a k).

Apply the prime-group construction to obtain T≡S modulo one with the
unreduced denominator Q times the active group products. Its total cost
over all blocks, including initial prime trees and all shifts, is O(NL²).

For clarity, the Euler construction works with either sign of D.
Define h₀=1, h_j/h_(j−1)=a j/[C(A+a j)] and H_r=Σ_{j<r} h_j.
Expanding 1/(D+x^a) as a geometric series in (1−x^a)/C and integrating
against A x^(A−1) on [0,1] gives

    S = (−1)^(ℓ−1) D^ℓ H_∞/(C A) + δ,
    |δ| ≤ 1/[(|D|−1)(A+aℓ)] ≤ 1/15.

The bound follows by summing the absolute tail starting at k=ℓ. Use
K=ceil(log₂|C|), d=floor(log₂(|C| A_min/(aℓ))) where A_min is the
first core denominator of this family, and R=ceil((Kℓ+8)/d).
Eventually d≥K+1, d=Θ(H), R≤ℓ and R=Θ(N/L).
Crucially |D|≤2^K for **all four** choices, including D=−16.
The first R ratios have absolute value at most 2^−d, and every later
ratio is at most 1/|C|. The scaled tail after H_R is below 1/128.
Thus with Z=(−1)^(ℓ−1) D^ℓ H_R/(C A),

    S = T + round(Z−T).

For H_r use the polynomial and integer recovery of the Euler note.
The identity follows from the finite geometric sum and is an algebraic
identity for negative D as well. Use |C| in the estimates for d_r and
K, keeping the **signed** powers in the equations. If D=−16 all odd
primes are units for D. If 5 divides D use the separate backwards row.
For r>max(ceil(√U),2(K+9)), the next length is
s=ceil((Kr+8)/floor(log₂(|C| A_min/(a r)))). The earlier geometric
argument gives error below 1/128 in replacing C^(r−1)H_r by
C^(r−1)H_s. The lengths contract by a fixed ratio below one. In
particular, over all nonterminal lengths r of a family,

    Σ r = O(R),     Σ r(1+log₂(U/r)) = O(RH),     JR=O(N/H).

For the finite exceptions use exact splitting. The shared valuation
and high-digit arguments of the Euler note need no change of sign
convention. In its identity for P_k the weight is D^i, which can be
negative.

## 4. The remaining coefficient costs

The loose O(L²H) per visit in the Euler note would reintroduce the
extra factor H for small primes. The following schedule avoids it.

**Small primes.** For p≤√r with p not dividing D, the needed low index
b within a block is fixed by A+ab≡0 mod p. Cache C^r modulo p^E and
initialize [D(−D)^b]^−1 there, E=floor(log_p U). As k=hp+b advances
by p, multiply this inverse by the fixed (−D)^(−p). There are at most
√N poly(L) initializations over all rows and blocks. The ordinary
updates use O(LH²) bit operations per visit, apart from the Horner
work already charged in §4 of the Euler note. Tabulate p^v up to E or
use zero for v≥E. For the high digit valuation use the stripped
recurrence even if the represented binomial vanishes modulo p^E.

The sum of the valuations stripped from the progression entries per
block and row is O(rH+√r L) for these primes, by summing r/p^v+1.
The high-row ratios likewise strip O(r/p+L) factors per prime.
Consequently O(JRH)=O(N) visits plus sublinear overhead suffice.
The polynomial tables and Horner evaluations cost
O(JR L²H)=O(NL²), as shown in the Euler note. The special 5 row costs
O(JR LH²) with a table of powers. Emit one coefficient per block and
prime, accumulating the visits as they occur.

**Larger primes.** For each nonterminal length r scan the prime list
above √r through U. For each block test b=(−A/a mod p)<r. Computing
the inverse of a needs no general inversion. Choose 0≤t<a with
1+t p divisible by a from p mod a, and use (1+t p)/a. Thus a negative
test costs O(LH), including a word division. There are O(L) row
lengths, O(J) starts per length and O(N/L) primes. All tests together
cost O(L · J · (N/L) · LH)=O(NL²). To perform them sequentially,
one may replay the prime list once per block per length.

For a positive test, all visits together number O(JR)=O(N/H).
Indeed p>√r>U^(1/4) for a nonterminal row, so each entry has at
most three such distinct factors. Even O(L²H) per visit fits O(NL²).
This pays for powers, the optional p² congruence test and unit
inversions. The exceptional **inflated** precision is handled by the
factorial transfer, not by word arithmetic. Its mass proof in §5 of
the Euler note gives O(N) bits of requests across all rows, including
the factorial losses. Constructing p^λ by geometric powering and
removing it by exact division cost O(M(b)) per b-bit inflated record.
Sort these records by row and index and return answers by block and
prime. Sequential merge sorting O(N) bits in O(L) levels fits the
bound. The integer transfer tree and accumulating remainder tree in
pieces of charged mass O(N/L) cost O(NL²) time with O(N) stored bits,
including the exact incoming prefix of **transfer matrices**.
This prefix contains binomial coefficients, not digits of π.

All auxiliary prime-fraction trees together have O(N) leaf bits by
the length sum above and the short-progression estimate. Their cost,
the recursive integer recoveries, and the terminal rows fit O(NL²)
with O(N) stored bits as in §§3–5 of the Euler note. Compute these
rows before sweeping the outer blocks.

## 5. Assembly without rebuilding common factors

Every block denominator is Q times a product of complete atoms.
Preserve zero coefficients and use integer pairs, without automatic
fraction reduction. A node for an interval of blocks stores its
normalized numerator, denominator, block count and the set of active
atom indices. The set can be a polynomial-in-L bit vector. If the
two children have values x/d and y/e and the right child covers b
blocks, form

    u = product of atom moduli present only on the left,
    v = product of atom moduli present only on the right,
    parent = (x v X^(bℓ) + y u)/(d v),     d v = e u.

This follows from the common Q and disjoint prime supports of atoms.
Build u,v from the stored moduli. There are O(J²) atoms, with O(N)
total modulus bits, so a sequential scan and balanced product trees
cost O(NLH) per merge. Even charging every one of the O(J) merges
this full amount gives O(NL²). The alignment power costs O(M(N)) by
geometric squaring and its exponent has magnitude O(N). Each integer
recovery in §3 also fits O(M(N)) once its two inputs are available.

Combine equal-length nodes on a binary-counter stack and fold the
remaining nodes from right to left. An interval of s terms has
O(s(1+log₂(U/s))+√U L) bits by the short-progression lcm bound,
including enlargements for p≤√U. The numerator adds O(s+L) bits
because the weights are geometric. Stack lengths decrease geometrically
and the additive √U L term occurs only O(H) times, giving O(N) live
bits. The constant number of families can be processed in turn.

## 6. Certificate and scope

Multiply the core by its outside signed powers at the last retained
index, reduce modulo one, and combine with the earlier word residues.
All final operands have O(N) bits. With f the combined exact fraction,
return j only if [f−2^−G,f+2^−G] lies strictly within the decimal cell
(j/10^w,(j+1)/10^w). Comparisons use integers.

Start at G=96. On failure jump to G=32(N+w+1), then double on any
further failures. The inequality μ(π)<8 used in the manuscript implies
a distance above 10^(−7n−8w) from any boundary for all sufficiently
large N, by applying the irrationality estimate with denominator
10^(n+w). Twice the error at the second pass is eventually below this
distance. Thus at most two passes suffice asymptotically. Irrationality
settles termination at the finitely many exceptions.

Adding the displayed costs gives the proposed O(N log² N) bound
with O(N) stored data plus primitive workspace. The argument concerns
a fixed number of fixed geometric families and a fixed output width.
It gives no sublinear-space claim, lower bound, proof of priority or
native performance prediction. See [exact tests](check_prime_atoms.py)
and [the end-to-end report](atom_extract_2026-12-14.json).

