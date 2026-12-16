# Reusing prime fractions across geometric blocks

14 December 2026

This note analyzes the outer rational trees and the early word terms
of a proposed decimal-window algorithm. The central observation is
that many primes visit the same sequence of blocks. Their weighted
fractions can be combined **once**, before advancing them as a group.
This removes a factor of log log N from the upper bound for building
the outer rational trees. It is an arithmetic construction, with no
timing claim. The real correction, final assembly and stopping test
are separate stages.

## Setting and claim

Use the [paper's bit model](../decimal_extraction_paper.tex), with
M(b)=O(b log(b+2)) for multiplication and division, and
O(M(b) log(b+2)) for general modular inversion. Set

    L = ceil(log₂(N+2)),      H = ceil(log₂(L+2)),
    J = max(64,ceil(L/H)),    ℓ = ceil(N/J).

Assume a sequential list of primes up to U=Θ(N) is available. The cost
of reading this list is included below. Its initial generation is a
separate sieve cost. There are a fixed number of families. For one of
them set

    d_k = A+a k,      X = −D = ε 2^b₂ 5^b₅,     ε ∈ {1,−1}.

The first denominator A is positive and odd, a≥2 is a fixed power of two,
and b₂,b₅ are fixed nonnegative integers. Examples are D=25, 640000 and
25000000 for the three-term formula, and D=−16 for the positive BBP
series. Assume |X|>1. Index k starts at zero in the region being treated.

For the core take B=O(J) **full** blocks. Extend the finite truncation
to the end of the last block by including the actual additional terms
and use U large enough for them. This preserves the usual decreasing
geometric bound on the absolute tail. Write

    e_j = (j+1)ℓ−1,
    S_j = Σ_{jℓ≤k≤e_j} X^(e_j−k) / d_k,      0≤j<B.

All d_k are at most U. The claim is that a sequential algorithm can
produce a rational T_j congruent to S_j modulo the integers, in block
order, in **O(NL²) bit operations and O(N) stored bits** plus arithmetic
workspace. Given an approximation R_j with |R_j−S_j|<1/2, recover

    S_j = T_j + round(R_j−T_j).

This recovery takes place before applying the
outside power of each block. Combining all the shifted prime fractions
first and discarding a single integer would not justify that step.

The analysis is asymptotic. We need ℓ>√U, ℓ>5 and floor(U/ℓ)<ℓ,
which hold eventually. Direct exact summation handles finite exceptions.

## 1. Prime fractions and the small primes

For each odd prime p use q_p=p^floor(log_p U). If u_k are integer
weights, then

    c_p = Σ_{p|d_k} (q_p / p^v) u_k (d_k / p^v)^(-1) mod q_p,
    v = v_p(d_k).

The sum of c_p/q_p over occurring primes equals the sum of u_k/d_k
modulo the integers. To see this, multiply the difference by the
product of the q_p. Its residue modulo each q_p vanishes, hence the
product divides the cleared difference. The same calculation allows
an extra prime with zero coefficient. It does not require the weights
to be units.

Keep every odd p≤ℓ in **every** core block, including zero coefficients.
Each such prime occurs since a is invertible modulo p. The shared
denominator Q=∏_{p≤ℓ, p odd} q_p has O(ℓ) bits. The first powers
contribute O(ℓ) by Chebyshev's estimate, and the higher powers add
O(√U L)=o(ℓ). Also q_p>√U, so the O(L)-bit metadata per leaf is
covered by the denominator length.

For each block and p, solve A+a k≡0 modulo p and start at its largest
k in the block. Walk **downwards** in steps of p. Initialize
u_k=X^(e_j−k) modulo q_p and multiply by X^p modulo q_p at each step.
Compute the single c_p by this scan. The recurrence also works for
p dividing X, since it never inverts X. Only the current coefficient
and working words need to be live during the scan. Combine these
fractions using a balanced rational tree, retaining the denominator Q.

There are O(B π(ℓ))=O(N/L) initializations. Each can afford a bounded
number of powers and O(L) word multiplications, at cost O(L²H). Across
all blocks, the total number of visits and divisions stripping p is
O(NH). Indeed each p^v occurs at most Bℓ/p^v+1 times in the whole
progression. The sum of reciprocal primes is O(H), higher reciprocal
powers sum to O(1), and the number of prime powers up to U is O(U).
A word multiplication or division costs O(LH) and a word inversion
costs O(LH²). Thus the scans cost

    O(NLH + NLH³) = O(NL²).

The small-prime rational trees take O(ℓL²) per block and O(NL²)
overall. At each of O(L) levels their total operand length is O(ℓ)
and each bit is charged O(L) for multiplication. The extra numerator
bits for summing bounded fractions fit this estimate, since each leaf
denominator already has Ω(L) bits. Keep only sequential adjacent levels.

## 2. Partitioning primes above ℓ

Every p>ℓ has p²>U. A term it divides can be written d_k=p c with
1≤c≤F=floor(U/ℓ)=O(J). No d_k contains two primes above ℓ. Call the
primes in one of the following classes an *atom*. Partition (ℓ,U] by

1. the residue of p modulo a,
2. the integer floor(p/ℓ), and
3. all integer breakpoints

       ceil((A+a jℓ)/c),   0≤j≤B,  1≤c≤F.

Use intervals closed on the left and open on the right. Item 3 has
O(J²) breakpoints, and item 2 adds O(J). The residue condition creates
only a fixed number of streams. Building and ordering all endpoints
costs a polynomial in L. Scan the prime list in increasing order,
splitting each interval by residue using a fixed number of streams.
Discard empty classes and those with no occurrence.

Within an atom, admissible c satisfy c≡A p^(-1) modulo a and
A≤pc<A+a Bℓ. Thus every member has exactly the same cofactor list

    c_h = c₀ + a h,      0≤h<m.

Each c_h visits the same block j_h for all primes in the atom, because
A+a jℓ≤p c_h<A+a(j+1)ℓ is constant in truth value between breakpoints.
The actual index k_h(p)=(p c_h−A)/a can vary with p. Consecutive
indices differ by p. Hence the j_h increase strictly and

    j_{h+1}−j_h ∈ {floor(p/ℓ), floor(p/ℓ)+1}.

These two possible gaps are shared by the atom. A representative prime
suffices to construct the entire visit schedule in O(J) word operations.
All schedules together need only a polynomial in L many bits.

## 3. One rational tree per atom

Let P be the product of the primes in an atom. Define

    W_h(p) = X^(e_{j_h}−k_h(p)) mod p,
    Y₀ = Σ_{p|P} (P/p) W₀(p) mod P.

A balanced tree summing W₀(p)/p gives P and Y₀ after reducing its
numerator. For every next visit update

    Δ_h = (j_{h+1}−j_h)ℓ−1,
    Y_{h+1} = Y_h X^Δ_h mod P.                                (1)

The invariant is

    Y_h ≡ (P/p) W_h(p) mod p       for every p|P.              (2)

It holds at the first visit by construction. To advance, the old
exponent plus Δ_h equals the new exponent plus p−1. Since p>5 and
X has no prime factors besides 2 and 5, Fermat's congruence proves
(2) at the next visit. This proof includes negative X. At most two
values of X^Δ_h modulo P need to be precomputed for the entire atom.

The contribution to block j_h is y_h/P, where

    s = −Y_h (P mod c_h)^(-1) mod c_h,
    y_h = (Y_h+sP)/c_h,                                       (3)

using s=0 for c_h=1. Indeed c_h≤F<ℓ<p for every p|P. The division
is exact and 0≤y_h<P. By (2), reducing y_h modulo p gives
(P/p) W_h(p) c_h^(-1) modulo p. These are precisely the cleared
prime fractions for d_{k_h(p)}=p c_h. Thus y_h/P represents their
sum modulo the integers. The other prime factors of c_h have already
been handled in Section 1. Keep Y_h separate from y_h because the
next cofactor changes.

Formula (3) uses one reduction of P by a small word, one inversion
modulo that word, a multiplication and an exact division. It avoids
general inversion modulo a large product. With b=bits(P)≥Ω(L), the
cost per visit including (1) is O(M(b)+LH²)=O(bL).

For a small example take d_k=1+2k, X=−25, ℓ=21, B=4 and U=167.
The primes 29 and 31 form one atom with P=899. Their first indices,
14 and 15, both lie in block 0. Adding the respective primes moves
them to 43 and 46 in block 2, then to 72 and 77 in block 3.

| Block j_h | Cofactor c_h | Update exponent Δ from previous visit | Y_h | s | Fraction emitted |
|---:|---:|---:|---:|---:|---:|
| 0 | 1 | — | 72 | 0 | 72/899 |
| 2 | 3 | 41 | 105 | 0 | 35/899 |
| 3 | 5 | 20 | 184 | 4 | 756/899 |

The last update starts from 105. Its output numerator is
(184+4·899)/5=756. Each emitted fraction still needs the other
prime contributions and the integer correction for its own block.

## 4. Total cost and streaming order

Across all atoms Σ bits(P)=O(N) by Chebyshev's estimate since the
prime sets are disjoint. There are O(N/L) individual initial powers
W₀(p), at cost O(NLH). The initial rational trees cost O(NL²). The
two modular powers per atom use exponents with O(L) bits, giving
O(Σ M(bits(P)) L)=O(NL²). Store P, the current Y_h, the two powers
and a visit pointer per atom.

Sweep this list in order once for each block, updating and emitting
only atoms due at this block. Copying the full list costs O(BN)=O(NL)
bits of traffic. This coarse bound also suffices for (1)–(3), since
each atom has at most one visit per block. More sharply, the active
atom products in a block divide the progression's lcm, since each
active prime divides an entry and primes are disjoint. The short
progression bound gives total active mass O(ℓ(1+log(U/ℓ)))=O(ℓH).
Thus the arithmetic for all updates and cofactor conversions costs
O(NLH).

Combine the active fractions and the small-prime result by an ordinary
balanced rational tree. There are only O(J²) atom leaves, so its height
is O(H). Across all blocks these trees cost

    O(B ℓ H · L · H) = O(NLH²) = O(NL²).

Together with Sections 1–3 this proves the stated bound. Consume
each T_j before moving to the next block. The active tree, small-prime
tree and all atom state fit in O(N) bits plus arithmetic workspace.
In the unreduced output the denominator is exactly Q times the
products of the active atoms. The full-block condition and retention
of zero coefficients make this support independent of coefficient
cancellation.

## 5. Earlier terms with nonnegative exponents

In the early region the actual integer weight has the form

    u_t = σ ε^t 2^(x−b₂t) 5^(y−b₅t),

where σ is a fixed sign and both exponents are nonnegative. Use one
prime scan through U for the whole early region of each family.
At each odd p initialize at the largest admissible index and traverse
downward with u_{t−p}=u_t X^p modulo q_p. This step includes p=5.
Accumulate one prime fraction as in Section 1, with zero coefficient
if no denominator is divisible by p. There are O(N/L) initializations
and O(NH) visits and stripping divisions. The q_p have total bit length
O(N), so the single rational tree costs O(NL²) with O(N) stored bits.

Only the fraction modulo one of this early sum is required. One can
therefore reduce the result immediately, with no real correction and
no computation of the lost integer prefix. This scan uses exact prime
fractions, avoiding a separate high-precision rounding of every term.
