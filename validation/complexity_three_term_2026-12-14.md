# Shorter coefficient batches for the three-term extractor

14 December 2026

This is a proposed algorithm and bit-cost derivation. It has not been
externally reviewed, implemented end to end, or formalized in Lean.
The timing tables for the native engines do not measure this construction.

Under the [manuscript's arithmetic model](../decimal_extraction_paper.tex)
the argument below gives a candidate **O(N log² N log log N)** time
bound with **O(N) stored bits plus arithmetic workspace** for a certified
fixed-width window. It transfers the order of the September Lucas draft
to the [three-term identity](../RESEARCH_STATUS.md#three-term-engine-1-december-2026).
It does not improve the order of that draft, establish O(N log² N), or
show a speed advantage over a prefix computation.

The changes from the September construction are useful for an implementation.

* For primes up to the square root of the Euler row length, a polynomial
  of degree below the required prime-power precision handles the low digit.
  The high digits take one shared pass.
* For larger primes, the entire factorial loss for exceptional prime powers
  fits in the query budget. Ordinary integer products suffice. No gcd
  reduction of matrix segments or inversion inside the tree is needed.
* Splitting the tree into consecutive pieces and carrying one exact prefix
  reduces the nominal outer block count from order L²/log L in the refined
  September draft to order L/log L, where L is the bit length of N.

## 1. Exact extraction target

Write n=N−1. The [native three-term source](../decimal_extract_three_term.cpp)
gives the seven series of the shifted identity

    10^n π = 10^n (16 atan(1/5) − 4 atan(1/41) + 8 atan(1/99)).

Each has terms

    σ (−1)^t 2^(n+c₂−b₂t) 5^(n+c₅−b₅t) / (A₀+a t),
    D = 2^b₂ 5^b₅ ∈ {25, 640000, 25000000}.

Here σ is a sign, A₀ is odd, a is 2 or 4, and the exponents' offsets
are fixed. Work on the seven series separately. While both exponents are
nonnegative, replace the signed numerator by its least residue modulo
the odd denominator. This throws away only integers. The first remaining
index is Θ(N) in each family. Keep terms through a point where the first
omitted absolute numerator is below 2^(−G−3), using the *whole* power
of 2 times the power of 5 for this comparison. The alternating tails
together are then smaller than 2^(−G). The exponents are monotone, so
binary search with exact integers suffices.

Use G=32(N+w+1) initially for a fixed output width w. As in the manuscript,
reduce the exact finite answer modulo one, call it f, and accept j only if
the interval [f−2^(−G), f+2^(−G)] is strictly inside the j-th decimal
cell of width 10^(−w). All these comparisons use integers. Double G
on failure. The published bound μ(π)<8 implies distance greater than
10^(−7n−8w) from every boundary for all sufficiently large N, so the
first attempt then succeeds. Irrationality gives termination for the
finite exceptions. This schedule is deliberately conservative.

On each pass take U at least the largest retained denominator plus 4ℓ,
where ℓ is the block length below. This covers the shared Euler rows
even for a final block shorter than the row length. Recompute U on a
retry. In the asymptotic pass U=Θ(N) with this choice and all remaining
denominators lie in [cN,U] for fixed c>0. No integer prefix of π is
formed. The earlier terms have already lost their integer parts.

## 2. Sizes, prime fractions and the outer pass

Take all logarithms to base 2, L=ceil(log(N+2)), H=ceil(log(L+2)),
J=max(64,ceil(L/H)) and ℓ=ceil(N/J). Split each family into O(J) consecutive
blocks of at most ℓ terms. For a block starting at denominator A with
t terms the exact normalized rational is

    S = Σ_{0≤k<t} (−D)^(t−1−k) / (A+a k).

Multiply back by the signed outside powers at the **last** index of
the block. No 5-adic inverse is required. Keep 5 in the denominator
support as an ordinary prime.

For any sum of integers u_k divided by odd d_k, take a power q_p of
each occurring prime p at least as large as its largest power dividing
any d_k. For v=v_p(d_k)>0 accumulate

    c_p = Σ (q_p / p^v) u_k (d_k / p^v)^(-1) mod q_p.

The sum differs from T=Σ c_p/q_p by an integer. Indeed after clearing
the product of the q_p, the difference vanishes modulo each q_p. The
formula only needs u_k modulo p^v. Use least nonnegative coefficients.

The manuscript's short-progression bound gives O(s(1+log(U/s))) bits
for the lcm of s consecutive denominators. Briefly, each odd prime
power visits at least floor(s/p^e) entries. After omitting one maximum
valuation, at least floor(s/p^e)−1 visits remain for p^e≤s. Hence the
lcm divides the product of the entries times the odd part of lcm(1,…,s)
divided by the odd part of s!. Chebyshev's estimate and Stirling give
the bound. Enlarging the powers for primes up to √U to
p^floor(log_p U) adds O(√U L) bits per block, harmless even over a
polynomial in L many blocks. For p>√U the power is p itself.

Use a sorted registry of these prime records per block. Process denominator
chunks of size at most ceil(N/L²), generating each numerator residue
only once. The manuscript's segmented sieve and sequential merges attach
it to the chunk's factor records, sort by prime and update the registry.
For powers up to √U the enlarged modulus is known immediately, so
later chunks never force rescaling. Use this same procedure with one
registry for the earlier word terms. There only the fractional part
of T is needed, so the missing integer needs no recovery.

Here and below multiplication costs M(b)=O(b log(b+2)), division costs
O(M(b)), and general modular inversion costs O(M(b) log(b+2)).
There are O(N) modular powers on O(L)-bit words, each costing O(L²H).
The O(NH) factor incidences follow by summing reciprocal primes, with
the higher prime powers adding O(N) and the chunk boundaries adding
at most √N times a polynomial in L. Sieve and sorting costs fit
O(NL²H). Each subsequent cofactor inversion costs O(LH²). The chunk
records use O(N) bits even with O(L) factors per denominator. Every
registry uses O(N) bits including metadata as its powers exceed √U,
and copying it for every chunk costs O(NL²) over O(L²) chunks.

A balanced rational tree with denominator leaf mass m and O(L) levels
costs O(mL²) using sequential levels. Zero coefficients may retain
their denominators. Numerator lengths include at most the logarithm of
the number of leaves in a subtree beyond its denominator length. The
word registry has O(N) mass. The outer block registries have aggregate
mass O(NH), giving O(NL²H) time. Section 6 describes how to consume
the outer blocks one by one.

## 3. Recovering the missing integers

Set C=D+1, K=ceil(log C), h₀=1 and

    h_j = ∏_{i=1}^j a i / [C(A+a i)],     H_r = Σ_{0≤j<r} h_j.

Integrating the geometric expansion of 1/(D+x^a) over [0,1] against
A x^(A−1) gives the infinite version of S as
(−1)^(t−1) D^t H_∞/(C A). The omitted finite-block tail has absolute
value at most 1/[D(A+a t)] ≤ 1/25.

For a family let A_min be the first core denominator. Use

    d = floor(log(C A_min / (a ℓ))),
    R = ceil((K ℓ + 8)/d) when d>K.

Eventually d=Θ(H), R≤ℓ and R=Θ(N/L). If d≤K or R>ℓ
on a finite input use ordinary exact rational splitting. Every h_j
for j≤ℓ is at most 2^(−d j), and subsequent ratios are below 1/C.
Replacing H_∞ by H_R contributes less than 1/128 after the outer
scaling. Thus rounding the scaled H_R minus T to the nearest integer
recovers S−T exactly.

To compute H_r define the integer polynomial

    E_r(x) = [C^r − (1−x)^r]/[D+x] = Σ_{k<r} e_k x^k.

The finite geometric sum for E_r and the same integral give

    F_r = C^(r−1) H_r = C^(r−1) − Σ_{1≤k<r} a k e_k/(A+a k).

Use the prime-fraction formula on F_r. For r>max(ceil(√U),2(K+9)),
approximate F_r by C^(r−1) H_s with

    d_r = floor(log(C A_min / (a r))),
    s = ceil((K r+8)/d_r).

Then d_r≥d≥K+1. Since s≤r−(r−8)/(K+1)+1, the ratio s/r is at
most ρ=1−1/(2(K+1))<1. Using r in place of ℓ in the tail bound gives
error below 1/128. Round after subtracting the exact prime fractions
to recover F_r, then divide by C^(r−1). At terminal lengths use ordinary
exact splitting of H_r. Use the same lengths for every block in a family.

This weaker geometric test avoids demanding halving at every row.
For D=25000000 one has K=25, and halving at large r would need d_r
above 50. The floor of 64 on J helps the weaker d≥K+1 test at
moderate N. It is a schedule choice, with no timing evidence here.

Writing r_j for the successive row lengths, geometric decay gives

    Σ r_j = O(R),
    Σ r_j (1+log(U/r_j)) = O(R H),
    J R = O(N/H).

For the second bound use r_j≤R ρ^j and monotonicity of
x(1+log(U/x)) in the relevant range. Thus all auxiliary prime fractions
for all blocks and rows have total denominator mass O(N). This includes
the negligible enlarged powers and denominators C^(r−1). Retain these
fractions to unwind the recursion. Each recovery uses a constant number
of rational operations and powers at the sizes of parent and child.
Even O(L) multiplications per power fits O(NL²) overall. Terminal
splitting over all blocks costs at most √N times a polynomial in L.

## 4. Small primes via polynomials in the high digit

The needed coefficients obey

    D e₀ = C^r−1,     D e_k+e_{k−1} = (−1)^(k+1) binom(r,k).
    P_k = Σ_{i=0}^k D^i binom(r,i),
    D (−D)^k e_k = C^r−P_k.                              (1)

The sign of D inside P_k is positive. For 5, which divides D, use
e_{r−1}=(−1)^(r+1) and the backwards recurrence instead. Generate
the binomial row by keeping its valuation and unit part, stripping
all powers of 5 before division. This fixed exceptional prime costs
O(rLH²) per row per block. Even repeating the row for each block costs
only O(J R L H²) overall. The odd denominators never require 2.

For an odd p≤√r with p not dividing D, set E=floor(log_p U) and work in

    (Z / p^E Z)[X] / (X^E).

Substitution X=hp is valid modulo p^E. For 0≤b<p form

    V_b(X) = D^b ∏_{i=1}^b (r+1−i−X)/(i+X),
    T_b(X) = Σ_{i=0}^b V_i(X).

The denominators have invertible constant terms. Put
W_h=D^(hp) binom(r,hp). The ordinary binomial ratio gives

    P_{hp+b} = P_{hp−1} + W_h T_b(hp) mod p^E,     P_{−1}=0.    (2)

Use T_{p−1} to advance the prefix between complete low rows. Each
block needs only T_b for b=(−A/a) mod p. Sort those requests by b,
emit the matching polynomials during one low-row scan and revisit
the block records in order at each h. Only indices below r contribute.
Carry a running prime-fraction coefficient modulo p^E in each block
record. Update it at each occurrence, emitting just one fraction per
block and prime after the scan. Do not retain all occurrences.

For the high row, write r=qp+r₀, i*=r₀+1 and form

    V*(X) = D^p ∏_{1≤i≤p, i≠i*}(r+1−i−X) / ∏_{1≤i<p}(i+X).

This is a unit at X=hp. The removed numerator and denominator are
p(q−h) and p(h+1), including when i*=p. Consequently

    W_{h+1} / W_h = V*(hp) (q−h)/(h+1),      0≤h<q.             (3)

Start with W₀=1. Maintain a valuation and a unit modulo p^E separately,
stripping powers of p from q−h and h+1. A zero represented residue
therefore loses no information for later steps. Equations (1)–(3)
provide all required e_k at the full local precision.

Here are the charges for this scan. Even quadratic polynomial operations
per low index cost O(rLH²) per common row, since
Σ_{p≤√r} p E²=O(r). To see this, bound p≤r^(1/4) by O(√r L²)
and use E=O(1) above that point as r>√U. One coefficient array needs
O(E L) bits. The block requests for one prime take O(J E L) bits.
Horner evaluation takes O(E) word multiplications. Chebyshev's bound
on dyadic prime ranges gives Σ_p 1/(p log p)=O(1), hence

    Σ_{p≤√r} (r/p+1) E = O(r L).

Including all O(J) block scans, total polynomial evaluation and record
movement cost O(J R L² H)=O(NL²). The O(J R H)=O(N) ordinary visits
can each afford O(L²H) for powers, inverses and stripping. This also
covers the shared high-row unit updates. Prime enumeration and the
initial ordering of O(J) requests per small prime have at most
√N times polynomial-in-L overhead beyond the stated sieve costs.

## 5. Large primes with unreduced factorials

For p>√r, request P_b modulo p once per block and occurring prime,
where b=(−A/a) mod p. Then b<r. The identity
(1+Dx)^r ≡ (1+Dx^p)^q (1+Dx)^r₀ modulo p gives

    P_{hp+b} ≡ C^r₀ P^(q)_{h−1} + D^h binom(q,h) P_b  (mod p).

Here P^(q) uses row q in place of r and P^(q)_{−1}=0. For b<p the
length-b prefix of row r reduces to that of row r₀, including the
case b>r₀. The high row is ordinary since q<p. This gives every
valuation-one occurrence. When r is an exact multiple of p the
formula still applies, and k=0 can simply have zero numerator in F_r.

If p² divides an entry, also request P_k at that actual k modulo p^v
where v=v_p(A+a k). There is at most one such index per block and
prime since p²>r. For *any* query (k,p,f) use the integer transfer

    [ D(r+1−i)   0   0 ]
    [ D(r+1−i)   i   0 ]
    [     0      0   i ]

at i=1,…,k, starting at (1,1,1). It returns
k! (D^k binom(r,k), P_k, 1). Request the entire vector modulo
p^(f+λ), with λ=floor(k/p)=v_p(k!) since k<p². Divide the last two
least residues by p^λ and invert the resulting third component modulo
p^f. This recovers P_k exactly modulo p^f. For the ordinary b queries
λ=0. Repeated query primes need no coprimality in a remainder tree.

**Why the extra precision fits.** The ordinary requests have bit mass
O(J r (1+log(U/r))) by the progression lcm bound. The exceptional
requests have the same bound for their target precisions. Their
additional factorial precision costs at most

    O(J r Σ_{√r<p≤√U} log(p)/p) = O(J r (1+log(U/r))).

Each dyadic interval contributes O(1) by Chebyshev's bound on the sum
of log p. Summing over r_j gives O(N) bits for *all* requests. Every
p>√r has Ω(L) bits, so constant-word metadata per request also fits.

To enumerate the requests, list primes in (√r,r] once, compute the
low class and test for the optional p² class for each block. Every
such prime occurs among the r indices including 0. Primes above r
are unique within a block and exceed √U. Emit them as residual
factors in a chunked segmented sieve of the progression. These scans
over O(JR) entries, and prime generation up to r once per level, fit
the sieve budget of Section 2. One pass per prime and block through
its consecutive h values costs at most O(L²H) per occurrence. The
total number is O(J R H) plus √N times a polynomial in L.
As for small primes, accumulate one coefficient per block and prime
while scanning h. The optional exceptional query supplies both the
position of the higher power and the maximum precision for that block.

**Sequential tree layout.** Sort requests by k within each row. Divide
the index range into consecutive pieces, charging O(L) bits per
integer transition and the inflated modulus length for every query.
Greedily fill a piece up to order N/L bits. Queries sharing an index
can stay together. Per block only O(1) primes exceeding √r divide a
given entry, and the inflated size of a single query is O(√r L).
The combined charge at any index is thus o(N/L). There are O(L)
pieces in total, including partial pieces, because Σ r_j L=O(N)
and the total query mass is O(N).

Carry the *exact* three-component prefix vector into each piece,
using O(rL)=O(N) bits. Reduce it once modulo the product of that
piece's query moduli. An ordinary balanced accumulating remainder tree
then propagates residues. A right child uses the integer transfer of
its left sibling. An index with many requests uses a balanced product
and remainder tree at the leaf. Advance the exact vector by the
piece's integer product. These two full-width operations per piece
cost O(NL²) in total. A piece of charged mass m has O(m) bits per
tree level and O(L) levels. All tree work and modulus construction
cost O(mL²) and the retained trees take O(mL)=O(N) bits. Returning
residues to block order fits by sorting the O(N)-bit record streams.

## 6. Assembly, result and limits

Construct the auxiliary corrections in Sections 3–5 first and store
the recovered H_R values for all blocks. Build the outer blocks from
Section 2 one at a time. Use exact lcm addition with a binary-counter
stack, as in the [Machin assembly analysis](weighted_machin_lcm_derivation_2026-10-24.md).
Keep the integer numerators and all prime-power metadata, with the
outside powers of 2 and 5 tracked separately. At a merge, align the
two outside powers at their respective minima and multiply the
numerators by the missing powers and denominator cofactors.

An interval of length s has stored length O(s(1+log(U/s))+√U L)
including the enlarged small primes, its normalized numerator and
metadata. The numerator adds only O(s+L) bits from the powers and
summands. A large prime shared by adjacent children divides their
index difference, so is at most s. Their common-factor product has
O(s+√U L) bits and is built by a balanced product tree. Across one
level this costs O(NL²), with a negligible polynomial number of
small-prime overheads. The other merges take O(NHL) per level if
powers use repeated squaring at geometrically increasing lengths.
There are O(H) levels, including the final low-to-high stack fold.
Stack lengths sum geometrically with the extra logarithmic size
factor, giving O(N) stored bits. A final short block can be kept out
of the stack until the last merge.

Only a fixed number of assembled fractions remain. Apply their outside
powers, combine with the word fraction, reduce modulo one and use the
certificate in Section 1. All final operands have O(N) bits.

The resulting candidate bound is O(NL²H) time and O(N) data plus
the manuscript's arithmetic workspace. The outer fraction trees,
small-modulus powering and sequential sorting still allow a factor H.
Replacing the outer registries by one global registry loses the
integers needed before applying the outside powers. This argument
does not remove that obstacle. The native block caps, simultaneous
storage of all outer blocks, binary splitting for each real correction
and per-term rounding at adaptive guards require separate analysis.

## 7. Small algebra check

The following Python 3.11 check printed `102 32244 8553` on 14 December
2026. It compares 102 exact Euler sums with the partial fractions,
32,244 low-polynomial prefix evaluations with direct binomial sums,
and 8,553 large-prime prefixes with both the digit formula and the
factorial-loss construction. It tests the formulas, including unit
updates through zeros, independently of the complexity accounting.
The check uses explicit lists and individual modular reductions for
small inputs. It does not test the proposed streaming implementation.

```python
from math import comb, factorial, isqrt
from itertools import accumulate
from fractions import Fraction as Q

def check_small(p, E, r, D, P):
    m = p**E
    def linear(v, a, b):
        return [(x*a + (v[i-1]*b if i else 0)) % m
                for i, x in enumerate(v)]
    def divide(v, i):
        u, out = pow(i, -1, m), []
        for x in v:
            out.append((x - (out[-1] if out else 0))*u % m)
        return out
    def eval_at(v, x):
        y = 0
        for a in reversed(v):
            y = (y*x+a) % m
        return y
    def strip(x):
        n = 0
        while x % p == 0:
            n, x = n+1, x//p
        return n, x

    q, b0 = divmod(r, p)
    V = star = [1]+[0]*(E-1)
    T = [V]
    for i in range(1,p+1):
        if i < p:
            V = divide(linear(V, D*(r+1-i), -D), i)
            T.append([(x+y) % m for x,y in zip(T[-1],V)])
            star = divide(star, i)
        star = linear(star, D, 0) if i == b0+1 else linear(star, D*(r+1-i), -D)

    prefix, unit, exponent = 0, 1, 0
    for h in range(q+1):
        w = unit*pow(p,exponent,m) % m
        for b in range(min(p,r-h*p)):
            assert (prefix+w*eval_at(T[b],h*p)) % m == P[h*p+b] % m
        if h < q:
            prefix = (prefix+w*eval_at(T[-1],h*p)) % m
            vn,n = strip(q-h)
            vd,d = strip(h+1)
            exponent += vn-vd
            unit = unit*eval_at(star,h*p)*n*pow(d,-1,m) % m
            assert exponent >= 0 and unit % p

def check_large(p, r, D, P):
    q, r0 = divmod(r,p)
    prefix = 0
    for h in range(q+1):
        w = D**h * comb(q,h)
        for b in range(min(p,r-h*p)):
            k = h*p+b
            assert (prefix*(1+D)**r0 + w*P[b]-P[k]) % p == 0
        prefix += w
    x,y,d = 1,1,1
    for k in range(r):
        if k:
            x = D*(r+1-k)*x
            y,d = x+k*y,k*d
        loss = p**(k//p)
        m = p**3
        u,v = (y % (m*loss))//loss, (d % (m*loss))//loss
        assert d == factorial(k) and u*pow(v,-1,m) % m == P[k] % m

small = large = rows = 0
for D in (25,640000,25000000):
    for r in (1,2,3,7,8,9,10,11,21,27,49,50,81,103,121,169,251):
        P = list(accumulate(D**k*comb(r,k) for k in range(r)))
        C = D+1
        e = [0]*r
        e[-1] = (-1)**(r+1)
        for k in range(r-1,0,-1):
            e[k-1] = (-1)**(k+1)*comb(r,k)-D*e[k]
        assert all(D*(-D)**k*e[k] == C**r-P[k] for k in range(r))
        for a,A in ((2,101),(4,175)):
            term = total = Q(1)
            for i in range(1,r):
                term *= Q(a*i,C*(A+a*i))
                total += term
            assert C**(r-1)*total == sum(Q(A*e[k],A+a*k) for k in range(r))
            rows += 1
        for p in (3,7,11,13,17,29):
            if p <= isqrt(r):
                for E in (1,2,4,7):
                    check_small(p,E,r,D,P)
                    small += r
            else:
                check_large(p,r,D,P)
                large += r
print(rows,small,large)
```
