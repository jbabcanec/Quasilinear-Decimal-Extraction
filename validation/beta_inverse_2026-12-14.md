# A real inverse-binomial series and a direct block table

14 December 2026 · Research draft

The [single Gaussian construction](beta_single_2026-12-14.md) can
be reduced to **one real recurrence**. Its first v terms represent
exactly the same finite approximation as the 2v-term triangle.
They avoid both the Gaussian low rows and the incomplete binomial
coefficients. For direct extraction, keep the sums in separate blocks
and reduce each block modulo its own denominator before combining any
results. No full normalized sum or preceding decimal digits are needed.

The series itself is a specialization of Euler's classical arctangent
series. Section 2 gives that independent derivation. I have not checked
the literature for this exact periodic coefficient table or the particular
block construction. There is no priority or measured speed claim.

## 1. From the triangle to one row

Put B=1+i, λ=B(B−1)=−1+i, and define the formal coefficient

    G_v = [x^(2v)] (−log(1−x)) (1−x)^v / (1−B x).

This is a device for deriving identities. The algorithm below never
evaluates G_v. Expanding the logarithm gives exactly the triangle sum
before its outside factors and imaginary projection. Since

    1−x−λx² = (1−B x)(1+(B−1)x),

the difference G_(v+1)−λG_v is a sum of just two coefficients of
(−log(1−x))(1−x)^v. For k>v those coefficients are

    H(k,v) = Σ_{j=0}^v (−1)^j binom(v,j)/(k−j)
           = (−1)^v ∫₀¹ t^(k−v−1)(1−t)^v dt
           = (−1)^v v! (k−v−1)! / k!.

Write T_v=H(2v+1,v)=(−1)^v/[(2v+1) binom(2v,v)]. Then
H(2v+2,v)=T_v/2 and

    G₀=0,    G_(v+1)=λG_v+(B−1/2)T_v,
    T₀=1,    T_(v+1)=−(v+1)T_v/[2(2v+3)].

These same identities give short formulas for the high-digit weights
in the single-family prime projection. Replace B by F=1±i throughout
G and λ. At c=2q+1 the two rational weights are L=T_q and R=G_q.
At c=2q they are L=−T_(q−1)/2 and R=(G_q−L)/F. Indeed L=H(c,q)
and R is the coefficient at c−1 of the generating function for G_q
with F in place of B. At c=2q use T_(q−1) directly, as a prime can
divide 2q+1 even when all the original denominators are units.

Now let e=ceil(v/2). The triangle's U_v is 2^e λ^(−v), so its
projected quantity is R_v=−4 Im(U_v G_v). Unrolling the recurrence
symbolically gives

    R_v / 2^e = Σ_{j=0}^{v−1} Re[(3+i) ((1+i)/2)^j]
                                  / [(2j+1) binom(2j,j)].

Here −1/λ=(1+i)/2 and (B−1/2)/λ=(1−3i)/4. Consequently

    C = (3, 1, −1, −2, −3, −1, 1, 2),
    D_j = 2^floor(j/2) (2j+1) binom(2j,j),      t_j = 1/D_j,
    R_v / 2^e = Σ_{0≤j<v} C[j mod 8] t_j.                       (1)

The factor t_j is positive. Consecutive terms use only

    t₀=1,    t_(j+1)/t_j = [(j+1)/2^(j mod 2)] / [2(2j+3)].     (2)

As an exact check on signs and indexing, the first four terms add to
3 + 1/6 − 1/60 − 2/280 = 22/7. The tail tends to zero, so the
corresponding infinite series equals π.

## 2. Relation to Euler's arctangent series

For z=(2+i)/5, (1+i z)/(1−i z)=(1+i)/2. The principal branch gives
8 Re atan(z)=π. Expanding the integral of z/(1+z² u²) on [0,1]
in powers of z²(1−u²)/(1+z²) gives Euler's series

    atan(z) = z/(1+z²) Σ_{j≥0} [4z²/(1+z²)]^j
                                  / [(2j+1) binom(2j,j)].

Indeed the integral of (1−u²)^j is 4^j/[(2j+1) binom(2j,j)].
The expansion converges absolutely at this z. Substituting
8z/(1+z²)=3+i and 4z²/(1+z²)=(1+i)/2 gives (1) in the limit.
The finite identification with the triangle used the recurrence above.

## 3. Direct table construction

For position N=n+1 choose v and put e=ceil(v/2). A table with this
fixed v can serve many shifts n≥e, subject to the tail test below.
Use, for example, consecutive blocks of length at most ceil(v/16),
shortening the final one. For very small v ensure there are at least
two blocks whenever v≥2. A single term is trivial. A contiguous block
[i,j) uses an inclusive denominator interval with one extra endpoint,

    M = lcm(D_i,…,D_j),
    P = M/D_j,          Q = M/D_i,
    T = Σ_{k=i}^{j−1} C[k mod 8] (M/D_k).

P,Q,T are integers. Section 4 explains how to produce them without
materializing the D_k inside a block. Start with D₀=1. At each block
boundary do the following.

1. Form M=D_i Q and the next endpoint D_j=M/P by exact division.
2. Set g=gcd(M,2^e), a power of two found from the trailing zero bits.
3. Store only the pair

       d=M/g,    u=[(T mod d) · (2^e/g mod d)] mod d.

   A denominator of one contributes zero.
4. Discard T, M, P, Q and D_i. Pass only D_j to the next block.

For a requested n≥e let M_n=2^(n−e)5^n. Evaluate each stored pair
separately by

    y = [(M_n mod d) u] mod d.

The fraction y/d represents exactly the contribution of that block
of (1) multiplied by 10^n, modulo the integers. Accumulate a directed
floor of this fraction at the requested guard precision. **Never join
the unscaled block sums.** In particular, no root for [0,v) is built
and no division selecting a digit window from a prefix is performed.
The endpoint D_j is a factorial expression independent of the signed
sum, so carrying it forward restores none of the discarded integers.

For a single shift, one can dispense with the stored pairs and use
[(10^n mod M)(T mod M)] mod M at each block instead. This works even
if n<e. A rejected table query can use a separately built longer direct
sum in this mode.

The pair table replaces a list of individual prime residues by a bounded
number of block residues. Each modulus has O(v) bits by the valuation
formula below and the bound on log lcm(1,…,2v+1). Thus with a fixed
number of blocks the table occupies O(v) bits. For n=O(v), guard G=O(v),
and M(b)=O(b log(b+2)) multiplication and division, one query costs
O(M(v)) bit operations. To attain this, build the integer multiplier
by geometric squaring, then reduce it separately at each block. This
cost excludes table construction. The same input data need not be
regenerated for another admissible n.

## 4. Building a block by local cancellation

At a leaf [i,i+1), reduce the small numerator and denominator of
(2) to coprime P,Q. Set T=C[i mod 8] Q. At an interior split b
denote the left and right child triples by subscripts l and r. Put

    g = gcd(P_l,Q_r),      x=P_l/g,      y=Q_r/g,
    P=x P_r,      Q=Q_l y,      T=T_l y + x T_r.                (3)

The common endpoint D_b divides both child moduli and
g=gcd(M_l,M_r)/D_b. Hence y=M/M_l and x=M/M_r, proving (3).
A direct gcd is correct. The next argument gives an alternative
depending only on the segment endpoints and small prime powers.

For odd p the factorial valuation formula gives

    v_p(D_k) = Σ_{q=p^h, h≥1} [ k mod q ≥ (q−1)/2 ].           (4)

The summand is floor((2k+1)/q)−2 floor(k/q). For each interval,
the maximum of (4) equals the sum of the individual indicator maxima.
To see this, choose the largest q whose indicator changes somewhere
in the interval. At a change the endpoint on the high side has
residue (q−1)/2 or q−1. All the lower powers then have high indicators
as well. The higher indicators are constant. If nothing changes the
claim is immediate.

For a fixed p write r=b mod q. Only powers with a **low** indicator
at b can contribute to g. In either child, among these low-at-b powers,
those reaching a high indicator form an initial segment in order of
exponent. Indeed reaching a high indicator from b requires a change,
which also witnesses a high indicator for every smaller power. Thus
taking the smaller of the two excess valuations over v_p(D_b) counts
exactly the powers that reach a high indicator on **both** sides.
The odd part of g therefore gets one factor p for each q satisfying

    r < (q−1)/2,     b−i ≥ r+1,      j−b ≥ (q−1)/2 − r.         (5)

The left and right distances in (5) are to the nearest high entries
in the two directions. Their sum is (q+1)/2, proving q≤2(j−i)−1.
No large primes outside this local range have to be tested.

For p=2 put f(k)=floor(k/2)+popcount(k), since
v₂(binom(2k,k))=popcount(k). Store the maximum f at each leaf's two
endpoints and take maxima at merges. The exponent of two in g is the
smaller of the children's stored maxima minus f(b). This handles
binary carries even where f decreases.

For width s=j−i the odd common product in (5) divides
lcm(1,…,2s−1). Balanced multiplication of these small prime powers
costs O(s log²(s+2)). For a balanced tree there is also a shared part.
Whenever q≤min(b−i,j−b), both children reach a high entry and the
only remaining test is whether the center is low. One prime list
through twice the largest block length suffices.

## 5. Operand sizes and limitations

The odd part of Q divides lcm(2i+3,2i+5,…,2j+1). In fact every power
contributing one extra factor beyond v_p(D_i) must turn on at some
k in (i,j], where q divides 2k+1. The corresponding odd part of P
divides lcm(i+1,…,j) by turning off at a multiple of q. The binary
parts add O(s+log(v+2)) bits. Finally |T|≤4Q by (2) and |C|≤3.
The short-progression estimate in the manuscript therefore bounds
each component by O(s(1+log(v/s))+log(v+2)) bits.

For L=ceil(log₂(v+2)) these bounds allow O(vL³) total bit operations
for balanced splitting. At dyadic depth h the aggregate operand length
is O(v(1+h)+2^h L), and multiplication costs O(L) per operand bit.
The common products above fit this bound. For example, testing all
powers up to 2s−1 uses O(s) word tests at a node, or O(vL) tests over
the tree, and even O(L log L) per word division fits. Prime generation
fits by the segmented sieve of the [log-squared note](log_squared_extraction_2026-12-14.md).
Depth-first evaluation uses O(v) stored bits plus arithmetic workspace
by the geometric sum of the active interval sizes.

The direct table removes binomial-prefix queries, Gaussian arithmetic
and large gcds. The displayed construction bound is **weaker** than
the separate candidate log-squared bound. Fewer operations of one kind
do not guarantee a faster executable. These derivations offer a native
implementation path with an explicit memory and correctness argument.

## 6. Tail and certification

The even and odd ratios in (2) are below 1/4 and 1/8 respectively.
Thus t_v≤2^(−floor(5v/2)). The absolute tail after multiplying by
10^n is bounded by

    E(n,v)=4·10^n / 2^floor(5v/2).

For a table one may use the earlier range ceil(v/2)≤n≤floor(2v/3)
and check E exactly. For an individual window with guard G, a sufficient
even v is

    v = 2 ceil((3322 n + 1000 (G+4))/5000).

This uses 10^1000<2^3322 and gives E≤2^(−G−2). With m block residues
let A be the sum of their floors at scale 2^G, reduced modulo 2^G.
The true shifted value, up to an integer, differs from A/2^G by at most

    (m + ceil(2^G E)) / 2^G.

Return a window only when the closed interval at this radius lies
strictly in one decimal cell. Rejection requires another direct pass
with a tighter tail or greater precision as applicable. In particular,
raising G alone cannot remove the analytic error for fixed v.

## 7. Small checks

On 14 December 2026 an independent Python arithmetic check compared
300 random local intervals with explicit factorial denominators and
exact local rational sums. It compared (5) and the binary correction
with direct gcds at 200,137 merges across the tests. The direct one-shot
pass with G=96 matched all 24 windows in the
[archived independent report](atom_extract_2026-12-14.json), through
position 100,000. A separate table at v=4096 with sixteen blocks
gave the same windows as fresh direct passes at shifts n=2048, 2100,
2345, 2600 and 2730. These tests check identities and window arithmetic.
They are not implementation timings.
