# Splitting the decimal multiplier into radix chunks

14 December 2026 · Research draft

This is a direct window construction from scratch. It uses the Gaussian
logarithm of the [single-family method](beta_single_2026-12-14.md).
Writing the **known decimal multiplier** in a power-of-two radix changes
one long binomial row into a single short row shared across many intervals.
All multipliers outside the intervals are integers. This eliminates the
need to recover an integer carry for each rational interval.

The projection identity and tail estimate below are elementary. The
proposed batched implementation has a candidate O(N log² N) cost for
one attempt at logarithmic guard precision, conditional on the arithmetic
and tree bounds in the linked project drafts. It matches the order of the
earlier log-squared proposal. There is no smaller exponent, external
review or priority claim here. The [Python check](radix_lift.py)
evaluates the identity directly with small instances. The separate
[C++ experiment](../decimal_extract_radix.hpp) uses the affine recurrence
in Section 6. Its [timings](cold_extraction_2026-12-14.md) do not measure
the proposed prime batching.

## 1. Choosing the lift

Let n=N−1 and B=1+i. Since 1−1/B=(1+i)/2, the principal logarithm
or a direct real integral gives

    π = −4 Im ∫₀¹ dx/(B−x).

Assume a fixed window width w and guard G=O(log N). Set

    L = ceil(log₂(N+2)),    H = ceil(log₂(L+2)),    J = max(64,ceil(L/H)),
    m = 8 floor(n/8),
    s = 8 ceil(max(ceil(N/J), 2(G+L+8))/8),
    d = floor(log₂(m/s)),   r = 4 ceil(s/(4d)).

For sufficiently large N, m≥2s, d≥1, and 1≤r≤s since s is a
multiple of eight. In particular

    s=Θ(NH/L),     d=Θ(H),     r=Θ(N/L),     Jr=O(N/H).

The small-input padding used in the check is described in Section 5.
The choices of m,s,r ensure that B^m=2^(m/2), B^s=2^(s/2) and
(1−B)^r=1. Write

    z = 2^(s/2),    W = 2^(n−m/2) 5^n = Σ_{j=0}^{K−1} V_j z^j,
    0≤V_j<z,        a_j=m+js,           K=O(N/s)=O(J).

These digits are disjoint bit ranges of W, which is computed from
the requested position alone. They contain no input digits of π.
The polynomial

    P(x) = x^m (1−x)^r Σ_{j=0}^{K−1} V_j x^(js)

satisfies P(B)=10^n exactly. If

    S = ∫₀¹ [P(B)−P(x)]/(B−x) dx,

then, using |B−x|≥1 on [0,1],

    |10^n π + 4 Im S|
        ≤ 4 K z max_{0≤x≤1} x^m (1−x)^r
        = 4 K z m^m r^r / (m+r)^(m+r)
        ≤ 4 K z (r/m)^r
        ≤ 4 K 2^(−s/2) = E.                                    (1)

The last inequality follows from r≤s, m≥2^d s and dr≥s.
In particular E<2^(−G) for sufficiently large N. The algorithm
can check this from K,s,G directly.

## 2. The finite projection

Use the geometric fractions and the low binomial row

    F(m) = Σ_{k=1}^m B^(m−k)/k,
    H_j  = Σ_{k=1}^s B^(s−k)/(a_(j−1)+k),             1≤j<K,
    W_h  = [x^h] (1−x)^r/(1−B x),
    L_j  = Σ_{k=1}^r W_(r−k)/(a_j+k),                 0≤j<K.

The use of W_h for a coefficient is distinct from the integer W.
Then

    S = W F(m) + Σ_{j=1}^{K−1} floor(W/z^j) H_j
               + Σ_{j=0}^{K−1} V_j L_j.                          (2)

To prove this, a monomial x^u in P contributes B^(u−t)/t at each
1≤t≤u by polynomial division and integration. In the j-th summand
V_j x^a_j (1−x)^r, the coefficient of 1/t for t≤a_j is
V_j B^(a_j−t)(1−B)^r = V_j B^(a_j−t). At t=a_j+k, 1≤k≤r,
the coefficient is

    V_j Σ_{h=k}^r (−1)^h binom(r,h) B^(h−k) = V_j W_(r−k),

by reversing h and using even r. No larger t contributes. Summing
the complete contributions for t≤m gives W F(m). On the next interval
t=a_(j−1)+k, 1≤k≤s, the sum from chunks j through K−1 has coefficient
B^(s−k) Σ_{u≥j} V_u z^(u−j). This proves (2), including the overlap
between a short row and the next geometric interval.

In particular one may evaluate each fraction in (2) **modulo Gaussian
integers**, then apply its outside multiplier and project by −4 Im.
If a rational with imaginary numerator y and positive denominator q
has outside multiplier c, the projected contribution is represented by

    ((−4 c y) mod q)/q.

There is no division by a large outside power after discarding integers.
One can consume each interval immediately and never construct S itself,
10^n π or a table of earlier decimal digits.

## 3. Candidate batched arithmetic

We use the [log-squared draft](log_squared_extraction_2026-12-14.md)
for the bit model, prime stream, short progression estimates and
sequential tree layout. U=m+(K−1)s+r=Θ(N) bounds the denominators.
Complex arithmetic modulo a positive integer uses pairs of residues
and a constant number of ordinary operations. No field assumption on
the entire Gaussian ring is needed.

### Geometric intervals

For F(m) make one ordinary prime-fraction pass for the whole interval,
as in [the prime-atom note](prime_atoms_2026-12-14.md), Section 5.
Walk occurrences of p in descending denominator order so the weight
advances by B^p. Include 2. A valuation v requires only the inverse
of the odd or prime-to-p cofactor after stripping p^v. No inversion of
B is needed here. Sum the two component fractions with a common
denominator and apply W only to their result. This distinction avoids
reducing an O(N)-bit multiplier independently at each small prime.

For the K−1 intervals of length s, use the same small-prime construction
at p≤s. For larger primes use the partition of the prime-atom note,
with progression step one, and split further by p modulo four. This
adds only a constant number of classes. Eventually s>√U. If the
current and next occurrence are h intervals apart, the new exponent
of B differs from the old one by hs−p. The correct common update
modulo the product Q of the primes in the class is

    Y ← Y B^(hs) F^(−1) mod Q,     F=1+i  or  1−i.

Indeed B^p≡1+i^p modulo p for each member. The inverse of F is its
conjugate times the inverse of 2, which exists since Q is odd. There
are still at most two h values per class. For each visit divide the
output by the common cofactor modulo Q separately on the real and
imaginary components, keeping the state before that division for
the next visit. The product and sweep costs remain O(NL²) and the
live data O(N). The progression estimates also apply to unit step
because every prime power visits a single residue class.

### One short binomial row

All L_j use the same r. For index h the required denominator is
a_j+r−h. At an occurrence of p^v it suffices to obtain W_h modulo
p^v. The [Euler coefficient note](complexity_three_term_2026-12-14.md),
Sections 4–5, supplies the following machinery with the weight changed.

* At 2 generate the row directly by
  W_h=B W_(h−1)+(−1)^h binom(r,h), W_(−1)=0. Keep the valuation and
  unit of the binomial separately, stripping powers of two before each
  division. Even one O(L²H) charge per coefficient per interval costs
  O(Jr L²H)=O(NL²).
* At odd p let Z=−1/B modulo the relevant power. This inverse exists
  since B has norm two. Then W_h=B^h P_h where
  P_h=Σ_{b≤h} binom(r,b) Z^b. For p≤√r use the low polynomials and
  high-digit unit recurrence of the Euler note with Z in place of
  its binomial weight. In each interval the indices form one class
  modulo p, so successive B^h values are advanced by the same B^p.
  The two-component ring only needs inverses of ordinary units and B.
  As there, O(J r L) Horner word products cost O(J r L²H)=O(NL²).
  The O(JrH) other visits have O(LH²) updates. Initialization at these
  primes adds only √N times a polynomial in L.
* For p>√r write r=q p+r₀ and h=u p+b. At valuation one the required
  prefix satisfies

      P_h ≡ (1+Z)^r₀ Σ_{j<u} binom(q,j) (Z^p)^j
              + binom(q,u) (Z^p)^u P_b   modulo p.

  This follows by grouping the coefficients of
  (1+Zx)^r≡(1+Z^p x^p)^q (1+Zx)^r₀. The conjugation in Z^p matters.
  There is only one low b per interval and prime. A second request
  at the actual h and precision p^v handles the unique possible
  occurrence divisible by p².

For these larger requests use the integral transfer for
i! ((−1)^i binom(r,i), W_i, 1), starting with (1,1,1). The matrix
for step i is

    [ i−1−r      0     0 ]
    [ i−1−r     i B    0 ]
    [    0       0     i ].

To obtain W_h modulo p^v request modulus p^(v+floor(h/p)). Because
h<p² this includes exactly the loss in h!. Divide the second and
third component residues by p^floor(h/p), then invert the stripped
third component. For the low requests h=b<p the loss is zero.

The total target mass is O(Jr(1+log(U/r)))=O(N) by the progression
lcm estimate. The extra factorial bits are bounded by

    O(J r Σ_{√r<p≤√U} log(p)/p) = O(Jr(1+log(U/r))) = O(N).

The integer value tree has O(rL)=O(N) bits of raw input. Use the
horizontal pieces of the Euler note, each with O(N/L) combined input
and query bits. Their exact incoming prefix vectors cost O(M(N)) per
piece and there are O(L) pieces. This gives O(NL²) work and O(N)
stored bits plus arithmetic workspace. The O(J π(U)) prime tests
and O(Jr) visits at p>√r also fit, even allowing O(L²H) per visit.
Indeed each denominator has at most a constant number of factors
above √r since log r=Θ(L). Emit only one coefficient per interval
and prime. Their rational trees have O(N) total leaf mass.

Finally the multiplier W is generated once by geometric powering.
The V_j and upper quotients are obtained by bit slicing or shifting.
There are O(J) multiplications and reductions on at most O(N)-bit
operands, hence O(J M(N))=O(NL²). No recursive integer recovery
is required. This accounts for one direct attempt and assumes the
costed sequential algorithms, not Python's large-integer internals.

## 4. Certificate and rejection

Let A be the sum of the dyadic floors of the individually reduced
contributions at scale 2^G, taken modulo 2^G. With t such floors the
error, up to an integer, is bounded by

    [t + ceil(2^G E)] / 2^G.

Accept only if the closed interval about A/2^G with that radius is
strictly inside a single cell of width 10^(−w). The small tail (1)
does not guarantee distance from a cell boundary. The check reports
failure on an ambiguous case. A complete extractor could fall back to
the earlier direct log-squared construction with its separate guard
argument. No all-position claim is made for the stand-alone lift.

## 5. Small checks

Run `python -B validation/radix_lift.py --check 1000`. On 14 December
2026 this checked 55,440 complex coefficients by direct synthetic
division, four values of P(B) and four rational tail inequalities. All
23 windows through position 10,000 in the
[archived direct-window report](atom_extract_2026-12-14.json) agreed.
Position 1000 returned `938095257201` at guard 96 and was rejected
as ambiguous at guard 8.

For small inputs the check uses n=max(N−1,512,8(G+4)) and recomputes
the schedule at that lift. It multiplies every individual denominator
by 10^(n−N+1) **before** modular reduction and divides the tail bound
by the same factor. The check uses exact binomial and geometric
coefficients and rounds each summand individually. It exercises (1),
(2) and the certificate, with no performance claim for the proposed
batched implementation.

## 6. A native affine recurrence

Let b=s/2, W_i=floor(W/2^(bi)), and take imaginary parts throughout.
On a range of geometric rows i in [l,h), represent their sum by

    Σ W_i Im H_i = (W_(h−1) T + U) / D.

At a leaf T/D = Im H_i and U=0. Split at j. Let c_l=D_r/g,
c_r=D_l/g where g=gcd(D_l,D_r), e=b(h−j), and v be the e bits
of W starting at offset b(j−1). Since W_(j−1)=2^e W_(h−1)+v,
the exact parent is

    T = 2^e T_l c_l + T_r c_r
    U = (U_l + v T_l) c_l + U_r c_r
    D = D_l c_l.

This reads a short slice at each internal node. Only the roots need
the long upper quotient. Grouping four adjacent terms gives the
geometric numerator row 2,2,1,0 times a power of −4. Cancelling
the second factor 2 leaves the same three odd progressions used
in the arctangent code. All projections take place before the
final window certificate.

The native schedule chooses m as in Section 1 after padding to
max(N−1,1024,8(G+12)). The ordinary bit chunk width b is half
the smallest multiple of 8 at least
max(2(G+bitlength(n)+10), min(ceil(n/32),32768)).
The program chooses the first multiple of four r≤s with

    r floor(log₂(m/r)) ≥ b + G + bitlength(K) + 2.

This checks the same bound (1) with a shorter explicit row.
Padding divides the rational contributions before modular reduction.
For unpadded F(m), the sign alternates every four powers and
|Im B^h|=2^floor(h/2) for h not divisible by four. These terms
therefore reduce to machine-word residues after removing factors of
2 and 5. The fixed coefficient row is regenerated within the process.

For the growing-word analogue with logarithmic guards, let the
logarithmic lower bound on s grow beyond the native word limits.
Eventually s=Θ(log N) and the choice above permits r=O(1).
The native strip evaluation uses simple exact rational trees.
The geometric transfer has the same interval size bound as the
streamed extractor. Each extra v has O(interval length) bits.
With quasi-linear multiplication and division this gives the same
conservative O(N log³ N) one-pass bit estimate and O(N) live data
for fixed parallelism, plus arithmetic workspace. Realistic N is
far from this last constant-r regime. Actual r and peak memory are
recorded in the measurements.
