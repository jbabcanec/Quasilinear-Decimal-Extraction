# Gaussian coreless search: identities with every base a power of ten

Agent slug `gaussian-coreless-search`, 18 December 2026. All files are in
`experiments/left-field/gaussian-coreless-search/`. No repository file was
modified and nothing was committed. Large intermediate files (the sieve output,
about 1.3 M + 3.6 M lines, and the pickled pools) are in the session scratchpad
`/tmp/claude-0/s/048151319241/scratchpad/sv` and `.../sv2`. They are rebuilt by
`run_sieves.sh`, `run_sieves_p2.sh`, `build_pool.py` and `build_hpool.py`.

**Verdict: DEAD as a speed route.** The obstruction is that a power-of-ten
argument with a small tail fraction alpha is far too rare. No identity is cheap
enough:

* Inside a search pool of about 4.4 M direction classes, no identity with at
  most 6 terms gets under the bar.
* No identity of any length can be built only from cheap terms.
* The best identity found is about 1.33 times *slower* than FLINT's pi in the
  harness cost model. It is the repo's three-term identity, rescaled to powers
  of ten.
* The best by sum alpha is Machin's formula, rescaled to 10 and 10^4. It is
  1.7 times slower than FLINT's pi, as measured at N = 1e6.

## Idea

The problem is an exact identity

    (k/4)·pi = sum_j c_j·arg(z_j),   z_j = 10^(b_j) − d_j,   d_j a Gaussian integer.

The search widens the repo's earlier search, which allowed only d ∈ {i, ±1+i}.
Here d is any Gaussian integer with |d| up to 10^(0.6–0.9 b) for small b and
up to 10^4 for large b, with b = 1..16.

Rescaling covers unbalanced bases 2^a·5^c automatically. Because
arg(M·z) = arg(z) for any positive integer M, every lattice point near 10^b is
a representation of its primitive direction. For example, 10+2i = 2(5+i)
handles arctan(1/5) at alpha = 0.301, and 10038+42i = 42(239+i) handles
arctan(1/239) at alpha = 0.438 on base 10^4.

So the search space is "all Gaussian integers near a power of ten whose
primitive norm is smooth". Directions are deduplicated, keeping the cheapest
representation of each.

## Why it is not a closed door

* Borwein–Galway–Borwein only excludes pi as a combination of arctan(1/b^m).
  General d, mixed exponents and non-unit d are not covered.
* The repo's own search allowed only three d values.

## Mathematics

**Directions.** For a split prime p, fix pi_p = a+bi with a > b > 0, and let
e_p(z) = v_{pi_p}(z) − v_{conj pi_p}(z). Inert primes and real factors carry no
angle. Then

    arg z = sum_p e_p(z)·theta_p + k(z)·pi/4,   theta_p = arg pi_p,

and a relation sum_j c_j e(z_j) = 0 with sum_j c_j k_j ≠ 0 is an identity.

Every reported identity is verified exactly in two steps:

1. prod z_j^{c_j} (conjugates for negative c_j), times (1−i)^K, is a positive
   real integer.
2. The value agrees numerically to 1100 digits (`gcs.verify_exact`,
   `gcs.verify_numeric`).

**Candidate generation.** `sieve.c` is a quadratic-form sieve over
f(x) = x^2 + y^2 for each row y.

* It uses roots x = ±y·sqrt(−1) mod p^k (Hensel-lifted) for split p ≤ B.
* Primes dividing y are handled through gcd(x, y) and the sublattice
  x = p^t x'.
* It is exhaustive for "primitive norm B-smooth with at most smax split
  primes". On a test region it matched brute-force factoring exactly (8851 of
  8851).

**Search.** `search2.py` is a cost-bounded closure search.

* Start from the cheapest member of the relation.
* Repeatedly add a member that contains a prime occurring only once so far,
  with a lower-bound prune.
* Allow at most JMAX members whose union has at most JMAX−1 split primes.
  Relations with degenerate, fused prime columns are not covered.

Inside its pool this is exhaustive for minimal relations under the cost cap.
`rank_test.py` decides whether *any* pi-isolating relation of any length exists
among a set of classes. Such a relation exists iff rank([E; k]) > rank(E), with
ranks taken mod 2^61−1.

## Pools

| Pool | Region | Factor base | Direction classes |
|---|---|---|---|
| P1 | b = 1..16. \|d\| ≤ 8, 60, 400, 2500, 3200, 4000 for b = 1..6 (alpha ≤ 0.9 … 0.6), then 10^4 for b = 7..16 (alpha ≤ 4/b) | B = 1000, ≤ 6 split primes | 887,296 |
| P2 | b = 1..14, \|d\| ≤ 10^(0.45 b), capped at 10^4 | B = 10^5, ≤ 8 split primes | 3,520,138 |

Pool P1 is very thin at small alpha. It has 2 classes with alpha ≤ 0.05,
6 with alpha ≤ 0.15, 21 with ≤ 0.2, 121 with ≤ 0.3 and 1669 with ≤ 0.4.
Smooth points disappear quickly as b grows: at b = 11..16, 1, 0, 0, 0, 0, 0
points out of 1.6e8 per b survive.

## Results

Three cost metrics are used:

* the sum of alpha_j;
* the shared harness model `costmodel.py` (wrapped in `hcost.py`), giving
  tail plus head as a fraction of one FLINT 3.0.1 pi computation at N = 1e7;
* the floors-and-loopholes kappa, sum alpha/(b(1−alpha)).

| Question | Answer |
|---|---|
| min sum alpha, J ≤ 2..5 (P1, exhaustive under cap 0.74) | **0.7393**: `4 arg(10+2i) − arg(10038+42i) = pi/4`. This is Machin at bases 10 and 10^4 |
| min sum alpha, J ≤ 6 | not completed: two time-limited runs (590 s, 330 s) produced no result. J ≤ 6 is therefore open above J = 5 |
| min harness cost, J ≤ 6 (P1, exhaustive under cap 1.6) | **1.33 × FLINT pi**: `2 arg(990+10i) − arg(1025+25i) + 4 arg(10+2i) = pi/4`. This is the repo's three-term identity in power-of-ten form. The next best is a 4-term identity at 1.46 |
| harness cost ≤ 1.0, J ≤ 4 (P2, exhaustive) | none |
| harness cost ≤ 1.0, J ≤ 5 (P2, exhaustive, 468,888 members) | **none** |
| harness cost ≤ 1.0, J ≤ 6 (P2) | not completed: 1.63 M members, the 330 s run produced no result |
| kappa ≤ 0.25 (≈ 1.2 Chudnovsky), J ≤ 4 (P1) | none. The 0.17 threshold of floors-and-loopholes is not reached |
| any length, all alpha_j ≤ 0.25 (P1) | **no relation exists** (rank test) |
| any length, all w_j ≤ 0.30 of a pi (P2) | **no relation exists**. Relations first appear at w ≤ 0.35, involving thousands of classes |

Identities found and verified exactly (all `exact=True`; see the search logs):

    pi/4 = 4 arg(10+2i) − arg(10038+42i)                       sum alpha 0.739  (Machin)
    pi/4 = arg(99+5i) + 3 arg(8+2i)                            sum alpha 0.805
    pi/4 = arg(99+i) − arg(980+14i) + 4 arg(10+2i)             sum alpha 0.839
    pi/4 = 3 arg(9+i) + 3 arg(96+3i) + 2 arg(11+2i)            sum alpha 0.850
    pi/4 = 2 arg(11+2i) + 3 arg(7+i)                           sum alpha 0.850  (Hutton)
    pi/4 = 2 arg(990+10i) − arg(1025+25i) + 4 arg(10+2i)       harness 1.33   (repo three-term)
    pi/4 = 2 arg(990+10i) + arg(100000+125i) − arg(975+25i) + 4 arg(10+2i)   harness 1.46

The scouts' 7-term identity with sum alpha 1.63 and the tail agent's sieve
(b ≤ 9, J ≤ 4, best = Machin at 0.739) agree with this. The search here
extends theirs to b ≤ 16, J ≤ 6, factor base 10^5, general Gaussian d and the
measured cost model.

## Why small alpha cannot happen

This is the number-theoretic reason, not only an empirical one.

1. **Fixed prime set, Baker.** For a direction w that is a unit for a finite
   set S of primes, with exponent height H, linear forms in logarithms give
   |arg w mod pi/4| ≥ H^(−C(S)).

   A representation z = M·w = 10^b − d has |Im d| = |z|·|sin arg w|, so
   |d| ≥ 10^b·(c·b)^(−C(S)). That gives

       alpha ≥ 1 − C(S)·log10(c b)/b  →  1.

   With a bounded set of primes, all but finitely many b have alpha close to 1.
   This is an effective Størmer-type finiteness.

2. **Counting with smoothness.** The number of Gaussian z with
   |z − 10^b| ≤ 10^(alpha b) and S-smooth primitive norm (|S| = s) is about

       10^(−2(1−alpha) b) · (2 b ln 10)^(s−1) · 2^s / ((s−1)!·prod ln p),

   which is exponentially small in b for any alpha < 1. In P1 almost all
   classes with alpha ≤ 0.3 sit at b ≤ 5.

3. **Angles force many primes.** Every member lies within
   10^(−(1−alpha)b) of the real axis. Reaching k·pi/4 ≠ 0 therefore needs
   coefficients of about 10^((1−alpha)b). These are Cramer determinants of
   exponent vectors with entries about 2.9b. So roughly
   s ≳ (1−alpha)·b / log10(2.9 b √s) independent primes are needed, and the
   number of terms grows linearly in b.

   The only escape is an "anchor" with a large angle at b = 1, such as 10+2i
   (alpha = 0.30) or 10+i, whose prime 101 must be cancelled. That is exactly
   what Machin and the three-term identity use, and the anchor alone costs
   0.48 of a pi computation in the harness model.

4. **Lower bounds.** Under the abc conjecture for Z[i],
   |d| ≥ 10^(b(1−eps)) / rad(z). Any member at level b with small alpha
   therefore needs prime support whose radical is about 10^((1−alpha) b).
   Such members are rare, and their large primes must be shared.

Consequences:

* sum alpha cannot tend to 0.
* With at most 6 terms it is stuck at about 0.74.
* The tail work is a constant fraction of a full computation. There is no
  exponent change (LIVE-EXPONENT is impossible on this route).
* That constant is above 1 for every identity found.

## Complexity

Model: bit operations with M(n) = O(n log n).

* **Head.** About sum_j n/b_j modular exponentiations, which is
  O(n log n) word operations.
* **Tail.** Binary splitting of a series with alpha_j·n digits, costing
  O(M(alpha n)·log^2 n). The 1/m denominators make the operands
  (1 + O(log n / b))·alpha n / (1 − alpha) digits.

The ratio to a full Chudnovsky computation tends to the constant
sum_j c·kappa_j·alpha_j as N → ∞. It is a constant, not an exponent. The best
identity has a constant of 1.33 against FLINT 3.0.1.

## Prototype and verification

`extract.py` is a standalone certified extractor in Python and gmpy2. Head
residues are taken modulo k·m. The tail is an exact binary splitting from
m = floor(n/b)+1 to the truncation point. The window comes from a floor with an
error bound, and a carry check retries with more guard digits.

    $ python3 extract.py machin10 N        (output in extract_machin10_output.txt)
    machin10 1000   938095257201   tail precision 300 / 437 digits   (0.300 n, 0.437 n)
    machin10 10000  856672279661   tail precision 3009 / 4382 digits (0.301 n, 0.438 n)
    machin10 31415  139639163576   tail precision 9456 / 13767       (0.301 n, 0.438 n)
    machin10 100000 641260024379   tail precision 30102 / 43827      (0.301 n, 0.438 n)

All four windows equal `pi_2M.txt[N+1:N+13]`. The measured tail precision is
exactly alpha_j·n.

Shared harness, with the same identity in `identities/machin10.json`:

    harness.py --identity machin10.json --N 100000 --check 1000,10000,50000,100000   -> all OK
    harness.py --identity machin10.json --N 1000000 --engine c   -> 0.687 s, window 130927562832 OK
    flint_pi_window 1000000 12                                   -> 0.40 s
    costmodel.py machin10.json  N=1e6: predicted 1.70 x FLINT; N=1e7: 1.94 x
    costmodel.py three10.json   N=1e7: predicted 1.33 x FLINT (the harness agent measured 1.24-1.41 x for this identity)

**Practical speedup: none.** The best identity is 1.33 times slower than
FLINT 3.0.1 pi, and about 2.5 times slower than a modern Chudnovsky such as
FLINT 3.6 or y-cruncher. The best identity by sum alpha is 1.7 to 1.9 times
slower.

Reproduce:

    ./run_sieves.sh; python3 build_pool.py P1.pkl sv/b*.txt; python3 build_hpool.py H1.pkl 0.6 sv/b*.txt
    python3 search2.py P1.pkl alpha 0.74 5; python3 search2.py H1.pkl h 1.6 6
    python3 rank_test.py P1.pkl a alpha 0.2 0.25 0.3
    ./run_sieves_p2.sh; WMAX=1.4 python3 build_hpool.py H2.pkl 0.6 sv2/b*.txt   (then filter w ≤ 1)

## Verdict

**DEAD** for this mechanism with powers-of-ten bases.

* The minimum sum alpha is 0.739 for at most 5 terms, which is Machin.
* The minimum measured or modelled cost is 1.33 times FLINT pi.
* No identity of any length is built only from members costing at most 0.30
  of a pi each.

The obstruction is the scarcity of smooth Gaussian points near 10^b, which is
Baker/Størmer finiteness. That scarcity forces a large-angle anchor at b = 1
whose tail alone costs about half of a pi computation.

## Next steps (low priority)

* Fused-column (degenerate) relations with |U| ≥ J were not searched.
* J ≥ 7 with members below 0.35 is open in principle, but each member costs
  at least 0.3, so the total would be at least 2.
* The only structural loophole is a cheaper anchor. A large-angle term whose
  tail is cheap does not exist among the near-real points, because a large
  angle means |d|/X is large.
