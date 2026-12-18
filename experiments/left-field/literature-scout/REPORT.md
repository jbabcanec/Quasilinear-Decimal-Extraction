# Literature scout: what the literature says about coreless expansion and fast pi (18 December 2026)

Slug: `literature-scout`. This is a literature reconnaissance to seed the other six agents. It also
includes one small computation that fills a gap the literature leaves open.

## Access and labels

WebSearch worked. Direct page fetches did not: `WebFetch` and `curl` to arxiv.org and
cambridge.org were refused because the session's network settings do not allow those hosts. So no
primary PDF was opened. Every claim carries one of these labels:

* **[S]**: confirmed through search-result text, which often quotes the primary source. The primary
  page itself was not opened.
* **[M]**: from memory. UNVERIFIED.
* **[C]**: computed here. The commands and outputs are listed below.
* **[N]**: a targeted search returned nothing (a negative search result).

Items already in `literature/README.md`, `validation/decimal_literature_2026-12-16.md` or attack-log
§15e are not repeated. These include Plouffe 1996/2022, Bellard 1997, Gourdon 2003, Kim 2026,
Zudilin 2409.10097, Cloitre 2025, BGS, Johansson MO answers and Harvey–van der Hoeven.

---

## Idea (of this report)

The repository's best new lead is the coreless expansion of Gaussian logarithms at X = 10^b. It
needs an exact identity (k/4)·pi = Σ c_j arg(10^{b_j} − d_j) in which every |d_j| is small. The
cost driver is Σ α_j, where α_j = log10|d_j| / b_j. This report asks five questions:

1. Has anybody published such identities?
2. Does any theorem forbid them?
3. Is there a 2020–2026 speed result that changes the target?
4. Is there a series family that is coreless for free?
5. Is there a left-field algorithm the closed-door list misses?

## Why it is not a closed door

The relevant exclusion theorem, Borwein–Galway–Borwein 2004, is narrower than the repository
assumes. It excludes only arguments that are exact powers b^m. The search below found no
literature that addresses arguments near powers of ten, mixed 10-smooth bases, or growing
numerators.

---

## Mathematics: findings by mission item

### 1. Machin-like identities, Størmer theory and large lists

| # | Reference | What it proves or contains | Label |
|---|---|---|---|
| 1.1 | Størmer, 1896 (Bull. SMF) and 1897 (Pell-equation paper). OEIS **A285282**, A285283, A285523 | Exactly four two-term integer Machin formulas exist. For any finite prime set S, only finitely many x have x²+1 S-smooth. A285282 lists every n with n²+1 13-smooth: 1, 2, 3, 5, 7, 8, 18, 57, 239. It is complete by Størmer, and 239²+1 = 2·13⁴ is the Ljunggren case | [S] for the OEIS list. [M] for the 1896 two-term classification |
| 1.2 | D. H. Lehmer, *On arccotangent relations for π*, AMM 45 (1938) 657–664 | Defines the Lehmer measure μ = Σ 1/log10 x_j as the cost of a Taylor-series evaluation. Machin's formula has μ = 1.8511 | [S] |
| 1.3 | Lehmer, *On a problem of Størmer*, Illinois J. Math 8 (1964) 57–79. Luca 2004 (100-smooth). **Najman**, *Smooth values of some quadratic polynomials*, Glasnik Mat. 45 (2010) 347–355, arXiv:1005.1535 | Lehmer gives a Pell-equation algorithm to list all x with x²+1 S-smooth. Najman lists all 811 x with P(x²+1) < 200. The largest is 69,971,515,635,443. Luca's 100-smooth count is 156 | [S] |
| 1.4 | Conrey–Holmstrom, *Smooth values of quadratic polynomials* (aimath preprint) | Størmer's method gives the complete set for some coefficient choices but not for all | [S]. Venue [M] |
| 1.5 | Todd, *A problem on arc tangent relations*, AMM 56 (1949) 517–528. Kroesche–Littlejohn–Reinhart, *Carl Størmer and his Numbers*, arXiv:2511.03030 (Nov 2025) | arccot n reduces to smaller arguments iff P(n²+1) < 2n. Numbers failing this are Størmer numbers. Their density lies between 0.5324 and 0.905 and is conjectured to be ln 2 (Everest–Harman 2008). The 2025 survey gives a heuristic for ln 2 | [S] |
| 1.6 | Wetherfield, *The enhancement of Machin's formula by Todd's process*, Math. Gaz. 80 (1996) 333–344. Hwang Chien-Lih, Math. Gaz. 81 (1997) and 88 (2004). Wetherfield–Hwang lists at machination.eclipse.co.uk | These are the large published lists of Machin-type identities. Hwang's 1997 six-term formula has μ ≈ 1.51244 | [S] for the existence and the μ value. Lists not opened |
| 1.7 | Arndt: 11-term formula (1993), *Matters Computational* (Springer 2011) and the "Big ArcTan Formula Bucket" notes | Further lists | [S] for the existence. Section numbers [M] |
| 1.8 | Takano 1982 and Størmer 1896 formula pair | Kanada used the pair in 2002 for 1.2411×10¹² digits. μ ≈ 1.78 and 1.59 | [S] |
| 1.9 | **Craig-Wood**, *Constrained PSLQ Search for Machin-like Identities…*, arXiv:2508.08307 (Aug 2025). Abrarov et al., arXiv:2202.13787 | New record-low Lehmer measures for 5- and 6-term formulas. A third-party summary gives λ ≈ 1.4572 and 1.3291. Abrarov et al. report 1.34085 | [S]. The record numbers are UNVERIFIED |
| 1.10 | **Gasull, Luca, Varona**, *Three essays on Machin's type formulas*, Indag. Math. 34 (2023) 1373–1396, arXiv:2302.00154 | Classifies all two-term Machin formulas whose arguments are **2-integers** b/2^a: ten sporadic formulas plus two parametric families from the doubling identity. Shows the Lehmer measure can be made arbitrarily small. Gives a "machine" that produces infinitely many N-term formulas | [S] |
| 1.11 | **Yamada**, *Three-term Machin-type formulae*, arXiv:1811.09273 (v6, Mar 2025) | Answers Størmer's 1896 question. There are only **finitely many nondegenerate three-term** formulas, with effective bounds (x_i < exp(5.07×10¹²) in v5) | [S] |
| 1.12 | Calcut, *Gaussian integers and arctangent identities for π*, AMM 116 (2009) 515–530 | The Gaussian-integer framework for Machin identities. It includes the result that kπ/n given as an integer combination of arctangents must be a multiple of π/4 | [S] |
| 1.13 | Farhi, *On refinements of two-term Machin-like formulas*, arXiv:2601.10300 (Jan 2026) | Uses continued fractions to build two-term formulas with rational arguments decreasing to 0 | [S] |
| 1.14 | **Schiessl**, *A rational series expansion of the arctangent and a method for generating BBP series for Machin-type formulas*, arXiv:2611.39383 (Nov 2026) | Writes Machin-type formulas as BBP series in **base −4m⁴**. This is the repository's (1±i)-expansion at X = 2m, so it is independent concurrent prior art for the d = ±1+i case in binary framing | [S] |
| 1.15 | Klingenstierna 1730: π/4 = 8 arctan(1/10) − arctan(1/239) − 4 arctan(1/515). Euler and Rutherford: π/4 = 4 arctan(1/5) − arctan(1/70) + arctan(1/99) | These are the only classical formulas found that contain an argument at or next to a power of ten | [S] |

**Gold list (all arguments of the form 10^b − d with small |d|).** **No published identity was
found** [N]. Klingenstierna's 10 is exact (α = 0), but 239 and 515 are far from any power of ten
(α ≈ 0.96 and 0.90 at X = 1000). Rutherford's 99 is good (α = 0.075), but 70 is not. Searches on
Wikipedia, MathWorld, Gourdon–Sebah and arXiv for arguments 99, 101, 999, 1001 and 10^k ± 1
returned nothing beyond these.

The computation in this report (section "Prototype") produced the first identities of this kind
seen here. All arguments lie at X ∈ {10, 100, 1000}. Both values were checked to 60 digits:

    pi/4 = arctan(1/9) + arctan(1/11) + 2 arctan(1/5) + arctan(2/11) + arctan(1/32)
           - arctan(1/499) - arctan(2/101)           [Σα = 1.63, 7 series]
    pi/4 = arctan(1/9) + arctan(1/5) + arctan(1/12) + arctan(2/11) + arctan(1/8)
           + arctan(1/32) + arctan(1/17)              [Σα = 2.25, 7 series]

Both are **worse** than the repository's three-term identity, which has Σα ≈ 0.88.

**Bearing on our problem.**

* The classical literature optimizes the Lehmer measure. That measure rewards large arguments x_j
  whatever their 10-adic shape, so it is the wrong objective. No published list optimizes
  Σ log|10^b − z| / log 10^b.
* Gasull–Luca–Varona (1.10) is the exact **binary analogue** of what we need. Arguments b/2^a with
  small |b| are "coreless at 2^a". Porting their Theorem 1 method (S-unit equations with
  S ∋ 2) to **10-integers** b/10^a, or to Gaussian points near 10^b, is a concrete, tractable
  classification that nobody has done [N]. Their "Lehmer measure arbitrarily small" families need
  numerators b of nearly full size, so α → 1. They are useless for us.
* Yamada (1.11) and Størmer (1.1) show that any fixed number of terms gives only finitely many
  candidate identities. Good ones must therefore be sporadic and small-b.
* Najman's list and Lehmer's Pell machinery (1.3) are a ready-made candidate pool. Check them for
  x within 10^{αb} of 2^e·10^b.

### 2. Speed results 2020–2026, lower bounds and new digit extraction

| # | Reference | Content | Label |
|---|---|---|---|
| 2.1 | Brent, *Fast multiple-precision evaluation of elementary functions*, JACM 23 (1976). Brent, *The Borwein brothers, π and the AGM*, arXiv:1802.07558 (Springer PROMS 313, 2020) | Proves O(M(n) log n) for π, exp and log through the AGM. Brent writes that it is "plausible to conjecture that O(M(n) log n) operations are necessary." The only proven lower bound is Ω(M(n)) | [S] |
| 2.2 | Sze, *A fast self-correcting π algorithm*, arXiv:1912.05319 | Proves O(M(n) log² n) and **conjectures** O(M(n) log n). Nothing below that | [S] |
| 2.3 | Johansson, arXiv:2207.02501 (ARITH 2022, multi-prime argument reduction). van der Hoeven & Johansson, *Fast multiple precision exp(x) with precomputations*, ARITH 2024 | Constant-factor gains of about 2×. The bit-burst regime stays at O(M(n) log² n) | [S] |
| 2.4 | **Zuniga**, *Fast Ramanujan-type series for logarithms* I and II, arXiv:2506.08245 and 2506.10321 (2025). Zuniga arXiv:2601.12495 (2026) | New ₄F₃-type series for log x, atanh x and atan x at rational x. They are linearly convergent and ranked by a binary-splitting cost. log 10 has been computed to 2.0×10¹² digits | [S] |
| 2.5 | Raz et al., arXiv:2502.17533 (2025) | Conservative matrix fields unify historical π formulas. The result is structural, not a faster algorithm | [S] |
| 2.6 | Abrarov et al., arXiv:2312.05413, 2406.08510, 2509.25221 | Argument-reduction and Newton-type iterations for two-term Machin formulas. All are full-precision | [S] |
| 2.7 | Robert Smith, blog and Hacker News, Nov 2026 | A hexadecimal extractor that claims "61% fewer divisions" than BBP, Bellard and Huvent. Commenters dispute the percentage and say it is equivalent to a Machin-style formula | [S]. The claims are UNVERIFIED |
| 2.8 | Searches for "faster than M(n) log n" for π, exp or log, and for new decimal π extraction in 2025–2026 | Nothing beyond Kim 2026, which the repository already has | [N] |

**Bearing on our problem.**

* No paper from 2020 to 2026 beats O(M(n) log n) for all of π. The standing expert conjecture
  (Brent 1976, restated in 2018) is that **o(M(n) log n) is impossible for the full computation**.
  An O(M(N)) extractor that also yields all digits would refute it. Under rule 1 that is an
  extraordinary claim.
* Brent's conjecture does not cover extracting one window, so the repository's target is not
  contradicted by it. It is, however, unsupported by any precedent.
* Zuniga's series (2.4) are a fresh, practical source of fast atan series at rational points. See
  the free-head observation in section 3 for why their **bases** matter.

### 3. Ramanujan–Sato and Chudnovsky series with 10-smooth bases

These series were checked numerically here [C]. The known series with rational prefactor have
2-power bases and sum to 1/π:

* Σ C(2n,n)³ (42n+5)/2^{12n} = 16/π
* Σ C(2n,n)³ (6n+1)/2^{8n} = 4/π
* Bauer: Σ (−1)^n C(2n,n)³ (4n+1)/2^{6n} = 2/π
* Ramanujan: Σ (−1)^n (½)_n(¼)_n(¾)_n/n!³ · (20n+3)/2^{2n} = 8/π
* Guillera: Σ (−1)^n (½)_n⁵/n!⁵ · (20n²+8n+1)/2^{2n} = 8/π²

Literature on 1/π series with bases involving 5 or 10:

* Cooper, *Level 10 analogues of Ramanujan's series for 1/π*, J. Ramanujan Math. Soc. 27 (2012) [S].
* Chan–Cooper, *Rational analogues of Ramanujan's series for 1/π*, Math. Proc. Camb. Phil. Soc. 153
  (2012) [S].
* Z.-W. Sun's conjectural lists (arXiv:1102.5649, 1101.0600, ERA 28 (2020); new types in
  arXiv:2603.29973, 2026) [S]. A search snippet mentions bases −100, 50, 121 and −324. The exact
  series were not seen.

Every one of these computes **1/π** (or 1/π²). No hypergeometric series for **π itself** with base
10^b and integer numerators was found [N]. Series for π itself come from arcsin or arctan and
carry binomials in the denominator. The one exception, 6·Σ C(2k,k)/((2k+1)·2^{4k+1}) = π, was
checked here [C]. It has base 16, and in decimal its α is about log10(2500)/4 ≈ 0.85.

**Free-head observation [C, elementary].** Let F = Σ A_n P(n)/10^{bn} with integer A_n of growth
γ^n and integer P. Every term with bn ≤ N is an integer after multiplication by 10^N, so it
contributes **nothing** to the fractional part. Only the tail n > N/b matters, at precision
α·N digits with α = log10 γ / b. That is the coreless mechanism with **zero head cost**.

**Bearing on our problem.**

* If a Ramanujan-type series for π itself, or a Zuniga-type atan or log series, existed with a base
  that is exactly 10^b and integral coefficients, it would be coreless and nearly free. For
  example, a Chudnovsky-shaped term ratio with γ ≈ 1728 and b = 12 would give α ≈ 0.27.
* The Ramanujan–Sato theory makes such series sum to 1/π. That door stays closed.
* A **specific check for the other agents:** list the bases of Zuniga's atan series (2.4) and test
  whether any is 2^a·5^c up to a small imbalance.

### 4. Base-10 BBP formulas and the exact scope of the exclusion theorem

* **Borwein, Borwein and Galway**, *Finding and excluding b-ary Machin-type individual digit
  formulae*, Canad. J. Math. 56 (2004) 897–925, DOI 10.4153/CJM-2004-041-2 [S, quoted from the
  CJM draft text].
  * **Definition.** Take b > 2, not a proper power. A *b-ary Machin-type BBP arctangent formula*
    for κ is κ = Σ_m a_m arctan(−b^{−m}) with a_m ∈ Q. "When b = 2, we also allow terms of the
    form a_m arctan(1/(1 − 2^m))."
  * **Theorem 7.** "Given b > 2 and not a proper power, there is no Q-linear b-ary Machin-type BBP
    arctangent formula for π."
  * The authors state that this does not rule out other digit-extraction schemes.
  * The proof is believed to use primitive prime divisors (Bang/Zsigmondy) of b^{2m} + 1 [M].
* **Precise answer to the mission question.** For b = 10 the theorem forbids only
  π ∈ Q-span{arctan(10^{−m})}. It does **not** cover:
  * the neighbours arctan(1/(10^m ± 1)), which are admitted only for b = 2 because only there is
    the series b-ary;
  * general 10^m − d;
  * mixed 10-smooth bases, such as the repository's 25, 2^{10}5^4 and 2^6 5^8;
  * growing-numerator series.

  **Borwein–Galway–Borwein does not exclude the coreless family.**
* What constrains the family:
  * **Ridout's theorem and the p-adic Subspace Theorem** (Ridout 1957; Schlickewei 1977; see
    Evertse–Győry, *Unit Equations in Diophantine Number Theory*, CUP 2015) [M]. Fix S, the
    Gaussian primes used, together with the primes of the gcd factor g ≤ |d|. Then
    |z − 10^b| ≥ |10^b|^{1−ε} for all but finitely many S-units z. So α_j → 1 for large b_j. The
    gcd caveat is that the corollary needs g's primes inside S.
  * **Yamada** (1.11): three-term formulas are finite, with effective bounds.
  * **Pasten**, arXiv:2312.03566 (2023), and arXiv:2609.01327 (Sep 2026): an effective lower bound
    on P(n²+1) of order (log log n)²/log₄ n for all n [S]. It is very weak but unconditional.
  * Results that P(n²+1) > n^{1.279} infinitely often (Merikoski), and 1.317 via
    Grimmelt–Merikoski, point the same way [S].
  * **[C] below:** for b ≤ 40, no relation at all exists among arctan(1/10^b) and
    arctan(1/(10^b ± 1)). This includes the d = ±1−i variants up to conjugation.
* **Base-10 BBP formulas for other constants** exist only trivially, for example
  log(9/10) = −Σ 1/(k·10^k) (MathWorld, from Bailey's compendium) [S]. Adegoke (arXiv:1603.08209,
  2208.07696) gives general-base arctan and log BBP families [S]. Zudilin 2409.10097 is now titled
  *A BBP-style computation for π in base 5* [S], which is consistent with attack log §15e.

**Bearing on our problem.** The literature neither forbids nor supplies a small-Σα identity.

* It forbids **α → 0 with a bounded identity**. Any fixed identity has constant α_j, and
  near-misses to 10^b thin out as b grows.
* Hence the coreless route is **LIVE-CONSTANT at best, never LIVE-EXPONENT**, unless a growing
  family of identities keeps Σα → 0. Subspace-type finiteness, together with the need to cancel
  every prime, makes that implausible. That last step is a heuristic, not a theorem.

### 5. Unusual algorithms outside the closed-door list

* Targeted searches combining digits of π with modular forms, singular moduli, p-adic methods,
  lattice points or dynamical systems, for 2024–2026, returned **nothing relevant** [N].
* Items known from memory [M]:
  * The Mandelbrot-set π of Boll (1991), Buffon-style and lattice-point counting are all
    exponential in the number of digits.
  * Bailey–Crandall Stoneham numbers α_{b,c} = Σ 1/(c^k b^{c^k}) (2002) have base-b, including
    base-10, digit extraction. This only works for engineered constants.
  * The Ramanujan Machine (Raayoni et al., Nature 2021) produces polynomial continued fractions,
    which lie in the binary-splitting class.
* **Bearing on our problem.** No new mechanism was found. The Gaussian-logarithm expansion at
  10-smooth points (or the free-head series of section 3) remains the only extraction-shaped
  structure in sight.

---

## Complexity

Nothing in this report changes an exponent.

* The literature's ceiling is O(M(n) log n) for full π. Brent conjectures this is optimal.
* Coreless expansion is a constant-factor mechanism. Its cost is about Σ_j α_j/(1 − α_j) times an
  arctan-series computation at precision N, plus a head of about Σ_j N/b_j modular exponentiations
  with O(log N)-bit moduli. α_j is constant for a fixed identity.
* The best Σα in hand is the repository's three-term identity, about 0.88, which needs unbalanced
  bases 5 and 40. Over pure powers of ten, my heuristic search found only 1.63.

## Prototype and verification

The scripts are in `experiments/left-field/literature-scout/scripts/`, outputs in `output/`. The
working copies were in the scratchpad. Every run used `nice -n 10` on a single thread.

1. **Census of near-power-of-ten S-units.** All z = 10^b − d with Im d ≠ 0, |d| ≤ min(10^{b/2}, 120)
   (so α ≤ ½), b ≤ 16 (b ≤ 14 for B = 10⁴), keeping those whose primitive part has a B-smooth norm.
   Command: `python3 near10_smooth.py B 16 120`.

   | B | Hits |
   |---:|---:|
   | 100 | 157 |
   | 200 | 454 |
   | 500 | 1132 |
   | 1000 | 2096 |
   | 10⁴ | 8750 |

   Integers x close to 10^b with x²+1 200-smooth: 8–12, 98–100, 105, 93, 91, 993, 999, 9901,
   99893 (from `census_B200.txt`). This matches Størmer-type sparsity. Lowest-α S-units at
   B = 10⁴: 10^8 − 1 − i (α = 0.019), 10^3 − 1 − i (0.050), 10^5 − 1 − 2i (0.070),
   10^2 ± 1 − i (0.075), 10^9 + 5 − 5i (0.094).
2. **Search for relations that isolate π.** `relations.py` computes signed exponents over split
   primes and prunes to the 2-core. `mkgp.py` and `rel2_tail.gp` then run PARI `matkerint`,
   reduce the relation lattice with an HNF so that one generator carries k, and run α-weighted LLL
   with an embedding CVP.
   * B = 100: 144 candidates and 11 primes after the core. Best found Σα = 2.25 with 7 terms.
   * B = 200 and 500: 417 and 1071 candidates. Best found Σα = **1.63** with 7 terms (identity
     above). Both identities were verified to 60 digits with mpmath (value/(π/4) = 1.0).
   * This is a heuristic search. It is not a minimum-weight solver.
3. **Exhaustive 2-core test.** Command: `python3 tiny_d.py 40 1.5`, which covers d ∈ {i, 1+i, −1+i}
   and 1 ≤ b ≤ 40, 120 candidates. Result: "survivors of 2-core: 0". No relation of any length
   exists, so none can isolate π. The test needs no factoring: cofactors are checked by gcd
   stripping against all other candidates. With |d| ≤ 3.2 and b ≤ 30 there are 62 survivors of
   this necessary condition. Most are b = 1 or 2 terms and doubling pairs
   10^{2c} − 2i = (10^c − 1 − i)(10^c + 1 + i).

## Verdict

**Literature undercuts the dream version of the coreless mechanism.**

* It is **DEAD as an exponent route**: α_j is constant per identity, and Subspace, Ridout, Yamada
  and Størmer finiteness rule out bounded identities with α → 0.
* It remains **LIVE-CONSTANT as an open, unexcluded search**. Borwein–Galway–Borwein does not apply,
  and nobody has optimized Σα.
* No literature item supplies a better identity than the repository's 0.88.

## Next steps for the other agents

1. Port Gasull–Luca–Varona's 2-integer classification to 10-integers b/10^a and to Gaussian points
   near 2^e·10^b. Allowing e makes the base nearly balanced.
2. Replace weighted LLL by an exact minimum-Σα search over the relation lattice, using an ILP or
   enumeration on the 2-core. Seed it with Najman's 200-smooth list.
3. Read Zuniga's series bases. A 10-smooth base with integral coefficients would get the free head
   of section 3.
4. Do not spend time on Lehmer-measure records, 1/π series, Borwein–Galway–Borwein-style "base-10
   BBP" hunts, or the November 2026 hexadecimal claims.
