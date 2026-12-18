# Wildcards: far-left-field generator and executioner

Agent `wildcards`, 18 December 2026. Everything here is in this folder. No repository
file was modified and nothing was committed.

**Verdict.** Every far-left-field mechanism is **DEAD**. I generated 25 mechanisms.
23 are DEAD with a named obstruction; this includes one constant-factor tail trick
(25) that gave no measured gain. One more (24) is a tail trick already in the
repository, worth a constant factor only. The remaining one (12) is the survivor
below.

The one survivor is the BRIEF's Gaussian α-game, and the analysis shows why every
linear route ends there. It is **LIVE-CONSTANT at best**, and its exponent cannot
improve.

This report supplies the conversion rate from an identity to measured speed. A
candidate identity beats same-code Chudnovsky only if

    Σ_j ( α_j κ_j + η / b_j ) < 1,

where κ and η are measured below. The known three-term identity scores about 7.

Two prototypes reproduce real digits, and both are slower than arb:

* **Leibniz–Euler extractor (new).** It is dead, and the reason is measured.
* **Generic α-game extractor.** It is correct and certified up to position 10^6.

---

## Idea

### The generator: 25 mechanisms, one paragraph each

Each paragraph gives the mechanism, the best plausible cost, and then the obstruction
or the reason it survives.

1. **Singular moduli and the j-function.** The relation e^{π√163} = 640320³ + 744 − ε
   gives π√163 as the logarithm of a near-integer. That logarithm is itself a
   real-log α-game. The correction ε needs exp(π√163) at full precision, and
   dividing by √163 is a full-precision operation. The 10-smooth class-number-one
   values j(i√2) = 8000 = 2⁶5³ and j((1+√−11)/2) = −2¹⁵ give Ramanujan series for
   **1/π** with algebraic prefactors only. These are closed doors (1/π, irrational
   prefactor). **DEAD.**

2. **Hecke T₁₀ as "multiply by 10".** T_n acts on a form, or on an eigenform as a
   scalar λ(10^N). It never acts on the value as the shift x ↦ 10x mod 1. The decimal
   tail Σ_{n>N} a_n 10^{N−n} of F(1/10) is not a Hecke image. This is the wrong
   operator. **DEAD.**

3. **Mahler functions, f(x¹⁰) = R(x, f(x)).** With bounded coefficients, the value at
   1/10 would have automatic-type digits and polylog extraction. No Mahler
   representation of π is known. Empirically π has full subword complexity:
   864,799 distinct 6-blocks in 2·10⁶ digits against 864,664 for random digits
   (`subword_complexity.txt`), whereas automatic sequences have O(k). With unbounded
   coefficients the functional equation carries full precision. **DEAD.**

4. **Chowla–Selberg and Γ-values.** CM periods are products of Γ(a/d) times π^{1/2}.
   Γ(1/4) needs the AGM, and π enters multiplicatively. **DEAD** (AGM and products
   are closed).

5. **Gross–Koblitz and p-adic Γ at p = 2, 5.** These express Gauss sums, which are
   algebraic, as p-adic quantities. Decimal digits are archimedean data; this is the
   wrong completion. The repo's 2-adic core (Open Problem E) is the only place where
   p-adics enter. **DEAD.**

6. **Gauss sums mod 10^N and Hiary's polylog theta sums.** Σ_{k≤K} e(ak+bk²) can be
   evaluated in polylog(K/ε) operations. With exact rational a, b the value is
   algebraic and contains no π. π enters only through a transcendental input or
   through a limit with polynomial error. **DEAD.**

7. **Lattice points in circles, fast floor sums, smoothed counts.** The count is
   A(R) = πR² + O(R^{0.63}) and also Ω(R^{1/2}), so position N needs R ≈ 10^{N/1.37}
   and an exact count. Counting is polynomial in R, which is exponential in N.
   Analytic weights give exponentially small error but take transcendental values
   (quadratic cost). Rational Riesz weights keep polynomial error. Universal-Euclid
   floor sums handle only linear floors. **DEAD.**

8. **Galperin collision counts mod 10^w.** The count is floor(10^N π), so it is the
   prefix. This is closed in `validation/wild_dynamics.md`. **DEAD.**

9. **Beatty, Sturmian and Ostrowski sequences.** floor(10^{N−1}π) requires the
   continued fraction of π up to denominators of about 10^N. **DEAD** (continued
   fractions are closed).

10. **Patterned continued fractions related to π** (Brouncker and generalized CFs).
    The convergents are P-recursive, so isolated terms hit the √N barrier, and the
    4/π fractions converge linearly. **DEAD** (closed).

11. **q-series at nome 10^{−b}** (θ, E₂, Lambert series). Values such as
    θ₃(1/10)² = Σ r₂(n)10^{−n} have *trivially* extractable digits: just factor n.
    π enters only through the S-transformation, for example
    θ₃(1/10)² = (π/ln10)·θ₃(e^{−π²/ln10})² and E₂(−1/τ) = τ²E₂ + 6τ/(πi). There π
    sits inside an exponential and multiplies ln 10. Hecke (upper-triangular) moves
    keep the nome algebraic but never produce π. **DEAD** (non-linear).

12. **Integer relations between π and logs of 10-smooth algebraic numbers.** Baker's
    theorem forces rational coefficients and Gaussian arguments, which is exactly the
    BRIEF's α-game (Mathematics, M1). This is the only survivor: **LIVE-CONSTANT
    candidate.** The exponent is killed in M4. The other agent's search owns the
    identities.

13. **Class-number and regulator formulas.** π appears only in L(1, χ) for imaginary
    quadratic fields, and evaluating that quickly is Leibniz/Machin again. Real
    quadratic fields give log ε. This is circular. **DEAD.**

14. **Probabilistic certification.** Certification already costs a few guard digits.
    Nothing randomized replaces computing the window, and guessing costs 10^w.
    **DEAD.**

15. **Analog and physical encodings.** Precision scales like samples^{−1/2} or with
    energy, so N digits cost e^{Θ(N)}. **DEAD.**

16. **Leibniz–Euler extractor (own, prototyped, deep dive M2).** This is the
    Borwein–Borwein–Dilcher "wrong digits" phenomenon run backwards. It works and is
    certified at N = 10⁴. It is **DEAD**: the Euler-number boundary needs a
    Θ(N/(γ−1))-digit Euler number when K = N^γ.

17. **Free-head integer-numerator series (own).** If S = Σ a_k J^{−k} with a_k ∈ Z,
    then frac(J^K S) is the tail alone: the head vanishes and α = log(growth)/log J.
    For example 16/π = Σ C(2k,k)³(42k+5)/4096^k is a tail-only *binary* extractor for
    1/π with α = 1/2, and Chudnovsky's series has α = 0.186 in base 640320³. For π
    itself, integer-coefficient G-functions at interior rational points give 1/π
    (a Legendre determinant) or Γ-values. They reach π only through monodromy at the
    boundary of convergence, where the rate is polynomial. **DEAD** for π.

18. **Complex 10-smooth expansion points and "complex decimal" base −3+i (own).** For
    |X|² = 10^a, 1/X^m = X̄^m/10^{am}, so numerators grow like |X|^m and α ≥ 1/2
    whatever d is. **DEAD.**

19. **Other imaginary fields: Q(√−10), Z[ω], Q(ζ₈) (own).** Im(d^m) lies in √D·Z, so
    the result is π/√D unless the coefficients are algebraic. Baker forbids that, as
    in `validation/decimal_rows.md`. **DEAD.**

20. **Sparse multiplier synthesis (own).** Write 10^N = Σ a_i 16^i, or (8+2)^N
    binomially, and add binary BBP windows. But 5^N has Θ(N) nonzero digits in every
    base 2^k, and the C(N,i) need N-bit windows. The cost is quadratic. **DEAD.**

21. **[10^N] on the lemniscatic CM curve (own).** Exact heights double at every step,
    and a floating evaluation loses N digits. This is the elliptic version of the
    closed rotation dynamics. **DEAD.**

22. **Asymptotic statistics (own):** Rademacher's partition formula, Lévy/Khinchin
    constants, Sato–Tate. π enters non-linearly, through exp(π√(2n/3)), or with
    polynomial error. **DEAD.**

23. **Exact rational Lerch/Eulerian tail (own).** The tail equals
    d^M·Σ_l (−1)^l Li_{−l}(z)/M^{l+1}, an exact Gaussian rational with denominators
    M^{l+1}(1−z)^{l+1}. It could be reduced mod 1, but the combined denominator is no
    smaller than the real tail and the Eulerian coefficients cost L². Information
    moves; it does not vanish. **DEAD.**

24. **Pfaff/Euler acceleration of the tail.** The identity
    Φ(z,1,M) = Σ r! w^r / (M(1−z)(M+1)_r) with w = z/(z−1) gains log₁₀(M/r) digits
    per term. This is **already known**: attack log §18c uses the 2-adic analogue. It
    is a constant factor only.

25. **Shift-only binary splitting for d = unit·(1+i)^s (own, `tailbs.c` mode
    `tail2`).** Here P = d^len and Q = 10^{b·len} become shifts and cached powers of
    5. Measured at 10⁶ it gives **no gain**, because the harmonic product
    B = Π(M+1+k), about log₂ n bits per term, dominates. That identifies B as the
    cost centre. **DEAD** as a trick.

### Deep dives

* **M1 (organizing result).** The weight-1 funnel: the far-left mechanisms that are
  linear all collapse into the Gaussian α-game.
* **M2.** Leibniz–Euler, the best "genuinely different" extractor. It works, and its
  obstruction is measured.
* **M3 and M4.** Converting the BRIEF's α-game from identities to seconds (κ, η), and
  the heuristic, data-supported kill of α → 0, which closes the exponent route.

## Why it is not a closed door

* **Leibniz–Euler.** The repo uses Euler transforms of Leibniz partial sums
  (`validation/cauchy_lattice.md`) and has a Faulhaber/Bernoulli rung (attack log §4).
  It has never used the Euler-number asymptotic expansion as a digit extractor, in
  which terms with c(2j+1) ≤ n are integers and vanish mod 1. The kill turns out to
  be the same Bernoulli/Euler wall, now measured on an actual extractor.
* **Funnel.** `validation/decimal_rows.md` proves the Baker step for degree-one rows
  with bounded numerators. M1 adds four things:
  * higher denominator powers, via weights (conditional);
  * growing numerators, which give the α-game;
  * modular nomes;
  * non-linear schemes.
* **α-game costing.** The repo ranked identities with a two-parameter model fitted to
  engine cores (`RESEARCH_STATUS.md`, around lines 830–845), and that model did not
  hold. This report supplies same-code, per-series measured κ and η, plus a supply
  model for good expansion points.

## Mathematics

### M1. The weight-1 funnel

An extraction scheme is **linear** if x = Σ c_j A_j with c_j ∈ Q and
frac(10^n x) = Σ c_j frac(10^n A_j) mod 1. It has **BBP-shaped atoms** if each A_j is
a sum of terms (algebraic numerator)·base^{−k}/q_j(k) with q_j ∈ Z[k], so that a head
term costs one residue mod q_j(k).

1. **Partial fractions.** Over Q̄, partial fractions write each A_j as a
   Q̄-combination of Li_s(β) at algebraic β (s is the pole order) plus algebraic
   numbers.
2. **Weight** (conditional on the grading part of the period conjecture for mixed
   Tate motives). π has weight one, so only the s = 1 parts, logarithms, can carry it.
   Higher-weight parts must cancel among themselves.
3. **Baker.** Rational c_j and linear independence of logarithms give
   π = Σ q_j arg(γ_j) with q_j ∈ Q. This is the argument of `decimal_rows.md`.
4. **Expansion at a real 10-smooth X.** arg(X − d) = −Im Σ d^m/(m X^m) has rational
   Im(d^m) only for d ∈ Q(i), by mechanism 19. Complex X gives α ≥ 1/2, by
   mechanism 18. With |d| = 1 there are no identities (BGB 2004 and decimal_rows).
   So **linear decimal extraction of π is the Gaussian α-game.**
5. **Non-linear schemes.** If π = F(U₁, …) with F not affine over Z, then
   frac(10^n π) depends on about n digits of some U_i. For example frac(10^n UV)
   needs floor(10^n U), so there is no locality; the repo's band methods pay full
   precision for the factors. Modular schemes produce π only through non-linear
   S-moves (mechanism 11).
6. **Outside the funnel.** Degree-2 irreducible denominators, Lerch functions at
   complex shifts, are not polylogs at algebraic points. The repo's PSLQ hunt there
   (`base10_gaussian_hunt.py` C3) was empty.

### M2. Leibniz–Euler extraction

For even K, by Watson's lemma applied to 4R_K = 2∫₀^∞ e^{−2Kt} sech t dt:

    π = 4 Σ_{k<K} (−1)^k/(2k+1)  +  2 Σ_{j≥0} E_{2j}/(2K)^{2j+1}.

This is Borwein, Borwein and Dilcher, *Amer. Math. Monthly* 96 (1989).

Take 2K = 10^c and n = N − 1.

* **Head.** frac(10^n · 4S_K) = Σ_k (−1)^k (4·10^n mod (2k+1))/(2k+1): one
  modexp per term.
* **Free terms.** Terms with c(2j+1) ≤ n are integers and **vanish mod 1**.
* **Boundary.** Terms with e_j = c(2j+1) − n > 0 need 2E_{2j} mod 10^{e_j}, the
  *low* digits of Euler numbers.
* **Small terms.** Once |2E_{2j}| < 10^{e_j}, only leading digits matter.

The remainder is bounded rigorously by a Cauchy estimate for sech on |z| = 1.55
(max |sech| ≤ 48.2):

    2·10^n [ 48.2/(1 − 1.55^{−2}) · (2M)! / (1.55^{2M} (2K)^{2M+1}) + e^{−K}/K ].

Euler numbers come from the integer boustrophedon recurrence, so no π is used.

**Obstruction.** The boundary ends at j\*, where e_j equals the digit count of
E_{2j}. Write L = log₁₀(4j\*/(eπ)). Then 2j\*(c − L) ≈ n, and the largest Euler
number needed to its last digit has about nL/(c−L) digits. For K = N^γ this is about
N/(γ−1)·(1 − o(1)).

Stern and Kummer congruences make E_{2j} mod 10^e periodic in j, but the period is
about 10^e, so they do not help. The cost is at least N^γ word modexps plus one
Euler number of Θ(N/(γ−1)) digits, which costs at least π at that precision. That is
superlinear for every γ > 1.

### M3. The α-game cost conversion

The tail of series j is T_j = −c_j Im[d^{M+1} 2^u 5^v Σ_r (d/X)^r/(M+1+r)], with
|T_j| ≈ 10^{α_j n}. Define:

* **κ_j:** tail cost divided by (α_j × Chudnovsky cost at n), with both binary
  splittings written in the same C/GMP code (single-term leaves, CPU time, minimum of
  three runs);
* **η/b_j:** cost of the naive word-modexp head, also in Chudnovsky units.

Then

    cost(identity) / cost(Chudnovsky) ≈ Σ_j ( α_j κ_j + η / b_j ).

Measured values at n = 10⁶, where same-code Chudnovsky costs 0.342 s CPU
(`kappa_table_1e6.txt`, `headc_1e6.txt`):

| Series (X, d) | α | Digits/term | κ | Tail / Chud |
|---|---|---|---|---|
| 10, 1−i | 0.151 | 0.85 | 6.2 | 0.94 |
| 10², 1−i | 0.075 | 1.85 | 2.6 | 0.19 |
| 10³, 1−i | 0.050 | 2.85 | 1.4 | 0.069 |
| 10⁴, 1−i | 0.038 | 3.85 | 1.0 | 0.038 |
| 10⁶, 1−i | 0.025 | 5.85 | 0.71 | 0.018 |
| 10⁸, 1−i | 0.019 | 7.85 | 0.48 | 0.009 |
| 10², 7+4i | 0.453 | 1.09 | 8.5 | 3.84 |
| 10⁴, 7+4i | 0.227 | 3.09 | 2.7 | 0.61 |
| 10⁸, 7+4i | 0.113 | 7.09 | 1.3 | 0.14 |
| **Three-term:** 10, −2i | 0.301 | 0.70 | 9.8 | 2.95 |
| **Three-term:** 40, −1−i | 0.516 | 1.45 | 5.0 | 2.57 |
| **Three-term:** 100, 1−i | 0.075 | 1.85 | 2.7 | 0.20 |

Naive C heads cost 0.24 s, 0.11 s, 0.083 s, 0.069 s, 0.032 s and 0.024 s for
b = 1, 2, 3, 4, 6, 8. That is η ≈ 0.6–0.8 in Chudnovsky units. The three-term identity
totals 5.7 (tails) plus about 1.26 (heads), roughly **7× same-code Chudnovsky**.

For scale, y-cruncher-class code is about 3× faster than this GMP Chudnovsky
(Kagari 0.109 s against arb 0.39 s at 10⁶), so an identity needs a score of about 0.3
to matter in practice.

### M4. The exponent: α cannot go to 0

For a fixed identity, the α_j and b_j are constants, so the cost is
Θ(arctan-class binary splitting at Θ(n) digits), the same log exponent as
Chudnovsky. A better exponent needs n-dependent identities with Σα_j → 0, found at
negligible cost.

**Supply heuristic.** Let z = 10^b − d with y-smooth norm. With u = 2b ln10/ln y,
there are about ρ(u)·(area) such points, so

    α_min(b, y) ≈ ln u / ln y,

which tends to 1 − 1/ln y in the S-unit regime.

The data fit this (`smooth_supply_y1e3.txt`, non-real z only). For y = 10³ and
b = 3…9 the observed minimum α is 0.05, 0.125, 0.169, 0.217, 0.253, 0.226 and 0.254;
the prediction is 0.10, 0.14, 0.17, 0.20, 0.22, 0.24 and 0.26.

Larger y lowers α_min, with sporadic gems. For example 10⁸ − (1−i) has α = 0.019
(`smooth_supply_y1e4.txt`). But each such point brings many fresh primes; its norm
is 2·13·53·557·809·3313·4861. An identity needs J ≥ (distinct split primes) + 1
points that close the prime set, and random points at large y almost never share
primes. So the minimum of Σα over identities is a fixed constant, set by small
sporadic configurations. **LIVE-EXPONENT through the α-game: DEAD (heuristic,
data-supported).**

## Complexity

The model counts bit operations, with M(n) = O(n log n).

* **Leibniz–Euler.** O(N^γ log N · M(log N)) for the head plus the Euler numbers up to
  Θ(N/(γ−1)) digits. Done by boustrophedon that is about j\*²·D bit operations; by any
  method it costs at least π to that precision. The total is superlinear for every
  γ. This is worse than computing π.
* **α-game with a fixed identity.**
  * Heads: O(N log N · M(log N)) naive, or O(N log log N) word operations with
    attack log §18a.
  * Tails: binary splitting of the same class as Chudnovsky, O(N log³ N).
  * The exponent is unchanged; only the constant Σ(α_jκ_j + η/b_j) matters.

## Prototype and verification

The reference file is `/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt` (digit N
is `s[N+1]`). All commands run in this folder under `nice -n 10`, single-threaded.

```
python3 arb_baseline.py N                 # one fresh process per N  -> arb_baseline_run.txt
python3 leibniz_euler.py 1000:4 1000:5 1000:6 2000:4 2000:5 2000:6 5000:5 5000:6 5000:7 10000:6 10000:7
python3 alpha_game.py 1000 10000 100000 1000000                          -> alpha_game_run.txt
gcc -O2 -o tailbs tailbs.c -lgmp -lm && ./kappa_table.sh 999999         -> kappa_table_1e6.txt
gcc -O2 -o headc headc.c && ./headc 999999 <b> 1 3 1                    -> headc_1e6.txt
python3 smooth_supply.py 1000 700 ; python3 smooth_supply.py 10000 500   -> smooth_supply_y1e{3,4}.txt
python3 kappa_arb.py pi|atan ...                                         -> arb_atan_vs_pi.txt
```

Every window below matched the reference and was certified.

| N | Window | arb π, fresh process | Leibniz–Euler | α-game, three-term (Py) | Same-code Chudnovsky (Py) |
|---|---|---|---|---|---|
| 1 000 | 938095257201 | 0.006 s | 0.015 s (K = 5·10⁴) | 0.005 s | <0.001 s |
| 2 000 | 994657640789 | — | 0.042 s (K = 5·10⁴) | — | — |
| 5 000 | 156951623965 | — | 0.40 s (K = 5·10⁵) | — | — |
| 10 000 | 856672279661 | 0.002–0.025 s | 2.48 s (K = 5·10⁶) | 0.030 s | 0.001 s |
| 100 000 | 641260024379 | 0.026–0.035 s | — | 0.43 s | 0.023 s |
| 1 000 000 | 130927562832 | 0.39–0.46 s | — | 6.9 s | 0.57 s |

The Leibniz–Euler obstruction, measured (`leibniz_euler_run.txt`):

| N | K | Largest Euler number needed exactly |
|---|---|---|
| 5 000 | 5·10⁴ | 5 907 digits (1.18 N) |
| 5 000 | 5·10⁵ | 3 637 digits (0.73 N) |
| 5 000 | 5·10⁶ | 2 615 digits (0.52 N) |
| 10 000 | 5·10⁵ | 9 196 digits (0.92 N) |
| 10 000 | 5·10⁶ | 6 431 digits (0.64 N) |

**Cross-checks.**

* The C tails reproduce the Python tails exactly at n = 99 999 (identical 96-bit
  fractions).
* Python heads and tails match exact `Fraction` sums at n = 199.
* The C head matches the numpy head to within the truncation bound.

**Also measured.** arb's generic `atan(1/x)` costs 10–18× arb π at 10⁶ digits
(`arb_atan_vs_pi.txt`), and acb `hypgeom_2f1` is about 13× slower than plain binary
splitting on these tails. Library special functions are not usable for tails.

## Verdict

* **The 22 analytic and arithmetic wildcards (1–11 and 13–23) are DEAD**, each with
  a named obstruction. Mechanism 24 is a known tail trick (constant only), and
  mechanism 25 gave no measured gain.
* **Gaussian α-game: LIVE-CONSTANT only.** The exponent is dead (M4). The constant
  test is Σ_j(α_jκ_j + η/b_j) < 1 for same-code Chudnovsky, and about 0.3 against
  y-cruncher. The three-term identity scores about 7.
* **Leibniz–Euler: DEAD** with a measured obstruction. It is a correct and certified
  extractor, superlinear for every K.

## Next steps

1. **Give the search agent the objective Σ(α_jκ_j + η/b_j), not Σα.** Points with
   b ≥ 3 and |d| ≈ √2 have κ ≤ 1.4, which is the only regime where a win is possible.
   Candidate points with factorizations are in `smooth_points_factored.txt`, for
   example 999+i, 10⁴−2i (which shares 13 and 29 with 99+i), 99999+2i and
   99999999+i.
2. **Attack the B product.** The harmonic product B = Π(M+1+k) dominates every tail.
   A weighted version of the attack-log §18a prime-CRT reorganization, the open §18b,
   is the single lever on tail cost.
3. **Use prime-sieved heads (§18a).** Naive heads alone cost about 0.7/b of
   Chudnovsky at 10⁶.
4. **Stop opening analytic far-left routes.** By M1 they either fall into the α-game
   or need full-precision non-linear steps. The only unfunneled corner is degree-2
   Lerch rows, already PSLQ-empty in the repo.
