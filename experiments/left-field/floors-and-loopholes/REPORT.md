# Floors and loopholes: what extraction can and cannot buy

Agent slug `floors-and-loopholes`, 18 December 2026. This is a theory report with small numerical checks.
Everything is in this folder. No repository file was modified.

**Verdict: DEAD for a smaller exponent (k < 2) in every class that contains a known
method.** The result is a conditional theorem (§4). The constant-factor route is
quantified in §3. It needs an identity that no known identity comes close to.
The "extraction floor" of commit 858ea30 is **false as stated**. §1 gives the
corrected statement.

Notation: n = N−1, w = 12, M(n) = O(n log n), log = log₂ unless marked.
Compute_c(p) is the bit cost of a binary approximation of c with error 2^−p.

---

## Idea

Turn the mission's four questions into statements that are either proved or clearly
labeled as conditional:

1. Where a log N × M(N) cost really arises in extraction, and where it does not.
2. When extraction can be cheaper than computation at all. Answer: only by being *lossy*.
   Every lossy route for decimal π leaves a *residual* of Θ(N) digits that must
   be evaluated as a transcendental number.
3. The exact constant-factor bookkeeping for the coreless family. This gives
   "head + Σ α_j κ_j × computation" with measured κ_j.
4. A conditional lower bound covering every known method, together with the precise
   escape hatches a k = 1 method would need.

## Why it is not a closed door

None of this re-walks a closed door. The BRIEF itself flags the 858ea30 floor as a
suspected error. The retention lemma, the 5^n window theorem, the head–tail
decomposition, the "no tail-free identity" theorem and the conditional lower bound
are statements *about* the doors. They explain why they close, and they give the
exact condition under which a new door could open. §17 of the attack log proves a
floor in a different model (merge forests for V). §18d says its unrestricted
version needs repair. The model in §4 here is independent of it and simpler.

---

## Mathematics

### 1. Audit of the floor (commit 858ea30)

**Prop 1.1 (exact powers).** 10^N costs O(M(N)). Repeated squaring has sizes
2^j log₂10, and Σ_j M(2^j s) ≤ 2 M(2^J s) because M(2x) ≥ 2M(x).

**Prop 1.2 (powers modulo an O(N)-bit modulus).** Let log q = Θ(N) and E = O(N).
Then 10^E mod q costs **O(M(N))**: form 10^E exactly (O(M(N)), about 3.32N bits),
then do one division (O(M(N))). Square-and-multiply modulo q costs Θ(log E)·M(N),
which is a wasteful implementation and not a floor. A Θ(log N)·M(N) powering cost is
forced only when E·log(base) ≫ log q·log E, that is, when the exponent is
exponentially larger than the modulus. No extraction route needs that.
*Measured (gmpy2):* `pow(10,N,q)` / `10**N % q` = 13.5, 14.3, 15.1, 20.1 at
N = 10^4, 10^5, 10^6, 3·10^6. The residues are equal, and the ratio grows like log N.

**Lemma A (finish without a prefix).** Let A = ⌊2^p c⌋ with p = n + L and
L = ⌈n log₂5 + (w+g) log₂10⌉. Put y = 5^n·(A mod 2^L) mod 2^L. Then
frac(10^n c) ∈ [y − 2·5^n, y + 2·5^n]/2^L (mod 1). The window is certified when both
ends fall in one decimal cell. Cost: O(M(N)). The step uses a *low* product modulo
2^L, so ⌊10^n c⌋ is never formed. Hence

  Extract_c(N) ≤ Compute_c(N log₂10 + O(g)) + O(M(N)) per pass.

Over all N the guard needed is g ≤ (μ(c) − 1)(n + w) + O(1). With μ(π) ≤ 7.103
(Zeilberger–Zudilin 2020) and guard doubling, worst-case Extract_π(N) = O(Compute_π(N)).
Typical positions need O(1) retries. *Verified at 11 positions from 1 to 1,999,988
against `pi_2M.txt`.*

**Corrections to 858ea30.**

| Claim in 858ea30 | Correct statement | Evidence |
|---|---|---|
| "applying 10^N = log N squarings at M(N) = N log² N" | 10^N costs O(M(N)), both exactly and modulo any O(N)-bit modulus | Props 1.1–1.2, measured |
| √2 extracts "at the floor" N log² N | √2 extraction is **Θ(M(N))**. The Pell unit is built by squaring in Z[√2] with doubling sizes, then the O(M(N)) finish. This equals the cost of computing √2. | `floor_audit.py` (3), N ≤ 10^6 |
| e "attains the floor" because of one modexp | e extraction is **O(M(N) log N)**. The log is the **binary-splitting depth** for Σ1/k! (or the CF matrix tree). Each level has O(N) bits because e is an E-function. The powering step is O(M(N)). This equals the known cost of computing e. | `floor_audit.py` (2), N ≤ 3·10^5 |
| "N log² N is the extraction floor for all methods" | **No power-of-ten floor exists.** No lower bound beyond trivial ones is known for extraction in a general model. What is true is the conditional statement of §4. | §4 |

The "redundancy" numbers in 858ea30 are a correct diagnosis of the *third* log:
binary-splitting top size per answer bit is 1.0 for √2, tends to 1 for e, and grows
like log N for π Chudnovsky (G-function versus E-function series). They describe
computation, not extraction. The "fifth paradigm" (a cheap O(N)-bit approximant
p/q) is computation as well, by Lemma R below.

**Corrected floor statement.**
(a) Extract_c(N) ≤ Compute_c(N) + O(M(N)) for every constant c (Lemma A). Powers of
ten cost O(M(N)) and never create a log factor.
(b) Every known decimal extraction of π costs Ω(M(N) log N) for a structural reason,
not because of the power. Each method either retains π-grade information (Lemma R) or
evaluates a residual transcendental quantity to Θ(N) digits (Theorems D and E).
(c) Therefore N log² N is "AGM parity" for π. It is a floor only conditionally, under
the AGM-optimality hypothesis H of §4.

### 2. Extraction versus computation

**Lemma R (retention).** Suppose an algorithm, at some step, holds data from which an
approximation of π with error < 10^−(N−c) follows in O(M(N)) bit operations. Then
Compute_π(N−c) ≤ (cost so far) + O(M(N)).

*Consequences.* Delta, Rapid and Next hold x ≈ 2^P·426880/S. From x, π follows with
one square root and one division, so these engines are **computation-grade**. Their
total advantage is bounded by the skipped finish (O(M(N))), the skipped radix
conversion (O(M(N) log N)) and engineering. Against an O(N log³N) splitting this
fraction tends to 0 like 1/log N. The approximant paradigm, AGM, Landen (Paper IV)
and every "full-precision then band" scheme are computation-grade too. **A method can
beat computation in exponent only if it is lossy**, meaning it never holds a
π-determining state.

**Theorem B (5^n window: binary routing).** For n ≥ 0,

  frac(10^n π) = frac(5^n x),  x = frac(2^n π),

because 5^n⌊2^n π⌋ is an integer. The map y ↦ frac(5^n y) sends every interval of
length 5^−n onto [0,1). Hence:

- (B1) An algorithm whose certificate has the form "x ∈ I" certifies the w-digit
  window only if |I| ≤ 5^−n·10^−w. It must determine **n log₂5 + w log₂10 ≈ 2.32n
  bits** of π after binary position n. That is 69.9% of the 3.32n bits of a full
  computation.
- (B2) Conversely, such a window plus O(M(n)) gives the decimal window (Lemma A).
  Binary-routed decimal extraction therefore *equals* binary-window extraction of
  length 2.32n.
- (B3) Measured threshold (`window_lemma.py`), with L = n log₂5 + w log₂10 + g. At
  N = 10^3, 10^5, 10^6 the window is first certified at g = 8, 2 and 8, and never at
  g ≤ 0. The certificate uses a conservative ±2·5^n error. The midpoint first becomes
  correct at g = 4, −2 and 2. L/n = 2.3220 at N = 10^6, against log₂5 = 2.3219.
- (B4) In tail language (Theorem D), a BBP-type series in base 2^a with bounded
  numerators has decimal tail fraction α = log₁₀5 = 0.699. In the repo this is the
  2-adic core V with J_max ≈ 2.32N. Its series gain 4 bits per term, so per digit it
  is more expensive than Chudnovsky (κ ≈ 3, so ακ ≈ 2). **Binary routing cannot give
  even a constant-factor win.**

**Theorem D (head–tail decomposition: coreless family).** Take an identity

  π = Σ_j c_j·Im L_j,  L_j = Σ_{m≥1} d_j^m/(m X_j^m),  X_j = 2^{a_j}5^{c_j},

with Gaussian d_j, |d_j| < X_j and c_j ∈ Z[1/10]. Put M_j = ⌊n/max(a_j,c_j)⌋. Then

  frac(10^n π) = frac( Σ_j c_j·Im[H_j + T_j] ),
  H_j = Σ_{m≤M_j} (10^n d_j^m X_j^{−m} mod m)/m      (Gaussian residues: the head)
  T_j = Σ_{m>M_j} 10^n d_j^m/(m X_j^m),  |T_j| ≤ C_j 10^{α_j n},

  **α_j = 1 − log₁₀(X_j/|d_j|) / max(a_j, c_j).**

That is, 1 minus (decimal decay per term) / (decimal shift absorbed per term). For
X = 10^b this gives log₁₀|d|/b. For X = 5 with |d| = 1 it gives log₁₀2. For X = 16 it
gives log₁₀5.

- (D1) **The head is not the obstacle.** CRT p-primary grouping needs one modexp per
  prime and O(1) word operations per (prime, term) incidence. That gives
  O(n log log n) word operations, or O(n log n (log log n)²) bit operations.
  Sources: the repo's `validation/nlogn_reduction_2026-12-14.md` §3 and attack log
  §18a. `bbp_prime_grouped.py` shows the mechanism and checks it.
- (D2) Tail j needs D_j = α_j n + log₁₀|c_j| + w + g significant digits of a Lerch value
  d^M·Φ(d/X, 1, M+1). Binary splitting costs O(M(D_j log n) log D_j). Each term carries
  log₂(n/b) bits, which is the third log. No AGM-type method is known for Φ(z,1,a)
  with a ≈ n. Its closed form needs the head partial sum as an exact real.
- (D3) Hence **Extract_I(n) = Õ(n) + Σ_j G_j(α_j n)**. Extraction is a head plus
  computation-type work on a δ_I = Σα_j fraction of the digits.

**Theorem E (no identity is tail-free).** Every identity of the Theorem D form for a
nonzero multiple of π/4 has max_j α_j > 0.
*Proof.* α_j = 0 forces X_j = 10^{b_j} and |d_j| = 1, so the non-real arguments are
10^b ± i. Let e_b be the net exponent of 10^b + i, with 10^b − i counted negatively.
Some e_b ≠ 0, otherwise the angle sum is 0. Take the largest such b. By Zsigmondy,
10^{4b} − 1 has a primitive prime p. Then 10^{2b} ≡ −1 (mod p), so p | 10^{2b}+1,
p ≡ 1 (mod 4) and p = ϖϖ̄. Also p ∤ 10^{2b′}+1 for b′ < b, since ord_p 10 = 4b, and
ϖ divides exactly one of 10^b ± i. So v_ϖ − v_ϖ̄ of Π z_j^{c_j} equals ±e_b·v ≠ 0.
But an angle sum in (π/4)Z forces Π z_j^{c_j} ∈ R·(1+i)^k·(units), whose ϖ- and
ϖ̄-valuations agree. Contradiction. This is consistent with Borwein–Galway–Borwein
2004. ∎

**Prop E′ (Baker: large bases cannot have small tails over a fixed prime set).** Let
S be a fixed finite set of Gaussian primes. If z = 10^b − d is an S-unit, then
α(z) ≥ 1 − (C(S)·log₁₀b + O(1))/b, with C(S) effective.
*Sketch.* Λ = Log(z/10^b) is a nonzero linear form in logarithms of the primes in S,
of 10 and of i, with integer coefficients O(b). Baker–Wüstholz gives
|Λ| ≥ b^{−C(S)}, and |Λ| ≈ |d|/10^b. So families with α → 0 need |S| → ∞. Every new
split prime must be balanced across terms (the Theorem E mechanism), so the term
count J grows as well.
*Measured supply* (`smooth_budget.py`): consider non-real z = 10^b − d with α ≤ 0.30
and every Gaussian prime factor of norm ≤ B. For B ≤ 101 there are **none for
b ≥ 4**. There are 2 at b = 1 (10 ± i), 6 at b = 2 and 2 at b = 3. With B = 1009 and
α ≤ 0.40, many exist (334 at b = 4, minimum α = 0.125). But a generic relation then
needs about 82 terms.

**Theorem F (the genuine binary loophole, upper bound).** Hex or binary digits of π at
position n cost O(n log log n) word operations, which is O(n log n (log log n)²) bit
operations. Method: BBP with prime grouping. This is below every known computation of
π (AGM: Θ(n log² n) bit operations, n log n word operations with w = Θ(log n)).
Here k is 1 + o(1) against 2. Note that *naive* BBP, with one modexp per term, costs
Θ(n log n) word operations, which is exactly AGM's word-RAM cost and a log log factor
worse than AGM in bits. **So "BBP beats computation" needs the prime grouping. The
exponent gap does not come from BBP alone.** What makes it possible is α = 0 in the
matching base, so no residual is left.
*Verified* to n = 10^6 against MPFR. The modexp count against naive is 1.20, 0.91,
0.73, 0.61 at n = 10^3..10^6, falling like c/ln n. Incidences per n are 7.7, 8.7, 9.4,
10.0, which matches 4·ln ln n + O(1).

**2(c) Which structure gives k < 2.** Combine R, D, E and E′. A decimal method has
k_extract < k_compute only if

- (i) it is lossy (Lemma R), and
- (ii) its residual precision is D_n = o(n). For k = 1 that means D_n = O(n/log n) if
  the residual can be evaluated in AGM style, or O(n/log² n) with binary splitting.

**Known loopholes** where extraction really is cheaper than computation:

| Loophole | Scope | Why it works |
|---|---|---|
| Base-matched BBP with prime grouping (binary π, log 2; decimal log(10/9), arctan(10^−b)) | Exponent, k ≈ 1 | α = 0 in that base |
| Explicit-digit constants (rationals, Liouville, Lambert series Σ f(k)10^−k, e in factorial base) | Exponential gain | Digits are local |
| Space (BBP O(log n)) and embarrassing parallelism | Not time | |
| Skipping radix conversion, O(M(N) log N) against O(M(N)) by Lemma A, and skipping the final division | Lower order; about 10–25% at 10^8 | Most of Delta's lead over y-cruncher |

For decimal π, case 1 is closed (Theorem E and BGB). Case 2 would need π in the span
of Lambert-type values at 10-smooth nomes. Modular transformations put π *into the
nome*, which is closed as the Dedekind/modular door.

### 3. What constant k is reachable

For identity I at position n, compared with a Chudnovsky binary splitting at n digits:

  **R_I(n) = h(n) + Σ_j γ_j·α_j·κ_j(n)**

- h ≈ 0.02–0.1 is the head share (repo: word residues 0.10 s at 10^7 with AVX2).
- γ_j ∈ [1, ≈2.5] is the cost of Gaussian against real tail arithmetic. It is 1 for
  d = 1 ± i, which reduces to real series.
- κ_j is the cost per digit of tail j relative to Chudnovsky. Measured values, and
  the model ρ_tail/ρ_chud with ρ = top bits per output bit:

| b | \|d\| | α | κ @10^6 | κ @4·10^6 | κ @10^8 (extrap.) | **α·κ @10^8** |
|---|---|---|---|---|---|---|
| 1 | 2 | 0.301 | 7.58 | 6.72 | 7.5 | **2.27** |
| 2 | 2 | 0.151 | 1.72 | 1.83 | 1.8 | **0.28** |
| 2 | 3 | 0.239 | 2.46 | 2.36 | 2.5 | **0.60** |
| 3 | 2 | 0.100 | 1.08 | 1.14 | 1.1 | **0.11** |
| 3 | 5 | 0.233 | 1.69 | 2.25 | 2.0 | **0.47** |
| 6 | 2 | 0.050 | 0.37 | 0.43 | 0.39 | **0.02** |
| 6 | 30 | 0.246 | 0.81 | 1.15 | 0.96 | **0.24** |
| X=5 (arctan 1/5) | 1 | 0.301 | 5.8 | 8.0 | | **≈2.1** |

- **Third log.** Both the tail (log₂(n/b) bits per term) and Chudnovsky (3 log₂K bits
  per 47 bits) carry it, so it cancels in the ratio. Asymptotically
  κ_j → 4.73/(b_j(1 − α_j)), so **α_j κ_j ≈ 4.73·log₁₀|d_j| / (b_j²(1−α_j))**.
  The base exponent b enters *quadratically*.
- **Known identities.** The three-term identity 16 arctan(1/5) − 4 arctan(1/41) +
  8 arctan(1/99) with real tails gives R ≈ 2.1 + 1.8 + 0.16 ≈ **4.1**. The X = 10
  cyclotomic-split identity (α = 0.30, 0.15, 0.24, all at b = 1) gives R ≈ **4.7**.
  Both are about 4× *slower* than computation.
- **Delta's ceiling.** Delta is computation-grade (Lemma R). At 10^8 it runs at
  0.75–0.88× of y-cruncher's total (per-pair ratios in `validation/delta.md`, median
  about 0.82) and 0.89–0.95× of y-cruncher's fastest π stage alone (3.418 s), before
  base conversion. That lead is the finish plus conversion plus engineering, and it tends to 0
  asymptotically.
- **Threshold.** A coreless identity beats Delta only if **Σ_j γ_j α_j κ_j ≲ 0.8 − h**.
  In practice that means at most about 3 terms, all with b ≥ 2 and |d| ≤ 2, or b ≥ 6
  with |d| ≤ 30. For example, two b = 2 terms with |d| = √2 plus one b = 3 term with
  |d| = 2 gives R ≈ 0.5, about a 2× win. Prop E′ and the supply table say such
  arguments exist only at b ≤ 3 for small prime sets. That leaves the question to an
  exhaustive search among a handful of candidates (the `gaussian-coreless-search`
  agent's job).

### 4. Conditional lower bound: k = 2 is optimal for every known class

**Hypothesis H (AGM optimality, residual form).** For fixed (X, d) with α > 0,
computing the tail T(n) to absolute precision 1 needs Ω(M(D) log D) bit operations,
with D = αn. The same holds for D digits of π and for the p-adic analogues (exact
cores). This is unproved. It is the standard belief, since no transcendental constant
of this kind is known in o(M(D) log D).

**Model HT.** The algorithm fixes one identity of Theorem D type (or BBP type, or
with exact p-adic cores). It computes the head by *any* means and each tail or core as
a number by any means, then adds.

**Theorem C.** Under H, every algorithm in HT costs Ω(N log² N) bit operations, and so
does every computation-grade algorithm.
*Proof.* For HT, Theorem E gives some α_j > 0, and that residual alone costs
Ω(M(α_j n) log n) by H. For computation-grade algorithms, Lemma R plus H gives the
same bound. ∎

*Coverage.* AGM and Brent–Salamin; Landen (IV); Chudnovsky Rapid, Delta, Next,
compact and fold; approximants (858ea30); Machin, three-term and cyclotomic split
with exact cores; weighted BBP (I: 2-adic core of 0.699n digits); and the packed
√n-angle construction, whose residual angle needs full n-digit precision. In other
words, **every method in the repo and in the literature known to me.**

**Escape hatches. A k < 2 method must take one of these:**

1. A *growing* identity family with residual o(n). By Prop E′ the prime set must grow,
   and the supply–sparsity tension makes this implausible.
   *Conjecture (positive decimal defect):* inf over all identities I of Σ_j α_j(I) > 0.
2. Refute H for some residual. That would likely also speed up computing π, which is
   an extraordinary claim.
3. A lossy method that is not of head–tail form. None is known.

---

## Complexity (summary, bit model, M(n) = n log n)

| Object | Cost | Exponent |
|---|---|---|
| 10^N exactly, or mod an O(N)-bit q | O(M(N)) | 1 |
| Finish from a binary approximation (Lemma A) | O(M(N)) | 1 |
| √2 extraction | Θ(M(N)) | 1 = compute |
| e extraction | O(M(N) log N) (tree depth) | 2 = compute |
| Binary π digit, BBP + prime grouping | O(N log N (log log N)²) | **1+o(1) < 2** |
| Binary π digit, naive BBP | Θ(N log² N log log N) | 2+ |
| Decimal head (any coreless identity) | O(N log N (log log N)²) | 1+o(1) |
| Decimal residual, fixed identity | Σ_j G(α_j N): O(N log³ N) by BS | 3 by BS, ≥ 2 under H |
| Decimal π, all known methods | ≥ Ω(N log² N) under H | 2 |

---

## Prototype and verification (exact commands and output)

All runs were single-threaded under `nice -n 10` on the shared 4-core machine. Times
are minima of 3 runs where marked. Folder:
`/home/user/Quasilinear-Decimal-Extraction/experiments/left-field/floors-and-loopholes/`.

1. `python3 floor_audit.py big` → `floor_audit_output.txt`
   ```
   N=1e6  pow(10,N,q) 0.4137 s   10**N % q 0.0274 s   ratio 15.1  equal True
   N=3e6  pow(10,N,q) 1.5819 s   10**N % q 0.0788 s   ratio 20.1  equal True
   e  N=300000  BS 0.0298 s  finish 0.0113 s  869035193856 = mpmath  OK (certified)
   sqrt2 N=1000000  Pell 0.0231 s finish 0.0485 s  390646281364 = isqrt  OK
   ```
2. `python3 window_lemma.py` → `window_lemma_output.txt`. Lemma A windows match
   `pi_2M.txt` at N = 1, 2, 50, 1000, 12345, 99999, 100000, 314159, 777777, 10^6 and
   1,999,988 (all OK). MPFR π at 6.64M bits took 2.05 s; all finishes together took
   0.064 s. Threshold rows at N = 10^6: g = −24, −8, −2, 0 give wrong midpoints and no
   certificate; g = 8 and 24 give a certified `130927562832`.
3. `python3 bbp_prime_grouped.py 1000 10000 100000 1000000` → `bbp_prime_grouped_output.txt`
   ```
   n        std modexp grp modexp ratio  incidences inc/n  grouped hex   MPFR hex
   1000     3998       4791       1.198  7717       7.717  49f1c09b0753  49f1c09b0753 OK
   10000    39998      36430      0.911  86507      8.651  8ac8fcfb8016  8ac8fcfb8016 OK
   100000   399998     292519     0.731  940822     9.408  35ea16c40636  35ea16c40636 OK
   1000000  4000000    2441167    0.610  10045307   10.045 6c65e52cb459  6c65e52cb459 OK
   ```
   The naive and grouped heads agree exactly as residues for n ≤ 10^5.
4. `gcc -O2 -o $SCRATCH/bs_tail bs_tail_vs_chud.c -lgmp -lm; python3 kappa_sweep.py 1e6 4e6`
   → `kappa_sweep_output.txt` (Chudnovsky BS 0.267 s at 10^6 and 1.592 s at 4·10^6;
   full table in the file). `python3 kappa_model.py` → `kappa_model_output.txt`
   (extrapolation to 10^8).
5. `python3 smooth_budget.py` → `smooth_budget_output.txt` (supply table of §2, Prop E′).

Caveats: timings come from a loaded shared machine, with about ±25% noise before
taking minima. κ compares *plain* GMP splitting on both sides. y-cruncher's constants
differ, but both series types benefit similarly. Tails use real d. γ is estimated, not
measured.

## Verdict

- **Floor of 858ea30: refuted as stated.** Powers of ten cost O(M(N)). The surviving
  statement is the conditional Theorem C.
- **Exponent (k < 2) for decimal π: DEAD in every class containing a known method.**
  Theorem C is conditional on H. The named obstruction is the *positive decimal
  residual*: Zsigmondy/BGB force α > 0 for every identity, and Baker forces α → 1 for
  large bases over any fixed prime set. With prime grouping the head is already
  near-linear. The residual is the whole game.
- **Binary is different.** BBP plus prime grouping is k = 1 + o(1), a genuine
  extraction-beats-computation loophole. Decimal equals binary plus a 0.699n-digit
  residual (Theorem B).
- **Constant: LIVE only above a quantified bar.** That bar is Σ γ α κ ≲ 0.8, roughly
  Σ log₁₀|d_j|/b_j² ≲ 0.17. Known identities sit at R ≈ 4–5, about 4× slower than
  computation.

## Next steps

1. Hand the threshold to the identity search. Score candidates by
   R = h + Σ γ_j α_j κ_j using the table above. Only relations with at most about
   3–4 terms, b ≥ 2 and |d| ≤ 2–3 can matter.
2. Measure γ for genuinely Gaussian d. Measure h for the prime-grouped head at 10^8.
3. A clean open subproblem for k < 2 that is not on the closed list: an
   O(M(D) log^{1−ε} D) evaluation of a single Lerch tail Φ(d/10^b, 1, a) with
   a ≈ n/b. By Theorem C, nothing else in head–tail form can move the exponent.
4. Optionally, write Theorem F (binary π digit in O(n log log n) word operations) as a
   short note. The method combines classical pieces (BBP 1997; prime grouping as in
   Bellard, Gourdon, and repo §18a), so no novelty is claimed. The *comparison* with
   AGM (naive BBP does not beat AGM in exponent) is worth stating explicitly.
