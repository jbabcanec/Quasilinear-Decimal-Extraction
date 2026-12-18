# Left-field campaign, 18 December 2026

**Question.** Can one certified decimal window of π at position N cost
O(N log^k N) with k below 2 (k = 1 is the open target in
[`open-problems/`](../../open-problems/))? Failing that, is there a
fundamentally new extraction route that beats computing the prefix?

Seven agents worked in parallel from a shared [brief](BRIEF.md). Each wrote a
report, code and raw output into its own folder. Every claimed digit window was
checked against an independent 2,000,000-digit reference computed with arb. The
orchestrator also re-ran the key claims at positions the agents never used.

## Bottom line

1. **No exponent gain for decimal π.**
   - Every route to a smaller k for decimal digits died, and each death has a
     named obstruction.
   - The best new mechanism is the "coreless" expansion at X = 10^b. It is at
     most a constant-factor method.
   - Every identity found is slower than computing π.
2. **Binary really is different.**
   - Hex digits of π cost O(n log log n) word operations once the BBP head is
     grouped by prime. That is O(n log n (log log n)²) bit operations, below
     AGM's Θ(n log² n). Checked to n = 10^6.
   - Plain BBP does *not* beat AGM in time.
   - The advantage needs the formula's base to match the output base (α = 0),
     and π has no such base-10 formula.
3. **The "N log² N extraction floor" in commit 858ea30 is wrong as stated.**
   - 10^N costs O(M(N)), exactly or modulo any O(N)-bit modulus.
   - The true statement: extraction never costs more than computation plus
     O(M(N)).
4. **Delta's lead over y-cruncher is mostly skipped radix conversion and the
   skipped final division.**
   - That share shrinks slowly as N grows.
   - A method that holds enough data to rebuild π in O(M(N)) cannot beat
     computation in the exponent (retention lemma).

## Why decimal is stuck

- **The 5^n factor.** frac(10^n π) = frac(5^n · frac(2^n π)), so a route
  through binary digits must pin about **2.32n bits** of π. That is roughly 70%
  of a full computation. The threshold was measured to within 2–8 bits up to
  N = 10^6.
- **The coreless family:**
  - With arguments X − d and X = 10^b, the modular head is near-linear.
  - The cost is a real-valued tail needing α_j·n digits, where
    α_j = log₁₀|d_j|/b_j.
  - **Zsigmondy:** every identity for π has some α_j > 0.
  - **Baker / subspace theorem:** over a fixed prime set, α → 1 as b grows.
  - **Smooth-number heuristic:** over growing prime sets, Σα stays bounded below
    by a constant.
  - So the tail is always a constant fraction of a computation.
- **Exhaustive searches:**

  | Search | Pool | Finding |
  |---|---|---|
  | Gaussian | 887k–3.5M direction classes, b ≤ 16 | Minimum Σα = **0.739**, Machin rescaled to bases 10 and 10⁴ |
  | Tail agent | 900k smooth points | Nothing with ≤ 4 terms and Σα ≤ 0.6 |
  | Rank test | Same pools | No identity of any length from terms each costing ≤ 0.30 of a π computation (≤ 5 split primes per term, factor base 10⁵) |
  | Literature scout | Lattice search | Best all-near-10^b identity has 7 terms and Σα = 1.63 |

  Every identity needs an expensive large-angle anchor at b = 1, such as
  10 + 2i, which alone costs about 0.48 of a π computation.
- **Other number fields are provably useless here.** In Q(√−D) with D ≠ 1,
  every argument series is Im(ω) times a rational series. A relation therefore
  gives π/Im(ω), for example 2π/√7, and never π itself. A certified extractor
  reproduced digits of 2π/√7 and 2π/√3 exactly to show this.
- **Measured.** These are single-thread runs on a shared machine.

  | N | FLINT 3.0.1 π + window | Coreless, three-term identity (head / tail) | Repo exact-core engine |
  |---|---|---|---|
  | 10^5 | 0.021 s | 0.027 s (0.005 / 0.020) | 0.023 s |
  | 10^6 | 0.390 s | 0.484 s (0.051 / 0.429) | 0.416 s |
  | 10^7 | 6.21 s | 8.78 s (0.57 / 8.20) | 6.27 s |

  - FLINT 3.0.1 is about 1.9× slower than the FLINT 3.6.0 the repo used before,
    so against a modern baseline the coreless engine is about 2.5× behind.
  - Real tails need less precision than the repo's exact cores: 1.00N, 1.39N and
    0.25N bits, against 2.27N, 1.65N and 0.42N. They still lose on time because
    the 1/m denominators inflate the splitting operands to 9–10× the precision.
- **25 far-left-field mechanisms were each killed** with a named obstruction:
  singular moduli, Hecke T₁₀, Mahler equations, Gross–Koblitz, theta sums,
  lattice-point floor sums, Galperin counts, Beatty sequences, patterned
  continued fractions, q-series at a nome of 10^−b, and more. The argument:
  - **Linear BBP-style formulas.** By the period conjecture and Baker, a
    formula linear in such series must express π through Gaussian angles,
    which is the coreless family.
  - **Non-linear routes** need full precision.
  - **Modular routes** carry π non-linearly.

## What is still worth doing

- **The one remaining lever.** Evaluate a Lerch-type tail
  Σ z^j/(m₀+j) to D digits in less than M(D)·log² D. Equivalently, compute the
  weighted prime-CRT correction Z_w of attack log §18b. Prime grouping only
  moves the harmonic denominators into Z_w; it does not remove them. Every
  coreless tail and the repo's exact cores are dominated by this product
  Π(m₀+1+j).
- **A practical constant.** A Pfaff transform of the 5-series tail cut its
  splitting time by 37% at 10^7 (3.77 s to 2.38 s). The same rewrite may carry
  over to the repo's exact-core engine.
- **A write-up.** The binary result (prime-grouped BBP below AGM) and the
  corrected floor are the clean, publishable pieces. Prior art for prime
  grouping in BBP-type sums should be checked first: Bellard and Gourdon group
  by prime in the decimal setting.

## Folders

| Folder | Agent | Verdict | Start with |
|---|---|---|---|
| [`floors-and-loopholes/`](floors-and-loopholes/) | Theory: floors, reductions, loopholes | DEAD for k < 2. Binary loophole confirmed | `REPORT.md`, `bbp_prime_grouped.py` |
| [`coreless-harness/`](coreless-harness/) | Certified extractor taking any identity as JSON (Python and C/FLINT), plus cost model | DEAD for the three-term identity. Harness validated on 2,228 windows | `REPORT.md`, `harness.py`, `costmodel.py` |
| [`gaussian-coreless-search/`](gaussian-coreless-search/) | S-unit search near powers of ten over Z[i] | DEAD. Minimum Σα = 0.739, best cost 1.33× FLINT π | `REPORT.md`, `rank_test.py` |
| [`other-fields-coreless/`](other-fields-coreless/) | Q(√−D), quadratic arguments, unbalanced bases | DEAD. Other fields give π/Im(ω) | `REPORT.md`, `extractor.py` |
| [`tail-and-exponent/`](tail-and-exponent/) | Fastest tail evaluators, whether α → 0 | DEAD for the exponent. Pfaff tails, κ measured | `REPORT.md`, `coreless.c` |
| [`wildcards/`](wildcards/) | 25 unconventional mechanisms | All DEAD except the coreless family | `REPORT.md` |
| [`literature-scout/`](literature-scout/) | Literature on Machin near 10^b, BGB scope, recent work | Coreless family not excluded, but no route to α → 0 | `REPORT.md` |

Large candidate pools and compiled binaries are not committed; the scripts in
each folder rebuild them. The reference digits came from
`flint.arb.pi()` at 2,000,100 digits.
