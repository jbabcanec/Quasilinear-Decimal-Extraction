# Left-field campaign: shared brief (18 December 2026)

Every agent in this campaign reads this file first.

## The problem

For position N (1-based after the decimal point) and width w (about 12), return

    W(N, w) = floor(10^w * frac(10^(N-1) * pi))

as w decimal digits. **Extraction** means the method never forms the prefix
integer floor(10^(N-1) pi) or the preceding decimal string. It must work from N
alone, with no stored digits and no precomputed tables. Table-building is
charged to the query. The answer must be **certified**: the method must detect
a window that sits too close to a carry and then retry with more guard digits.

**Cost model.** Count bit operations. M(n) = O(n log n) is the cost of
multiplying two n-bit numbers (Harvey and van der Hoeven). Division and square
root cost O(M(n)). Work is summed across all threads and includes retries.

## Where things stand

| Route | Bit cost for one window | Notes |
|---|---|---|
| Computing all of pi with the AGM (Brent–Salamin) | O(M(N) log N) = O(N log^2 N) | 50-year-old bound for the full prefix |
| Chudnovsky binary splitting (y-cruncher) | O(N log^3 N) | Top numbers are ~(3/47) N log N bits. The third log is weak in practice |
| Repo, weighted BBP (Paper I) | O(N log^(5/2) N) | Open Problem E core |
| Repo, Landen transform (Paper IV) | O(N log^2 N) | Matches AGM. Slow in practice (189 ms vs 25 ms at 1M) |
| Repo, Delta/Rapid (Paper II) | O(N log^3 N) | Full-precision Chudnovsky, then only the band of the last product. Beats y-cruncher by a constant factor at 1e8 |
| **Target** | **O(N log N) = O(M(N))**, or any smaller log exponent k | `open-problems/README.md`. Nobody can compute all of pi in O(M(N)) either |

The user's goal is either a smaller constant k in O(N log^k N), or a
**fundamentally new extraction route from far left field** that beats
full-prefix computation (y-cruncher) on speed. A large constant-factor win
from a genuinely new mechanism also counts. "Extraction cheaper than
computation" is the prize.

## One mechanism to know: the coreless expansion at X = 10^b

The repo already expands Gaussian logarithms at 10-smooth points.
See `RESEARCH_STATUS.md`, section "Expanding at a 10-smooth point" (around
lines 777–845), `validation/gaussian_expansion_search.py` and its output, and
`validation/three_term_identity_check.py`.

For a Gaussian integer z = X − d with |d| < X:

    arg(z) = −Im  sum_{m>=1} d^m / (m X^m)

Suppose an exact identity (k/4)·pi = sum_j c_j·arg(z_j) holds with
c_j ∈ Z and z_j = X_j − d_j. Multiply term m of series j by 10^n:

* With X_j = 10^(b_j), every term with b_j·m ≤ n is
  (Gaussian integer)·10^(n − b_j m)/m. Its fractional part needs only residues
  modulo m: one Gaussian modexp and one ordinary modexp, so O(log n) word
  operations. This is the **head**, about n/b_j terms. It is cheap and
  BBP-like.
* The **tail** m > n/b_j is a real number of size about |d_j|^(n/b_j). It needs
  only about **alpha_j·n digits of precision**, where
  alpha_j = log10|d_j| / b_j. No exact 2-adic or 5-adic "core" remains.
* For an unbalanced base X = 2^a 5^c, the leftover factor adds to alpha.
  For example arctan(1/5) at X = 5 has alpha = log10 2 = 0.301, plus
  log10|d|/max(a,c). Otherwise you pay an exact core, which is Open Problem E.

So the work is roughly the head (near-linear) plus sum_j(tail at alpha_j·n
digits). If an identity exists with **few terms, all bases exactly 10^b, and
small |d_j|**, the tail work is a fraction sum_j alpha_j of a full
computation. That beats computation by a constant factor and needs no exact
core. The repo's search allowed only d ∈ {i, ±1+i} and found **no** identity
with every argument next to a power of ten. Larger d has not been searched.
The repo's three-term identity
pi = 16 arctan(1/5) − 4 arctan(1/41) + 8 arctan(1/99) has
alpha ≈ 0.30, ≈ 0.5 and 0.075 as real tails.

This mechanism is a lead, not a result. Treat it critically. It caps out at a
constant factor unless alpha can be driven to 0 as N grows.

## Doors already closed: do not re-walk these without a new idea

Details are in `OPEN_PROBLEM_E_ATTACK_LOG.md` (§4 ladder, §15e negative intel),
`RESEARCH_STATUS.md` and `git log`.

* **Base-10 BBP formulas for pi** with bounded numerators. Machin-type ones
  are excluded (Borwein–Galway–Borwein 2004). Zudilin's arXiv:2409.10097
  "base 10" was self-retracted. Lattice searches for base-10 rows to height
  1e9 found nothing (`validation/decimal_rows.md`).
* **Binary splitting tree rearrangement.** The third log is intrinsic to
  tree-merging (`validation/band_tree.md`). Reduced trees and more complete
  cancellation do not remove it.
* **Products** (Wallis, Gamma, AP-products). Crackable products converge like
  1/n.
* **Single rational approximants and continued fractions.** pi's continued
  fraction is unpatterned, and the "approximant redundancy" grows like log N.
* **AGM and other iterations.** Perturbations mix globally, and no windowed
  step is known.
* **Proof-system folding (FRI etc.)** is precision-uniform, about N^2.
* **Kedlaya–Umans multipoint, Kuznetsov/trace formula, the Dedekind/reciprocity
  cascade, Umans–Wang covers, Graeffe, Baur–Strassen, FMM, BSGS, Faulhaber,
  Iwasawa.** Each died with a named obstruction (attack log §§13–17).
* **Isolated terms of P-recursive sequences and modular values.** The √N
  barrier (Chudnovsky, BGS) is unmoved.
* **CRT/residue representations.** Converting residues back to a positional
  window equals the open "CRT-to-positional" problem (commit 266b897).
* **Randomness and learning on the digit stream** behaved like coin flips.
* **Wave filters, rotation dynamics and Galperin-style collisions**
  (`validation/wild_dynamics.md`), **Gaussian logarithms in sublinear space**
  (Paper III) and **cyclotomic variants**.
* **Quantum.** Amplitude estimation costs 1/eps, which is exponential here.
* **1/pi series (Ramanujan, Chudnovsky)** give 1/pi or carry an irrational
  prefactor (√10005). Turning 1/pi into pi needs full-precision division.

A suspected error worth checking: commit 858ea30 claims an "extraction floor"
of N log^2 N because "10^N needs log N squarings at M(N)". Computing 10^N
**exactly** by repeated squaring costs O(M(N)) in total, because the sizes
double. Only modular powering at a fixed N-bit modulus costs log N·M(N).

## Rules for every agent

1. **Honesty over hype.** Each verdict is one of:
   **LIVE-EXPONENT** (a provable or credible smaller k),
   **LIVE-CONSTANT** (a measurable constant-factor win over full computation),
   or **DEAD** (with the precise obstruction named). An idea that would also
   compute *all* of pi faster than AGM is an extraordinary claim. Check it
   twice and say so.
2. **Prototype what you claim.** Any extraction scheme must reproduce real
   digits. Use the reference file
   `/tmp/claude-0/s/048151319241/scratchpad/pi_2M.txt`: it holds "3." followed
   by 2,000,000 digits, so the digit at 1-based position N is `s[N+1]`. Check
   several positions up to at least 1e4. Go to 1e5 or 1e6 when timing matters.
3. **Complexity claims** state the model, name the dominant term and separate
   exponent changes from constants.
4. **Environment.** Python 3 has mpmath, gmpy2, sympy, numpy and python-flint
   (`flint.arb`, `flint.fmpz`). C/C++ have g++ 13, GMP (`-lgmp`), MPFR and
   FLINT 3.0.1 (`-lflint`). PARI/GP is available as `gp`. The machine has
   **4 cores shared by about 7 agents**. Run heavy jobs with `nice -n 10`,
   single-threaded, and keep any single run under about 10 minutes. Don't
   install anything big.
5. **Files.** Write only inside your own folder `experiments/left-field/<your-slug>/`.
   Do not modify any existing repository file, and do not git commit or push.
   Put a `REPORT.md` there with these sections: Idea · Why it is not a closed
   door · Mathematics · Complexity · Prototype and verification (exact
   commands and output) · Verdict · Next steps.
6. **Final message** (≤ 350 words). Start with the verdict line, then give the
   key numbers, the files written and the one thing the orchestrator should
   know.
