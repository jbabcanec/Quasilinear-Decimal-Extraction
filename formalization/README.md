# Lean formalization of certified decimal digit extraction of pi

1 December 2026. Lean 4.33.0, mathlib v4.33.0.

This directory defines one program, `certifiedExtract`, and proves two
theorems about it. The first says that it returns the requested decimal
digits of pi at every position, with no hypothesis. The second says that
its cost is `O(N log^(5/2) N)` bit operations. The second theorem is
conditional in two ways, both stated below: the cost is counted in a
bit-cost model whose charges are fixed by definition, and one published
bound on rational approximations to pi is taken as a hypothesis.

Nothing is assumed by `sorry` or by a new axiom. The axiom audit allows
only `propext`, `Classical.choice` and `Quot.sound`.

## The two theorems

Both are in [BBP/Main.lean](BBP/Main.lean).

```lean
def certifiedExtract (N w : ℕ) : Cost ℤ :=
  extract sieveFactorizer sieveFactorizer_valid N w

theorem certifiedExtract_correct (N w : ℕ) :
    (certifiedExtract N w).val =
      Int.floor ((10 : ℝ) ^ w * Int.fract ((10 : ℝ) ^ (N - 1) * Real.pi))

theorem certifiedExtract_isBigO (w : ℕ) (hirr : IrrationalityMeasureEight) :
    (fun N : ℕ => ((certifiedExtract N w).cost : ℝ)) =O[Filter.atTop]
      (fun N : ℕ => (N : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ))
```

`N` is the decimal position, with the first digit after the point at
position 1, and `w` is the number of digits wanted. The value is the
integer `⌊10^w frac(10^(N-1) π)⌋` of the manuscript, equation
`eq:window`. Subtraction on natural numbers makes `N = 0` read the same as
`N = 1`. `certifiedExtract_cost` gives the same bound with natural
numbers: for each `w` there are `C` and `N₀` with cost at most
`C N L² u` for all `N ≥ N₀`, where `L` is the bit length of `N` and
`u = ⌊√L⌋ + 1`.

The program runs. Evaluating `(certifiedExtract N w).val` in Lean gives
14159, 41592, 58979 and 05820 at positions 1, 2, 10 and 50 with `w = 5`,
982148 and 644288 at positions 100 and 200 with `w = 6`, and 43305727 at
position 400 with `w = 8`. These agree with digits of pi computed
separately from Machin's formula. The evaluation is a sanity check on the
definitions and plays no part in the proofs.

## What the cost theorem assumes

### The cost model

A program is a value of `Cost α`: a result together with a number of bit
operations. Programs are built from the primitives below by sequencing and
structural recursion, and the cost of a program is the sum of the charges
of the primitives it runs. These are all the primitives. They are defined
in [BBP/CostModel.lean](BBP/CostModel.lean) and
[BBP/Factor.lean](BBP/Factor.lean), plus `absC` in
[BBP/BlockAlg.lean](BBP/BlockAlg.lean).

| Operation | Charge |
| --- | --- |
| add, subtract, compare, absolute value (integers) | sum of the operand bit lengths |
| shift left by `k`; write `2^k` | bit length plus `k`; `k + 2` |
| multiply, divide, remainder (integers) | `mulCost b` for total operand length `b`, with `mulCost b = b * size b` |
| add, subtract, compare (naturals) | `size x + size y + 2` |
| multiply, divide, remainder (naturals) | `mulCost (size x + size y + 2)` |
| modular inverse | `mulCost b * size b` with `b = size x + size m + 2` |
| route records by key into `n` groups | (total bit length of the records `+ n`) times the bit length of (number of records `+ n`) |
| `tick c` | `c` |

Here `size b` is the bit length of `b`, so `mulCost b` is `b log b` up to
rounding. The charges stand for published results: multiplication in
`O(b log b)` (Harvey and van der Hoeven), division by Newton iteration at
the cost of a multiplication, a modular inverse by a fast extended gcd,
and routing by a merge sort. Lean does not prove that a multitape Turing
machine attains these charges. A constant factor in any charge changes
only the constant `C`.

Everything else is derived from these primitives, including the block
sieve and the list of primes ([BBP/Sieve.lean](BBP/Sieve.lean)), modular
powering, and the three product trees.

The embedding is shallow. Lean checks that the stated cost is the sum of
the charges the program incurs. It does not check that every step of a
real machine is charged. Three kinds of work carry no charge of their own:
control flow and tests against zero, writing a result once or appending
lists, and arithmetic on the parameters of a pass (`L`, `u`, the block
length, the cutoff), which are numbers of `O(log N)` bits handled a
bounded number of times. Index arithmetic that happens once per term or
per block is charged through explicit `tick`s. A count by hand gives
`O(N log N)` primitive calls in a pass, each with `O(log N)` bit operations
of uncharged control, so `O(N log² N)` in all, and the data moved between
calls is no larger than the data the calls were charged for. That count is
made by reading the programs, not by Lean. The programs are short: the
definitions in `CostModel`, `Trees`, `BlockAlg`, `Family`, `Extract`,
`Factor`, `Sieve`, `FactorGroup` and `FactorValid`.

The outer loop doubles the guard until the integer stopping test passes.
Its cost is the sum of the costs of the passes it runs. Lean needs a bound
on the number of passes to define the loop, and takes it from the proof
that some pass succeeds.

### The hypothesis on pi

```lean
def ApproxBound (q : ℕ) : Prop :=
  ∀ p : ℤ, 1 / ((q : ℝ)) ^ 8 < |Real.pi - (p : ℝ) / q|

def IrrationalityMeasureEight : Prop := ∃ q₀ : ℕ, ∀ q : ℕ, q₀ ≤ q → ApproxBound q
```

This follows from the irrationality measure bound `μ(π) ≤ 7.1032…` of
Zeilberger and Zudilin, which is not formalized here or in mathlib. It is
used only in the cost theorem, where it makes the first pass succeed for
large `N`. Correctness uses only mathlib's proof that pi is irrational,
which gives termination with no bound on the number of passes.

## How the formal algorithm differs from the manuscript

The formal program follows `decimal_extraction_paper.tex` in its main
steps: the four denominator families of the BBP sum, blocks of about
`N / 2^u` terms, prime-fraction data for each block from a block sieve,
the integer correction from the transformed real series by binary
splitting and exact rounding, a shifted assembly tree, and the integer
stopping test with a doubling guard.

It differs in these places.

- The assembly tree carries exact rationals. A block whose weight is a
  multiple of `2^m` keeps only its prime-fraction sum, and every other
  block is reconstructed exactly. There is no reduction modulo `2^m` and no
  2-adic inversion inside the tree. One reduction is done at the end.
- The exact word aggregation of Section `sec:word` is not used.
- If the first truncation of the real series fails its integer test, the
  program uses `R = 2t + 2` terms, which always suffices, where the
  manuscript doubles `R`.
- The count of prime incidences is the crude `u t + 2^u + t K` of
  [BBP/Incidence.lean](BBP/Incidence.lean), which needs no estimate on the
  distribution of primes. The manuscript uses `O(t log L)`.
- The transformed series is proved as a finite identity with an explicit
  remainder, with extension error at most `1/(14 (A + a t))`. The
  manuscript derives it from an integral and has `1/15`.
- `L = size N`, `u = ⌊√L⌋ + 1` and `ℓ = ⌊N / 2^u⌋ + 1`, which agree with
  the manuscript's parameters up to bounded factors.

None of these changes the time bound. They do change storage: the formal
program keeps all block rationals of a family at once, about `N u` bits,
so it does not meet the `O(N)` storage statement of Theorem `thm:main`.

## What is not formalized

- A machine model. The cost theorem is about the charges above, not about
  steps of a Turing machine.
- The irrationality measure of pi.
- Space. No statement about stored bits or workspace is proved.
- The no-prefix property. The program works with the family sums modulo
  `2^m` and never forms the integer part of `10^(N-1) π`, but that is an
  observation about the code and not a theorem.
- The manuscript's own algorithm with the 2-adic core and word
  aggregation, and the C++ programs in the repository. Nothing here says
  that a C++ program implements the verified one.
- An explicit threshold. `N₀` is at least `2^1521` plus the unknown `q₀`
  of the hypothesis, so the theorem says nothing about practical sizes.

The manuscript's proof has also not been reviewed by another person.

## Modules

Mathematics.

- `BBPIdentity`: `bbp_hasSum : HasSum bbpTerm Real.pi`, from the complex
  logarithm series at `(1 + i)/2` and the real one at `1/2`.
- `Denominator`: the least common multiple of a short arithmetic
  progression, `blockLcm_le_two_pow`.
- `RealSeries`: the transformed series, `blockSum_eq` and
  `blockSum_approx`.
- `Reconstruction`, `Certificate`, `Block`, `Series`, `Guard`, `Pipeline`,
  `CostBalance`: the finite algebra, certificate and tail estimates of the
  27 September development.

Programs and their correctness.

- `CostModel`: `Cost`, the integer primitives, tree reduction with a
  generic value theorem and a generic cost theorem.
- `Trees`: the three merges (prime fractions, binary splitting, shifted
  assembly) with their invariants.
- `BlockAlg`: one block, `blockC_spec`.
- `Family`: one denominator family, `familyC_spec`.
- `Factor`, `Sieve`, `FactorGroup`, `FactorValid`: the block factorizer,
  `sieveFactorizer_valid`.
- `Extract`: one pass, the stopping test and the loop, `extract_correct`.

Costs.

- `BlockCost`, `FamilyCost`, `PassCost`: explicit bounds for a block, a
  family and a pass.
- `Incidence`, `SieveCost`, `FactorCost`: the factorizer.
- `Regime`, `RegimeBlock`, `FactorRegime`: sizes of the parameters for
  large `N`, and `sieveFactorizer_costBounded`.
- `Complexity`, `ComplexityReal`: `extract_cost` and `extract_cost_isBigO`
  for any valid factorizer within the cost bound.
- `Main`: the two theorems above.

## Reproduce the checks

With elan installed, run from this directory:

```powershell
lake exe cache get
```

```powershell
powershell -File verify.ps1 -ReportPath verification.json
```

The manifest pins every dependency (mathlib commit
`db584cd6d46c92f209a44c0f1c829460d327499d`), so `lake update` is not
needed. The script was last run with Windows PowerShell 5.1. The direct
checks are:

```powershell
lake build
lake env lean Audit.lean
```

`verify.ps1` checks the installed dependency revisions, builds the whole
library, audits the transitive axioms of every public `BBP` declaration,
and writes tool versions and source hashes to a report. It refuses to pass
if a source file changes during the run or if a module is missing from
`BBP.lean`. The audit rejects `sorryAx`, new axioms and `Lean.ofReduceBool`.
[verification-2026-12-01.json](verification-2026-12-01.json) records the
run on the sources described here. Any later edit needs a new run.

A passing audit does not discharge a hypothesis in a theorem's type. Read
the statements above for what is assumed.

[PROOF_AUDIT.md](PROOF_AUDIT.md) is the proof plan written on 27 September
with a note on which of its items are now done.
