import BBP.FactorRegime
import BBP.ComplexityReal

/-!
# Certified decimal extraction: the final statements

`certifiedExtract N w` is the complete program: the block factorizer of
`FactorValid.lean` inside the extractor of `Extract.lean`.

* `certifiedExtract_correct`: for every position `N` and width `w` it
  returns `⌊10^w frac(10^(N-1) π)⌋`. No hypothesis.
* `certifiedExtract_cost`, `certifiedExtract_isBigO`: for every fixed `w`
  its cost in the model of `CostModel.lean` is `O(N (log N)^(5/2))`,
  assuming the exponent-eight rational-approximation bound for `π` at all
  large denominators (`IrrationalityMeasureEight`).

The cost model charges each primitive at the cost of a cited sequential
algorithm; see `CostModel.lean` and `Factor.lean` for the list.
-/

namespace BBP

open Cost

/-- The certified extractor. -/
def certifiedExtract (N w : ℕ) : Cost ℤ :=
  extract sieveFactorizer sieveFactorizer_valid N w

/-- **Correctness.** The program returns the `w` decimal digits of `π`
starting at position `N` after the decimal point, as an integer. -/
theorem certifiedExtract_correct (N w : ℕ) :
    (certifiedExtract N w).val =
      Int.floor ((10 : ℝ) ^ w * Int.fract ((10 : ℝ) ^ (N - 1) * Real.pi)) :=
  extract_correct sieveFactorizer sieveFactorizer_valid N w

/-- **Cost.** At most `C N L² u` bit operations for all large `N`, where
`L = size N` and `u = ⌊√L⌋ + 1`. -/
theorem certifiedExtract_cost (w : ℕ) (hirr : IrrationalityMeasureEight) :
    ∃ C N₀ : ℕ, ∀ N : ℕ, N₀ ≤ N →
      (certifiedExtract N w).cost ≤ C * (N * Lpar N ^ 2 * upar N) :=
  extract_cost sieveFactorizer sieveFactorizer_valid w (sieveFactorizer_costBounded w) hirr

/-- **Theorem `thm:main`, time bound.** `O(N (log N)^(5/2))`. -/
theorem certifiedExtract_isBigO (w : ℕ) (hirr : IrrationalityMeasureEight) :
    (fun N : ℕ => ((certifiedExtract N w).cost : ℝ)) =O[Filter.atTop]
      (fun N : ℕ => (N : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ)) :=
  extract_cost_isBigO sieveFactorizer sieveFactorizer_valid w
    (sieveFactorizer_costBounded w) hirr

end BBP
