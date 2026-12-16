import BBP.Complexity
import BBP.CostBalance

/-!
# The complexity theorem in the form `O(N log^(5/2) N)`

`extract_cost` bounds the cost by `C N L² u` with `L = size N` and
`u = ⌊√L⌋ + 1`. Here that natural-number majorant is compared with
`N (log₂ N)^(5/2)`, giving the statement of Theorem `thm:main` of the
manuscript as an `IsBigO` assertion.
-/

namespace BBP

open Filter Asymptotics

theorem two_rpow_five_half_le : (2 : ℝ) ^ (5 / 2 : ℝ) ≤ 6 := by
  rw [← pow_two_mul_sqrt (by norm_num : (0 : ℝ) < 2)]
  have h : Real.sqrt 2 ≤ 3 / 2 := by
    rw [Real.sqrt_le_left (by norm_num)]
    norm_num
  nlinarith

/-- The natural-number majorant is at most `12 N (log₂ N)^(5/2)`. -/
theorem param_real_bound (N : ℕ) (hN : 2 ≤ N) :
    ((N * Lpar N ^ 2 * upar N : ℕ) : ℝ) ≤
      12 * ((N : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ)) := by
  obtain ⟨_, hlow⟩ := size_bounds N (by omega)
  have hNpos : (0 : ℝ) < N := by exact_mod_cast (show 0 < N by omega)
  have hL1 : 1 ≤ Lpar N := Nat.size_pos.mpr (by omega)
  have hLr : (1 : ℝ) ≤ (Lpar N : ℝ) := by exact_mod_cast hL1
  -- logb 2 N ≥ L - 1
  have hlog : ((Lpar N : ℝ) - 1) ≤ Real.logb 2 N := by
    have h1 : ((2 : ℝ) ^ (Lpar N - 1)) ≤ N := by exact_mod_cast hlow
    have h2 : Real.logb 2 ((2 : ℝ) ^ (Lpar N - 1)) ≤ Real.logb 2 N :=
      Real.logb_le_logb_of_le (by norm_num) (by positivity) h1
    rw [Real.logb_pow, Real.logb_self_eq_one (by norm_num), mul_one] at h2
    have h3 : ((Lpar N - 1 : ℕ) : ℝ) = (Lpar N : ℝ) - 1 := by
      rw [Nat.cast_sub hL1]
      simp
    linarith
  have hlog1 : (1 : ℝ) ≤ Real.logb 2 N := by
    have h1 : (2 : ℝ) ≤ N := by exact_mod_cast hN
    have h2 := Real.logb_le_logb_of_le (by norm_num : (1 : ℝ) < 2) (by norm_num) h1
    rwa [Real.logb_self_eq_one (by norm_num)] at h2
  have hL2 : (Lpar N : ℝ) ≤ 2 * Real.logb 2 N := by linarith
  -- u ≤ 2 √L
  have hu : (upar N : ℝ) ≤ 2 * Real.sqrt (Lpar N) := by
    have h1 : ((Nat.sqrt (Lpar N) : ℕ) : ℝ) ≤ Real.sqrt (Lpar N) := Real.nat_sqrt_le_real_sqrt
    have h2 : (1 : ℝ) ≤ Real.sqrt (Lpar N) := Real.one_le_sqrt.mpr hLr
    simp only [upar]
    push_cast
    linarith
  have hpow := pow_two_mul_sqrt (lt_of_lt_of_le zero_lt_one hLr)
  have hmono : (Lpar N : ℝ) ^ (5 / 2 : ℝ) ≤ (2 * Real.logb 2 N) ^ (5 / 2 : ℝ) :=
    Real.rpow_le_rpow (by linarith) hL2 (by norm_num)
  have hsplit : (2 * Real.logb 2 N) ^ (5 / 2 : ℝ) =
      (2 : ℝ) ^ (5 / 2 : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ) :=
    Real.mul_rpow (by norm_num) (by linarith)
  have hrp : (0 : ℝ) ≤ (Real.logb 2 N) ^ (5 / 2 : ℝ) := Real.rpow_nonneg (by linarith) _
  have h6 := two_rpow_five_half_le
  have hsq : (0 : ℝ) ≤ (Lpar N : ℝ) ^ 2 := by positivity
  push_cast
  calc (N : ℝ) * (Lpar N : ℝ) ^ 2 * (upar N : ℝ)
      ≤ (N : ℝ) * (Lpar N : ℝ) ^ 2 * (2 * Real.sqrt (Lpar N)) :=
        mul_le_mul_of_nonneg_left hu (by positivity)
    _ = 2 * ((N : ℝ) * ((Lpar N : ℝ) ^ 2 * Real.sqrt (Lpar N))) := by ring
    _ = 2 * ((N : ℝ) * (Lpar N : ℝ) ^ (5 / 2 : ℝ)) := by rw [hpow]
    _ ≤ 2 * ((N : ℝ) * ((2 : ℝ) ^ (5 / 2 : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ))) := by
        rw [← hsplit]
        gcongr
    _ ≤ 2 * ((N : ℝ) * (6 * (Real.logb 2 N) ^ (5 / 2 : ℝ))) := by
        gcongr
    _ = 12 * ((N : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ)) := by ring

/-- **Theorem `thm:main`, time bound.** For every fixed width, the cost of
the certified extractor is `O(N (log N)^(5/2))` in the cost model of
`CostModel.lean`, for any valid block factorizer of cost `O(N L² u)` and
under the exponent-eight approximation bound for `π`. -/
theorem extract_cost_isBigO (fz : BlockFactorizer) (hfz : fz.Valid) (w : ℕ)
    (hfc : fz.CostBounded w) (hirr : IrrationalityMeasureEight) :
    (fun N : ℕ => ((extract fz hfz N w).cost : ℝ)) =O[atTop]
      (fun N : ℕ => (N : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ)) := by
  obtain ⟨C, N₀, hC⟩ := extract_cost fz hfz w hfc hirr
  apply IsBigO.of_bound (12 * (C : ℝ))
  filter_upwards [eventually_ge_atTop (max N₀ 2)] with N hN
  have hN0 : N₀ ≤ N := le_trans (le_max_left _ _) hN
  have hN2 : 2 ≤ N := le_trans (le_max_right _ _) hN
  have h1 := hC N hN0
  have h2 : ((extract fz hfz N w).cost : ℝ) ≤
      ((C * (N * Lpar N ^ 2 * upar N) : ℕ) : ℝ) := by exact_mod_cast h1
  have h3 := param_real_bound N hN2
  have hlog : (0 : ℝ) ≤ Real.logb 2 N := by
    apply Real.logb_nonneg (by norm_num)
    exact_mod_cast (show 1 ≤ N by omega)
  have htarget : (0 : ℝ) ≤ (N : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ) :=
    mul_nonneg (Nat.cast_nonneg N) (Real.rpow_nonneg hlog _)
  rw [Real.norm_of_nonneg (Nat.cast_nonneg _), Real.norm_of_nonneg htarget]
  have hCr : (0 : ℝ) ≤ C := Nat.cast_nonneg C
  calc ((extract fz hfz N w).cost : ℝ)
      ≤ ((C * (N * Lpar N ^ 2 * upar N) : ℕ) : ℝ) := h2
    _ = (C : ℝ) * ((N * Lpar N ^ 2 * upar N : ℕ) : ℝ) := by push_cast; ring
    _ ≤ (C : ℝ) * (12 * ((N : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ))) :=
        mul_le_mul_of_nonneg_left h3 hCr
    _ = 12 * (C : ℝ) * ((N : ℝ) * (Real.logb 2 N) ^ (5 / 2 : ℝ)) := by ring

end BBP
