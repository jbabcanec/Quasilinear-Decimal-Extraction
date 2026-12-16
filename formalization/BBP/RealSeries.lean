import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Algebra.Field.GeomSum
import Mathlib.Tactic
import BBP.Series

/-!
# The transformed series for a weighted block

This file proves Lemma `lem:real-series` of the manuscript in an exact
finite form. For `A > 0`, `a ≥ 0`, put

* `blockSum A a t = ∑_{j<t} 16^(t-1-j) / (A + a j)`,
* `hCoef A a r = ∏_{i<r} -(a (i+1)) / (15 (A + a (i+1)))`,
* `hSum A a R = ∑_{r<R} hCoef A a r`.

The identity `blockSum_eq` is

`blockSum A a t = 16^t/(15 A) * hSum A a R
    - hSum (A + a t) a R / (15 (A + a t))
    + ∑_{j<t} 16^(t-1-j) * hCoef (A + a j) a R / (A + a j)`.

It holds for every `t` and `R`, with no limit. The manuscript obtains the
same expansion from an integral; here it follows from the one-step
relation `hSum_step`. The second term is the manuscript's extension error
and the third is its truncation error, so `blockSum_approx` gives

`|blockSum A a t - 16^t/(15 A) * hSum A a R|
    ≤ 1/(14 (A + a t)) + 16^t/(15 A) * |hCoef A a R|`.
-/

namespace BBP

open Finset

/-- A ratio of consecutive coefficients, indexed from zero. -/
def hRatio (A a : ℚ) (i : ℕ) : ℚ := -(a * (i + 1)) / (15 * (A + a * (i + 1)))

/-- The coefficient `h_r` of the transformed series. -/
def hCoef (A a : ℚ) (r : ℕ) : ℚ := ∏ i ∈ range r, hRatio A a i

/-- The partial sum `∑_{r<R} h_r`. -/
def hSum (A a : ℚ) (R : ℕ) : ℚ := ∑ r ∈ range R, hCoef A a r

/-- The exponentially weighted block sum. -/
def blockSum (A a : ℚ) (t : ℕ) : ℚ :=
  ∑ j ∈ range t, (16 : ℚ) ^ (t - 1 - j) / (A + a * j)

@[simp] theorem hCoef_zero (A a : ℚ) : hCoef A a 0 = 1 := by simp [hCoef]

theorem hCoef_succ (A a : ℚ) (r : ℕ) :
    hCoef A a (r + 1) = hCoef A a r * hRatio A a r := by
  simp [hCoef, prod_range_succ]

theorem hRatio_mul (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (i : ℕ) :
    hRatio A a i * (A + a * (i + 1)) = -(a * (i + 1)) / 15 := by
  have h1 : (0 : ℚ) < A + a * ((i : ℚ) + 1) := by positivity
  unfold hRatio
  field_simp

/-- Shifting the base by one step. -/
theorem hCoef_shift (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (r : ℕ) :
    hCoef (A + a) a r * (A + a * (r + 1)) = hCoef A a r * (A + a) := by
  induction r with
  | zero => simp
  | succ r ih =>
    have hAa : 0 < A + a := by positivity
    have e1 := hRatio_mul (A + a) a hAa ha r
    have e2 := hRatio_mul A a hA ha r
    have e3 : A + a * (((r + 1 : ℕ) : ℚ) + 1) = A + a + a * ((r : ℚ) + 1) := by
      push_cast
      ring
    rw [hCoef_succ, hCoef_succ, e3]
    calc hCoef (A + a) a r * hRatio (A + a) a r * (A + a + a * ((r : ℚ) + 1))
        = hCoef (A + a) a r * (hRatio (A + a) a r * (A + a + a * ((r : ℚ) + 1))) := by ring
      _ = hCoef (A + a) a r * (-(a * ((r : ℚ) + 1)) / 15) := by rw [e1]
      _ = hCoef (A + a) a r * (hRatio A a r * (A + a * ((r : ℚ) + 1))) := by rw [e2]
      _ = hCoef (A + a) a r * (A + a * ((r : ℚ) + 1)) * hRatio A a r := by ring
      _ = hCoef A a r * (A + a) * hRatio A a r := by rw [ih]
      _ = hCoef A a r * hRatio A a r * (A + a) := by ring

/-- The contiguous relation behind the transformation. -/
theorem hCoef_key (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (r : ℕ) :
    hCoef (A + a) a r / (A + a) = (hCoef A a r + 15 * hCoef A a (r + 1)) / A := by
  have hAa : 0 < A + a := by positivity
  have h1 : (0 : ℚ) < A + a * ((r : ℚ) + 1) := by positivity
  have hs := hCoef_shift A a hA ha r
  have e2 := hRatio_mul A a hA ha r
  rw [hCoef_succ, div_eq_div_iff hAa.ne' hA.ne']
  have h3 : hCoef (A + a) a r = hCoef A a r * (A + a) / (A + a * ((r : ℚ) + 1)) := by
    rw [eq_div_iff h1.ne']
    exact hs
  have h4 : hRatio A a r = -(a * ((r : ℚ) + 1)) / 15 / (A + a * ((r : ℚ) + 1)) := by
    rw [eq_div_iff h1.ne']
    exact e2
  rw [h3, h4]
  field_simp
  ring

/-- One step of the recurrence satisfied by the transformed partial sums. -/
theorem hSum_step (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (R : ℕ) :
    16 / (15 * A) * hSum A a R - hSum (A + a) a R / (15 * (A + a)) =
      (1 - hCoef A a R) / A := by
  have hAa : 0 < A + a := by positivity
  have hkey : ∀ r, hCoef (A + a) a r / (15 * (A + a)) =
      (hCoef A a r + 15 * hCoef A a (r + 1)) / (15 * A) := by
    intro r
    have h := hCoef_key A a hA ha r
    rw [mul_comm 15 (A + a), mul_comm 15 A, ← div_div, ← div_div, h]
  have htel : ∑ r ∈ range R, (hCoef A a r - hCoef A a (r + 1)) = 1 - hCoef A a R := by
    rw [Finset.sum_range_sub', hCoef_zero]
  unfold hSum
  rw [Finset.sum_div, Finset.sum_congr rfl fun r _ => hkey r, Finset.mul_sum,
    ← Finset.sum_sub_distrib, ← htel, Finset.sum_div]
  refine Finset.sum_congr rfl fun r _ => ?_
  field_simp
  ring

theorem blockSum_succ (A a : ℚ) (t : ℕ) :
    blockSum A a (t + 1) = 16 * blockSum A a t + 1 / (A + a * t) := by
  unfold blockSum
  rw [Finset.sum_range_succ, Finset.mul_sum]
  congr 1
  · refine Finset.sum_congr rfl fun j hj => ?_
    have hjt : j < t := mem_range.mp hj
    have h1 : t + 1 - 1 - j = (t - 1 - j) + 1 := by omega
    rw [h1, pow_succ]
    ring
  · have h2 : t + 1 - 1 - t = 0 := by omega
    rw [h2, pow_zero]

/-- The truncation term of the finite identity. -/
def blockRem (A a : ℚ) (t R : ℕ) : ℚ :=
  ∑ j ∈ range t, (16 : ℚ) ^ (t - 1 - j) * hCoef (A + a * j) a R / (A + a * j)

theorem blockRem_succ (A a : ℚ) (t R : ℕ) :
    blockRem A a (t + 1) R =
      16 * blockRem A a t R + hCoef (A + a * t) a R / (A + a * t) := by
  unfold blockRem
  rw [Finset.sum_range_succ, Finset.mul_sum]
  congr 1
  · refine Finset.sum_congr rfl fun j hj => ?_
    have hjt : j < t := mem_range.mp hj
    have h1 : t + 1 - 1 - j = (t - 1 - j) + 1 := by omega
    rw [h1, pow_succ]
    ring
  · have h2 : t + 1 - 1 - t = 0 := by omega
    rw [h2, pow_zero, one_mul]

/-- **The finite transformation identity.** -/
theorem blockSum_eq (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (t R : ℕ) :
    blockSum A a t = 16 ^ t / (15 * A) * hSum A a R -
      hSum (A + a * t) a R / (15 * (A + a * t)) + blockRem A a t R := by
  induction t with
  | zero =>
    simp [blockSum, blockRem]
    ring
  | succ t ih =>
    have hAt : 0 < A + a * (t : ℚ) := by positivity
    have hstep := hSum_step (A + a * t) a hAt ha R
    have e : A + a * ((t + 1 : ℕ) : ℚ) = A + a * t + a := by
      push_cast
      ring
    rw [blockSum_succ, blockRem_succ, ih, e]
    have h5 : hSum (A + a * ↑t + a) a R / (15 * (A + a * ↑t + a)) =
        16 / (15 * (A + a * ↑t)) * hSum (A + a * ↑t) a R -
          (1 - hCoef (A + a * ↑t) a R) / (A + a * ↑t) := by
      rw [← hstep]
      ring
    rw [h5, pow_succ]
    field_simp
    ring

/-! ### Bounds -/

theorem abs_hRatio (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (i : ℕ) :
    |hRatio A a i| = a * (i + 1) / (15 * (A + a * (i + 1))) := by
  unfold hRatio
  rw [abs_div, abs_neg, abs_of_nonneg (by positivity), abs_of_pos (by positivity)]

theorem abs_hRatio_le (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (i : ℕ) :
    |hRatio A a i| ≤ 1 / 15 := by
  rw [abs_hRatio A a hA ha, div_le_div_iff₀ (by positivity) (by norm_num)]
  have h1 : (0 : ℚ) ≤ a * ((i : ℚ) + 1) := by positivity
  nlinarith

theorem abs_hRatio_anti (A A' a : ℚ) (hA : 0 < A) (hAA : A ≤ A') (ha : 0 ≤ a) (i : ℕ) :
    |hRatio A' a i| ≤ |hRatio A a i| := by
  have hA' : 0 < A' := lt_of_lt_of_le hA hAA
  rw [abs_hRatio A a hA ha, abs_hRatio A' a hA' ha]
  apply div_le_div_of_nonneg_left (by positivity) (by positivity)
  linarith

theorem abs_hCoef_le (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (r : ℕ) :
    |hCoef A a r| ≤ (1 / 15) ^ r := by
  unfold hCoef
  rw [Finset.abs_prod]
  calc ∏ i ∈ range r, |hRatio A a i| ≤ ∏ _i ∈ range r, (1 / 15 : ℚ) :=
        Finset.prod_le_prod (fun _ _ => abs_nonneg _)
          (fun i _ => abs_hRatio_le A a hA ha i)
    _ = (1 / 15) ^ r := by simp

theorem abs_hCoef_anti (A A' a : ℚ) (hA : 0 < A) (hAA : A ≤ A') (ha : 0 ≤ a) (r : ℕ) :
    |hCoef A' a r| ≤ |hCoef A a r| := by
  unfold hCoef
  rw [Finset.abs_prod, Finset.abs_prod]
  exact Finset.prod_le_prod (fun _ _ => abs_nonneg _)
    (fun i _ => abs_hRatio_anti A A' a hA hAA ha i)

/-- The sharper bound used for the `ℓ/u` truncation count. -/
theorem abs_hCoef_le_pow (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (R : ℕ) :
    |hCoef A a R| ≤ (a * R / (15 * A)) ^ R := by
  unfold hCoef
  rw [Finset.abs_prod]
  calc ∏ i ∈ range R, |hRatio A a i| ≤ ∏ _i ∈ range R, a * R / (15 * A) := by
        apply Finset.prod_le_prod (fun _ _ => abs_nonneg _)
        intro i hi
        have hi' : (i : ℚ) + 1 ≤ (R : ℚ) := by
          exact_mod_cast Nat.succ_le_of_lt (mem_range.mp hi)
        rw [abs_hRatio A a hA ha]
        apply div_le_div₀ (by positivity) (mul_le_mul_of_nonneg_left hi' ha) (by positivity)
        nlinarith [show (0 : ℚ) ≤ a * ((i : ℚ) + 1) by positivity]
    _ = (a * R / (15 * A)) ^ R := by rw [Finset.prod_const, Finset.card_range]

theorem abs_hSum_le (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (R : ℕ) :
    |hSum A a R| ≤ 15 / 14 := by
  unfold hSum
  have hp : (0 : ℚ) ≤ (1 / 15) ^ R := by positivity
  calc |∑ r ∈ range R, hCoef A a r| ≤ ∑ r ∈ range R, |hCoef A a r| :=
        Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ r ∈ range R, (1 / 15 : ℚ) ^ r :=
        Finset.sum_le_sum fun r _ => abs_hCoef_le A a hA ha r
    _ = 15 / 14 * (1 - (1 / 15) ^ R) := by
        rw [geom_sum_eq (by norm_num) R]
        field_simp
        ring
    _ ≤ 15 / 14 := by nlinarith

theorem sum_pow_reflect_le (t : ℕ) :
    ∑ j ∈ range t, (16 : ℚ) ^ (t - 1 - j) ≤ 16 ^ t / 15 := by
  rw [Finset.sum_range_reflect (fun j => (16 : ℚ) ^ j) t, geom_sum_eq (by norm_num) t]
  have hp : (0 : ℚ) < 16 ^ t := by positivity
  rw [div_le_div_iff₀ (by norm_num) (by norm_num)]
  nlinarith

theorem abs_blockRem_le (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (t R : ℕ) :
    |blockRem A a t R| ≤ 16 ^ t / (15 * A) * |hCoef A a R| := by
  unfold blockRem
  calc |∑ j ∈ range t, (16 : ℚ) ^ (t - 1 - j) * hCoef (A + a * j) a R / (A + a * j)|
      ≤ ∑ j ∈ range t, |(16 : ℚ) ^ (t - 1 - j) * hCoef (A + a * j) a R / (A + a * j)| :=
        Finset.abs_sum_le_sum_abs _ _
    _ ≤ ∑ j ∈ range t, (16 : ℚ) ^ (t - 1 - j) * (|hCoef A a R| / A) := by
        apply Finset.sum_le_sum
        intro j _
        have hAj : 0 < A + a * (j : ℚ) := by positivity
        have hle : A ≤ A + a * (j : ℚ) := by
          have h0 : (0 : ℚ) ≤ a * (j : ℚ) := by positivity
          linarith
        rw [abs_div, abs_mul, abs_of_pos (show (0 : ℚ) < 16 ^ (t - 1 - j) by positivity),
          abs_of_pos hAj, mul_div_assoc]
        apply mul_le_mul_of_nonneg_left _ (by positivity)
        exact div_le_div₀ (abs_nonneg _) (abs_hCoef_anti A _ a hA hle ha R) hA hle
    _ = (∑ j ∈ range t, (16 : ℚ) ^ (t - 1 - j)) * (|hCoef A a R| / A) := by
        rw [Finset.sum_mul]
    _ ≤ 16 ^ t / 15 * (|hCoef A a R| / A) :=
        mul_le_mul_of_nonneg_right (sum_pow_reflect_le t) (by positivity)
    _ = 16 ^ t / (15 * A) * |hCoef A a R| := by
        field_simp

/-- **Approximation of a block by its transformed partial sum.** The first
term is the extension error and the second the first omitted term. -/
theorem blockSum_approx (A a : ℚ) (hA : 0 < A) (ha : 0 ≤ a) (t R : ℕ) :
    |blockSum A a t - 16 ^ t / (15 * A) * hSum A a R| ≤
      1 / (14 * (A + a * t)) + 16 ^ t / (15 * A) * |hCoef A a R| := by
  have hAt : 0 < A + a * (t : ℚ) := by positivity
  have heq := blockSum_eq A a hA ha t R
  have h1 : blockSum A a t - 16 ^ t / (15 * A) * hSum A a R =
      -(hSum (A + a * t) a R / (15 * (A + a * t))) + blockRem A a t R := by
    rw [heq]
    ring
  rw [h1]
  have h2 : |hSum (A + a * t) a R / (15 * (A + a * t))| ≤ 1 / (14 * (A + a * t)) := by
    rw [abs_div, abs_of_pos (show (0 : ℚ) < 15 * (A + a * t) by positivity)]
    have hs := abs_hSum_le (A + a * t) a hAt ha R
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    nlinarith
  calc |-(hSum (A + a * t) a R / (15 * (A + a * t))) + blockRem A a t R|
      ≤ |-(hSum (A + a * t) a R / (15 * (A + a * t)))| + |blockRem A a t R| :=
        abs_add_le _ _
    _ ≤ 1 / (14 * (A + a * t)) + 16 ^ t / (15 * A) * |hCoef A a R| := by
        rw [abs_neg]
        exact add_le_add h2 (abs_blockRem_le A a hA ha t R)

end BBP
