import Mathlib.Analysis.SpecialFunctions.Complex.LogBounds
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import BBP.Series

/-!
# The Bailey--Borwein--Plouffe identity for `Real.pi`

This file proves `HasSum bbpTerm Real.pi`, the identity that `Series.lean`
and `Pipeline.lean` previously carried as a hypothesis.

The proof uses the Taylor series of the complex logarithm at
`ζ = (1 + i)/2` and of the real logarithm at `1/2`:

* `∑ ζ^(n+1)/(n+1) = -log (1 - ζ) = (log 2)/2 + i π/4`,
* `∑ (1/2)^(n+1)/(n+1) = log 2`.

Since `ζ^8 = 1/16`, grouping the first series in blocks of eight and the
second in blocks of four, the combination
`4 (Re + Im) (first) - 2 (second)` has block `k` equal to the BBP term, and
its value is `4 ((log 2)/2 + π/4) - 2 log 2 = π`.
-/

namespace BBP
namespace Series

open Complex Filter Topology

/-- The base point `(1 + i)/2`. -/
noncomputable def zeta : ℂ := (1 + I) / 2

theorem zeta_pow_two : zeta ^ 2 = I / 2 := by
  unfold zeta
  linear_combination (1 / 4 : ℂ) * I_sq

theorem zeta_pow_three : zeta ^ 3 = (-1 + I) / 4 := by
  rw [pow_succ, zeta_pow_two]
  unfold zeta
  linear_combination (1 / 4 : ℂ) * I_sq

theorem zeta_pow_four : zeta ^ 4 = -1 / 4 := by
  have h : zeta ^ 4 = (zeta ^ 2) ^ 2 := by ring
  rw [h, zeta_pow_two]
  linear_combination (1 / 4 : ℂ) * I_sq

theorem zeta_pow_five : zeta ^ 5 = -(1 + I) / 8 := by
  rw [pow_succ, zeta_pow_four]
  unfold zeta
  ring

theorem zeta_pow_six : zeta ^ 6 = -I / 8 := by
  have h : zeta ^ 6 = zeta ^ 4 * zeta ^ 2 := by ring
  rw [h, zeta_pow_four, zeta_pow_two]
  ring

theorem zeta_pow_seven : zeta ^ 7 = (1 - I) / 16 := by
  rw [pow_succ, zeta_pow_six]
  unfold zeta
  linear_combination (-1 / 16 : ℂ) * I_sq

theorem zeta_pow_eight : zeta ^ 8 = 1 / 16 := by
  have h : zeta ^ 8 = (zeta ^ 4) ^ 2 := by ring
  rw [h, zeta_pow_four]
  norm_num

theorem norm_zeta_lt_one : ‖zeta‖ < 1 := by
  by_contra h
  have h1 : 1 ≤ ‖zeta‖ := not_lt.mp h
  have h8 : ‖zeta‖ ^ 8 = 1 / 16 := by
    rw [← norm_pow, zeta_pow_eight]
    norm_num
  have h9 := one_le_pow₀ h1 (n := 8)
  linarith

/-- Powers of `ζ` are periodic up to the real factor `1/16`. -/
theorem zeta_pow_block (k i : ℕ) :
    zeta ^ (8 * k + i) = (((1 / 16 : ℝ) ^ k : ℝ) : ℂ) * zeta ^ i := by
  rw [pow_add, pow_mul, zeta_pow_eight]
  push_cast
  ring

theorem zeta_pow_block_re (k i : ℕ) :
    (zeta ^ (8 * k + i)).re = (1 / 16 : ℝ) ^ k * (zeta ^ i).re := by
  rw [zeta_pow_block, re_ofReal_mul]

theorem zeta_pow_block_im (k i : ℕ) :
    (zeta ^ (8 * k + i)).im = (1 / 16 : ℝ) ^ k * (zeta ^ i).im := by
  rw [zeta_pow_block, im_ofReal_mul]

/-- The value of the complex logarithm series at `ζ`. -/
theorem neg_log_one_sub_zeta :
    -log (1 - zeta) = ((Real.log 2 / 2 : ℝ) : ℂ) + ((Real.pi / 4 : ℝ) : ℂ) * I := by
  have h2 : Real.exp (-(Real.log 2 / 2)) ^ 2 = 1 / 2 := by
    rw [← Real.exp_nat_mul]
    have h : ((2 : ℕ) : ℝ) * (-(Real.log 2 / 2)) = -Real.log 2 := by
      push_cast; ring
    rw [h, Real.exp_neg, Real.exp_log (by norm_num)]
    norm_num
  have hpos : 0 < Real.exp (-(Real.log 2 / 2)) * Real.sqrt 2 := by positivity
  have hsq : (Real.exp (-(Real.log 2 / 2)) * Real.sqrt 2) ^ 2 = 1 := by
    rw [mul_pow, h2, Real.sq_sqrt (by norm_num)]
    norm_num
  have he : Real.exp (-(Real.log 2 / 2)) * Real.sqrt 2 = 1 := by
    have hfac : (Real.exp (-(Real.log 2 / 2)) * Real.sqrt 2 - 1) *
        (Real.exp (-(Real.log 2 / 2)) * Real.sqrt 2 + 1) = 0 := by
      ring_nf
      ring_nf at hsq
      linarith
    rcases mul_eq_zero.mp hfac with h | h
    · linarith
    · linarith
  have hexp : exp ((( -(Real.log 2 / 2) : ℝ) : ℂ) + ((-(Real.pi / 4) : ℝ) : ℂ) * I) =
      1 - zeta := by
    rw [exp_add_mul_I, ← ofReal_exp, ← ofReal_cos, ← ofReal_sin, Real.cos_neg,
      Real.sin_neg, Real.cos_pi_div_four, Real.sin_pi_div_four]
    unfold zeta
    apply Complex.ext
    · simp only [mul_re, ofReal_re, ofReal_im, add_re, I_re, I_im, sub_re, one_re,
        div_ofNat_re]
      nlinarith [he]
    · simp only [mul_im, ofReal_re, ofReal_im, add_re, add_im, mul_re, I_re, I_im, sub_im,
        one_im, div_ofNat_im]
      nlinarith [he]
  have hlog : log (1 - zeta) =
      (( -(Real.log 2 / 2) : ℝ) : ℂ) + ((-(Real.pi / 4) : ℝ) : ℂ) * I := by
    rw [← hexp, log_exp]
    · simp only [add_im, ofReal_im, mul_im, ofReal_re, I_im, I_re]
      linarith [Real.pi_pos]
    · simp only [add_im, ofReal_im, mul_im, ofReal_re, I_im, I_re]
      linarith [Real.pi_pos]
  rw [hlog]
  push_cast
  ring

/-- Real parts of the logarithm series at `ζ`. -/
theorem hasSum_zeta_re :
    HasSum (fun n : ℕ => (zeta ^ (n + 1)).re / ((n : ℝ) + 1)) (Real.log 2 / 2) := by
  have h := ((Complex.hasSum_iff _ _).mp
    (hasSum_taylorSeries_neg_log' norm_zeta_lt_one)).1
  rw [neg_log_one_sub_zeta] at h
  have hval : (((Real.log 2 / 2 : ℝ) : ℂ) + ((Real.pi / 4 : ℝ) : ℂ) * I).re =
      Real.log 2 / 2 := by
    simp only [add_re, mul_re, ofReal_re, ofReal_im, I_re, I_im, mul_zero, zero_mul,
      sub_zero, add_zero]
  rw [hval] at h
  convert h using 2 with n
  have hc : ((n : ℂ) + 1) = ((n + 1 : ℕ) : ℂ) := by push_cast; ring
  rw [hc, div_natCast_re]
  push_cast
  ring

/-- Imaginary parts of the logarithm series at `ζ`. -/
theorem hasSum_zeta_im :
    HasSum (fun n : ℕ => (zeta ^ (n + 1)).im / ((n : ℝ) + 1)) (Real.pi / 4) := by
  have h := ((Complex.hasSum_iff _ _).mp
    (hasSum_taylorSeries_neg_log' norm_zeta_lt_one)).2
  rw [neg_log_one_sub_zeta] at h
  have hval : (((Real.log 2 / 2 : ℝ) : ℂ) + ((Real.pi / 4 : ℝ) : ℂ) * I).im =
      Real.pi / 4 := by
    simp only [add_im, mul_im, ofReal_re, ofReal_im, I_re, I_im, mul_zero, mul_one,
      zero_add, add_zero]
  rw [hval] at h
  convert h using 2 with n
  have hc : ((n : ℂ) + 1) = ((n + 1 : ℕ) : ℂ) := by push_cast; ring
  rw [hc, div_natCast_im]
  push_cast
  ring

/-- The real logarithm series at `1/2`. -/
theorem hasSum_half_log :
    HasSum (fun n : ℕ => (1 / 2 : ℝ) ^ (n + 1) / ((n : ℝ) + 1)) (Real.log 2) := by
  have h := Real.hasSum_pow_div_log_of_abs_lt_one
    (x := (1 / 2 : ℝ)) (by rw [abs_of_pos (by norm_num)]; norm_num)
  have hval : -Real.log (1 - 1 / 2) = Real.log 2 := by
    rw [show (1 : ℝ) - 1 / 2 = 2⁻¹ by norm_num, Real.log_inv, neg_neg]
  rwa [hval] at h

/-- The combined real series whose blocks are the BBP terms. -/
noncomputable def zetaTerm (n : ℕ) : ℝ :=
  4 * ((zeta ^ (n + 1)).re / ((n : ℝ) + 1) + (zeta ^ (n + 1)).im / ((n : ℝ) + 1))

noncomputable def halfTerm (n : ℕ) : ℝ := (1 / 2 : ℝ) ^ (n + 1) / ((n : ℝ) + 1)

theorem hasSum_zetaTerm : HasSum zetaTerm (Real.pi + 2 * Real.log 2) := by
  have h := (hasSum_zeta_re.add hasSum_zeta_im).mul_left 4
  have hval : 4 * (Real.log 2 / 2 + Real.pi / 4) = Real.pi + 2 * Real.log 2 := by ring
  rw [hval] at h
  exact h

theorem zeta_values :
    (zeta ^ 1).re = 1 / 2 ∧ (zeta ^ 1).im = 1 / 2 ∧
    (zeta ^ 2).re = 0 ∧ (zeta ^ 2).im = 1 / 2 ∧
    (zeta ^ 3).re = -1 / 4 ∧ (zeta ^ 3).im = 1 / 4 ∧
    (zeta ^ 4).re = -1 / 4 ∧ (zeta ^ 4).im = 0 ∧
    (zeta ^ 5).re = -1 / 8 ∧ (zeta ^ 5).im = -1 / 8 ∧
    (zeta ^ 6).re = 0 ∧ (zeta ^ 6).im = -1 / 8 ∧
    (zeta ^ 7).re = 1 / 16 ∧ (zeta ^ 7).im = -1 / 16 ∧
    (zeta ^ 8).re = 1 / 16 ∧ (zeta ^ 8).im = 0 := by
  rw [pow_one, zeta_pow_two, zeta_pow_three, zeta_pow_four, zeta_pow_five, zeta_pow_six,
    zeta_pow_seven, zeta_pow_eight]
  unfold zeta
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_, ?_⟩ <;> simp

/-- One block of eight terms of the `ζ` series minus twice one block of four
terms of the `1/2` series is one BBP term. -/
theorem bbpTerm_eq_block (k : ℕ) :
    bbpTerm k = (∑ i ∈ Finset.range 8, zetaTerm (8 * k + i)) -
      2 * ∑ i ∈ Finset.range 4, halfTerm (4 * k + i) := by
  obtain ⟨r1, i1, r2, i2, r3, i3, r4, i4, r5, i5, r6, i6, r7, i7, r8, i8⟩ := zeta_values
  have hp : ∀ i : ℕ, (1 / 2 : ℝ) ^ (4 * k + i) = (1 / 16 : ℝ) ^ k * (1 / 2 : ℝ) ^ i := by
    intro i
    rw [pow_add, pow_mul]
    norm_num
  have hk : (0 : ℝ) ≤ k := Nat.cast_nonneg k
  simp only [Finset.sum_range_succ, Finset.sum_range_zero, zetaTerm, halfTerm, bbpTerm,
    add_assoc, zeta_pow_block_re, zeta_pow_block_im, hp, zero_add]
  norm_num only [r1, i1, r2, i2, r3, i3, r4, i4, r5, i5, r6, i6, r7, i7, r8, i8]
  push_cast
  field_simp
  ring

theorem bbp_partial_sum (K : ℕ) :
    ∑ k ∈ Finset.range K, bbpTerm k =
      (∑ n ∈ Finset.range (8 * K), zetaTerm n) -
        2 * ∑ n ∈ Finset.range (4 * K), halfTerm n := by
  induction K with
  | zero => simp
  | succ K ih =>
    rw [Finset.sum_range_succ, ih, bbpTerm_eq_block,
      show 8 * (K + 1) = 8 * K + 8 by ring, show 4 * (K + 1) = 4 * K + 4 by ring,
      Finset.sum_range_add, Finset.sum_range_add]
    ring

theorem summable_bbpTerm : Summable bbpTerm := by
  refine Summable.of_norm_bounded
    ((summable_geometric_of_lt_one (by norm_num) (by norm_num : (1 / 16 : ℝ) < 1)).mul_left 8)
    bbpTerm_bound

/-- **The Bailey--Borwein--Plouffe identity.** -/
theorem bbp_hasSum : HasSum bbpTerm Real.pi := by
  rw [summable_bbpTerm.hasSum_iff_tendsto_nat]
  have h8 : Tendsto (fun K : ℕ => 8 * K) atTop atTop :=
    tendsto_atTop_atTop.mpr fun b => ⟨b, fun a ha => by omega⟩
  have h4 : Tendsto (fun K : ℕ => 4 * K) atTop atTop :=
    tendsto_atTop_atTop.mpr fun b => ⟨b, fun a ha => by omega⟩
  have hz := hasSum_zetaTerm.tendsto_sum_nat.comp h8
  have hh := (hasSum_half_log.tendsto_sum_nat.comp h4).const_mul 2
  have h := hz.sub hh
  have hval : Real.pi + 2 * Real.log 2 - 2 * Real.log 2 = Real.pi := by ring
  rw [hval] at h
  refine h.congr fun K => ?_
  simp only [Function.comp]
  exact (bbp_partial_sum K).symm

end Series
end BBP
