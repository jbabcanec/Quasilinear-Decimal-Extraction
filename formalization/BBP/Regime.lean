import BBP.PassCost

/-!
# Parameter estimates for large positions

Elementary facts about `L = size N`, `u = ⌊√L⌋ + 1`, `ℓ = ⌊N/2^u⌋ + 1`,
`v = max 1 ⌊u/2⌋` and the first-pass quantities `K, T, m`, valid once
`u ≥ 40` and `N ≥ 64 w + 1000`. They feed the uniform block bound and the
final summation.
-/

namespace BBP

open Cost Series

/-- The range in which the asymptotic estimates are proved. -/
def Large (N w : ℕ) : Prop := 40 ≤ upar N ∧ 64 * w + 1000 ≤ N

theorem size_bounds (N : ℕ) (hN : 1 ≤ N) : N < 2 ^ Lpar N ∧ 2 ^ (Lpar N - 1) ≤ N := by
  constructor
  · exact Nat.lt_size_self N
  · have hpos : 0 < Lpar N := Nat.size_pos.mpr hN
    exact Nat.lt_size.mp (by simp only [Lpar] at hpos ⊢; omega)

theorem upar_sq (N : ℕ) :
    (upar N - 1) * (upar N - 1) ≤ Lpar N ∧ Lpar N < upar N * upar N := by
  simp only [upar, Nat.add_sub_cancel]
  exact ⟨Nat.sqrt_le _, Nat.lt_succ_sqrt _⟩

theorem ellpar_bounds (N : ℕ) :
    N < ellpar N * 2 ^ upar N ∧ (ellpar N - 1) * 2 ^ upar N ≤ N := by
  simp only [ellpar, Nat.add_sub_cancel]
  have hp : 0 < 2 ^ upar N := by positivity
  constructor
  · have h := Nat.lt_mul_div_succ N hp
    rw [Nat.mul_comm] at h
    exact h
  · exact Nat.div_mul_le_self N _

theorem vpar_bounds (N : ℕ) (hu : 2 ≤ upar N) :
    1 ≤ vpar N ∧ 2 * vpar N ≤ upar N ∧ upar N ≤ 3 * vpar N := by
  simp only [vpar]
  have h1 : 1 ≤ upar N / 2 := by omega
  rw [max_eq_right h1]
  omega

/-- The first-pass guard, cutoff, number of terms and largest exponent. -/
theorem first_pass_values (N w : ℕ) (hN : 1 ≤ N) :
    initialGuard (N - 1) w = 32 * (N + w + 1) ∧
    Kof N (initialGuard (N - 1) w) = 9 * N + 8 * w + 9 ∧
    mof N (initialGuard (N - 1) w) = 35 * N + 32 * w + 38 := by
  have hG : initialGuard (N - 1) w = 32 * (N + w + 1) := by
    simp only [initialGuard]
    omega
  have hK : Kof N (initialGuard (N - 1) w) = 9 * N + 8 * w + 9 := by
    simp only [Kof, cutoff, hG]
    omega
  refine ⟨hG, hK, ?_⟩
  simp only [mof, hK]
  omega

/-- Consequences of `u ≥ 40`. -/
theorem large_basic (N w : ℕ) (h : Large N w) :
    1 ≤ N ∧ 16 * upar N ≤ Lpar N ∧ upar N * upar N ≤ 2 * Lpar N ∧
    2 ^ (15 * upar N) ≤ N := by
  obtain ⟨hu, hN⟩ := h
  have hN1 : 1 ≤ N := by omega
  obtain ⟨hlo, _⟩ := upar_sq N
  obtain ⟨_, h2⟩ := size_bounds N hN1
  have h16 : 16 * upar N ≤ Lpar N := by
    have h1 : 39 * (upar N - 1) ≤ (upar N - 1) * (upar N - 1) :=
      Nat.mul_le_mul_right _ (by omega)
    omega
  have hsq : upar N * upar N ≤ 2 * Lpar N := by
    have h1 : upar N * upar N = (upar N - 1) * (upar N - 1) + 2 * upar N - 1 := by
      have h3 : upar N = (upar N - 1) + 1 := by omega
      conv_lhs => rw [h3]
      ring_nf
      omega
    omega
  refine ⟨hN1, h16, hsq, ?_⟩
  calc 2 ^ (15 * upar N) ≤ 2 ^ (Lpar N - 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
    _ ≤ N := h2

theorem two_pow_ge (k : ℕ) (hk : 40 ≤ k) : 1024 * k ≤ 2 ^ k := by
  induction k, hk using Nat.le_induction with
  | base => norm_num
  | succ k hk ih =>
    rw [pow_succ]
    omega

/-- Size relations between `N`, `ℓ`, `u` in the large range. -/
theorem large_ell (N w : ℕ) (h : Large N w) :
    1024 * 2 ^ upar N ≤ ellpar N ∧ ellpar N * 2 ^ upar N ≤ 2 * N ∧
    1024 * ellpar N ≤ N ∧ 1024 * upar N ≤ ellpar N := by
  obtain ⟨hN1, _, _, hpow⟩ := large_basic N w h
  obtain ⟨hu, _⟩ := h
  obtain ⟨hlt, hle⟩ := ellpar_bounds N
  have hp : 0 < 2 ^ upar N := by positivity
  have e15 : 15 * upar N = upar N + 14 * upar N := by ring
  have e14 : 14 * upar N = 13 * upar N + upar N := by ring
  have h15 : (2 : ℕ) ^ (15 * upar N) = 2 ^ upar N * 2 ^ (14 * upar N) := by
    rw [← pow_add, ← e15]
  have h14 : (2 : ℕ) ^ (14 * upar N) = 2 ^ (13 * upar N) * 2 ^ upar N := by
    rw [← pow_add, ← e14]
  have h10 : (2 : ℕ) ^ 10 = 1024 := by norm_num
  have h11 : (2 : ℕ) ^ 11 = 2048 := by norm_num
  have h13 : 1024 ≤ 2 ^ (13 * upar N) := by
    rw [← h10]
    exact Nat.pow_le_pow_right (by norm_num) (by omega)
  have hu11 : 2048 ≤ 2 ^ upar N := by
    rw [← h11]
    exact Nat.pow_le_pow_right (by norm_num) (by omega)
  have hu20 : 1024 * upar N ≤ 2 ^ upar N := two_pow_ge (upar N) hu
  have hell : 2 ^ (14 * upar N) < ellpar N := by
    have h1 : 2 ^ upar N * 2 ^ (14 * upar N) < 2 ^ upar N * ellpar N := by
      rw [← h15, Nat.mul_comm (2 ^ upar N) (ellpar N)]
      exact lt_of_le_of_lt hpow hlt
    exact Nat.lt_of_mul_lt_mul_left h1
  have hbig : 1024 * 2 ^ upar N ≤ ellpar N := by
    have h1 : 1024 * 2 ^ upar N ≤ 2 ^ (13 * upar N) * 2 ^ upar N :=
      Nat.mul_le_mul_right _ h13
    rw [← h14] at h1
    exact h1.trans hell.le
  have hmul : ellpar N * 2 ^ upar N ≤ 2 * N := by
    have h2 : ellpar N = (ellpar N - 1) + 1 := by
      have := ellpar_pos N
      omega
    have h1 : ellpar N * 2 ^ upar N = (ellpar N - 1) * 2 ^ upar N + 2 ^ upar N := by
      conv_lhs => rw [h2]
      ring
    have h4 : 2 ^ upar N ≤ 2 ^ (15 * upar N) :=
      Nat.pow_le_pow_right (by norm_num) (by omega)
    have h3 : 2 ^ upar N ≤ N := h4.trans hpow
    rw [h1]
    exact (Nat.add_le_add hle h3).trans (by omega)
  refine ⟨hbig, hmul, ?_, ?_⟩
  · have h1 : ellpar N * 2048 ≤ ellpar N * 2 ^ upar N := Nat.mul_le_mul_left _ hu11
    have h2 := h1.trans hmul
    omega
  · have h1 : 2 ^ upar N ≤ 1024 * 2 ^ upar N := Nat.le_mul_of_pos_left _ (by norm_num)
    exact hu20.trans (h1.trans hbig)

end BBP
