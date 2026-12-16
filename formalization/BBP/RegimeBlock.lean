import BBP.Regime

/-!
# Sizes of the first pass in the large range

* `valid_weight`: valid prime-fraction data have at most `(v + 12) ℓ`
  fractions and leaf weight at most `5 (v + 12) ℓ`, by Lemma `lem:lcm`.
* the quantities `HbOf, RbOf, lamOf, LamOf, SOf` bound the block sizes of
  the first pass, and the lemmas `regime_*` relate them to `N`, `L`, `u`,
  `ℓ` when `Large N w` holds.
-/

namespace BBP

open Cost Series

/-! ### Sizes of valid prime-fraction data -/

theorem blockLcm_pos (A a t : ℕ) (hA : 0 < A) : 0 < blockLcm A a t := by
  apply Nat.pos_of_ne_zero
  rw [blockLcm, Ne, Finset.lcm_eq_zero_iff]
  rintro ⟨j, _, hj⟩
  omega

theorem list_weight_bound (mods : BlockData) (h : ∀ cq ∈ mods, 2 ≤ cq.2) :
    ∃ σ : ℕ, (2 : ℤ) ^ σ ≤ (mods.map Prod.snd).prod ∧ mods.length ≤ σ ∧
      leafWeight mods ≤ σ + 4 * mods.length := by
  induction mods with
  | nil => exact ⟨0, by simp, by simp, by simp [leafWeight]⟩
  | cons cq rest ih =>
    obtain ⟨σ, h1, h2, h3⟩ := ih fun x hx => h x (by simp [hx])
    have hq : 2 ≤ cq.2 := h cq (by simp)
    obtain ⟨s, hs⟩ : ∃ s, s = cq.2.natAbs.size := ⟨_, rfl⟩
    have hs2 : 2 ≤ s := by
      rw [hs]
      have h4 : 1 < cq.2.natAbs.size := Nat.lt_size.mpr (by omega)
      omega
    have hpow : (2 : ℤ) ^ (s - 1) ≤ cq.2 := by
      have h4 : 2 ^ (s - 1) ≤ cq.2.natAbs := Nat.lt_size.mp (by omega)
      have h5 : ((2 ^ (s - 1) : ℕ) : ℤ) ≤ (cq.2.natAbs : ℤ) := by exact_mod_cast h4
      rw [Int.natCast_natAbs, abs_of_nonneg (by omega)] at h5
      exact_mod_cast h5
    refine ⟨σ + (s - 1), ?_, ?_, ?_⟩
    · simp only [List.map_cons, List.prod_cons]
      rw [pow_add, mul_comm]
      exact mul_le_mul hpow h1 (by positivity) (by omega)
    · simp only [List.length_cons]
      omega
    · have hlw : leafWeight (cq :: rest) = bits cq.2 + 2 + leafWeight rest := by
        simp [leafWeight]
      have hb : bits cq.2 = s + 1 := by rw [hs]; rfl
      rw [hlw, hb]
      simp only [List.length_cons]
      omega

/-- **Sizes of valid block data**, from the least-common-denominator bound. -/
theorem valid_weight (A a s t B l v : ℕ) (mods : BlockData)
    (hvalid : ValidBlockData A a t mods) (hA : Odd A) (hs : 0 < s) (ha : a = 2 ^ s)
    (ht : 0 < t) (htl : t ≤ l) (hB : ∀ j < t, A + a * j ≤ B) (hBl : B ≤ l * 2 ^ v) :
    mods.length ≤ (v + 12) * l ∧ leafWeight mods ≤ 5 * ((v + 12) * l) := by
  obtain ⟨σ, h1, h2, h3⟩ := list_weight_bound mods fun cq hcq => (hvalid.range cq hcq).2.2
  have hlcm := blockLcm_le_two_pow A a s t B l v hA hs ha ht htl hB hBl
  have hpos : (0 : ℤ) < ((blockLcm A a t : ℕ) : ℤ) := by
    exact_mod_cast blockLcm_pos A a t hA.pos
  have hle : (mods.map Prod.snd).prod ≤ ((blockLcm A a t : ℕ) : ℤ) :=
    Int.le_of_dvd hpos hvalid.dvd
  have hcast : ((blockLcm A a t : ℕ) : ℤ) ≤ (2 : ℤ) ^ ((v + 12) * l) := by
    exact_mod_cast hlcm
  have hσ : σ ≤ (v + 12) * l :=
    (pow_le_pow_iff_right₀ (by norm_num : (1 : ℤ) < 2)).mp (h1.trans (hle.trans hcast))
  constructor <;> omega

/-! ### First-pass size parameters -/

/-- Bound on the prime-fraction leaf weight of a block. -/
def HbOf (N : ℕ) : ℕ := 5 * ((upar N + 19) * ellpar N)

/-- Bound on the number of terms of the transformed series. -/
def RbOf (N : ℕ) : ℕ := (4 * ellpar N + 6) / vpar N + 1

/-- Bound on all denominators of the first pass. -/
def BOf (N w : ℕ) : ℕ := 8 * (Kof N (initialGuard (N - 1) w) + 1) + 8

/-- Bound on the bit length of a leaf of the real tree. -/
def lamOf (N w : ℕ) : ℕ := leafBits (BOf N w) 8 (RbOf N)

/-- The common logarithm bound. -/
def LamOf (N : ℕ) : ℕ := 3 * Lpar N

/-- The size scale of one block. -/
def SOf (N w : ℕ) : ℕ := HbOf N + RbOf N * lamOf N w + ellpar N + 1

theorem regime_T (N w : ℕ) (h : Large N w) :
    Kof N (initialGuard (N - 1) w) + 1 = 9 * N + 8 * w + 10 ∧
    mof N (initialGuard (N - 1) w) = 35 * N + 32 * w + 38 ∧
    BOf N w = 72 * N + 64 * w + 88 ∧ BOf N w ≤ 128 * N := by
  obtain ⟨_, hN⟩ := h
  obtain ⟨_, hK, hm⟩ := first_pass_values N w (by omega)
  have hT : Kof N (initialGuard (N - 1) w) + 1 = 9 * N + 8 * w + 10 := by rw [hK]
  have hB : BOf N w = 72 * N + 64 * w + 88 := by
    rw [BOf, hK]
    omega
  exact ⟨hT, hm, hB, by omega⟩

theorem regime_B (N w : ℕ) (h : Large N w) :
    BOf N w ≤ ellpar N * 2 ^ (upar N + 7) := by
  obtain ⟨_, _, _, hB⟩ := regime_T N w h
  obtain ⟨hlt, _⟩ := ellpar_bounds N
  have h7 : (2 : ℕ) ^ (upar N + 7) = 2 ^ upar N * 128 := by
    rw [pow_add]
    norm_num
  rw [h7, ← Nat.mul_assoc]
  omega

theorem regime_Rb (N w : ℕ) (h : Large N w) :
    RbOf N * vpar N ≤ 5 * ellpar N ∧ RbOf N ≤ 5 * ellpar N ∧ 1 ≤ RbOf N := by
  obtain ⟨_, _, _, hlu⟩ := large_ell N w h
  obtain ⟨hv1, hv2, _⟩ := vpar_bounds N (by have := h.1; omega)
  obtain ⟨R, hR⟩ : ∃ R, R = RbOf N := ⟨_, rfl⟩
  have hRv : R * vpar N ≤ 5 * ellpar N := by
    rw [hR, RbOf, Nat.add_mul, Nat.one_mul]
    have h1 : (4 * ellpar N + 6) / vpar N * vpar N ≤ 4 * ellpar N + 6 :=
      Nat.div_mul_le_self _ _
    have hu := h.1
    omega
  rw [← hR]
  refine ⟨hRv, ?_, ?_⟩
  · have h1 : R * 1 ≤ R * vpar N := Nat.mul_le_mul_left R hv1
    omega
  · rw [hR, RbOf]
    exact Nat.le_add_left 1 _

theorem regime_lam (N w : ℕ) (h : Large N w) :
    lamOf N w ≤ Lpar N + 12 := by
  obtain ⟨hN1, _, _, _⟩ := large_basic N w h
  obtain ⟨_, _, _, hB⟩ := regime_T N w h
  obtain ⟨_, hR, _⟩ := regime_Rb N w h
  obtain ⟨_, _, hlN, _⟩ := large_ell N w h
  obtain ⟨hNlt, _⟩ := size_bounds N hN1
  simp only [lamOf, leafBits]
  have hb : bits (15 * ((BOf N w : ℤ) + (8 : ℕ) * (RbOf N : ℤ))) ≤ Lpar N + 11 + 1 := by
    apply bits_lt_two_pow (by positivity)
    have h1 : (15 * ((BOf N w : ℤ) + (8 : ℕ) * (RbOf N : ℤ))) ≤ ((2040 * N : ℕ) : ℤ) := by
      have h2 : 15 * (BOf N w + 8 * RbOf N) ≤ 2040 * N := by omega
      exact_mod_cast h2
    have h3 : ((2040 * N : ℕ) : ℤ) < 2 ^ (Lpar N + 11) := by
      have h4 : 2040 * N < 2 ^ (Lpar N + 11) := by
        rw [pow_add]
        have h5 : (2 : ℕ) ^ 11 = 2048 := by norm_num
        rw [h5]
        omega
      exact_mod_cast h4
    exact lt_of_le_of_lt h1 h3
  omega

/-- `u ℓ` is small against `N`. -/
theorem regime_ul (N w : ℕ) (h : Large N w) : 512 * (upar N * ellpar N) ≤ N := by
  obtain ⟨_, hmul, _, _⟩ := large_ell N w h
  have hu := two_pow_ge (upar N) h.1
  have h1 : 1024 * upar N * ellpar N ≤ 2 ^ upar N * ellpar N := Nat.mul_le_mul_right _ hu
  have h2 : 2 ^ upar N * ellpar N = ellpar N * 2 ^ upar N := Nat.mul_comm _ _
  have h3 : 1024 * upar N * ellpar N = 1024 * (upar N * ellpar N) := Nat.mul_assoc _ _ _
  omega

/-- The transformed series has total leaf weight `O(u ℓ)`. -/
theorem regime_Rlam (N w : ℕ) (h : Large N w) :
    RbOf N * lamOf N w ≤ 30 * (upar N * ellpar N) := by
  obtain ⟨_, h16, _, _⟩ := large_basic N w h
  obtain ⟨hRv, _, _⟩ := regime_Rb N w h
  obtain ⟨_, hLu⟩ := upar_sq N
  obtain ⟨_, _, hv3⟩ := vpar_bounds N (by have := h.1; omega)
  have hlam := regime_lam N w h
  have hu := h.1
  -- λ ≤ 2L ≤ 6 u v
  have hL : Lpar N ≤ 3 * (upar N * vpar N) := by
    have h1 : upar N * upar N ≤ upar N * (3 * vpar N) := Nat.mul_le_mul_left _ hv3
    have h2 : upar N * (3 * vpar N) = 3 * (upar N * vpar N) := by ring
    omega
  have hlam2 : lamOf N w ≤ 6 * (upar N * vpar N) := by omega
  calc RbOf N * lamOf N w ≤ RbOf N * (6 * (upar N * vpar N)) := Nat.mul_le_mul_left _ hlam2
    _ = 6 * upar N * (RbOf N * vpar N) := by ring
    _ ≤ 6 * upar N * (5 * ellpar N) := Nat.mul_le_mul_left _ hRv
    _ = 30 * (upar N * ellpar N) := by ring

theorem regime_S (N w : ℕ) (h : Large N w) :
    SOf N w ≤ 41 * (upar N * ellpar N) ∧ 1 ≤ SOf N w := by
  have hR := regime_Rlam N w h
  have hu := h.1
  have hℓ := ellpar_pos N
  simp only [SOf, HbOf]
  have h1 : (upar N + 19) * ellpar N ≤ 2 * upar N * ellpar N :=
    Nat.mul_le_mul_right _ (by omega)
  have h2 : 2 * upar N * ellpar N = 2 * (upar N * ellpar N) := Nat.mul_assoc _ _ _
  have h3 : ellpar N + 1 ≤ upar N * ellpar N := by
    have h4 : 2 * ellpar N ≤ upar N * ellpar N := Nat.mul_le_mul_right _ (by omega)
    omega
  constructor <;> omega

/-- Everything of size `O(L N)` is below `2^Λ`. -/
theorem lt_two_pow_Lam (N w : ℕ) (h : Large N w) (x : ℕ)
    (hx : x ≤ 8192 * (Lpar N * N)) : x < 2 ^ LamOf N := by
  obtain ⟨hN1, h16, _, _⟩ := large_basic N w h
  obtain ⟨hNlt, _⟩ := size_bounds N hN1
  have hu := h.1
  have hL13 : 13 ≤ Lpar N := by omega
  have h8192 : (8192 : ℕ) ≤ 2 ^ Lpar N := by
    have h13 : (2 : ℕ) ^ 13 = 8192 := by norm_num
    rw [← h13]
    exact Nat.pow_le_pow_right (by norm_num) hL13
  have hLlt : Lpar N < 2 ^ Lpar N := Nat.lt_two_pow_self
  have h3 : (2 : ℕ) ^ LamOf N = 2 ^ Lpar N * (2 ^ Lpar N * 2 ^ Lpar N) := by
    rw [LamOf, ← pow_add, ← pow_add]
    congr 1
    ring
  rw [h3]
  have hp : 0 < 2 ^ Lpar N := by positivity
  calc x ≤ 8192 * (Lpar N * N) := hx
    _ ≤ 2 ^ Lpar N * (Lpar N * N) := Nat.mul_le_mul_right _ h8192
    _ < 2 ^ Lpar N * (2 ^ Lpar N * 2 ^ Lpar N) := by
        apply Nat.mul_lt_mul_of_pos_left _ hp
        exact Nat.mul_lt_mul'' hLlt hNlt

theorem regime_Lam (N w : ℕ) (h : Large N w) :
    16 ≤ LamOf N ∧ lamOf N w ≤ LamOf N ∧ 256 * (SOf N w * LamOf N) < 2 ^ LamOf N := by
  obtain ⟨hN1, h16, _, _⟩ := large_basic N w h
  have hu := h.1
  have hlam := regime_lam N w h
  obtain ⟨hS, _⟩ := regime_S N w h
  have hul := regime_ul N w h
  refine ⟨by simp only [LamOf]; omega, by simp only [LamOf]; omega, ?_⟩
  apply lt_two_pow_Lam N w h
  have h1 : SOf N w * LamOf N ≤ 41 * (upar N * ellpar N) * (3 * Lpar N) :=
    Nat.mul_le_mul_right _ hS
  have h2 : 41 * (upar N * ellpar N) * (3 * Lpar N) =
      123 * (Lpar N * (upar N * ellpar N)) := by ring
  have h3 : Lpar N * (512 * (upar N * ellpar N)) ≤ Lpar N * N := Nat.mul_le_mul_left _ hul
  have h4 : Lpar N * (512 * (upar N * ellpar N)) = 512 * (Lpar N * (upar N * ellpar N)) := by
    ring
  omega

/-- The number of blocks of a family. -/
theorem regime_nb (N w : ℕ) (h : Large N w) :
    ((Kof N (initialGuard (N - 1) w) + 1) / ellpar N + 1) * ellpar N ≤ 11 * N ∧
    (Kof N (initialGuard (N - 1) w) + 1) / ellpar N + 1 ≤ 11 * N ∧
    Nat.clog 2 ((Kof N (initialGuard (N - 1) w) + 1) / ellpar N + 1) ≤ upar N + 4 := by
  obtain ⟨hT, _, _, _⟩ := regime_T N w h
  obtain ⟨_, _, hlN, _⟩ := large_ell N w h
  obtain ⟨hlt, _⟩ := ellpar_bounds N
  have hN := h.2
  have hℓ := ellpar_pos N
  obtain ⟨T, hTdef⟩ : ∃ T, T = Kof N (initialGuard (N - 1) w) + 1 := ⟨_, rfl⟩
  rw [← hTdef] at hT ⊢
  have hT10 : T ≤ 10 * N := by omega
  have h1 : (T / ellpar N + 1) * ellpar N ≤ 11 * N := by
    rw [Nat.add_mul, Nat.one_mul]
    have h2 : T / ellpar N * ellpar N ≤ T := Nat.div_mul_le_self _ _
    omega
  have h3 : T / ellpar N + 1 ≤ (T / ellpar N + 1) * ellpar N :=
    Nat.le_mul_of_pos_right _ hℓ
  refine ⟨h1, h3.trans h1, ?_⟩
  apply Nat.clog_le_of_le_pow
  have h4 : T / ellpar N < 10 * 2 ^ upar N := by
    apply Nat.div_lt_of_lt_mul
    have h5 : ellpar N * (10 * 2 ^ upar N) = 10 * (ellpar N * 2 ^ upar N) := by ring
    omega
  have h6 : (2 : ℕ) ^ (upar N + 4) = 16 * 2 ^ upar N := by
    rw [pow_add]
    norm_num
    ring
  have hp : 0 < 2 ^ upar N := by positivity
  omega

/-- Exactly reconstructed blocks have denominators of order `N`. -/
theorem regime_exact (N w : ℕ) (h : Large N w) (lo rem : ℕ)
    (hT : lo + rem = Kof N (initialGuard (N - 1) w) + 1)
    (hex : 4 * (rem - min (ellpar N) rem) < mof N (initialGuard (N - 1) w)) :
    RbOf N * 2 ^ vpar N ≤ 15 * lo := by
  obtain ⟨hTv, hm, _, _⟩ := regime_T N w h
  obtain ⟨_, hmul, hlN, _⟩ := large_ell N w h
  obtain ⟨_, hR, _⟩ := regime_Rb N w h
  obtain ⟨hv1, hv2, hv3⟩ := vpar_bounds N (by have := h.1; omega)
  have hu := h.1
  rw [hm] at hex
  rw [hTv] at hT
  have hlo : N ≤ 8 * lo := by omega
  -- R 2^v 8 ≤ R 2^u ≤ 5 ℓ 2^u ≤ 10 N
  have hpow : 2 ^ vpar N * 8 ≤ 2 ^ upar N := by
    have h8 : (8 : ℕ) = 2 ^ 3 := by norm_num
    rw [h8, ← pow_add]
    exact Nat.pow_le_pow_right (by norm_num) (by omega)
  have h1 : RbOf N * (2 ^ vpar N * 8) ≤ 5 * ellpar N * 2 ^ upar N :=
    Nat.mul_le_mul hR hpow
  have h2 : 5 * ellpar N * 2 ^ upar N = 5 * (ellpar N * 2 ^ upar N) := Nat.mul_assoc _ _ _
  have h3 : RbOf N * (2 ^ vpar N * 8) = 8 * (RbOf N * 2 ^ vpar N) := by ring
  omega

end BBP
