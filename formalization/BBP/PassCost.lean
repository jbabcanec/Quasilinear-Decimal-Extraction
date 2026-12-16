import BBP.FamilyCost
import BBP.Extract

/-!
# Bit cost of one pass

Explicit bounds for binary powering, the combination of the four families,
and the fractional part with its stopping test, followed by the cost of a
whole pass in terms of a uniform bound for its blocks.
-/

namespace BBP

open Cost Series

/-! ### Binary powering -/

theorem size_half_lt (k : ℕ) (hk : 0 < k) : (k / 2).size + 1 ≤ k.size := by
  have h : (k / 2).size < k.size := by
    rw [Nat.lt_size]
    by_cases h2 : k / 2 = 0
    · rw [h2, Nat.size_zero, pow_zero]
      exact hk
    · have hpos : 0 < (k / 2).size := Nat.size_pos.mpr (Nat.pos_of_ne_zero h2)
      have h3 : 2 ^ ((k / 2).size - 1) ≤ k / 2 := Nat.lt_size.mp (by omega)
      have h4 : 2 ^ (k / 2).size = 2 * 2 ^ ((k / 2).size - 1) := by
        conv_lhs => rw [show (k / 2).size = ((k / 2).size - 1) + 1 by omega]
        rw [pow_succ]
        ring
      omega
  omega

theorem bits_pow_le (b : ℤ) (β : ℕ) (hb0 : 0 ≤ b) (hb : b < 2 ^ β) (e n : ℕ) (he : e ≤ n) :
    bits (b ^ e) ≤ β * n + 2 := by
  have h1 : b ^ e ≤ (2 ^ β) ^ e := pow_le_pow_left₀ hb0 hb.le e
  have h2 : ((2 : ℤ) ^ β) ^ e ≤ 2 ^ (β * n) := by
    rw [← pow_mul]
    exact pow_le_pow_right₀ (by norm_num) (Nat.mul_le_mul_left β he)
  have h3 := bits_le_of_le (pow_nonneg hb0 e) (h1.trans h2)
  rwa [bits_two_pow] at h3

theorem powFuelC_cost (b : ℤ) (β : ℕ) (hb0 : 0 ≤ b) (hb : b < 2 ^ β) (n : ℕ) :
    ∀ fuel k : ℕ, k ≤ fuel → k ≤ n →
      (powFuelC b fuel k).cost ≤ k.size * (2 * mulCost (2 * (β * n + 2) + β + 1)) := by
  intro fuel
  induction fuel with
  | zero =>
    intro k hk _
    have h0 : k = 0 := Nat.le_zero.mp hk
    subst h0
    simp [powFuelC]
  | succ fuel ih =>
    intro k hk hkn
    by_cases h0 : k = 0
    · subst h0
      simp [powFuelC]
    · have hhalf : k / 2 ≤ fuel := by omega
      have ihc := ih (k / 2) hhalf (by omega)
      have hsize := size_half_lt k (Nat.pos_of_ne_zero h0)
      have hval := powFuelC_val b fuel (k / 2) hhalf
      have bh : bits (b ^ (k / 2)) ≤ β * n + 2 := bits_pow_le b β hb0 hb _ n (by omega)
      have bs : bits (b ^ (k / 2) * b ^ (k / 2)) ≤ β * n + 2 := by
        rw [← pow_add]
        exact bits_pow_le b β hb0 hb _ n (by omega)
      have bb : bits b ≤ β + 1 := bits_lt_two_pow hb0 hb
      have m1 : mulCost (bits (b ^ (k / 2)) + bits (b ^ (k / 2))) ≤
          mulCost (2 * (β * n + 2) + β + 1) := mulCost_mono (by omega)
      have m2 : mulCost (bits (b ^ (k / 2) * b ^ (k / 2)) + bits b) ≤
          mulCost (2 * (β * n + 2) + β + 1) := mulCost_mono (by omega)
      have hexp : k.size * (2 * mulCost (2 * (β * n + 2) + β + 1)) ≥
          (k / 2).size * (2 * mulCost (2 * (β * n + 2) + β + 1)) +
            2 * mulCost (2 * (β * n + 2) + β + 1) := by
        have h1 : ((k / 2).size + 1) * (2 * mulCost (2 * (β * n + 2) + β + 1)) ≤
            k.size * (2 * mulCost (2 * (β * n + 2) + β + 1)) :=
          Nat.mul_le_mul_right _ hsize
        rw [Nat.add_mul, Nat.one_mul] at h1
        exact h1
      by_cases hodd : k % 2 = 1
      · simp only [powFuelC, if_neg h0, cost_bind, if_pos hodd, cost_mulC, val_mulC, hval]
        omega
      · simp only [powFuelC, if_neg h0, cost_bind, if_neg hodd, cost_mulC, cost_pure, hval]
        omega

theorem powC_cost (b : ℤ) (β : ℕ) (hb0 : 0 ≤ b) (hb : b < 2 ^ β) (n : ℕ) :
    (powC b n).cost ≤ n.size * (2 * mulCost (2 * (β * n + 2) + β + 1)) :=
  powFuelC_cost b β hb0 hb n n n (le_refl n) (le_refl n)

/-! ### Combining the four families -/

set_option maxHeartbeats 4000000 in
theorem combineC_cost (f1 f2 f3 f4 : ℤ × ℤ) (W : ℕ)
    (h1 : bits f1.1 ≤ W ∧ bits f1.2 ≤ W) (h2 : bits f2.1 ≤ W ∧ bits f2.2 ≤ W)
    (h3 : bits f3.1 ≤ W ∧ bits f3.2 ≤ W) (h4 : bits f4.1 ≤ W ∧ bits f4.2 ≤ W) :
    (combineC f1 f2 f3 f4).cost ≤ 12 * mulCost (12 * W + 8) ∧
    bits (combineC f1 f2 f3 f4).val.1 ≤ 12 * W + 8 ∧
    bits (combineC f1 f2 f3 f4).val.2 ≤ 12 * W + 8 := by
  obtain ⟨n1, d1⟩ := h1
  obtain ⟨n2, d2⟩ := h2
  obtain ⟨n3, d3⟩ := h3
  obtain ⟨n4, d4⟩ := h4
  have a1 := bits_mul_le f1.1 f2.2
  have a2 := bits_shl_le (f1.1 * f2.2) 3
  have a3 := bits_mul_le f2.1 f1.2
  have n12 := bits_sub_le' (f1.1 * f2.2 * 2 ^ 3) (f2.1 * f1.2)
  have d12 := bits_mul_le f1.2 f2.2
  have b1 := bits_mul_le f3.1 f4.2
  have b2 := bits_shl_le (f3.1 * f4.2) 1
  have b3 := bits_mul_le f4.1 f3.2
  have n34 := bits_add_le' (f3.1 * f4.2 * 2 ^ 1) (f4.1 * f3.2)
  have d34 := bits_mul_le f3.2 f4.2
  have c1 := bits_mul_le (f1.1 * f2.2 * 2 ^ 3 - f2.1 * f1.2) (f3.2 * f4.2)
  have c2 := bits_mul_le (f3.1 * f4.2 * 2 ^ 1 + f4.1 * f3.2) (f1.2 * f2.2)
  have nn := bits_sub_le' ((f1.1 * f2.2 * 2 ^ 3 - f2.1 * f1.2) * (f3.2 * f4.2))
    ((f3.1 * f4.2 * 2 ^ 1 + f4.1 * f3.2) * (f1.2 * f2.2))
  have dd := bits_mul_le (f1.2 * f2.2) (f3.2 * f4.2)
  obtain ⟨X, hX⟩ : ∃ X, X = 12 * W + 8 := ⟨_, rfl⟩
  rw [← hX]
  have hcost : (combineC f1 f2 f3 f4).cost =
      mulCost (bits f1.1 + bits f2.2) + (bits (f1.1 * f2.2) + 3 +
        (mulCost (bits f2.1 + bits f1.2) +
          (bits (f1.1 * f2.2 * 2 ^ 3) + bits (f2.1 * f1.2) +
            (mulCost (bits f1.2 + bits f2.2) +
              (mulCost (bits f3.1 + bits f4.2) + (bits (f3.1 * f4.2) + 1 +
                (mulCost (bits f4.1 + bits f3.2) +
                  (bits (f3.1 * f4.2 * 2 ^ 1) + bits (f4.1 * f3.2) +
                    (mulCost (bits f3.2 + bits f4.2) +
                      (mulCost (bits (f1.1 * f2.2 * 2 ^ 3 - f2.1 * f1.2) +
                          bits (f3.2 * f4.2)) +
                        (mulCost (bits (f3.1 * f4.2 * 2 ^ 1 + f4.1 * f3.2) +
                            bits (f1.2 * f2.2)) +
                          (bits ((f1.1 * f2.2 * 2 ^ 3 - f2.1 * f1.2) * (f3.2 * f4.2)) +
                              bits ((f3.1 * f4.2 * 2 ^ 1 + f4.1 * f3.2) * (f1.2 * f2.2)) +
                            (mulCost (bits (f1.2 * f2.2) + bits (f3.2 * f4.2)) +
                              0))))))))))))) := by
    simp only [combineC, cost_bind, cost_mulC, cost_shlC, cost_subC, cost_addC, cost_pure,
      val_mulC, val_shlC, val_subC, val_addC]
  rw [hcost, combineC_val]
  have hWpos : 0 < X := by omega
  have hlin := le_mulCost hWpos
  have m1 : mulCost (bits f1.1 + bits f2.2) ≤ mulCost X := mulCost_mono (by omega)
  have m2 : mulCost (bits f2.1 + bits f1.2) ≤ mulCost X := mulCost_mono (by omega)
  have m3 : mulCost (bits f1.2 + bits f2.2) ≤ mulCost X := mulCost_mono (by omega)
  have m4 : mulCost (bits f3.1 + bits f4.2) ≤ mulCost X := mulCost_mono (by omega)
  have m5 : mulCost (bits f4.1 + bits f3.2) ≤ mulCost X := mulCost_mono (by omega)
  have m6 : mulCost (bits f3.2 + bits f4.2) ≤ mulCost X := mulCost_mono (by omega)
  have m7 : mulCost (bits (f1.1 * f2.2 * 2 ^ 3 - f2.1 * f1.2) + bits (f3.2 * f4.2)) ≤
      mulCost X := mulCost_mono (by omega)
  have m8 : mulCost (bits (f3.1 * f4.2 * 2 ^ 1 + f4.1 * f3.2) + bits (f1.2 * f2.2)) ≤
      mulCost X := mulCost_mono (by omega)
  have m9 : mulCost (bits (f1.2 * f2.2) + bits (f3.2 * f4.2)) ≤ mulCost X :=
    mulCost_mono (by omega)
  refine ⟨by omega, ?_, ?_⟩
  · show bits ((f1.1 * f2.2 * 2 ^ 3 - f2.1 * f1.2) * (f3.2 * f4.2) -
        (f3.1 * f4.2 * 2 ^ 1 + f4.1 * f3.2) * (f1.2 * f2.2)) ≤ X
    omega
  · show bits (f1.2 * f2.2 * (f3.2 * f4.2)) ≤ X
    omega

/-! ### The fractional part and the stopping test -/

/-- Size scale of the final step. -/
def finishWeight (n w G m Wc : ℕ) : ℕ := 3 * n + 4 * w + 2 * Wc + 2 * m + G + 16

set_option maxHeartbeats 4000000 in
theorem finishC_cost (num den : ℤ) (n w G m Wc : ℕ) (hden : 0 < den)
    (hnum : bits num ≤ Wc) (hdenb : bits den ≤ Wc) :
    (finishC num den n w G m).cost ≤
      n.size * (2 * mulCost (6 * n + 8)) + w.size * (2 * mulCost (8 * w + 9)) +
        12 * mulCost (finishWeight n w G m Wc) := by
  obtain ⟨Q, hQ⟩ : ∃ Q, Q = den * 2 ^ m := ⟨_, rfl⟩
  obtain ⟨X, hXdef⟩ : ∃ X : ℤ, X = 5 ^ n := ⟨_, rfl⟩
  obtain ⟨tw, htw⟩ : ∃ tw : ℤ, tw = 10 ^ w := ⟨_, rfl⟩
  obtain ⟨U, hU⟩ : ∃ U, U = X * num % Q := ⟨_, rfl⟩
  obtain ⟨r, hr⟩ : ∃ r, r = tw * U % Q := ⟨_, rfl⟩
  have hQpos : 0 < Q := by
    rw [hQ]
    positivity
  have p5 := powC_cost 5 3 (by norm_num) (by norm_num) n
  have p10 := powC_cost 10 4 (by norm_num) (by norm_num) w
  have e5 : 2 * (3 * n + 2) + 3 + 1 = 6 * n + 8 := by ring
  have e10 : 2 * (4 * w + 2) + 4 + 1 = 8 * w + 9 := by ring
  rw [e5] at p5
  rw [e10] at p10
  have bX : bits X ≤ 3 * n + 2 := by
    rw [hXdef]
    exact bits_pow_le 5 3 (by norm_num) (by norm_num) n n (le_refl n)
  have btw : bits tw ≤ 4 * w + 2 := by
    rw [htw]
    exact bits_pow_le 10 4 (by norm_num) (by norm_num) w w (le_refl w)
  have bQ : bits Q ≤ Wc + m + 2 := by
    have := bits_shl_le den m
    rw [hQ]
    omega
  have bXN := bits_mul_le X num
  have bU : bits U ≤ bits Q := by
    rw [hU]
    exact bits_emod_le _ _ hQpos
  have btU := bits_mul_le tw U
  have br : bits r ≤ bits Q := by
    rw [hr]
    exact bits_emod_le _ _ hQpos
  have hr0 : 0 ≤ r := by
    rw [hr]
    exact Int.emod_nonneg _ hQpos.ne'
  have hrQ : r < Q := by
    rw [hr]
    exact Int.emod_lt_of_pos _ hQpos
  have bqr : bits (Q - r) ≤ bits Q := bits_le_of_le (by omega) (by omega)
  have blhs := bits_mul_le tw Q
  have btG : bits ((2 : ℤ) ^ G) = G + 2 := bits_two_pow G
  have br1 := bits_mul_le ((2 : ℤ) ^ G) r
  have br2 := bits_mul_le ((2 : ℤ) ^ G) (Q - r)
  obtain ⟨W, hW⟩ : ∃ W, W = finishWeight n w G m Wc := ⟨_, rfl⟩
  have hWdef : W = 3 * n + 4 * w + 2 * Wc + 2 * m + G + 16 := by rw [hW, finishWeight]
  rw [← hW]
  have hcost : (finishC num den n w G m).cost =
      (powC 5 n).cost + (bits den + m + (mulCost (bits X + bits num) +
        (mulCost (bits (X * num) + bits Q) + ((powC 10 w).cost +
          (mulCost (bits tw + bits U) + (mulCost (bits (tw * U) + bits Q) +
            (mulCost (bits (tw * U) + bits Q) + (mulCost (bits tw + bits Q) +
              (G + 2 + (mulCost (bits ((2 : ℤ) ^ G) + bits r) +
                (bits Q + bits r + (mulCost (bits ((2 : ℤ) ^ G) + bits (Q - r)) +
                  (bits (tw * Q) + bits (2 ^ G * r) +
                    (bits (tw * Q) + bits (2 ^ G * (Q - r)) + 0)))))))))))))) := by
    rw [hr, hU, hQ, hXdef, htw]
    simp only [finishC, cost_bind, cost_shlC, cost_mulC, cost_modC, cost_divC, cost_pow2C,
      cost_subC, cost_ltC, cost_pure, val_shlC, val_mulC, val_modC, val_divC, val_pow2C,
      val_subC, powC_val]
  rw [hcost]
  have hlin := le_mulCost (show 0 < W by omega)
  have m1 : mulCost (bits X + bits num) ≤ mulCost W := mulCost_mono (by omega)
  have m2 : mulCost (bits (X * num) + bits Q) ≤ mulCost W := mulCost_mono (by omega)
  have m3 : mulCost (bits tw + bits U) ≤ mulCost W := mulCost_mono (by omega)
  have m4 : mulCost (bits (tw * U) + bits Q) ≤ mulCost W := mulCost_mono (by omega)
  have m5 : mulCost (bits tw + bits Q) ≤ mulCost W := mulCost_mono (by omega)
  have m6 : mulCost (bits ((2 : ℤ) ^ G) + bits r) ≤ mulCost W := mulCost_mono (by omega)
  have m7 : mulCost (bits ((2 : ℤ) ^ G) + bits (Q - r)) ≤ mulCost W :=
    mulCost_mono (by omega)
  omega

/-! ### One pass -/

set_option maxHeartbeats 4000000 in
/-- **Explicit cost of a pass**, given a uniform bound `Cb` on the cost of
generating one block leaf and a uniform bound `Wb` on its weight, for each
of the four families. -/
theorem passC_cost (fz : BlockFactorizer) (hfz : fz.Valid) (N w G Cb Wb : ℕ)
    (hblock : ∀ A₀ a : ℕ, (A₀, a) ∈ [(1, 8), (1, 2), (5, 8), (3, 4)] →
      ∀ lo rem : ℕ, 0 < rem → lo + rem = Kof N G + 1 →
      (blockLeafC fz (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).val (A₀ + a * lo) a
        (min (ellpar N) rem) (vpar N)
        (decide (4 * (rem - min (ellpar N) rem) < mof N G))).cost +
          (4 * (A₀ + a * (lo + rem)).size + 4) ≤ Cb ∧
      Asm.Good (blockLeafC fz (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).val
        (A₀ + a * lo) a (min (ellpar N) rem) (vpar N)
        (decide (4 * (rem - min (ellpar N) rem) < mof N G))).val ∧
      Asm.wt (blockLeafC fz (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).val
        (A₀ + a * lo) a (min (ellpar N) rem) (vpar N)
        (decide (4 * (rem - min (ellpar N) rem) < mof N G))).val ≤ Wb) :
    (passC fz N w G).cost ≤
      (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).cost +
      4 * (((Kof N G + 1) / ellpar N + 1) * Cb +
        Nat.clog 2 ((Kof N G + 1) / ellpar N + 1) *
          (5 * mulCost (3 * (((Kof N G + 1) / ellpar N + 1) * Wb)))) +
      12 * mulCost (12 * (((Kof N G + 1) / ellpar N + 1) * Wb) + 8) +
      ((N - 1).size * (2 * mulCost (6 * (N - 1) + 8)) +
        w.size * (2 * mulCost (8 * w + 9)) +
        12 * mulCost (finishWeight (N - 1) w G (mof N G)
          (12 * (((Kof N G + 1) / ellpar N + 1) * Wb) + 8))) := by
  obtain ⟨ctx, hctx⟩ : ∃ ctx, ctx = (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).val :=
    ⟨_, rfl⟩
  rw [← hctx] at hblock
  have hℓ := ellpar_pos N
  have hT : 0 < Kof N G + 1 := Nat.succ_pos _
  obtain ⟨c1, n1, d1⟩ := familyC_cost fz ctx 1 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)
    Cb Wb hℓ hT (hblock 1 8 (by simp))
  obtain ⟨c2, n2, d2⟩ := familyC_cost fz ctx 1 2 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)
    Cb Wb hℓ hT (hblock 1 2 (by simp))
  obtain ⟨c3, n3, d3⟩ := familyC_cost fz ctx 5 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)
    Cb Wb hℓ hT (hblock 5 8 (by simp))
  obtain ⟨c4, n4, d4⟩ := familyC_cost fz ctx 3 4 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)
    Cb Wb hℓ hT (hblock 3 4 (by simp))
  obtain ⟨cc, cn, cd⟩ := combineC_cost _ _ _ _ (((Kof N G + 1) / ellpar N + 1) * Wb)
    ⟨n1, d1⟩ ⟨n2, d2⟩ ⟨n3, d3⟩ ⟨n4, d4⟩
  have hB : ∀ A₀ a s : ℕ, Odd A₀ → a = 2 ^ s → 0 < s → A₀ + a * (Kof N G + 1) ≤
      8 * (Kof N G + 1) + 8 →
      0 < (familyC fz ctx A₀ a (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val.2 := by
    intro A₀ a s hA₀ ha hs hBnd
    rw [hctx]
    exact (familyC_spec fz hfz (ellpar N) _ hℓ A₀ a s (vpar N) (mof N G) (Kof N G + 1)
      hA₀ ha hs hBnd).1
  have p1 := hB 1 8 3 (by decide) (by norm_num) (by norm_num) (by omega)
  have p2 := hB 1 2 1 (by decide) (by norm_num) (by norm_num) (by omega)
  have p3 := hB 5 8 3 (by decide) (by norm_num) (by norm_num) (by omega)
  have p4 := hB 3 4 2 (by decide) (by norm_num) (by norm_num) (by omega)
  have pc := (combineC_spec _ _ _ _ p1 p2 p3 p4).1
  have fc := finishC_cost _ _ (N - 1) w G (mof N G) _ pc cn cd
  have hcost : (passC fz N w G).cost =
      (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).cost +
      ((familyC fz ctx 1 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).cost +
      ((familyC fz ctx 1 2 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).cost +
      ((familyC fz ctx 5 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).cost +
      ((familyC fz ctx 3 4 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).cost +
      ((combineC
          (familyC fz ctx 1 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
          (familyC fz ctx 1 2 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
          (familyC fz ctx 5 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
          (familyC fz ctx 3 4 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val).cost +
        (finishC
          (combineC
            (familyC fz ctx 1 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
            (familyC fz ctx 1 2 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
            (familyC fz ctx 5 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
            (familyC fz ctx 3 4 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val).val.1
          (combineC
            (familyC fz ctx 1 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
            (familyC fz ctx 1 2 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
            (familyC fz ctx 5 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val
            (familyC fz ctx 3 4 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val).val.2
          (N - 1) w G (mof N G)).cost))))) := by
    rw [hctx]
    simp only [passC, cost_bind]
  rw [hcost]
  omega

end BBP
