import BBP.BlockCost
import BBP.Family

/-!
# Bit cost of a family

* `blockC_cost_uniform`: the cost of one block is at most
  `400 Λ² (H + R λ + ℓ + 1)` when every size involved is below `2^Λ`.
  Here `H` bounds the prime-fraction leaf weight (the manuscript's `ℓ u`),
  `R λ` the leaf weight of the real tree (the manuscript's `ℓ L / u`), and
  `Λ` is a common logarithm bound (the manuscript's `O(L)`).
* `familyLeavesC_cost`: a family has at most `⌊T/ℓ⌋ + 1` blocks.
* `familyC_cost`: the assembly tree adds `⌈log₂(blocks)⌉` levels, each
  within `5 M(3 W)` of the total leaf weight `W`.
-/

namespace BBP

open Cost

theorem mulCost_le_mul {x Λ : ℕ} (h : x < 2 ^ Λ) : mulCost x ≤ x * Λ :=
  Nat.mul_le_mul_left x (Nat.size_le.mpr h)

theorem clog_le_of_lt {x Λ : ℕ} (h : x < 2 ^ Λ) : Nat.clog 2 x ≤ Λ :=
  Nat.clog_le_of_le_pow h.le

theorem size_le_of_lt {x Λ : ℕ} (h : x < 2 ^ Λ) : x.size ≤ Λ := Nat.size_le.mpr h

set_option maxHeartbeats 4000000 in
/-- **Uniform cost of one block.** -/
theorem blockC_cost_uniform (A a t v ℓ Hb Rb lamb Λ : ℕ) (mods : BlockData) (exact : Bool)
    (hA : 0 < A) (ha : 0 < a) (ht : t ≤ ℓ)
    (hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2)
    (hH : leafWeight mods ≤ Hb) (hm : mods.length ≤ Hb)
    (hR : (4 * t + 6) / v + 1 ≤ Rb)
    (hlam : leafBits A a ((4 * t + 6) / v + 1) ≤ lamb) (hlamΛ : lamb ≤ Λ)
    (hΛ16 : 16 ≤ Λ)
    (hΛ : 256 * ((Hb + Rb * lamb + ℓ + 1) * Λ) < 2 ^ Λ)
    (hok : exact = true → (realTestC A a t ((4 * t + 6) / v + 1)
      (realTreeC A a ((4 * t + 6) / v + 1)).val).val = true) :
    (blockC A a t v mods exact).cost ≤ 400 * (Λ ^ 2 * (Hb + Rb * lamb + ℓ + 1)) := by
  obtain ⟨S, hS⟩ : ∃ S, S = Hb + Rb * lamb + ℓ + 1 := ⟨_, rfl⟩
  rw [← hS] at hΛ ⊢
  obtain ⟨P1, hP1⟩ : ∃ P1, P1 = S * Λ := ⟨_, rfl⟩
  obtain ⟨P2, hP2⟩ : ∃ P2, P2 = Λ ^ 2 * S := ⟨_, rfl⟩
  rw [← hP1] at hΛ
  rw [← hP2]
  have hS1 : 1 ≤ S := by omega
  have hP1P2 : P1 * Λ = P2 := by rw [hP1, hP2]; ring
  have hSP1 : 16 * S ≤ P1 := by
    rw [hP1]
    nlinarith
  have hΛP1 : Λ ≤ P1 := by
    rw [hP1]
    nlinarith
  have hP1le : 16 * P1 ≤ P2 := by
    rw [← hP1P2]
    nlinarith
  have hHS : Hb ≤ S := by omega
  have hlw : leafWeight mods ≤ S := hH.trans hHS
  have hmS : mods.length ≤ S := hm.trans hHS
  have hpow : P1 < 2 ^ Λ := by omega
  -- the prime-fraction tree
  have hclogm : Nat.clog 2 mods.length ≤ Λ := clog_le_of_lt (by omega)
  have hmulH : mulCost (leafWeight mods) ≤ P1 := by
    have h1 := mulCost_le_mul (show leafWeight mods < 2 ^ Λ by omega)
    have h2 : leafWeight mods * Λ ≤ S * Λ := Nat.mul_le_mul_right Λ hlw
    rw [hP1]
    omega
  have hprime : Nat.clog 2 mods.length * (6 * mulCost (leafWeight mods)) ≤ 6 * P2 := by
    have h1 : Nat.clog 2 mods.length * (6 * mulCost (leafWeight mods)) ≤ Λ * (6 * P1) :=
      Nat.mul_le_mul hclogm (Nat.mul_le_mul_left 6 hmulH)
    have h2 : Λ * (6 * P1) = 6 * P2 := by rw [← hP1P2]; ring
    omega
  cases exact with
  | false =>
    have h := blockC_cost_frac A a t v mods hrange
    omega
  | true =>
    obtain ⟨R, hRdef⟩ : ∃ R, R = (4 * t + 6) / v + 1 := ⟨_, rfl⟩
    obtain ⟨lam, hlamdef⟩ : ∃ lam, lam = leafBits A a R := ⟨_, rfl⟩
    have hcost := blockC_cost_exact A a t v mods hA ha hrange (hok rfl)
    rw [← hRdef] at hcost hR hlam
    rw [← hlamdef] at hcost hlam
    have hlamΛ' : lam ≤ Λ := hlam.trans hlamΛ
    have hRlam : R * lam ≤ S := by
      have h1 : R * lam ≤ Rb * lamb := Nat.mul_le_mul hR hlam
      omega
    have hRS : R ≤ S := by
      have h5 := five_le_leafBits A a R hA
      rw [← hlamdef] at h5
      have h1 : R * 1 ≤ R * lam := Nat.mul_le_mul_left R (by omega)
      omega
    have htS : t ≤ S := by omega
    -- the real tree
    have hsizeR : R.size ≤ Λ := size_le_of_lt (by omega)
    have hclogR : Nat.clog 2 R ≤ Λ := clog_le_of_lt (by omega)
    have h2lam : mulCost (2 * lam) ≤ 2 * Λ * Λ := by
      have h1 : mulCost (2 * lam) ≤ mulCost (2 * Λ) := mulCost_mono (by omega)
      have h2 := mulCost_le_mul (show 2 * Λ < 2 ^ Λ by omega)
      omega
    have hmulR : mulCost (R * lam) ≤ P1 := by
      have h1 := mulCost_le_mul (show R * lam < 2 ^ Λ by omega)
      have h2 : R * lam * Λ ≤ S * Λ := Nat.mul_le_mul_right Λ hRlam
      rw [hP1]
      omega
    have hΛΛ : S * (Λ * Λ) = P2 := by rw [hP2]; ring
    have htree : realTreeBound R lam ≤ 15 * P2 := by
      simp only [realTreeBound]
      have t1 : R * R.size ≤ S * Λ := Nat.mul_le_mul hRS hsizeR
      have t2 : R * (4 * mulCost (2 * lam)) ≤ S * (4 * (2 * Λ * Λ)) :=
        Nat.mul_le_mul hRS (Nat.mul_le_mul_left 4 h2lam)
      have t2' : S * (4 * (2 * Λ * Λ)) = 8 * P2 := by rw [← hΛΛ]; ring
      have t3 : Nat.clog 2 R * (6 * mulCost (R * lam)) ≤ Λ * (6 * P1) :=
        Nat.mul_le_mul hclogR (Nat.mul_le_mul_left 6 hmulR)
      have t3' : Λ * (6 * P1) = 6 * P2 := by rw [← hP1P2]; ring
      rw [← hP1] at t1
      omega
    -- the test
    have htest : 9 * mulCost (R * lam + 4 * t + 3 * lam + 17) ≤ 81 * P2 := by
      have hx : R * lam + 4 * t + 3 * lam + 17 ≤ 9 * P1 := by omega
      have h1 := mulCost_le_mul (show R * lam + 4 * t + 3 * lam + 17 < 2 ^ Λ by omega)
      have h2 : (R * lam + 4 * t + 3 * lam + 17) * Λ ≤ 9 * P1 * Λ :=
        Nat.mul_le_mul_right Λ hx
      have h3 : 9 * P1 * Λ = 9 * P2 := by rw [← hP1P2]; ring
      omega
    -- the rounding step
    have hbA : bits (A : ℤ) ≤ lam := by
      rw [hlamdef]
      simp only [leafBits]
      apply bits_le_of_le (Int.natCast_nonneg A)
      have h1 : (0 : ℤ) ≤ (a : ℤ) * (R : ℤ) := by positivity
      have h2 : (0 : ℤ) ≤ (A : ℤ) := Int.natCast_nonneg A
      linarith
    have hg : guardBits mods.length ≤ Λ := by
      simp only [guardBits]
      exact size_le_of_lt (by omega)
    have hmsize : mods.length.size ≤ Λ := size_le_of_lt (by omega)
    have hmprod : mods.length * (2 * guardBits mods.length + mods.length.size + 4) ≤
        3 * P1 + 4 * S := by
      have h1 : mods.length * (2 * guardBits mods.length + mods.length.size + 4) ≤
          S * (3 * Λ + 4) := Nat.mul_le_mul hmS (by omega)
      have h2 : S * (3 * Λ + 4) = 3 * (S * Λ) + 4 * S := by ring
      rw [hP1]
      omega
    obtain ⟨W, hW⟩ : ∃ W, W = roundWeight A t (R * lam) mods := ⟨_, rfl⟩
    rw [← hW] at hcost
    have hWle : W ≤ 11 * P1 := by
      rw [hW]
      simp only [roundWeight]
      omega
    have hround : 8 * mulCost W ≤ 88 * P2 := by
      have h1 := mulCost_le_mul (show W < 2 ^ Λ by omega)
      have h2 : W * Λ ≤ 11 * P1 * Λ := Nat.mul_le_mul_right Λ hWle
      have h3 : 11 * P1 * Λ = 11 * P2 := by rw [← hP1P2]; ring
      omega
    have hlast : mulCost (W + leafWeight mods + 3) ≤ 12 * P2 := by
      have hx : W + leafWeight mods + 3 ≤ 12 * P1 := by omega
      have h1 := mulCost_le_mul (show W + leafWeight mods + 3 < 2 ^ Λ by omega)
      have h2 : (W + leafWeight mods + 3) * Λ ≤ 12 * P1 * Λ := Nat.mul_le_mul_right Λ hx
      have h3 : 12 * P1 * Λ = 12 * P2 := by rw [← hP1P2]; ring
      omega
    omega

/-! ### The leaves of a family -/

/-- `⌈rem/ℓ⌉`, the number of blocks of a family with `rem` terms. -/
def ceilDiv (rem ℓ : ℕ) : ℕ := (rem + ℓ - 1) / ℓ

theorem ceilDiv_le (rem ℓ : ℕ) (hℓ : 0 < ℓ) : ceilDiv rem ℓ ≤ rem / ℓ + 1 := by
  simp only [ceilDiv]
  calc (rem + ℓ - 1) / ℓ ≤ (rem + ℓ) / ℓ := Nat.div_le_div_right (Nat.sub_le _ _)
    _ = rem / ℓ + 1 := Nat.add_div_right rem hℓ

theorem ceilDiv_step (rem ℓ : ℕ) (hℓ : 0 < ℓ) (hrem : 0 < rem) :
    ceilDiv (rem - min ℓ rem) ℓ + 1 ≤ ceilDiv rem ℓ := by
  simp only [ceilDiv]
  by_cases h : ℓ ≤ rem
  · rw [min_eq_left h]
    have h1 : rem + ℓ - 1 = (rem - ℓ + ℓ - 1) + ℓ := by omega
    rw [h1, Nat.add_div_right _ hℓ]
  · have hlt : rem < ℓ := not_le.mp h
    rw [min_eq_right hlt.le]
    have h1 : (rem - rem + ℓ - 1) / ℓ = 0 := Nat.div_eq_of_lt (by omega)
    have h2 : 1 ≤ (rem + ℓ - 1) / ℓ := (Nat.one_le_div_iff hℓ).mpr (by omega)
    omega

/-- Cost and sizes of the leaves of a family, given a uniform bound for
every block starting at an index `lo` with `rem` terms remaining, where
`lo + rem = T`. A family has `⌈rem/ℓ⌉` blocks. -/
theorem familyLeavesC_cost (fz : BlockFactorizer) (ctx : fz.Ctx) (A₀ a ℓ v m T Cb Wb : ℕ)
    (hℓ : 0 < ℓ)
    (hblock : ∀ lo rem : ℕ, 0 < rem → lo + rem = T →
      (blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
        (decide (4 * (rem - min ℓ rem) < m))).cost + (4 * (A₀ + a * (lo + rem)).size + 4) ≤ Cb ∧
      Asm.Good (blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
        (decide (4 * (rem - min ℓ rem) < m))).val ∧
      Asm.wt (blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
        (decide (4 * (rem - min ℓ rem) < m))).val ≤ Wb) :
    ∀ fuel lo rem : ℕ, rem ≤ fuel → lo + rem = T →
      (familyLeavesC fz ctx A₀ a ℓ v m fuel lo rem).cost ≤ ceilDiv rem ℓ * Cb ∧
      (∀ x ∈ (familyLeavesC fz ctx A₀ a ℓ v m fuel lo rem).val, Asm.Good x) ∧
      ((familyLeavesC fz ctx A₀ a ℓ v m fuel lo rem).val.map Asm.wt).sum ≤
        ceilDiv rem ℓ * Wb ∧
      (familyLeavesC fz ctx A₀ a ℓ v m fuel lo rem).val.length ≤ ceilDiv rem ℓ ∧
      (0 < rem → (familyLeavesC fz ctx A₀ a ℓ v m fuel lo rem).val ≠ []) := by
  intro fuel
  induction fuel with
  | zero =>
    intro lo rem hrem _
    have h0 : rem = 0 := Nat.le_zero.mp hrem
    subst h0
    refine ⟨by simp [familyLeavesC], by simp [familyLeavesC], by simp [familyLeavesC],
      by simp [familyLeavesC], fun h => absurd h (by omega)⟩
  | succ fuel ih =>
    intro lo rem hrem hT
    by_cases h0 : rem = 0
    · subst h0
      refine ⟨by simp [familyLeavesC], by simp [familyLeavesC], by simp [familyLeavesC],
        by simp [familyLeavesC], fun h => absurd h (by omega)⟩
    · have hpos : 0 < rem := Nat.pos_of_ne_zero h0
      obtain ⟨hc, hg, hw⟩ := hblock lo rem hpos hT
      have hmin : min ℓ rem ≤ rem := min_le_right _ _
      obtain ⟨ihc, ihg, ihw, ihl, _⟩ := ih (lo + min ℓ rem) (rem - min ℓ rem) (by
        have : 0 < min ℓ rem := lt_min hℓ hpos
        omega) (by omega)
      have hdiv := ceilDiv_step rem ℓ hℓ hpos
      have hval : (familyLeavesC fz ctx A₀ a ℓ v m (fuel + 1) lo rem).val =
          (blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
            (decide (4 * (rem - min ℓ rem) < m))).val ::
          (familyLeavesC fz ctx A₀ a ℓ v m fuel (lo + min ℓ rem) (rem - min ℓ rem)).val := by
        simp only [familyLeavesC, if_neg h0, val_bind, val_pure]
      have hcost : (familyLeavesC fz ctx A₀ a ℓ v m (fuel + 1) lo rem).cost =
          4 * (A₀ + a * (lo + rem)).size + 4 +
          ((blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
            (decide (4 * (rem - min ℓ rem) < m))).cost +
          ((familyLeavesC fz ctx A₀ a ℓ v m fuel (lo + min ℓ rem) (rem - min ℓ rem)).cost +
            0)) := by
        simp only [familyLeavesC, if_neg h0, cost_bind, cost_tick, cost_pure]
      have hmulC : (ceilDiv (rem - min ℓ rem) ℓ + 1) * Cb ≤ ceilDiv rem ℓ * Cb :=
        Nat.mul_le_mul_right Cb hdiv
      have hmulW : (ceilDiv (rem - min ℓ rem) ℓ + 1) * Wb ≤ ceilDiv rem ℓ * Wb :=
        Nat.mul_le_mul_right Wb hdiv
      rw [Nat.add_mul, Nat.one_mul] at hmulC hmulW
      refine ⟨?_, ?_, ?_, ?_, ?_⟩
      · rw [hcost]
        omega
      · rw [hval]
        intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · exact hg
        · exact ihg x hx
      · rw [hval, List.map_cons, List.sum_cons]
        omega
      · rw [hval, List.length_cons]
        omega
      · intro _
        rw [hval]
        exact List.cons_ne_nil _ _

theorem F5_mono : Monotone fun W => 5 * mulCost (3 * W) :=
  fun _ _ h => Nat.mul_le_mul_left 5 (mulCost_mono (Nat.mul_le_mul_left 3 h))

theorem F5_super (x y : ℕ) :
    5 * mulCost (3 * x) + 5 * mulCost (3 * y) ≤ 5 * mulCost (3 * (x + y)) := by
  have h := mulCost_superadd (3 * x) (3 * y)
  have he : 3 * x + 3 * y = 3 * (x + y) := by ring
  rw [he] at h
  omega

/-- **Cost of a family**, with the sizes of the assembled rational. -/
theorem familyC_cost (fz : BlockFactorizer) (ctx : fz.Ctx) (A₀ a ℓ v m T Cb Wb : ℕ)
    (hℓ : 0 < ℓ) (hT : 0 < T)
    (hblock : ∀ lo rem : ℕ, 0 < rem → lo + rem = T →
      (blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
        (decide (4 * (rem - min ℓ rem) < m))).cost + (4 * (A₀ + a * (lo + rem)).size + 4) ≤ Cb ∧
      Asm.Good (blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
        (decide (4 * (rem - min ℓ rem) < m))).val ∧
      Asm.wt (blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
        (decide (4 * (rem - min ℓ rem) < m))).val ≤ Wb) :
    (familyC fz ctx A₀ a ℓ v m T).cost ≤ (T / ℓ + 1) * Cb +
      Nat.clog 2 (T / ℓ + 1) * (5 * mulCost (3 * ((T / ℓ + 1) * Wb))) ∧
    bits (familyC fz ctx A₀ a ℓ v m T).val.1 ≤ (T / ℓ + 1) * Wb ∧
    bits (familyC fz ctx A₀ a ℓ v m T).val.2 ≤ (T / ℓ + 1) * Wb := by
  obtain ⟨lc, lg, lw, ll, lne⟩ := familyLeavesC_cost fz ctx A₀ a ℓ v m T Cb Wb hℓ hblock
    T 0 T (le_refl _) (by omega)
  obtain ⟨hg, hw, hc⟩ := treeReduce_spec Asm.mergeC Asm.unit Asm.Good Asm.wt
    (fun W => 5 * mulCost (3 * W)) F5_mono F5_super Asm.merge_spec _ _ (le_refl _)
    (lne hT) lg
  have hcost : (familyC fz ctx A₀ a ℓ v m T).cost =
      (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).cost +
      ((treeReduce Asm.mergeC Asm.unit (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val.length
        (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val).cost + 0) := by
    simp only [familyC, cost_bind, cost_pure]
  have hval : (familyC fz ctx A₀ a ℓ v m T).val =
      ((treeReduce Asm.mergeC Asm.unit (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val.length
        (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val).val.num,
       (treeReduce Asm.mergeC Asm.unit (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val.length
        (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val).val.den) := by
    simp only [familyC, val_bind, val_pure]
  have hnb := ceilDiv_le T ℓ hℓ
  have lw' : ((familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val.map Asm.wt).sum ≤
      (T / ℓ + 1) * Wb := lw.trans (Nat.mul_le_mul_right Wb hnb)
  have lc' : (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).cost ≤ (T / ℓ + 1) * Cb :=
    lc.trans (Nat.mul_le_mul_right Cb hnb)
  have hwt := hw.trans lw'
  have hclog : Nat.clog 2 (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val.length ≤
      Nat.clog 2 (T / ℓ + 1) := Nat.clog_mono_right 2 (ll.trans hnb)
  have hc' : (treeReduce Asm.mergeC Asm.unit
      (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val.length
      (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val).cost ≤
      Nat.clog 2 (T / ℓ + 1) * (5 * mulCost (3 * ((T / ℓ + 1) * Wb))) :=
    hc.trans (Nat.mul_le_mul hclog (F5_mono lw'))
  refine ⟨?_, ?_, ?_⟩
  · rw [hcost]
    omega
  · rw [hval]
    exact (Asm.bits_num_le hg).trans hwt
  · rw [hval]
    have h1 : bits (treeReduce Asm.mergeC Asm.unit
        (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val.length
        (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val).val.den ≤
        Asm.wt (treeReduce Asm.mergeC Asm.unit
          (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val.length
          (familyLeavesC fz ctx A₀ a ℓ v m T 0 T).val).val := by
      simp only [Asm.wt]
      omega
    exact h1.trans hwt

end BBP
