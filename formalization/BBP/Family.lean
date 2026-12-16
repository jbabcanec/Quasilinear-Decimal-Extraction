import BBP.BlockAlg

/-!
# One denominator family: blocks and shifted assembly

A family is the sum `blockSum A₀ a T = ∑_{j<T} 16^(T-1-j) / (A₀ + a j)`.
It is cut into consecutive blocks of at most `ℓ` terms. A block whose
weight `16^(number of later terms)` is a multiple of `2^m` contributes only
its prime-fraction sum; the integer it omits is a multiple of `2^m` in the
family sum and disappears from the fractional part computed at the end.
Every other block is reconstructed exactly. The block rationals are then
combined by the shifted assembly tree.

`familyC_spec` states that the returned rational differs from the family
sum by an integer multiple of `2^m`.
-/

namespace BBP

open Cost

/-- A procedure producing the prime-fraction data of a block, with a
shared context prepared once for a block length `ℓ` and a denominator
bound `B`. -/
structure BlockFactorizer where
  Ctx : Type
  prepare : (ℓ B : ℕ) → Cost Ctx
  run : Ctx → (A a t : ℕ) → Cost BlockData

/-- Correctness of a block factorizer on the blocks the extractor uses. -/
def BlockFactorizer.Valid (fz : BlockFactorizer) : Prop :=
  ∀ ℓ B A a t s : ℕ, Odd A → a = 2 ^ s → 0 < s → 0 < t → t ≤ ℓ → A + a * t ≤ B →
    ValidBlockData A a t (fz.run (fz.prepare ℓ B).val A a t).val

theorem blockSum_zero (A a : ℚ) : blockSum A a 0 = 0 := by simp [blockSum]

/-- Splitting a block sum at an index. -/
theorem blockSum_add (A a : ℚ) (t₁ t₂ : ℕ) :
    blockSum A a (t₁ + t₂) =
      16 ^ t₂ * blockSum A a t₁ + blockSum (A + a * t₁) a t₂ := by
  induction t₂ with
  | zero => simp [blockSum_zero]
  | succ t₂ ih =>
    rw [← Nat.add_assoc, blockSum_succ, ih, blockSum_succ, pow_succ]
    push_cast
    ring

/-- The leaf of the assembly tree for one block. -/
def blockLeafC (fz : BlockFactorizer) (ctx : fz.Ctx) (A a t v : ℕ) (exact : Bool) :
    Cost Asm := do
  let mods ← fz.run ctx A a t
  let r ← blockC A a t v mods exact
  let _ ← tick (mods.length.size + 1)
  pure ⟨r.1, r.2, t, mods.length.size + 1⟩

/-- The leaves of a family, from index `lo`, with `rem` terms remaining. -/
def familyLeavesC (fz : BlockFactorizer) (ctx : fz.Ctx) (A₀ a ℓ v m : ℕ) :
    ℕ → ℕ → ℕ → Cost (List Asm)
  | 0, _, _ => pure []
  | fuel + 1, lo, rem =>
    if rem = 0 then pure [] else do
      let _ ← tick (4 * (A₀ + a * (lo + rem)).size + 4)
      let leaf ← blockLeafC fz ctx (A₀ + a * lo) a (min ℓ rem) v
        (decide (4 * (rem - min ℓ rem) < m))
      let rest ← familyLeavesC fz ctx A₀ a ℓ v m fuel (lo + min ℓ rem) (rem - min ℓ rem)
      pure (leaf :: rest)

/-- The assembled rational of a family. -/
def familyC (fz : BlockFactorizer) (ctx : fz.Ctx) (A₀ a ℓ v m T : ℕ) : Cost (ℤ × ℤ) := do
  let leaves ← familyLeavesC fz ctx A₀ a ℓ v m T 0 T
  let root ← treeReduce Asm.mergeC Asm.unit leaves.length leaves
  pure (root.num, root.den)

theorem Asm.foldr_den_pos (l : List Asm) (h : ∀ x ∈ l, 0 < x.den) :
    0 < (l.foldr Asm.mergeV Asm.unit).den := by
  induction l with
  | nil => simp [Asm.unit]
  | cons x rest ih =>
    simp only [List.foldr_cons, Asm.mergeV]
    exact mul_pos (h x (by simp)) (ih fun y hy => h y (by simp [hy]))

/-- Value of the leaves: positive denominators, the right number of terms,
and a family sum that is correct up to an integer multiple of `2^m`. -/
theorem familyLeavesC_spec (fz : BlockFactorizer) (hfz : fz.Valid) (ℓ B : ℕ) (hℓ : 0 < ℓ)
    (A₀ a s v m : ℕ) (hA₀ : Odd A₀) (ha : a = 2 ^ s) (hs : 0 < s) :
    ∀ fuel lo rem : ℕ, rem ≤ fuel → A₀ + a * (lo + rem) ≤ B →
      (∀ x ∈ (familyLeavesC fz (fz.prepare ℓ B).val A₀ a ℓ v m fuel lo rem).val, 0 < x.den) ∧
      Asm.lenSum (familyLeavesC fz (fz.prepare ℓ B).val A₀ a ℓ v m fuel lo rem).val = rem ∧
      ∃ Z : ℤ, blockSum ((A₀ + a * lo : ℕ) : ℚ) (a : ℚ) rem -
        Asm.listVal (familyLeavesC fz (fz.prepare ℓ B).val A₀ a ℓ v m fuel lo rem).val =
          (2 : ℚ) ^ m * Z := by
  intro fuel
  induction fuel with
  | zero =>
    intro lo rem hrem _
    have h0 : rem = 0 := Nat.le_zero.mp hrem
    subst h0
    refine ⟨by simp [familyLeavesC], by simp [familyLeavesC, Asm.lenSum], 0, ?_⟩
    simp [familyLeavesC, Asm.listVal, blockSum_zero]
  | succ fuel ih =>
    intro lo rem hrem hB
    by_cases h0 : rem = 0
    · subst h0
      refine ⟨by simp [familyLeavesC], by simp [familyLeavesC, Asm.lenSum], 0, ?_⟩
      simp [familyLeavesC, Asm.listVal, blockSum_zero]
    · obtain ⟨t, htdef⟩ : ∃ t, t = min ℓ rem := ⟨_, rfl⟩
      have ht0 : 0 < t := by
        rw [htdef]
        exact lt_min hℓ (Nat.pos_of_ne_zero h0)
      have htl : t ≤ ℓ := htdef ▸ min_le_left _ _
      have htr : t ≤ rem := htdef ▸ min_le_right _ _
      have hAodd : Odd (A₀ + a * lo) := by
        have heven : Even (a * lo) := by
          rw [ha]
          exact (Nat.even_pow.mpr ⟨even_two, hs.ne'⟩).mul_right lo
        exact hA₀.add_even heven
      have hApos : 0 < A₀ + a * lo := hAodd.pos
      have hBt : A₀ + a * lo + a * t ≤ B := by
        have h1 : a * (lo + t) ≤ a * (lo + rem) := Nat.mul_le_mul_left a (by omega)
        have h2 : a * (lo + t) = a * lo + a * t := by ring
        omega
      have hvalid := hfz ℓ B (A₀ + a * lo) a t s hAodd ha hs ht0 htl hBt
      obtain ⟨hden, hpos, hex, hnex⟩ := blockC_spec (A₀ + a * lo) a t v _
        (decide (4 * (rem - t) < m)) hApos hvalid
      have hB' : A₀ + a * (lo + t + (rem - t)) ≤ B := by
        have h1 : lo + t + (rem - t) = lo + rem := by omega
        rw [h1]
        exact hB
      obtain ⟨ihpos, ihlen, Z', hZ'⟩ := ih (lo + t) (rem - t) (by omega) hB'
      have hunf : (familyLeavesC fz (fz.prepare ℓ B).val A₀ a ℓ v m (fuel + 1) lo rem).val =
          (blockLeafC fz (fz.prepare ℓ B).val (A₀ + a * lo) a t v
            (decide (4 * (rem - t) < m))).val ::
          (familyLeavesC fz (fz.prepare ℓ B).val A₀ a ℓ v m fuel (lo + t) (rem - t)).val := by
        simp only [familyLeavesC, if_neg h0, val_bind, val_pure, htdef]
      rw [hunf]
      refine ⟨?_, ?_, ?_⟩
      · intro x hx
        rcases List.mem_cons.mp hx with rfl | hx
        · exact hpos
        · exact ihpos x hx
      · simp only [Asm.lenSum, List.map_cons, List.sum_cons] at ihlen ⊢
        rw [ihlen]
        show t + (rem - t) = rem
        omega
      · simp only [Asm.listVal]
        rw [ihlen]
        have hsplit := blockSum_add ((A₀ + a * lo : ℕ) : ℚ) (a : ℚ) t (rem - t)
        have hrem : t + (rem - t) = rem := by omega
        rw [hrem] at hsplit
        have hcast : ((A₀ + a * lo : ℕ) : ℚ) + (a : ℚ) * t = ((A₀ + a * (lo + t) : ℕ) : ℚ) := by
          push_cast
          ring
        rw [hcast] at hsplit
        rw [hsplit]
        obtain ⟨z, hz⟩ := hvalid.integral
        by_cases hexact : 4 * (rem - t) < m
        · have hval := hex (decide_eq_true hexact)
          refine ⟨Z', ?_⟩
          have hleaf : (((blockLeafC fz (fz.prepare ℓ B).val (A₀ + a * lo) a t v
              (decide (4 * (rem - t) < m))).val.num : ℚ)) /
              (blockLeafC fz (fz.prepare ℓ B).val (A₀ + a * lo) a t v
                (decide (4 * (rem - t) < m))).val.den =
              blockSum ((A₀ + a * lo : ℕ) : ℚ) (a : ℚ) t := hval
          rw [hleaf, ← hZ']
          ring
        · have hval := hnex (decide_eq_false hexact)
          have hge : m ≤ 4 * (rem - t) := not_lt.mp hexact
          refine ⟨2 ^ (4 * (rem - t) - m) * z + Z', ?_⟩
          have hleaf : (((blockLeafC fz (fz.prepare ℓ B).val (A₀ + a * lo) a t v
              (decide (4 * (rem - t) < m))).val.num : ℚ)) /
              (blockLeafC fz (fz.prepare ℓ B).val (A₀ + a * lo) a t v
                (decide (4 * (rem - t) < m))).val.den =
              fracSum (fz.run (fz.prepare ℓ B).val (A₀ + a * lo) a t).val := hval
          have h16 : (16 : ℚ) ^ (rem - t) = 2 ^ m * 2 ^ (4 * (rem - t) - m) := by
            rw [← pow_add, show m + (4 * (rem - t) - m) = 4 * (rem - t) by omega, pow_mul]
            norm_num
          rw [hleaf, h16]
          simp only [Int.cast_add, Int.cast_mul, Int.cast_pow, Int.cast_ofNat]
          linear_combination (2 ^ m * 2 ^ (4 * (rem - t) - m) : ℚ) * hz + hZ'

/-- **Family assembly.** The returned rational has a positive denominator
and differs from the family sum by an integer multiple of `2^m`. -/
theorem familyC_spec (fz : BlockFactorizer) (hfz : fz.Valid) (ℓ B : ℕ) (hℓ : 0 < ℓ)
    (A₀ a s v m T : ℕ) (hA₀ : Odd A₀) (ha : a = 2 ^ s) (hs : 0 < s)
    (hB : A₀ + a * T ≤ B) :
    0 < (familyC fz (fz.prepare ℓ B).val A₀ a ℓ v m T).val.2 ∧
    ∃ Z : ℤ, blockSum (A₀ : ℚ) (a : ℚ) T -
      ((familyC fz (fz.prepare ℓ B).val A₀ a ℓ v m T).val.1 : ℚ) /
        (familyC fz (fz.prepare ℓ B).val A₀ a ℓ v m T).val.2 = (2 : ℚ) ^ m * Z := by
  obtain ⟨hpos, _, Z, hZ⟩ := familyLeavesC_spec fz hfz ℓ B hℓ A₀ a s v m hA₀ ha hs T 0 T
    (le_refl _) (by simpa using hB)
  have hval : (familyC fz (fz.prepare ℓ B).val A₀ a ℓ v m T).val =
      (((familyLeavesC fz (fz.prepare ℓ B).val A₀ a ℓ v m T 0 T).val.foldr
          Asm.mergeV Asm.unit).num,
        ((familyLeavesC fz (fz.prepare ℓ B).val A₀ a ℓ v m T 0 T).val.foldr
          Asm.mergeV Asm.unit).den) := by
    simp only [familyC, val_bind, val_pure]
    rw [treeReduce_val Asm.mergeC Asm.unit Asm.mergeV Asm.mergeC_val Asm.mergeV_assoc
      Asm.mergeV_unit _ _ (le_refl _)]
  obtain ⟨_, _, hlist⟩ := Asm.foldr_spec _ (fun x hx => (hpos x hx).ne')
  rw [hval]
  refine ⟨Asm.foldr_den_pos _ hpos, Z, ?_⟩
  simp only
  rw [hlist, ← hZ]
  simp

end BBP
