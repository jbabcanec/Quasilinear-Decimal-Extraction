import BBP.BlockAlg

/-!
# Bit cost of the block program

Explicit cost and size bounds for the programs of `BlockAlg.lean`, in terms
of the charges of `CostModel.lean`.

* `primeTreeC_cost`: `⌈log₂ m⌉` levels, each within `6 M(H)` for total leaf
  weight `H` (Lemma `lem:prime-tree`);
* `realTreeC_cost`: leaf generation plus `⌈log₂ R⌉` levels, each within
  `6 M(R λ)` for `R` leaves of at most `λ` bits (Lemma `lem:real-cost`);
* `realTest_passes`: the first truncation passes its integer test whenever
  `a R 2^v ≤ 15 A` and `R v ≥ 4 t + 6`;
* `blockC_cost`: the complete block.
-/

namespace BBP

open Cost

/-! ### Size helpers -/

theorem bits_le_of_le {x y : ℤ} (hx : 0 ≤ x) (hxy : x ≤ y) : bits x ≤ bits y :=
  bits_mono (by omega)

theorem bits_shl_le (x : ℤ) (k : ℕ) : bits (x * 2 ^ k) ≤ bits x + k + 2 := by
  have h := bits_mul_le x (2 ^ k)
  rw [bits_two_pow] at h
  omega

theorem bits_ediv_le (x y : ℤ) : bits (x / y) ≤ bits x :=
  bits_mono (Int.natAbs_ediv_le_natAbs x y)

theorem bits_emod_le (x y : ℤ) (hy : 0 < y) : bits (x % y) ≤ bits y :=
  bits_le_of_le (Int.emod_nonneg x hy.ne') (Int.emod_lt_of_pos x hy).le

theorem bits_abs (x : ℤ) : bits |x| = bits x := by
  rw [bits, bits, Int.natAbs_abs]

theorem bits_lt_two_pow {x : ℤ} {e : ℕ} (h0 : 0 ≤ x) (h : x < 2 ^ e) : bits x ≤ e + 1 := by
  apply bits_le_of_abs_lt
  rwa [abs_of_nonneg h0]

theorem F6_mono : Monotone fun W => 6 * mulCost W :=
  fun _ _ h => Nat.mul_le_mul_left 6 (mulCost_mono h)

theorem F6_super (x y : ℕ) : 6 * mulCost x + 6 * mulCost y ≤ 6 * mulCost (x + y) := by
  have := mulCost_superadd x y
  omega

/-- A sum of multiplication charges is at most the charge of the sum. -/
theorem sum_mulCost_le (l : List ℕ) : (l.map mulCost).sum ≤ mulCost l.sum := by
  induction l with
  | nil => simp [mulCost]
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons]
    exact (Nat.add_le_add_left ih _).trans (mulCost_superadd x xs.sum)

theorem nsmul_mulCost_le (k x : ℕ) : k * mulCost x ≤ mulCost (k * x) := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.succ_mul, Nat.succ_mul]
    exact (Nat.add_le_add_right ih _).trans (mulCost_superadd _ _)

/-! ### The prime-fraction tree -/

/-- Total leaf weight of the prime-fraction tree. -/
def leafWeight (mods : BlockData) : ℕ := (mods.map fun cq => bits cq.2 + 2).sum

theorem fracSum_bounds (mods : BlockData) (h : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2) :
    0 ≤ fracSum mods ∧ fracSum mods ≤ mods.length := by
  induction mods with
  | nil => simp [fracSum]
  | cons cq rest ih =>
    obtain ⟨i0, i1⟩ := ih fun x hx => h x (by simp [hx])
    obtain ⟨c0, c1⟩ := h cq (by simp)
    have hq : (0 : ℚ) < cq.2 := by exact_mod_cast lt_of_le_of_lt c0 c1
    have hc0 : (0 : ℚ) ≤ cq.1 := by exact_mod_cast c0
    have hc1 : (cq.1 : ℚ) ≤ cq.2 := by exact_mod_cast c1.le
    have f0 : (0 : ℚ) ≤ (cq.1 : ℚ) / cq.2 := div_nonneg hc0 hq.le
    have f1 : (cq.1 : ℚ) / cq.2 ≤ 1 := (div_le_one hq).mpr hc1
    simp only [fracSum, List.map_cons, List.sum_cons, List.length_cons, Nat.cast_add,
      Nat.cast_one] at i0 i1 ⊢
    constructor <;> linarith

theorem leaf_wt (cq : ℤ × ℤ) : Frac.wt (Frac.leaf cq) = bits cq.2 + 2 := by
  simp only [Frac.wt, Frac.leaf]
  rfl

theorem primeTreeC_cost (mods : BlockData) (h : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2) :
    (primeTreeC mods).cost ≤ Nat.clog 2 mods.length * (6 * mulCost (leafWeight mods)) ∧
    bits (primeTreeC mods).val.den ≤ leafWeight mods + 3 ∧
    bits (primeTreeC mods).val.num ≤ leafWeight mods + 3 := by
  by_cases hne : mods = []
  · subst hne
    refine ⟨Nat.zero_le _, ?_, ?_⟩
    · show bits (1 : ℤ) ≤ leafWeight [] + 3
      decide
    · show bits (0 : ℤ) ≤ leafWeight [] + 3
      decide
  · have hgood : ∀ x ∈ mods.map Frac.leaf, Frac.Good x := by
      intro x hx
      obtain ⟨cq, hcq, rfl⟩ := List.mem_map.mp hx
      exact Frac.good_leaf (h cq hcq).1 (h cq hcq).2
    have hW : ((mods.map Frac.leaf).map Frac.wt).sum = leafWeight mods := by
      simp only [List.map_map, leafWeight]
      congr 1
      exact List.map_congr_left fun cq _ => leaf_wt cq
    obtain ⟨hg, hw, hc⟩ := treeReduce_spec Frac.mergeC Frac.unit Frac.Good Frac.wt
      (fun W => 6 * mulCost W) F6_mono F6_super Frac.merge_spec mods.length
      (mods.map Frac.leaf) (by simp) (by simpa using hne) hgood
    rw [hW] at hw hc
    rw [List.length_map] at hc
    refine ⟨hc, ?_, ?_⟩
    · have h1 : bits (primeTreeC mods).val.den ≤ Frac.wt (primeTreeC mods).val := by
        simp only [Frac.wt]
        omega
      exact h1.trans (hw.trans (Nat.le_add_right _ _))
    · exact (Frac.bits_num_le hg).trans (hw.trans (Nat.le_add_right _ _))

/-! ### The binary-splitting tree -/

/-- A bound on the bit length of every leaf entry of the tree with `R` terms. -/
def leafBits (A a R : ℕ) : ℕ := bits (15 * ((A : ℤ) + (a : ℤ) * (R : ℤ)))

theorem five_le_leafBits (A a R : ℕ) (hA : 0 < A) : 5 ≤ leafBits A a R := by
  have h15 : bits (15 : ℤ) = 5 := by decide
  rw [← h15]
  apply bits_le_of_le (by norm_num)
  have h1 : (1 : ℤ) ≤ A := by exact_mod_cast hA
  have h2 : (0 : ℤ) ≤ (a : ℤ) * (R : ℤ) := by positivity
  nlinarith

theorem splitLeaf_good (A a i : ℕ) (hA : 0 < A) :
    Split.Good (Series.leaf (splitPQ A a i)) := by
  refine ⟨splitPQ_pos A a i hA, ?_⟩
  simp only [Series.leaf, splitPQ]
  have hx : (0 : ℤ) ≤ (a : ℤ) * ((i : ℤ) + 1) := by positivity
  have hA' : (0 : ℤ) < A := by exact_mod_cast hA
  rw [abs_neg, abs_of_nonneg hx]
  linarith

theorem splitLeaf_wt (A a i R : ℕ) (hi : i + 1 ≤ R) :
    Split.wt (Series.leaf (splitPQ A a i)) ≤ leafBits A a R := by
  simp only [Split.wt, Series.leaf, splitPQ, leafBits]
  apply bits_le_of_le (by positivity)
  have h1 : ((i : ℤ) + 1) ≤ R := by exact_mod_cast hi
  have ha : (0 : ℤ) ≤ a := Int.natCast_nonneg a
  nlinarith

theorem splitLeafC_cost (A a i R : ℕ) (hA : 0 < A) (ha : 0 < a) (hi : i + 1 ≤ R) :
    (splitLeafC A a i).cost ≤ 4 * mulCost (2 * leafBits A a R) := by
  have hA' : (1 : ℤ) ≤ A := by exact_mod_cast hA
  have ha' : (1 : ℤ) ≤ a := by exact_mod_cast ha
  have hi' : ((i : ℤ) + 1) ≤ R := by exact_mod_cast hi
  have hi0 : (0 : ℤ) ≤ i := Int.natCast_nonneg i
  have hR0 : (1 : ℤ) ≤ R := by linarith
  have haR : (a : ℤ) * ((i : ℤ) + 1) ≤ (a : ℤ) * R := mul_le_mul_of_nonneg_left hi' (by linarith)
  have hRle : (R : ℤ) ≤ (a : ℤ) * R := by nlinarith
  have b1 : bits (a : ℤ) ≤ leafBits A a R := by
    apply bits_le_of_le (by linarith)
    nlinarith
  have b2 : bits ((i : ℤ) + 1) ≤ leafBits A a R := by
    apply bits_le_of_le (by linarith)
    nlinarith
  have b3 : bits (A : ℤ) ≤ leafBits A a R := by
    apply bits_le_of_le (by linarith)
    nlinarith
  have b4 : bits ((a : ℤ) * ((i : ℤ) + 1)) ≤ leafBits A a R := by
    apply bits_le_of_le (by nlinarith)
    nlinarith
  have b5 : bits ((A : ℤ) + (a : ℤ) * ((i : ℤ) + 1)) ≤ leafBits A a R := by
    apply bits_le_of_le (by nlinarith)
    nlinarith
  have b6 : bits (15 : ℤ) = 5 := by decide
  have b7 : bits (0 : ℤ) = 1 := by decide
  have h5 := five_le_leafBits A a R hA
  show mulCost (bits (a : ℤ) + bits ((i : ℤ) + 1)) +
      (bits (A : ℤ) + bits ((a : ℤ) * ((i : ℤ) + 1)) +
        (mulCost (bits (15 : ℤ) + bits ((A : ℤ) + (a : ℤ) * ((i : ℤ) + 1))) +
          (bits (0 : ℤ) + bits ((a : ℤ) * ((i : ℤ) + 1)) + 0))) ≤
    4 * mulCost (2 * leafBits A a R)
  have m1 : mulCost (bits (a : ℤ) + bits ((i : ℤ) + 1)) ≤ mulCost (2 * leafBits A a R) :=
    mulCost_mono (by omega)
  have m2 : mulCost (bits (15 : ℤ) + bits ((A : ℤ) + (a : ℤ) * ((i : ℤ) + 1))) ≤
      mulCost (2 * leafBits A a R) := mulCost_mono (by omega)
  have hlin := le_mulCost (show 0 < 2 * leafBits A a R by omega)
  omega

/-- The explicit cost bound of the splitting tree with `R` terms whose
leaf entries have at most `lam` bits. -/
def realTreeBound (R lam : ℕ) : ℕ :=
  R * R.size + R * (4 * mulCost (2 * lam)) + Nat.clog 2 R * (6 * mulCost (R * lam))

theorem good_empty : Split.Good Series.empty := by
  refine ⟨by simp [Series.empty], ?_⟩
  simp [Series.empty]

theorem realTreeC_cost (A a R : ℕ) (hA : 0 < A) (ha : 0 < a) (hR : 1 ≤ R) :
    (realTreeC A a R).cost ≤ realTreeBound R (leafBits A a R) ∧
    Split.Good (realTreeC A a R).val ∧
    bits (realTreeC A a R).val.Q ≤ R * leafBits A a R := by
  obtain ⟨L, hL⟩ : ∃ L, L = (List.range (R - 1)).map fun i => (splitLeafC A a i).val :=
    ⟨_, rfl⟩
  have hcost : (realTreeC A a R).cost = R * R.size +
      (((List.range (R - 1)).map fun i => (splitLeafC A a i).cost).sum +
        (treeReduce Split.mergeC Series.empty L.length L).cost) := by
    simp only [realTreeC, cost_bind, cost_tick, cost_mapC, val_mapC, hL]
  have hval : (realTreeC A a R).val =
      (treeReduce Split.mergeC Series.empty L.length L).val := by
    simp only [realTreeC, val_bind, val_mapC, hL]
  have h5 := five_le_leafBits A a R hA
  have hleafsum : ((List.range (R - 1)).map fun i => (splitLeafC A a i).cost).sum ≤
      R * (4 * mulCost (2 * leafBits A a R)) := by
    have h1 : ((List.range (R - 1)).map fun i => (splitLeafC A a i).cost).sum ≤
        ((List.range (R - 1)).map fun i => (splitLeafC A a i).cost).length •
          (4 * mulCost (2 * leafBits A a R)) := by
      apply List.sum_le_card_nsmul
      intro x hx
      obtain ⟨i, hi, rfl⟩ := List.mem_map.mp hx
      rw [List.mem_range] at hi
      exact splitLeafC_cost A a i R hA ha (by omega)
    rw [List.length_map, List.length_range, smul_eq_mul] at h1
    exact h1.trans (Nat.mul_le_mul_right _ (Nat.sub_le R 1))
  by_cases hR1 : R = 1
  · have hLnil : L = [] := by
      rw [hL, hR1]
      rfl
    rw [hcost, hval, hLnil]
    refine ⟨?_, good_empty, ?_⟩
    · simp only [realTreeBound]
      have : (treeReduce Split.mergeC Series.empty ([] : List Series.SplitData).length
          []).cost = 0 := rfl
      omega
    · show bits (1 : ℤ) ≤ R * leafBits A a R
      have h1 : bits (1 : ℤ) = 2 := by decide
      have h2 : leafBits A a R ≤ R * leafBits A a R := Nat.le_mul_of_pos_left _ hR
      rw [h1]
      omega
  · have hLlen : L.length = R - 1 := by
      rw [hL, List.length_map, List.length_range]
    have hLne : L ≠ [] := by
      intro h
      rw [h] at hLlen
      simp only [List.length_nil] at hLlen
      omega
    have hgood : ∀ x ∈ L, Split.Good x := by
      intro x hx
      rw [hL] at hx
      obtain ⟨i, _, rfl⟩ := List.mem_map.mp hx
      rw [splitLeafC_val]
      exact splitLeaf_good A a i hA
    have hwsum : (L.map Split.wt).sum ≤ R * leafBits A a R := by
      have h1 : (L.map Split.wt).sum ≤ (L.map Split.wt).length • leafBits A a R := by
        apply List.sum_le_card_nsmul
        intro x hx
        obtain ⟨y, hy, rfl⟩ := List.mem_map.mp hx
        rw [hL] at hy
        obtain ⟨i, hi, rfl⟩ := List.mem_map.mp hy
        rw [List.mem_range] at hi
        rw [splitLeafC_val]
        exact splitLeaf_wt A a i R (by omega)
      rw [List.length_map, hLlen, smul_eq_mul] at h1
      exact h1.trans (Nat.mul_le_mul_right _ (Nat.sub_le R 1))
    obtain ⟨hg, hw, hc⟩ := treeReduce_spec Split.mergeC Series.empty Split.Good Split.wt
      (fun W => 6 * mulCost W) F6_mono F6_super Split.merge_spec L.length L (le_refl _)
      hLne hgood
    rw [hcost, hval]
    refine ⟨?_, hg, hw.trans hwsum⟩
    simp only [realTreeBound]
    have hclog : Nat.clog 2 L.length ≤ Nat.clog 2 R := by
      rw [hLlen]
      exact Nat.clog_mono_right 2 (Nat.sub_le R 1)
    have hc' : (treeReduce Split.mergeC Series.empty L.length L).cost ≤
        Nat.clog 2 R * (6 * mulCost (R * leafBits A a R)) :=
      hc.trans (Nat.mul_le_mul hclog (F6_mono hwsum))
    omega

/-! ### The integer test -/

theorem realTestC_cost (A a t R D : ℕ) (d : Series.SplitData) (hA : 0 < A) (ha : 0 < a)
    (hR : 1 ≤ R) (hd : Split.Good d) (hD : bits d.Q ≤ D) :
    (realTestC A a t R d).cost ≤ 9 * mulCost (D + 4 * t + 3 * leafBits A a R + 17) := by
  have hA' : (1 : ℤ) ≤ A := by exact_mod_cast hA
  have ha' : (1 : ℤ) ≤ a := by exact_mod_cast ha
  have hR' : (1 : ℤ) ≤ R := by exact_mod_cast hR
  have haR : (1 : ℤ) ≤ (a : ℤ) * R := by nlinarith
  have hRle : (R : ℤ) ≤ (a : ℤ) * R := by nlinarith
  have hale : (a : ℤ) ≤ (a : ℤ) * R := by nlinarith
  have b1 : bits (a : ℤ) ≤ leafBits A a R := by
    apply bits_le_of_le (by linarith)
    nlinarith
  have b2 : bits (R : ℤ) ≤ leafBits A a R := by
    apply bits_le_of_le (by linarith)
    nlinarith
  have b3 : bits (A : ℤ) ≤ leafBits A a R := by
    apply bits_le_of_le (by linarith)
    nlinarith
  have b4 : bits ((a : ℤ) * R) ≤ leafBits A a R := by
    apply bits_le_of_le (by linarith)
    nlinarith
  have b5 : bits ((A : ℤ) + (a : ℤ) * R) ≤ leafBits A a R := by
    apply bits_le_of_le (by linarith)
    nlinarith
  have b6 : bits (225 : ℤ) = 9 := by decide
  have bP : bits d.P ≤ D := (Split.bits_P_le hd).trans hD
  have bP' : bits |d.P| ≤ D := by rwa [bits_abs]
  have s1 := bits_shl_le |d.P| (4 * t + 6)
  have s2 := bits_mul_le (|d.P| * 2 ^ (4 * t + 6)) ((a : ℤ) * R)
  have s3 := bits_mul_le (A : ℤ) ((A : ℤ) + (a : ℤ) * R)
  have s4 := bits_mul_le (225 : ℤ) ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R))
  have s5 := bits_mul_le (225 * ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R))) d.Q
  obtain ⟨X, hX⟩ : ∃ X, X = D + 4 * t + 3 * leafBits A a R + 17 := ⟨_, rfl⟩
  rw [← hX]
  show bits d.P + (bits |d.P| + (4 * t + 6) +
      (mulCost (bits (a : ℤ) + bits (R : ℤ)) +
        (mulCost (bits (|d.P| * 2 ^ (4 * t + 6)) + bits ((a : ℤ) * R)) +
          (bits (A : ℤ) + bits ((a : ℤ) * R) +
            (mulCost (bits (A : ℤ) + bits ((A : ℤ) + (a : ℤ) * R)) +
              (mulCost (bits (225 : ℤ) + bits ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R))) +
                (mulCost (bits (225 * ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R))) + bits d.Q) +
                  (bits (|d.P| * 2 ^ (4 * t + 6) * ((a : ℤ) * R)) +
                    bits (225 * ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R)) * d.Q))))))))) ≤
    9 * mulCost X
  have m1 : mulCost (bits (a : ℤ) + bits (R : ℤ)) ≤ mulCost X := mulCost_mono (by omega)
  have m2 : mulCost (bits (|d.P| * 2 ^ (4 * t + 6)) + bits ((a : ℤ) * R)) ≤ mulCost X :=
    mulCost_mono (by omega)
  have m3 : mulCost (bits (A : ℤ) + bits ((A : ℤ) + (a : ℤ) * R)) ≤ mulCost X :=
    mulCost_mono (by omega)
  have m4 : mulCost (bits (225 : ℤ) + bits ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R))) ≤
      mulCost X := mulCost_mono (by omega)
  have m5 : mulCost (bits (225 * ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R))) + bits d.Q) ≤
      mulCost X := mulCost_mono (by omega)
  have hlin := le_mulCost (show 0 < X by omega)
  omega

/-- The integer test holds whenever the first omitted term is below `1/64`. -/
theorem test_of_trunc (A a t R : ℕ) (hA : 0 < A) (hR : 1 ≤ R) (P Q : ℤ) (hQ : 0 < Q)
    (hPQ : (P : ℚ) / Q = hCoef A a (R - 1))
    (hE : (16 : ℚ) ^ t / (15 * A) * |hCoef A a R| < 1 / 64) :
    |P| * 2 ^ (4 * t + 6) * ((a : ℤ) * R) <
      225 * ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R)) * Q := by
  have hQ' : (0 : ℚ) < Q := by exact_mod_cast hQ
  have hA' : (0 : ℚ) < A := by exact_mod_cast hA
  have ha' : (0 : ℚ) ≤ a := Nat.cast_nonneg a
  have hs : (0 : ℚ) < (A : ℚ) + (a : ℚ) * R := by positivity
  have hR' : R = (R - 1) + 1 := by omega
  have hcast : (((R - 1 : ℕ) : ℚ) + 1) = (R : ℚ) := by
    have h1 : ((R - 1 : ℕ) : ℚ) = (R : ℚ) - 1 := by
      rw [Nat.cast_sub hR]
      simp
    rw [h1]
    ring
  have hcoef : |hCoef (A : ℚ) (a : ℚ) R| =
      |(P : ℚ)| / Q * ((a : ℚ) * R / (15 * ((A : ℚ) + (a : ℚ) * R))) := by
    have hsucc : hCoef (A : ℚ) (a : ℚ) R =
        hCoef (A : ℚ) (a : ℚ) (R - 1) * hRatio (A : ℚ) (a : ℚ) (R - 1) := by
      conv_lhs => rw [hR']
      exact hCoef_succ _ _ _
    rw [hsucc, abs_mul, abs_hRatio (A : ℚ) (a : ℚ) hA' ha', ← hPQ, abs_div,
      abs_of_pos hQ', hcast]
  have hpow : (2 : ℚ) ^ (4 * t + 6) = 16 ^ t * 64 := by
    rw [pow_add, pow_mul]
    norm_num
  have key : (16 : ℚ) ^ t / (15 * A) *
      (|(P : ℚ)| / Q * ((a : ℚ) * R / (15 * ((A : ℚ) + (a : ℚ) * R)))) =
      (|(P : ℚ)| * 2 ^ (4 * t + 6) * ((a : ℚ) * R)) /
        (64 * (225 * ((A : ℚ) * ((A : ℚ) + (a : ℚ) * R)) * Q)) := by
    rw [hpow]
    field_simp
    ring
  rw [hcoef, key, div_lt_div_iff₀ (by positivity) (by norm_num)] at hE
  have h1 : |(P : ℚ)| * 2 ^ (4 * t + 6) * ((a : ℚ) * R) <
      225 * ((A : ℚ) * ((A : ℚ) + (a : ℚ) * R)) * Q := by linarith
  have hc : ((|P| : ℤ) : ℚ) = |(P : ℚ)| := by simp
  rw [← hc] at h1
  exact_mod_cast h1

/-- **The first truncation suffices in the asymptotic range.** If each
term gains `v` bits (`a R 2^v ≤ 15 A`) and `R v ≥ 4t + 6`, the integer
test passes. -/
theorem realTest_passes (A a t R v : ℕ) (hA : 0 < A) (hR : 1 ≤ R)
    (hv : 4 * t + 6 ≤ R * v) (hsmall : a * R * 2 ^ v ≤ 15 * A) :
    (realTestC A a t R (realTreeC A a R).val).val = true := by
  obtain ⟨hQ, hP, _⟩ := realTreeC_spec A a R hA hR
  rw [realTestC_val]
  apply decide_eq_true
  apply test_of_trunc A a t R hA hR _ _ hQ hP
  have hA' : (0 : ℚ) < A := by exact_mod_cast hA
  have hA1 : (1 : ℚ) ≤ A := by exact_mod_cast hA
  have ha' : (0 : ℚ) ≤ a := Nat.cast_nonneg a
  have h1 := abs_hCoef_le_pow (A : ℚ) (a : ℚ) hA' ha' R
  have h2 : (a : ℚ) * R / (15 * A) ≤ 1 / 2 ^ v := by
    rw [div_le_div_iff₀ (by positivity) (by positivity)]
    have h : ((a * R * 2 ^ v : ℕ) : ℚ) ≤ ((15 * A : ℕ) : ℚ) := by exact_mod_cast hsmall
    push_cast at h
    linarith
  have h3 : ((a : ℚ) * R / (15 * A)) ^ R ≤ (1 / 2 ^ v) ^ R :=
    pow_le_pow_left₀ (by positivity) h2 R
  have h4 : ((1 : ℚ) / 2 ^ v) ^ R ≤ 1 / 2 ^ (4 * t + 6) := by
    rw [one_div_pow, ← pow_mul]
    apply one_div_le_one_div_of_le (by positivity)
    exact pow_le_pow_right₀ (by norm_num) (le_of_le_of_eq hv (Nat.mul_comm R v))
  have h5 : |hCoef (A : ℚ) (a : ℚ) R| ≤ 1 / 2 ^ (4 * t + 6) := h1.trans (h3.trans h4)
  have hpow : (2 : ℚ) ^ (4 * t + 6) = 16 ^ t * 64 := by
    rw [pow_add, pow_mul]
    norm_num
  calc (16 : ℚ) ^ t / (15 * A) * |hCoef (A : ℚ) (a : ℚ) R|
      ≤ 16 ^ t / (15 * A) * (1 / 2 ^ (4 * t + 6)) :=
        mul_le_mul_of_nonneg_left h5 (by positivity)
    _ = 1 / (64 * (15 * A)) := by
        rw [hpow]
        field_simp
    _ < 1 / 64 := by
        rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
        linarith

theorem chosenTreeC_ok (A a t v : ℕ)
    (hok : (realTestC A a t ((4 * t + 6) / v + 1)
      (realTreeC A a ((4 * t + 6) / v + 1)).val).val = true) :
    (chosenTreeC A a t v).val = (realTreeC A a ((4 * t + 6) / v + 1)).val ∧
    (chosenTreeC A a t v).cost = (realTreeC A a ((4 * t + 6) / v + 1)).cost +
      (realTestC A a t ((4 * t + 6) / v + 1)
        (realTreeC A a ((4 * t + 6) / v + 1)).val).cost := by
  simp only [chosenTreeC, val_bind, cost_bind, hok, if_true, val_pure, cost_pure, add_zero,
    and_self]

/-! ### Fixed-point rounding -/

theorem fixedFrac_bounds (g : ℕ) (cq : ℤ × ℤ) (h0 : 0 ≤ cq.1) (h1 : cq.1 < cq.2) :
    0 ≤ cq.1 * 2 ^ g / cq.2 ∧ cq.1 * 2 ^ g / cq.2 < 2 ^ g := by
  have hq : 0 < cq.2 := lt_of_le_of_lt h0 h1
  constructor
  · exact Int.ediv_nonneg (by positivity) hq.le
  · apply Int.ediv_lt_of_lt_mul hq
    have hp : (0 : ℤ) < 2 ^ g := by positivity
    nlinarith

theorem sumC_cost (g M : ℕ) (l : List ℤ) (hl : ∀ x ∈ l, 0 ≤ x ∧ x < 2 ^ g)
    (hM : l.length ≤ M) :
    (sumC l).cost ≤ l.length * (2 * g + M.size + 2) ∧ 0 ≤ l.sum ∧
      l.sum < (l.length : ℤ) * 2 ^ g + 1 := by
  induction l with
  | nil => simp [sumC]
  | cons x xs ih =>
    obtain ⟨hx0, hx1⟩ := hl x (by simp)
    have hlen : xs.length + 1 ≤ M := by simpa using hM
    obtain ⟨ihc, ih0, ih1⟩ := ih (fun y hy => hl y (by simp [hy])) (by omega)
    have hp : (1 : ℤ) ≤ 2 ^ g := one_le_pow₀ (by norm_num)
    have bx : bits x ≤ g + 1 := bits_lt_two_pow hx0 hx1
    have bs : bits xs.sum ≤ g + M.size + 1 := by
      apply bits_lt_two_pow ih0
      have hM' : (M : ℤ) < 2 ^ M.size := by exact_mod_cast Nat.lt_size_self M
      have hlen' : (xs.length : ℤ) + 1 ≤ M := by exact_mod_cast hlen
      have h2 : xs.sum < (M : ℤ) * 2 ^ g := by nlinarith
      calc xs.sum < (M : ℤ) * 2 ^ g := h2
        _ ≤ 2 ^ M.size * 2 ^ g := by nlinarith
        _ = 2 ^ (g + M.size) := by rw [← pow_add, add_comm]
    refine ⟨?_, ?_, ?_⟩
    · simp only [sumC, cost_bind, cost_addC, val_sumC, List.length_cons]
      have hexp : (xs.length + 1) * (2 * g + M.size + 2) =
          xs.length * (2 * g + M.size + 2) + (2 * g + M.size + 2) := by ring
      omega
    · simp only [List.sum_cons]
      linarith
    · simp only [List.sum_cons, List.length_cons, Nat.cast_add, Nat.cast_one]
      nlinarith

theorem val_fixedFracC (g : ℕ) (cq : ℤ × ℤ) :
    (fixedFracC g cq).val = cq.1 * 2 ^ g / cq.2 := rfl

theorem fixedFracC_cost (g : ℕ) (mods : BlockData)
    (hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2) :
    (mapC (fixedFracC g) mods).cost ≤
      leafWeight mods + mods.length * g + mulCost (2 * leafWeight mods + mods.length * g) := by
  induction mods with
  | nil => simp [leafWeight, mulCost]
  | cons cq rest ih =>
    obtain ⟨h0, h1⟩ := hrange cq (by simp)
    have ih' := ih fun x hx => hrange x (by simp [hx])
    have bc : bits cq.1 ≤ bits cq.2 := bits_le_of_le h0 h1.le
    have bs := bits_shl_le cq.1 g
    have hcost : (fixedFracC g cq).cost =
        bits cq.1 + g + mulCost (bits (cq.1 * 2 ^ g) + bits cq.2) := rfl
    have m1 : mulCost (bits (cq.1 * 2 ^ g) + bits cq.2) ≤ mulCost (2 * (bits cq.2 + 2) + g) :=
      mulCost_mono (by omega)
    have m2 := mulCost_superadd (2 * (bits cq.2 + 2) + g)
      (2 * leafWeight rest + rest.length * g)
    have hlw : leafWeight (cq :: rest) = bits cq.2 + 2 + leafWeight rest := by
      simp [leafWeight]
    have hlen : (cq :: rest).length * g = g + rest.length * g := by
      simp only [List.length_cons]
      ring
    have harg : 2 * (bits cq.2 + 2) + g + (2 * leafWeight rest + rest.length * g) =
        2 * (bits cq.2 + 2 + leafWeight rest) + (g + rest.length * g) := by ring
    rw [harg] at m2
    simp only [cost_mapC, List.map_cons, List.sum_cons] at ih' ⊢
    rw [hcost, hlw, hlen]
    omega

/-- Size scale of the rounding step. -/
def roundWeight (A t D : ℕ) (mods : BlockData) : ℕ :=
  2 * D + 4 * t + 4 * guardBits mods.length + mods.length.size + bits (A : ℤ) + 16 +
    2 * leafWeight mods + mods.length * (2 * guardBits mods.length + mods.length.size + 4)

theorem roundC_cost (A t D : ℕ) (d : Series.SplitData) (mods : BlockData)
    (hd : Split.Good d) (hD : bits d.Q ≤ D)
    (hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2) :
    (roundC A t d mods).cost ≤ 8 * mulCost (roundWeight A t D mods) ∧
    bits (roundC A t d mods).val ≤ roundWeight A t D mods := by
  obtain ⟨g, hg⟩ : ∃ g, g = guardBits mods.length := ⟨_, rfl⟩
  obtain ⟨m, hm⟩ : ∃ m, m = mods.length := ⟨_, rfl⟩
  have bQ : bits d.Q ≤ D := hD
  have bU : bits d.U ≤ D := (Split.bits_U_le hd).trans hD
  have b15 : bits (15 : ℤ) = 5 := by decide
  obtain ⟨num, hnum⟩ : ∃ num, num = (d.Q + d.U) * 2 ^ (4 * t + g) := ⟨_, rfl⟩
  obtain ⟨den, hden⟩ : ∃ den, den = 15 * (A : ℤ) * d.Q := ⟨_, rfl⟩
  obtain ⟨fl, hfl⟩ : ∃ fl, fl = (mapC (fixedFracC g) mods).val := ⟨_, rfl⟩
  obtain ⟨B, hB⟩ : ∃ B, B = num / den := ⟨_, rfl⟩
  have hflrange : ∀ x ∈ fl, 0 ≤ x ∧ x < 2 ^ g := by
    intro x hx
    rw [hfl, val_mapC] at hx
    obtain ⟨cq, hcq, rfl⟩ := List.mem_map.mp hx
    exact fixedFrac_bounds g cq (hrange cq hcq).1 (hrange cq hcq).2
  have hfllen : fl.length = m := by
    rw [hfl, val_mapC, List.length_map, hm]
  obtain ⟨sc, s0, s1⟩ := sumC_cost g m fl hflrange (by omega)
  rw [hfllen] at sc s1
  have hfc := fixedFracC_cost g mods hrange
  rw [← hm] at hfc
  have bs : bits (d.Q + d.U) ≤ D + 1 := by
    have := bits_add_le d.Q d.U
    omega
  have bnum : bits num ≤ D + 4 * t + g + 3 := by
    have := bits_shl_le (d.Q + d.U) (4 * t + g)
    rw [hnum]
    omega
  have bden1 := bits_mul_le (15 : ℤ) (A : ℤ)
  have bden : bits den ≤ 5 + bits (A : ℤ) + D := by
    have := bits_mul_le (15 * (A : ℤ)) d.Q
    rw [hden]
    omega
  have bB : bits B ≤ D + 4 * t + g + 3 := by
    rw [hB]
    exact (bits_ediv_le _ _).trans bnum
  have bC0 : bits fl.sum ≤ g + m.size + 1 := by
    apply bits_lt_two_pow s0
    have hM' : (m : ℤ) < 2 ^ m.size := by exact_mod_cast Nat.lt_size_self m
    have hp : (1 : ℤ) ≤ 2 ^ g := one_le_pow₀ (by norm_num)
    calc fl.sum < (m : ℤ) * 2 ^ g + 1 := s1
      _ ≤ 2 ^ m.size * 2 ^ g := by nlinarith
      _ = 2 ^ (g + m.size) := by rw [← pow_add, add_comm]
  have bx := bits_sub_le' B fl.sum
  have bh : bits ((2 : ℤ) ^ (g - 1)) = g - 1 + 2 := bits_two_pow _
  have bp : bits ((2 : ℤ) ^ g) = g + 2 := bits_two_pow _
  have by' := bits_add_le' (B - fl.sum) (2 ^ (g - 1))
  have bz := bits_ediv_le (B - fl.sum + 2 ^ (g - 1)) (2 ^ g)
  obtain ⟨W, hW⟩ : ∃ W, W = roundWeight A t D mods := ⟨_, rfl⟩
  have hWdef : W = 2 * D + 4 * t + 4 * g + m.size + bits (A : ℤ) + 16 +
      2 * leafWeight mods + m * (2 * g + m.size + 4) := by
    rw [hW, roundWeight, ← hg, ← hm]
  have hmul : m * (2 * g + m.size + 4) = 2 * (m * g) + m * m.size + 4 * m := by ring
  have hmul2 : m * (2 * g + m.size + 2) = 2 * (m * g) + m * m.size + 2 * m := by ring
  have hval : (roundC A t d mods).val = (B - fl.sum + 2 ^ (g - 1)) / 2 ^ g := by
    rw [roundC_val, hB, hnum, hden, hfl, val_mapC, ← hg]
    rfl
  have hcost : (roundC A t d mods).cost =
      bits d.Q + bits d.U + (bits (d.Q + d.U) + (4 * t + g) +
        (mulCost (bits (15 : ℤ) + bits (A : ℤ)) +
          (mulCost (bits (15 * (A : ℤ)) + bits d.Q) +
            (mulCost (bits num + bits den) +
              ((mapC (fixedFracC g) mods).cost +
                ((sumC fl).cost +
                  (bits B + bits fl.sum +
                    (g - 1 + 2 +
                      (bits (B - fl.sum) + bits ((2 : ℤ) ^ (g - 1)) +
                        (g + 2 +
                          mulCost (bits (B - fl.sum + 2 ^ (g - 1)) +
                            bits ((2 : ℤ) ^ g)))))))))))) := by
    rw [hB, hnum, hden, hfl, hg]
    simp only [roundC, cost_bind, cost_addC, cost_shlC, cost_mulC, cost_divC, cost_subC,
      cost_pow2C, val_addC, val_shlC, val_mulC, val_divC, val_subC, val_pow2C, val_sumC]
  rw [hcost, hval, ← hW]
  have m1 : mulCost (bits (15 : ℤ) + bits (A : ℤ)) ≤ mulCost W := mulCost_mono (by omega)
  have m2 : mulCost (bits (15 * (A : ℤ)) + bits d.Q) ≤ mulCost W := mulCost_mono (by omega)
  have m3 : mulCost (bits num + bits den) ≤ mulCost W := mulCost_mono (by omega)
  have m4 : mulCost (2 * leafWeight mods + m * g) ≤ mulCost W := mulCost_mono (by omega)
  have m5 : mulCost (bits (B - fl.sum + 2 ^ (g - 1)) + bits ((2 : ℤ) ^ g)) ≤ mulCost W :=
    mulCost_mono (by omega)
  have hlin := le_mulCost (show 0 < W by omega)
  constructor
  · omega
  · omega

/-! ### The block -/

theorem blockSum_bounds (A a : ℚ) (hA : 1 ≤ A) (ha : 0 ≤ a) (t : ℕ) :
    0 ≤ blockSum A a t ∧ blockSum A a t < 16 ^ t := by
  have hterm : ∀ j : ℕ, 0 ≤ (16 : ℚ) ^ (t - 1 - j) / (A + a * j) ∧
      (16 : ℚ) ^ (t - 1 - j) / (A + a * j) ≤ 16 ^ (t - 1 - j) := by
    intro j
    have hden : (1 : ℚ) ≤ A + a * j := by
      have h0 : (0 : ℚ) ≤ a * j := by positivity
      linarith
    constructor
    · positivity
    · exact div_le_self (by positivity) hden
  constructor
  · exact Finset.sum_nonneg fun j _ => (hterm j).1
  · calc blockSum A a t ≤ ∑ j ∈ Finset.range t, (16 : ℚ) ^ (t - 1 - j) :=
          Finset.sum_le_sum fun j _ => (hterm j).2
      _ ≤ 16 ^ t / 15 := sum_pow_reflect_le t
      _ < 16 ^ t := by
          have hp : (0 : ℚ) < 16 ^ t := by positivity
          rw [div_lt_iff₀ (by norm_num)]
          linarith

/-- Size and sign facts of a block rational, in the form needed by the
assembly invariant. -/
theorem blockC_bounds (A a t v : ℕ) (mods : BlockData) (exact : Bool) (hA : 0 < A)
    (hvalid : ValidBlockData A a t mods) :
    0 ≤ (blockC A a t v mods exact).val.1 ∧
    (blockC A a t v mods exact).val.1 <
      2 ^ (4 * t + (mods.length.size + 1)) * (blockC A a t v mods exact).val.2 ∧
    bits (blockC A a t v mods exact).val.2 ≤ leafWeight mods + 3 := by
  have hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2 := fun cq hcq =>
    ⟨(hvalid.range cq hcq).1, (hvalid.range cq hcq).2.1⟩
  obtain ⟨hden, hpos, hex, hnex⟩ := blockC_spec A a t v mods exact hA hvalid
  obtain ⟨hTden, _, _⟩ := primeTreeC_spec mods hrange
  obtain ⟨_, hbden, _⟩ := primeTreeC_cost mods hrange
  have hposq : (0 : ℚ) < ((blockC A a t v mods exact).val.2 : ℚ) := by exact_mod_cast hpos
  have hbits : bits (blockC A a t v mods exact).val.2 ≤ leafWeight mods + 3 := by
    rw [hden, ← hTden]
    exact hbden
  have hpow : (2 : ℤ) ^ (4 * t + (mods.length.size + 1)) =
      16 ^ t * (2 ^ mods.length.size * 2) := by
    have h1 : (2 : ℤ) ^ (4 * t) = 16 ^ t := by
      rw [pow_mul]
      norm_num
    rw [pow_add, h1, pow_succ]
  have hsize : (mods.length : ℤ) < 2 ^ mods.length.size := by
    exact_mod_cast Nat.lt_size_self mods.length
  have h16 : (1 : ℤ) ≤ 16 ^ t := one_le_pow₀ (by norm_num)
  cases exact with
  | true =>
    have hval := hex rfl
    obtain ⟨s0, s1⟩ := blockSum_bounds (A : ℚ) (a : ℚ) (by exact_mod_cast hA)
      (Nat.cast_nonneg a) t
    have hnum : ((blockC A a t v mods true).val.1 : ℚ) =
        blockSum (A : ℚ) (a : ℚ) t * (blockC A a t v mods true).val.2 := by
      rw [← hval]
      field_simp
    have h0 : (0 : ℚ) ≤ ((blockC A a t v mods true).val.1 : ℚ) := by
      rw [hnum]
      positivity
    have h1 : ((blockC A a t v mods true).val.1 : ℚ) <
        16 ^ t * (blockC A a t v mods true).val.2 := by
      rw [hnum]
      exact mul_lt_mul_of_pos_right s1 hposq
    have h0' : 0 ≤ (blockC A a t v mods true).val.1 := by exact_mod_cast h0
    have h1' : (blockC A a t v mods true).val.1 <
        16 ^ t * (blockC A a t v mods true).val.2 := by exact_mod_cast h1
    refine ⟨h0', ?_, hbits⟩
    rw [hpow]
    have hfac : (1 : ℤ) ≤ 2 ^ mods.length.size * 2 := by
      have h2 : (1 : ℤ) ≤ 2 ^ mods.length.size := one_le_pow₀ (by norm_num)
      linarith
    have hd' : 0 < 16 ^ t * (blockC A a t v mods true).val.2 := by positivity
    nlinarith
  | false =>
    have hval := hnex rfl
    obtain ⟨f0, f1⟩ := fracSum_bounds mods hrange
    have hnum : ((blockC A a t v mods false).val.1 : ℚ) =
        fracSum mods * (blockC A a t v mods false).val.2 := by
      rw [← hval]
      field_simp
    have h0 : (0 : ℚ) ≤ ((blockC A a t v mods false).val.1 : ℚ) := by
      rw [hnum]
      positivity
    have h1 : ((blockC A a t v mods false).val.1 : ℚ) ≤
        (mods.length : ℚ) * (blockC A a t v mods false).val.2 := by
      rw [hnum]
      exact mul_le_mul_of_nonneg_right f1 hposq.le
    have h0' : 0 ≤ (blockC A a t v mods false).val.1 := by exact_mod_cast h0
    have h1' : (blockC A a t v mods false).val.1 ≤
        (mods.length : ℤ) * (blockC A a t v mods false).val.2 := by exact_mod_cast h1
    refine ⟨h0', ?_, hbits⟩
    rw [hpow]
    have hX : 0 < 2 ^ mods.length.size * (blockC A a t v mods false).val.2 := by positivity
    have h2 : (mods.length : ℤ) * (blockC A a t v mods false).val.2 <
        2 ^ mods.length.size * (blockC A a t v mods false).val.2 :=
      mul_lt_mul_of_pos_right hsize hpos
    have h3 := mul_le_mul_of_nonneg_left h16 hX.le
    nlinarith

/-- Cost of a block that keeps only its prime-fraction sum. -/
theorem blockC_cost_frac (A a t v : ℕ) (mods : BlockData)
    (hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2) :
    (blockC A a t v mods false).cost ≤
      Nat.clog 2 mods.length * (6 * mulCost (leafWeight mods)) := by
  have h := (primeTreeC_cost mods hrange).1
  simpa [blockC] using h

/-- Cost of an exactly reconstructed block whose first truncation passes. -/
theorem blockC_cost_exact (A a t v : ℕ) (mods : BlockData) (hA : 0 < A) (ha : 0 < a)
    (hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2)
    (hok : (realTestC A a t ((4 * t + 6) / v + 1)
      (realTreeC A a ((4 * t + 6) / v + 1)).val).val = true) :
    (blockC A a t v mods true).cost ≤
      Nat.clog 2 mods.length * (6 * mulCost (leafWeight mods)) +
      realTreeBound ((4 * t + 6) / v + 1) (leafBits A a ((4 * t + 6) / v + 1)) +
      9 * mulCost (((4 * t + 6) / v + 1) * leafBits A a ((4 * t + 6) / v + 1) + 4 * t +
        3 * leafBits A a ((4 * t + 6) / v + 1) + 17) +
      8 * mulCost (roundWeight A t
        (((4 * t + 6) / v + 1) * leafBits A a ((4 * t + 6) / v + 1)) mods) +
      mulCost (roundWeight A t
        (((4 * t + 6) / v + 1) * leafBits A a ((4 * t + 6) / v + 1)) mods +
          leafWeight mods + 3) +
      (roundWeight A t
        (((4 * t + 6) / v + 1) * leafBits A a ((4 * t + 6) / v + 1)) mods +
          2 * leafWeight mods + 6) := by
  obtain ⟨R, hR⟩ : ∃ R, R = (4 * t + 6) / v + 1 := ⟨_, rfl⟩
  rw [← hR] at hok ⊢
  have hR1 : 1 ≤ R := by
    rw [hR]
    exact Nat.le_add_left 1 _
  obtain ⟨pc, pden, pnum⟩ := primeTreeC_cost mods hrange
  obtain ⟨tc, tg, tq⟩ := realTreeC_cost A a R hA ha hR1
  have tt := realTestC_cost A a t R (R * leafBits A a R) _ hA ha hR1 tg tq
  obtain ⟨cv, cc⟩ := chosenTreeC_ok A a t v (by rw [← hR]; exact hok)
  rw [← hR] at cv cc
  obtain ⟨rc, rz⟩ := roundC_cost A t (R * leafBits A a R) (chosenTreeC A a t v).val mods
    (by rw [cv]; exact tg) (by rw [cv]; exact tq) hrange
  obtain ⟨W, hW⟩ : ∃ W, W = roundWeight A t (R * leafBits A a R) mods := ⟨_, rfl⟩
  rw [← hW] at rc rz ⊢
  have hcost : (blockC A a t v mods true).cost =
      (primeTreeC mods).cost + ((chosenTreeC A a t v).cost +
        (roundC A t (chosenTreeC A a t v).val mods).cost +
        (mulCost (bits (roundC A t (chosenTreeC A a t v).val mods).val +
          bits (primeTreeC mods).val.den) +
          (bits (primeTreeC mods).val.num +
            bits ((roundC A t (chosenTreeC A a t v).val mods).val *
              (primeTreeC mods).val.den) + 0))) := by
    simp only [blockC, correctionC, cost_bind, if_true, cost_mulC, cost_addC, cost_pure,
      val_bind, val_mulC]
  rw [hcost, cc]
  have b1 := bits_mul_le (roundC A t (chosenTreeC A a t v).val mods).val
    (primeTreeC mods).val.den
  have m1 : mulCost (bits (roundC A t (chosenTreeC A a t v).val mods).val +
      bits (primeTreeC mods).val.den) ≤ mulCost (W + leafWeight mods + 3) :=
    mulCost_mono (by omega)
  omega

end BBP
