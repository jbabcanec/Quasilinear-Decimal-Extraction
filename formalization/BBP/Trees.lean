import BBP.CostModel
import BBP.Series

/-!
# The three arithmetic trees

Each tree is an instance of `Cost.treeReduce` with

* an exact value semantics (an associative merge with a right identity),
* an invariant `Good` that is stable under merging,
* a subadditive weight `wt` bounding all bit lengths in a node,
* a merge cost bounded by a superadditive function of the weights.

`Frac` is the prime-fraction tree of Lemma `lem:prime-tree`, `Split` is the
binary-splitting tree of Lemma `lem:real-cost`, and `Asm` is the shifted
assembly of Section `sec:forests`.
-/

namespace BBP

open Cost

/-! ### Sums of fractions -/

/-- A fraction with the number of leaves it sums. -/
structure Frac where
  num : ℤ
  den : ℤ
  cnt : ℤ

namespace Frac

def mergeV (x y : Frac) : Frac :=
  ⟨x.num * y.den + y.num * x.den, x.den * y.den, x.cnt + y.cnt⟩

def mergeC (x y : Frac) : Cost Frac := do
  let n1 ← mulC x.num y.den
  let n2 ← mulC y.num x.den
  let n ← addC n1 n2
  let d ← mulC x.den y.den
  let c ← addC x.cnt y.cnt
  pure ⟨n, d, c⟩

def unit : Frac := ⟨0, 1, 0⟩

def leaf (cq : ℤ × ℤ) : Frac := ⟨cq.1, cq.2, 1⟩

theorem mergeC_val (x y : Frac) : (mergeC x y).val = mergeV x y := rfl

theorem mergeV_assoc (x y z : Frac) :
    mergeV (mergeV x y) z = mergeV x (mergeV y z) := by
  cases x; cases y; cases z
  simp only [mergeV, Frac.mk.injEq]
  refine ⟨by ring, by ring, by ring⟩

theorem mergeV_unit (x : Frac) : mergeV x unit = x := by
  cases x
  simp [mergeV, unit]

/-- The invariant: a positive denominator and a value in `[0, cnt)`. -/
def Good (x : Frac) : Prop :=
  0 < x.den ∧ 0 ≤ x.num ∧ x.num < x.cnt * x.den ∧ 0 < x.cnt

def wt (x : Frac) : ℕ := bits x.den + bits x.cnt

theorem bits_num_le {x : Frac} (hx : Good x) : bits x.num ≤ wt x := by
  obtain ⟨hd, hn, hlt, hc⟩ := hx
  have h1 : x.num.natAbs < (x.cnt * x.den).natAbs :=
    Int.natAbs_lt_natAbs_of_nonneg_of_lt hn hlt
  rw [Int.natAbs_mul] at h1
  have h2 : x.num.natAbs < 2 ^ (x.cnt.natAbs.size + x.den.natAbs.size) := by
    rw [pow_add]
    exact lt_trans h1 (Nat.mul_lt_mul'' (Nat.lt_size_self _) (Nat.lt_size_self _))
  have h3 := bits_le_of_natAbs_lt h2
  simp only [wt, bits] at h3 ⊢
  omega

theorem merge_spec (x y : Frac) (hx : Good x) (hy : Good y) :
    Good (mergeC x y).val ∧ wt (mergeC x y).val ≤ wt x + wt y ∧
    (mergeC x y).cost ≤ 6 * mulCost (wt x + wt y) := by
  have hbx := bits_num_le hx
  have hby := bits_num_le hy
  obtain ⟨hxd, hxn, hxlt, hxc⟩ := hx
  obtain ⟨hyd, hyn, hylt, hyc⟩ := hy
  rw [mergeC_val]
  refine ⟨⟨?_, ?_, ?_, ?_⟩, ?_, ?_⟩
  · exact mul_pos hxd hyd
  · exact add_nonneg (mul_nonneg hxn hyd.le) (mul_nonneg hyn hxd.le)
  · show x.num * y.den + y.num * x.den < (x.cnt + y.cnt) * (x.den * y.den)
    have h1 : x.num * y.den < x.cnt * x.den * y.den := mul_lt_mul_of_pos_right hxlt hyd
    have h2 : y.num * x.den < y.cnt * y.den * x.den := mul_lt_mul_of_pos_right hylt hxd
    nlinarith
  · exact add_pos hxc hyc
  · show bits (x.den * y.den) + bits (x.cnt + y.cnt) ≤ wt x + wt y
    have h1 := bits_mul_le x.den y.den
    have h2 := bits_add_le' x.cnt y.cnt
    simp only [wt]
    omega
  · show mulCost (bits x.num + bits y.den) + (mulCost (bits y.num + bits x.den) +
        (bits (x.num * y.den) + bits (y.num * x.den) +
          (mulCost (bits x.den + bits y.den) + (bits x.cnt + bits y.cnt + 0)))) ≤
      6 * mulCost (wt x + wt y)
    have hW : 0 < wt x + wt y := by
      have := bits_pos x.den
      simp only [wt]
      omega
    have hlin := le_mulCost hW
    have m1 : mulCost (bits x.num + bits y.den) ≤ mulCost (wt x + wt y) :=
      mulCost_mono (by simp only [wt] at hbx ⊢; omega)
    have m2 : mulCost (bits y.num + bits x.den) ≤ mulCost (wt x + wt y) :=
      mulCost_mono (by simp only [wt] at hby ⊢; omega)
    have m3 : mulCost (bits x.den + bits y.den) ≤ mulCost (wt x + wt y) :=
      mulCost_mono (by simp only [wt]; omega)
    have b1 := bits_mul_le x.num y.den
    have b2 := bits_mul_le y.num x.den
    simp only [wt] at hbx hby hlin m1 m2 m3 ⊢
    omega

/-- Exact value of the ordered fold of leaves. -/
theorem foldr_spec (l : List (ℤ × ℤ)) (h : ∀ cq ∈ l, cq.2 ≠ 0) :
    ((l.map leaf).foldr mergeV unit).den = (l.map Prod.snd).prod ∧
    ((l.map leaf).foldr mergeV unit).den ≠ 0 ∧
    (((l.map leaf).foldr mergeV unit).num : ℚ) / ((l.map leaf).foldr mergeV unit).den =
      (l.map fun cq => (cq.1 : ℚ) / cq.2).sum := by
  induction l with
  | nil => simp [unit]
  | cons cq rest ih =>
    have hq : cq.2 ≠ 0 := h cq (by simp)
    obtain ⟨hden, hne, hval⟩ := ih (fun x hx => h x (by simp [hx]))
    refine ⟨?_, ?_, ?_⟩
    · simp only [List.map_cons, List.foldr_cons, mergeV, leaf, List.prod_cons, hden]
    · simp only [List.map_cons, List.foldr_cons, mergeV, leaf]
      exact mul_ne_zero hq hne
    · simp only [List.map_cons, List.foldr_cons, mergeV, leaf, List.sum_cons, ← hval]
      have hq' : (cq.2 : ℚ) ≠ 0 := by exact_mod_cast hq
      have hne' : ((List.foldr mergeV unit (List.map leaf rest)).den : ℚ) ≠ 0 := by
        exact_mod_cast hne
      push_cast
      field_simp

theorem good_leaf {cq : ℤ × ℤ} (h0 : 0 ≤ cq.1) (h1 : cq.1 < cq.2) : Good (leaf cq) := by
  refine ⟨?_, h0, ?_, ?_⟩
  · exact lt_of_le_of_lt h0 h1
  · simpa [leaf] using h1
  · simp [leaf]

end Frac

/-! ### Binary splitting -/

namespace Split

open Series

def mergeC (x y : SplitData) : Cost SplitData := do
  let p ← mulC x.P y.P
  let q ← mulC x.Q y.Q
  let u1 ← mulC x.U y.Q
  let u2 ← mulC x.P y.U
  let u ← addC u1 u2
  pure ⟨p, q, u⟩

theorem mergeC_val (x y : SplitData) : (mergeC x y).val = merge x y := rfl

theorem merge_empty (x : SplitData) : merge x empty = x := by
  cases x
  simp [merge, empty]

/-- The invariant: positive `Q` and `14 |U| + |P| ≤ Q`. It holds for
every node all of whose ratios have absolute value at most `1/15`. -/
def Good (x : SplitData) : Prop := 0 < x.Q ∧ 14 * |x.U| + |x.P| ≤ x.Q

def wt (x : SplitData) : ℕ := bits x.Q

theorem bits_P_le {x : SplitData} (hx : Good x) : bits x.P ≤ wt x := by
  apply bits_mono
  have h1 : |x.P| ≤ |x.Q| := by
    rw [abs_of_pos hx.1]
    have := abs_nonneg x.U
    linarith [hx.2]
  exact Int.ofNat_le.mp (by rw [Int.natCast_natAbs, Int.natCast_natAbs]; exact h1)

theorem bits_U_le {x : SplitData} (hx : Good x) : bits x.U ≤ wt x := by
  apply bits_mono
  have h1 : |x.U| ≤ |x.Q| := by
    rw [abs_of_pos hx.1]
    have := abs_nonneg x.P
    have := abs_nonneg x.U
    linarith [hx.2]
  exact Int.ofNat_le.mp (by rw [Int.natCast_natAbs, Int.natCast_natAbs]; exact h1)

theorem merge_spec (x y : SplitData) (hx : Good x) (hy : Good y) :
    Good (mergeC x y).val ∧ wt (mergeC x y).val ≤ wt x + wt y ∧
    (mergeC x y).cost ≤ 6 * mulCost (wt x + wt y) := by
  have hPx := bits_P_le hx
  have hUx := bits_U_le hx
  have hPy := bits_P_le hy
  have hUy := bits_U_le hy
  obtain ⟨hxq, hxb⟩ := hx
  obtain ⟨hyq, hyb⟩ := hy
  rw [mergeC_val]
  refine ⟨⟨?_, ?_⟩, ?_, ?_⟩
  · exact mul_pos hxq hyq
  · show 14 * |x.U * y.Q + x.P * y.U| + |x.P * y.P| ≤ x.Q * y.Q
    have h1 : |x.U * y.Q + x.P * y.U| ≤ |x.U| * y.Q + |x.P| * |y.U| := by
      calc |x.U * y.Q + x.P * y.U| ≤ |x.U * y.Q| + |x.P * y.U| := abs_add_le _ _
        _ = |x.U| * y.Q + |x.P| * |y.U| := by
          rw [abs_mul, abs_mul, abs_of_pos hyq]
    rw [abs_mul]
    have a1 := abs_nonneg x.U
    have a2 := abs_nonneg x.P
    have a3 := abs_nonneg y.U
    have a4 := abs_nonneg y.P
    have e1 : |x.P| * (14 * |y.U| + |y.P|) ≤ |x.P| * y.Q :=
      mul_le_mul_of_nonneg_left hyb a2
    have e2 : y.Q * (14 * |x.U| + |x.P|) ≤ y.Q * x.Q :=
      mul_le_mul_of_nonneg_left hxb hyq.le
    nlinarith
  · show bits (x.Q * y.Q) ≤ wt x + wt y
    exact bits_mul_le x.Q y.Q
  · show mulCost (bits x.P + bits y.P) + (mulCost (bits x.Q + bits y.Q) +
        (mulCost (bits x.U + bits y.Q) + (mulCost (bits x.P + bits y.U) +
          (bits (x.U * y.Q) + bits (x.P * y.U) + 0)))) ≤ 6 * mulCost (wt x + wt y)
    have hW : 0 < wt x + wt y := by
      have := bits_pos x.Q
      simp only [wt]
      omega
    have hlin := le_mulCost hW
    have m1 : mulCost (bits x.P + bits y.P) ≤ mulCost (wt x + wt y) :=
      mulCost_mono (by omega)
    have m2 : mulCost (bits x.Q + bits y.Q) ≤ mulCost (wt x + wt y) :=
      mulCost_mono (by simp only [wt]; omega)
    have m3 : mulCost (bits x.U + bits y.Q) ≤ mulCost (wt x + wt y) :=
      mulCost_mono (by simp only [wt] at hUx ⊢; omega)
    have m4 : mulCost (bits x.P + bits y.U) ≤ mulCost (wt x + wt y) :=
      mulCost_mono (by omega)
    have b1 := bits_mul_le x.U y.Q
    have b2 := bits_mul_le x.P y.U
    simp only [wt] at hPx hUx hPy hUy hlin m1 m2 m3 m4 ⊢
    omega

/-- Exact value of the ordered fold of leaves. -/
theorem foldr_spec (l : List (ℤ × ℤ)) (h : ∀ pq ∈ l, pq.2 ≠ 0) :
    ((l.map leaf).foldr merge empty).Q ≠ 0 ∧
    productValue ((l.map leaf).foldr merge empty) = ratioProduct l ∧
    sumValue ((l.map leaf).foldr merge empty) = prefixSum l := by
  induction l with
  | nil => simp [empty, productValue, sumValue, ratioProduct, prefixSum]
  | cons pq rest ih =>
    have hq : pq.2 ≠ 0 := h pq (by simp)
    obtain ⟨hne, hprod, hsum⟩ := ih (fun x hx => h x (by simp [hx]))
    have hleaf : (leaf pq).Q ≠ 0 := hq
    refine ⟨?_, ?_, ?_⟩
    · simp only [List.map_cons, List.foldr_cons, merge]
      exact mul_ne_zero hleaf hne
    · simp only [List.map_cons, List.foldr_cons, merge_product, hprod, ratioProduct]
      simp [productValue, leaf]
    · simp only [List.map_cons, List.foldr_cons, merge_sum _ _ hleaf hne, hsum, prefixSum]
      simp only [sumValue, productValue, leaf]
      ring

end Split

/-! ### Shifted assembly -/

/-- A node of the assembly: the value `num/den` of a run of `len`
consecutive terms. `slack` only serves the size invariant. -/
structure Asm where
  num : ℤ
  den : ℤ
  len : ℕ
  slack : ℕ

namespace Asm

def mergeV (x y : Asm) : Asm :=
  ⟨x.num * 2 ^ (4 * y.len) * y.den + y.num * x.den, x.den * y.den,
    x.len + y.len, x.slack + y.slack⟩

def mergeC (x y : Asm) : Cost Asm := do
  let s ← shlC x.num (4 * y.len)
  let n1 ← mulC s y.den
  let n2 ← mulC y.num x.den
  let n ← addC n1 n2
  let d ← mulC x.den y.den
  let _ ← tick (x.len.size + y.len.size + x.slack.size + y.slack.size)
  pure ⟨n, d, x.len + y.len, x.slack + y.slack⟩

def unit : Asm := ⟨0, 1, 0, 0⟩

theorem mergeC_val (x y : Asm) : (mergeC x y).val = mergeV x y := rfl

theorem mergeV_assoc (x y z : Asm) :
    mergeV (mergeV x y) z = mergeV x (mergeV y z) := by
  cases x; cases y; cases z
  simp only [mergeV, Asm.mk.injEq]
  refine ⟨?_, by ring, by ring, by ring⟩
  rw [show ∀ p q : ℕ, 4 * (p + q) = 4 * p + 4 * q from fun p q => by ring, pow_add]
  ring

theorem mergeV_unit (x : Asm) : mergeV x unit = x := by
  cases x
  simp [mergeV, unit]

/-- The invariant: positive denominator and a value in `[0, 2^(4 len + slack))`. -/
def Good (x : Asm) : Prop :=
  0 < x.den ∧ 0 ≤ x.num ∧ x.num < 2 ^ (4 * x.len + x.slack) * x.den ∧ 1 ≤ x.slack

def wt (x : Asm) : ℕ := bits x.den + 4 * x.len + x.slack

theorem bits_num_le {x : Asm} (hx : Good x) : bits x.num ≤ wt x := by
  obtain ⟨hd, hn, hlt, _⟩ := hx
  have h1 : x.num.natAbs < ((2 : ℤ) ^ (4 * x.len + x.slack) * x.den).natAbs :=
    Int.natAbs_lt_natAbs_of_nonneg_of_lt hn hlt
  rw [Int.natAbs_mul, Int.natAbs_pow] at h1
  have h2 : x.num.natAbs < 2 ^ (4 * x.len + x.slack + x.den.natAbs.size) := by
    rw [pow_add]
    exact lt_of_lt_of_le h1
      (Nat.mul_le_mul_left _ (Nat.lt_size_self _).le)
  have h3 := bits_le_of_natAbs_lt h2
  simp only [wt, bits] at h3 ⊢
  omega

theorem size_le_self (n : ℕ) : n.size ≤ n := Nat.size_le.mpr Nat.lt_two_pow_self

theorem merge_spec (x y : Asm) (hx : Good x) (hy : Good y) :
    Good (mergeC x y).val ∧ wt (mergeC x y).val ≤ wt x + wt y ∧
    (mergeC x y).cost ≤ 5 * mulCost (3 * (wt x + wt y)) := by
  have hbx := bits_num_le hx
  have hby := bits_num_le hy
  obtain ⟨hxd, hxn, hxlt, hxs⟩ := hx
  obtain ⟨hyd, hyn, hylt, hys⟩ := hy
  rw [mergeC_val]
  refine ⟨⟨?_, ?_, ?_, ?_⟩, ?_, ?_⟩
  · exact mul_pos hxd hyd
  · exact add_nonneg (mul_nonneg (mul_nonneg hxn (by positivity)) hyd.le)
      (mul_nonneg hyn hxd.le)
  · show x.num * 2 ^ (4 * y.len) * y.den + y.num * x.den <
      2 ^ (4 * (x.len + y.len) + (x.slack + y.slack)) * (x.den * y.den)
    obtain ⟨E1, hE1⟩ : ∃ E1 : ℤ, E1 = 2 ^ (4 * x.len + x.slack) := ⟨_, rfl⟩
    obtain ⟨E2, hE2⟩ : ∃ E2 : ℤ, E2 = 2 ^ y.slack := ⟨_, rfl⟩
    obtain ⟨E3, hE3⟩ : ∃ E3 : ℤ, E3 = 2 ^ (4 * y.len) := ⟨_, rfl⟩
    have hE1two : (2 : ℤ) ≤ E1 := by
      rw [hE1]
      calc (2 : ℤ) = 2 ^ 1 := by norm_num
        _ ≤ 2 ^ (4 * x.len + x.slack) := pow_le_pow_right₀ (by norm_num) (by omega)
    have hE2two : (2 : ℤ) ≤ E2 := by
      rw [hE2]
      calc (2 : ℤ) = 2 ^ 1 := by norm_num
        _ ≤ 2 ^ y.slack := pow_le_pow_right₀ (by norm_num) hys
    have hE3pos : (1 : ℤ) ≤ E3 := by
      rw [hE3]
      exact one_le_pow₀ (by norm_num)
    have hpow : (2 : ℤ) ^ (4 * (x.len + y.len) + (x.slack + y.slack)) = E1 * E3 * E2 := by
      rw [hE1, hE2, hE3, ← pow_add, ← pow_add]
      congr 1
      ring
    have hy' : (2 : ℤ) ^ (4 * y.len + y.slack) = E3 * E2 := by
      rw [hE2, hE3, ← pow_add]
    rw [hpow, ← hE3]
    rw [← hE1] at hxlt
    rw [hy'] at hylt
    have h1 : x.num + 1 ≤ E1 * x.den := hxlt
    have h2 : y.num + 1 ≤ E3 * E2 * y.den := hylt
    have h3 : (x.num + 1) * (E3 * y.den) ≤ E1 * x.den * (E3 * y.den) :=
      mul_le_mul_of_nonneg_right h1 (by positivity)
    have h4 : (y.num + 1) * x.den ≤ E3 * E2 * y.den * x.den :=
      mul_le_mul_of_nonneg_right h2 hxd.le
    have h5 : 0 < E3 * (x.den * y.den) := by positivity
    have h6 : E1 + E2 ≤ E1 * E2 := by nlinarith
    have h7 : (E1 + E2) * (E3 * (x.den * y.den)) ≤ E1 * E2 * (E3 * (x.den * y.den)) :=
      mul_le_mul_of_nonneg_right h6 h5.le
    have h8 : 0 < E3 * y.den := by positivity
    nlinarith
  · show 1 ≤ x.slack + y.slack
    omega
  · show bits (x.den * y.den) + 4 * (x.len + y.len) + (x.slack + y.slack) ≤ wt x + wt y
    have h1 := bits_mul_le x.den y.den
    simp only [wt]
    omega
  · show bits x.num + 4 * y.len +
        (mulCost (bits (x.num * 2 ^ (4 * y.len)) + bits y.den) +
          (mulCost (bits y.num + bits x.den) +
            (bits (x.num * 2 ^ (4 * y.len) * y.den) + bits (y.num * x.den) +
              (mulCost (bits x.den + bits y.den) +
                (x.len.size + y.len.size + x.slack.size + y.slack.size + 0))))) ≤
      5 * mulCost (3 * (wt x + wt y))
    have hxd1 := bits_pos x.den
    have hyd1 := bits_pos y.den
    have hW : 0 < 3 * (wt x + wt y) := by
      simp only [wt]
      omega
    have hlin := le_mulCost hW
    have bs : bits (x.num * 2 ^ (4 * y.len)) ≤ bits x.num + 4 * y.len + 2 := by
      have h1 := bits_mul_le x.num (2 ^ (4 * y.len))
      rw [bits_two_pow] at h1
      omega
    have m1 : mulCost (bits (x.num * 2 ^ (4 * y.len)) + bits y.den) ≤
        mulCost (3 * (wt x + wt y)) :=
      mulCost_mono (by simp only [wt] at hbx ⊢; omega)
    have m2 : mulCost (bits y.num + bits x.den) ≤ mulCost (3 * (wt x + wt y)) :=
      mulCost_mono (by simp only [wt] at hby ⊢; omega)
    have m3 : mulCost (bits x.den + bits y.den) ≤ mulCost (3 * (wt x + wt y)) :=
      mulCost_mono (by simp only [wt]; omega)
    have b1 := bits_mul_le (x.num * 2 ^ (4 * y.len)) y.den
    have b2 := bits_mul_le y.num x.den
    have s1 := size_le_self x.len
    have s2 := size_le_self y.len
    have s3 := size_le_self x.slack
    have s4 := size_le_self y.slack
    simp only [wt] at hbx hby hlin m1 m2 m3 ⊢
    omega

/-- Total number of terms in a list of nodes. -/
def lenSum (l : List Asm) : ℕ := (l.map Asm.len).sum

/-- The value of a list of consecutive runs: each run is weighted by
`16` to the number of terms after it. -/
def listVal : List Asm → ℚ
  | [] => 0
  | x :: rest => (16 : ℚ) ^ lenSum rest * ((x.num : ℚ) / x.den) + listVal rest

theorem foldr_spec (l : List Asm) (h : ∀ x ∈ l, x.den ≠ 0) :
    (l.foldr mergeV unit).den ≠ 0 ∧
    (l.foldr mergeV unit).len = lenSum l ∧
    ((l.foldr mergeV unit).num : ℚ) / (l.foldr mergeV unit).den = listVal l := by
  induction l with
  | nil => simp [unit, lenSum, listVal]
  | cons x rest ih =>
    have hx : x.den ≠ 0 := h x (by simp)
    obtain ⟨hne, hlen, hval⟩ := ih (fun y hy => h y (by simp [hy]))
    refine ⟨?_, ?_, ?_⟩
    · simp only [List.foldr_cons, mergeV]
      exact mul_ne_zero hx hne
    · simp only [List.foldr_cons, mergeV, hlen, lenSum, List.map_cons, List.sum_cons]
    · simp only [List.foldr_cons, mergeV, listVal, ← hval, hlen]
      have hx' : (x.den : ℚ) ≠ 0 := by exact_mod_cast hx
      have hne' : ((List.foldr mergeV unit rest).den : ℚ) ≠ 0 := by exact_mod_cast hne
      have h16 : (16 : ℚ) ^ lenSum rest = 2 ^ (4 * lenSum rest) := by
        rw [pow_mul]
        norm_num
      rw [h16]
      push_cast
      field_simp

end Asm

end BBP
