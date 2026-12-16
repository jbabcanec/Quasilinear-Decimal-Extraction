import BBP.Trees
import BBP.RealSeries
import BBP.Denominator
import BBP.Certificate

/-!
# Exact reconstruction of one weighted block

This file contains the program for Proposition `prop:block` of the
manuscript and the proof that it returns the exact rational

`blockSum A a t = ∑_{j<t} 16^(t-1-j) / (A + a j)`.

Input: the prime-fraction data of the block, a list of pairs `(c, q)` with
`∑ c/q ≡ blockSum A a t` modulo the integers (`ValidBlockData`). The program

1. sums the prime fractions in a tree (`primeTreeC`),
2. evaluates the transformed series by binary splitting, accepting the
   first truncation only when the integer first-omitted-term test holds and
   otherwise using `R = 2t + 2`, which always suffices (`chosenTreeC`),
3. rounds the difference to the integer correction (`roundC`).

Values are proved here; costs are in `BlockCost.lean`.
-/

namespace BBP

open Cost Finset

/-- Prime-fraction data of a block: pairs `(c, q)`. -/
abbrev BlockData := List (ℤ × ℤ)

/-- The sum of the prime fractions. -/
def fracSum (mods : BlockData) : ℚ := (mods.map fun cq => (cq.1 : ℚ) / cq.2).sum

/-- Validity of prime-fraction data for the block `(A, a, t)`. -/
structure ValidBlockData (A a t : ℕ) (mods : BlockData) : Prop where
  range : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2 ∧ 2 ≤ cq.2
  dvd : (mods.map Prod.snd).prod ∣ ((blockLcm A a t : ℕ) : ℤ)
  integral : ∃ z : ℤ, blockSum (A : ℚ) (a : ℚ) t - fracSum mods = z

/-! ### The prime-fraction tree -/

def primeTreeC (mods : BlockData) : Cost Frac :=
  treeReduce Frac.mergeC Frac.unit mods.length (mods.map Frac.leaf)

theorem primeTreeC_val (mods : BlockData) :
    (primeTreeC mods).val = (mods.map Frac.leaf).foldr Frac.mergeV Frac.unit :=
  treeReduce_val Frac.mergeC Frac.unit Frac.mergeV Frac.mergeC_val Frac.mergeV_assoc
    Frac.mergeV_unit mods.length _ (by simp)

theorem primeTreeC_spec (mods : BlockData) (h : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2) :
    (primeTreeC mods).val.den = (mods.map Prod.snd).prod ∧
    0 < (primeTreeC mods).val.den ∧
    ((primeTreeC mods).val.num : ℚ) / (primeTreeC mods).val.den = fracSum mods := by
  have hne : ∀ cq ∈ mods, cq.2 ≠ 0 := fun cq hcq => by
    have := h cq hcq
    omega
  obtain ⟨h1, _, h3⟩ := Frac.foldr_spec mods hne
  rw [primeTreeC_val]
  refine ⟨h1, ?_, h3⟩
  rw [h1]
  apply List.prod_pos
  intro q hq
  obtain ⟨cq, hcq, rfl⟩ := List.mem_map.mp hq
  have := h cq hcq
  omega

/-! ### The binary-splitting tree for the transformed series -/

/-- The integer ratio `(-a (i+1), 15 (A + a (i+1)))`. -/
def splitPQ (A a i : ℕ) : ℤ × ℤ :=
  (-((a : ℤ) * ((i : ℤ) + 1)), 15 * ((A : ℤ) + (a : ℤ) * ((i : ℤ) + 1)))

def splitLeafC (A a i : ℕ) : Cost Series.SplitData := do
  let n1 ← mulC (a : ℤ) ((i : ℤ) + 1)
  let n2 ← addC (A : ℤ) n1
  let q ← mulC 15 n2
  let p ← subC 0 n1
  pure ⟨p, q, p⟩

theorem splitLeafC_val (A a i : ℕ) :
    (splitLeafC A a i).val = Series.leaf (splitPQ A a i) := by
  simp [splitLeafC, Series.leaf, splitPQ]

/-- The tree over the ratios `1, …, R-1`; the leading term `h_0 = 1` is
added afterwards. -/
def realTreeC (A a R : ℕ) : Cost Series.SplitData := do
  let _ ← tick (R * R.size)
  let leaves ← mapC (splitLeafC A a) (List.range (R - 1))
  treeReduce Split.mergeC Series.empty leaves.length leaves

theorem realTreeC_val (A a R : ℕ) :
    (realTreeC A a R).val =
      (((List.range (R - 1)).map (splitPQ A a)).map Series.leaf).foldr
        Series.merge Series.empty := by
  simp only [realTreeC, val_bind, val_mapC]
  rw [treeReduce_val Split.mergeC Series.empty Series.merge Split.mergeC_val
    Series.merge_assoc Split.merge_empty _ _ (le_refl _)]
  simp only [splitLeafC_val, List.map_map]
  rfl

theorem splitPQ_ratio (A a i : ℕ) :
    ((splitPQ A a i).1 : ℚ) / (splitPQ A a i).2 = hRatio A a i := by
  simp [splitPQ, hRatio]

theorem splitPQ_pos (A a i : ℕ) (hA : 0 < A) : 0 < (splitPQ A a i).2 := by
  simp only [splitPQ]
  positivity

theorem ratioProduct_split (A a n : ℕ) :
    Series.ratioProduct ((List.range n).map (splitPQ A a)) = hCoef A a n := by
  induction n with
  | zero => simp [Series.ratioProduct]
  | succ n ih =>
    rw [List.range_succ, List.map_append, Series.ratioProduct_append, ih,
      hCoef_succ (A : ℚ) (a : ℚ) n]
    simp [Series.ratioProduct, splitPQ_ratio]

theorem prefixSum_split (A a n : ℕ) :
    Series.prefixSum ((List.range n).map (splitPQ A a)) =
      ∑ k ∈ Finset.range n, hCoef A a (k + 1) := by
  induction n with
  | zero => simp [Series.prefixSum]
  | succ n ih =>
    rw [List.range_succ, List.map_append, Series.prefixSum_append, ih, ratioProduct_split,
      Finset.sum_range_succ, hCoef_succ (A : ℚ) (a : ℚ) n]
    simp [Series.prefixSum, splitPQ_ratio]

theorem hSum_succ' (A a : ℚ) (n : ℕ) :
    hSum A a (n + 1) = 1 + ∑ k ∈ Finset.range n, hCoef A a (k + 1) := by
  unfold hSum
  rw [Finset.sum_range_succ', hCoef_zero]
  ring

theorem foldr_Q_pos (l : List (ℤ × ℤ)) (h : ∀ pq ∈ l, 0 < pq.2) :
    0 < ((l.map Series.leaf).foldr Series.merge Series.empty).Q := by
  induction l with
  | nil => simp [Series.empty]
  | cons pq rest ih =>
    simp only [List.map_cons, List.foldr_cons, Series.merge]
    exact mul_pos (h pq (by simp)) (ih fun x hx => h x (by simp [hx]))

theorem realTreeC_spec (A a R : ℕ) (hA : 0 < A) (hR : 1 ≤ R) :
    0 < (realTreeC A a R).val.Q ∧
    ((realTreeC A a R).val.P : ℚ) / (realTreeC A a R).val.Q = hCoef A a (R - 1) ∧
    (((realTreeC A a R).val.Q + (realTreeC A a R).val.U : ℤ) : ℚ) /
      (realTreeC A a R).val.Q = hSum A a R := by
  have hpos : ∀ pq ∈ (List.range (R - 1)).map (splitPQ A a), 0 < pq.2 := by
    intro pq hpq
    obtain ⟨i, _, rfl⟩ := List.mem_map.mp hpq
    exact splitPQ_pos A a i hA
  have hQ := foldr_Q_pos _ hpos
  obtain ⟨_, hprod, hsum⟩ := Split.foldr_spec _ (fun pq hpq => (hpos pq hpq).ne')
  rw [realTreeC_val]
  refine ⟨hQ, ?_, ?_⟩
  · rw [← ratioProduct_split, ← hprod]
    rfl
  · have hQ' : (0 : ℚ) < ((((List.range (R - 1)).map (splitPQ A a)).map Series.leaf).foldr
        Series.merge Series.empty).Q := by exact_mod_cast hQ
    have hR' : R = (R - 1) + 1 := by omega
    rw [hR', hSum_succ', ← prefixSum_split, ← hsum]
    simp only [Nat.add_sub_cancel, Series.sumValue]
    push_cast
    field_simp

/-! ### The first-omitted-term test -/

/-- Absolute value, linear cost. -/
def absC (x : ℤ) : Cost ℤ := ⟨|x|, bits x⟩

/-- The integer test `2^(4t+6) |P| a R < 225 A (A + a R) Q`. -/
def realTestC (A a t R : ℕ) (d : Series.SplitData) : Cost Bool := do
  let p ← absC d.P
  let l1 ← shlC p (4 * t + 6)
  let aR ← mulC (a : ℤ) (R : ℤ)
  let lhs ← mulC l1 aR
  let s ← addC (A : ℤ) aR
  let r1 ← mulC (A : ℤ) s
  let r2 ← mulC 225 r1
  let rhs ← mulC r2 d.Q
  ltC lhs rhs

theorem realTestC_val (A a t R : ℕ) (d : Series.SplitData) :
    (realTestC A a t R d).val =
      decide (|d.P| * 2 ^ (4 * t + 6) * ((a : ℤ) * R) <
        225 * ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R)) * d.Q) := rfl

/-- The integer test certifies that the first omitted term is below `1/64`. -/
theorem trunc_of_test (A a t R : ℕ) (hA : 0 < A) (hR : 1 ≤ R) (P Q : ℤ) (hQ : 0 < Q)
    (hPQ : (P : ℚ) / Q = hCoef A a (R - 1))
    (htest : |P| * 2 ^ (4 * t + 6) * ((a : ℤ) * R) <
      225 * ((A : ℤ) * ((A : ℤ) + (a : ℤ) * R)) * Q) :
    (16 : ℚ) ^ t / (15 * A) * |hCoef A a R| < 1 / 64 := by
  have hQ' : (0 : ℚ) < Q := by exact_mod_cast hQ
  have hA' : (0 : ℚ) < A := by exact_mod_cast hA
  have ha' : (0 : ℚ) ≤ a := Nat.cast_nonneg a
  have hs : (0 : ℚ) < (A : ℚ) + (a : ℚ) * R := by positivity
  have hR' : R = (R - 1) + 1 := by omega
  have hcast : (((R - 1 : ℕ) : ℚ) + 1) = (R : ℚ) := by
    have : ((R - 1 : ℕ) : ℚ) = (R : ℚ) - 1 := by
      rw [Nat.cast_sub hR]
      simp
    rw [this]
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
  have htest' : |(P : ℚ)| * 2 ^ (4 * t + 6) * ((a : ℚ) * R) <
      225 * ((A : ℚ) * ((A : ℚ) + (a : ℚ) * R)) * Q := by
    have h := htest
    have hc : ((|P| : ℤ) : ℚ) = |(P : ℚ)| := by simp
    rw [← hc]
    exact_mod_cast h
  rw [hcoef]
  have key : (16 : ℚ) ^ t / (15 * A) *
      (|(P : ℚ)| / Q * ((a : ℚ) * R / (15 * ((A : ℚ) + (a : ℚ) * R)))) =
      (|(P : ℚ)| * 2 ^ (4 * t + 6) * ((a : ℚ) * R)) /
        (64 * (225 * ((A : ℚ) * ((A : ℚ) + (a : ℚ) * R)) * Q)) := by
    rw [hpow]
    field_simp
    ring
  rw [key, div_lt_div_iff₀ (by positivity) (by norm_num)]
  linarith

/-- With `R = 2t + 2` the first omitted term is always below `1/64`. -/
theorem trunc_fallback (A a t : ℕ) (hA : 0 < A) :
    (16 : ℚ) ^ t / (15 * A) * |hCoef A a (2 * t + 2)| < 1 / 64 := by
  have hA' : (1 : ℚ) ≤ A := by exact_mod_cast hA
  have ha' : (0 : ℚ) ≤ a := Nat.cast_nonneg a
  have h1 : |hCoef (A : ℚ) (a : ℚ) (2 * t + 2)| ≤ (1 / 15) ^ (2 * t + 2) :=
    abs_hCoef_le _ _ (by linarith) ha' _
  have h2 : ((1 : ℚ) / 15) ^ (2 * t + 2) = (1 / 225) ^ t * (1 / 225) := by
    rw [pow_add, pow_mul]
    norm_num
  have h3 : (16 : ℚ) ^ t * (1 / 225) ^ t = (16 / 225) ^ t := by
    rw [← mul_pow]
    norm_num
  have h4 : ((16 : ℚ) / 225) ^ t ≤ 1 := pow_le_one₀ (by norm_num) (by norm_num)
  have h5 : (16 : ℚ) ^ t / (15 * A) ≤ 16 ^ t / 15 := by
    apply div_le_div_of_nonneg_left (by positivity) (by norm_num)
    linarith
  calc (16 : ℚ) ^ t / (15 * A) * |hCoef (A : ℚ) (a : ℚ) (2 * t + 2)|
      ≤ 16 ^ t / 15 * (1 / 15) ^ (2 * t + 2) :=
        mul_le_mul h5 h1 (abs_nonneg _) (by positivity)
    _ = (16 / 225) ^ t * (1 / 3375) := by
        rw [h2, ← h3]
        ring
    _ ≤ 1 * (1 / 3375) := mul_le_mul_of_nonneg_right h4 (by norm_num)
    _ < 1 / 64 := by norm_num

/-- Try the short truncation; fall back to `R = 2t + 2` if its integer
test fails. -/
def chosenTreeC (A a t v : ℕ) : Cost Series.SplitData := do
  let d0 ← realTreeC A a ((4 * t + 6) / v + 1)
  let ok ← realTestC A a t ((4 * t + 6) / v + 1) d0
  if ok then pure d0 else realTreeC A a (2 * t + 2)

/-- Either way the returned tree approximates the block within
`1/14 + 1/64`. -/
theorem chosenTreeC_spec (A a t v : ℕ) (hA : 0 < A) :
    0 < (chosenTreeC A a t v).val.Q ∧
    |blockSum (A : ℚ) (a : ℚ) t - (16 : ℚ) ^ t / (15 * A) *
      ((((chosenTreeC A a t v).val.Q + (chosenTreeC A a t v).val.U : ℤ) : ℚ) /
        (chosenTreeC A a t v).val.Q)| < 1 / 14 + 1 / 64 := by
  have hA' : (0 : ℚ) < A := by exact_mod_cast hA
  have hA1 : (1 : ℚ) ≤ A := by exact_mod_cast hA
  have ha' : (0 : ℚ) ≤ a := Nat.cast_nonneg a
  have hext : (1 : ℚ) / (14 * ((A : ℚ) + (a : ℚ) * t)) ≤ 1 / 14 := by
    apply div_le_div_of_nonneg_left (by norm_num) (by norm_num)
    have : (0 : ℚ) ≤ (a : ℚ) * t := by positivity
    linarith
  have main : ∀ R : ℕ, 1 ≤ R →
      (16 : ℚ) ^ t / (15 * A) * |hCoef (A : ℚ) (a : ℚ) R| < 1 / 64 →
      0 < (realTreeC A a R).val.Q ∧
      |blockSum (A : ℚ) (a : ℚ) t - (16 : ℚ) ^ t / (15 * A) *
        ((((realTreeC A a R).val.Q + (realTreeC A a R).val.U : ℤ) : ℚ) /
          (realTreeC A a R).val.Q)| < 1 / 14 + 1 / 64 := by
    intro R hR hE
    obtain ⟨hQ, _, hS⟩ := realTreeC_spec A a R hA hR
    refine ⟨hQ, ?_⟩
    rw [hS]
    have happ := blockSum_approx (A : ℚ) (a : ℚ) hA' ha' t R
    linarith
  simp only [chosenTreeC, val_bind]
  split
  · rename_i hok
    simp only [val_pure]
    rw [realTestC_val] at hok
    have htest := of_decide_eq_true hok
    obtain ⟨hQ, hP, _⟩ := realTreeC_spec A a ((4 * t + 6) / v + 1) hA (Nat.le_add_left 1 _)
    exact main _ (Nat.le_add_left 1 _)
      (trunc_of_test A a t _ hA (Nat.le_add_left 1 _) _ _ hQ hP htest)
  · exact main _ (by omega) (trunc_fallback A a t hA)

/-! ### Fixed-point rounding -/

/-- Guard bits: `2^g > 256 (m + 1)` for `m` prime fractions. -/
def guardBits (m : ℕ) : ℕ := Nat.size (256 * (m + 1))

theorem guardBits_spec (m : ℕ) : 256 * (m + 1) < 2 ^ guardBits m := Nat.lt_size_self _

theorem guardBits_pos (m : ℕ) : 1 ≤ guardBits m := by
  have h := guardBits_spec m
  by_contra hc
  have h0 : guardBits m = 0 := by omega
  rw [h0] at h
  omega

/-- `⌊2^g c / q⌋`. -/
def fixedFracC (g : ℕ) (cq : ℤ × ℤ) : Cost ℤ := do
  let x ← shlC cq.1 g
  divC x cq.2

def sumC : List ℤ → Cost ℤ
  | [] => pure 0
  | x :: xs => do
    let s ← sumC xs
    addC x s

@[simp] theorem val_sumC (l : List ℤ) : (sumC l).val = l.sum := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp [sumC, ih]

/-- Round the difference of the real approximation and the prime-fraction
sum to the nearest integer. -/
def roundC (A t : ℕ) (d : Series.SplitData) (mods : BlockData) : Cost ℤ := do
  let s ← addC d.Q d.U
  let num ← shlC s (4 * t + guardBits mods.length)
  let den1 ← mulC 15 (A : ℤ)
  let den ← mulC den1 d.Q
  let B ← divC num den
  let fl ← mapC (fixedFracC (guardBits mods.length)) mods
  let C0 ← sumC fl
  let x ← subC B C0
  let h ← pow2C (guardBits mods.length - 1)
  let y ← addC x h
  let p ← pow2C (guardBits mods.length)
  divC y p

theorem roundC_val (A t : ℕ) (d : Series.SplitData) (mods : BlockData) :
    (roundC A t d mods).val =
      ((d.Q + d.U) * 2 ^ (4 * t + guardBits mods.length) / (15 * (A : ℤ) * d.Q) -
        (mods.map fun cq => cq.1 * 2 ^ guardBits mods.length / cq.2).sum +
          2 ^ (guardBits mods.length - 1)) / 2 ^ guardBits mods.length := by
  simp [roundC, fixedFracC]

theorem ediv_rat_bounds (x y : ℤ) (hy : 0 < y) :
    ((x / y : ℤ) : ℚ) ≤ (x : ℚ) / y ∧ (x : ℚ) / y < ((x / y : ℤ) : ℚ) + 1 := by
  have hy' : (0 : ℚ) < y := by exact_mod_cast hy
  have h1 : x / y * y ≤ x := Int.ediv_mul_le x hy.ne'
  have h2 : x < (x / y + 1) * y := Int.lt_ediv_add_one_mul_self x hy
  constructor
  · rw [le_div_iff₀ hy']
    exact_mod_cast h1
  · rw [div_lt_iff₀ hy']
    exact_mod_cast h2

/-- Accumulated flooring error of the prime fractions. -/
theorem floor_sum_bounds (g : ℕ) (mods : BlockData) (h : ∀ cq ∈ mods, 0 < cq.2) :
    (((mods.map fun cq => cq.1 * 2 ^ g / cq.2).sum : ℤ) : ℚ) ≤ 2 ^ g * fracSum mods ∧
    2 ^ g * fracSum mods - mods.length ≤
      (((mods.map fun cq => cq.1 * 2 ^ g / cq.2).sum : ℤ) : ℚ) := by
  induction mods with
  | nil => simp [fracSum]
  | cons cq rest ih =>
    obtain ⟨ih1, ih2⟩ := ih fun x hx => h x (by simp [hx])
    have hq : 0 < cq.2 := h cq (by simp)
    have hq' : (0 : ℚ) < cq.2 := by exact_mod_cast hq
    obtain ⟨b1, b2⟩ := ediv_rat_bounds (cq.1 * 2 ^ g) cq.2 hq
    have e : ((cq.1 * 2 ^ g : ℤ) : ℚ) / cq.2 = 2 ^ g * ((cq.1 : ℚ) / cq.2) := by
      push_cast
      ring
    rw [e] at b1 b2
    simp only [List.map_cons, List.sum_cons, fracSum, List.length_cons] at ih1 ih2 ⊢
    rw [Int.cast_add, mul_add, Nat.cast_add, Nat.cast_one]
    constructor
    · linarith
    · linarith

theorem rounding_exact (g : ℕ) (hg : 1 ≤ g) (D z : ℤ)
    (h : |(D : ℚ) / 2 ^ g - z| < 1 / 2) :
    (D + 2 ^ (g - 1)) / 2 ^ g = z := by
  have hpow : (2 : ℤ) ^ g = 2 * 2 ^ (g - 1) := by
    conv_lhs => rw [show g = (g - 1) + 1 by omega]
    rw [pow_succ]
    ring
  have hpos : (0 : ℤ) < 2 ^ g := by positivity
  have hposq : (0 : ℚ) < 2 ^ g := by positivity
  have hpowq : (2 : ℚ) ^ g = 2 * 2 ^ (g - 1) := by exact_mod_cast hpow
  obtain ⟨hlo, hhi⟩ := abs_lt.mp h
  have h1 : (z : ℚ) * 2 ^ g - 2 ^ (g - 1) < D := by
    have := (lt_div_iff₀ hposq).mp (by linarith : (z : ℚ) - 1 / 2 < (D : ℚ) / 2 ^ g)
    nlinarith
  have h2 : (D : ℚ) < (z : ℚ) * 2 ^ g + 2 ^ (g - 1) := by
    have := (div_lt_iff₀ hposq).mp (by linarith : (D : ℚ) / 2 ^ g < (z : ℚ) + 1 / 2)
    nlinarith
  have h1' : z * 2 ^ g - 2 ^ (g - 1) < D := by exact_mod_cast h1
  have h2' : D < z * 2 ^ g + 2 ^ (g - 1) := by exact_mod_cast h2
  apply le_antisymm
  · have h3 : (D + 2 ^ (g - 1)) / 2 ^ g < z + 1 := by
      rw [Int.ediv_lt_iff_lt_mul hpos]
      nlinarith
    omega
  · rw [Int.le_ediv_iff_mul_le hpos]
    linarith

/-- The rounded value is the exact integer correction. -/
theorem roundC_exact (A t : ℕ) (d : Series.SplitData) (mods : BlockData) (z : ℤ)
    (hA : 0 < A) (hQ : 0 < d.Q)
    (hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2)
    (S : ℚ) (hz : S - fracSum mods = z)
    (happ : |S - (16 : ℚ) ^ t / (15 * A) * (((d.Q + d.U : ℤ) : ℚ) / d.Q)| <
      1 / 14 + 1 / 64) :
    (roundC A t d mods).val = z := by
  rw [roundC_val]
  obtain ⟨g, hgdef⟩ : ∃ g, g = guardBits mods.length := ⟨_, rfl⟩
  rw [← hgdef]
  have hg1 : 1 ≤ g := hgdef ▸ guardBits_pos _
  have hgspec : 256 * (mods.length + 1) < 2 ^ g := hgdef ▸ guardBits_spec _
  have hgq : (256 : ℚ) * ((mods.length : ℚ) + 1) < 2 ^ g := by exact_mod_cast hgspec
  have hposq : (0 : ℚ) < 2 ^ g := by positivity
  have hA' : (0 : ℚ) < A := by exact_mod_cast hA
  have hQ' : (0 : ℚ) < d.Q := by exact_mod_cast hQ
  have hden : (0 : ℤ) < 15 * (A : ℤ) * d.Q := by positivity
  obtain ⟨b1, b2⟩ := ediv_rat_bounds ((d.Q + d.U) * 2 ^ (4 * t + g)) _ hden
  obtain ⟨c1, c2⟩ := floor_sum_bounds g mods (fun cq hcq => by
    have := hrange cq hcq
    omega)
  have happE : (((d.Q + d.U) * 2 ^ (4 * t + g) : ℤ) : ℚ) / ((15 * (A : ℤ) * d.Q : ℤ) : ℚ) =
      2 ^ g * ((16 : ℚ) ^ t / (15 * A) * (((d.Q + d.U : ℤ) : ℚ) / d.Q)) := by
    have h16 : (2 : ℚ) ^ (4 * t + g) = 16 ^ t * 2 ^ g := by
      rw [pow_add, pow_mul]
      norm_num
    push_cast
    rw [h16]
    field_simp
  rw [happE] at b1 b2
  apply rounding_exact g hg1
  obtain ⟨a1, a2⟩ := abs_lt.mp happ
  have hm : (0 : ℚ) ≤ (mods.length : ℚ) := Nat.cast_nonneg _
  have hsmall : ((mods.length : ℚ) + 1) / 2 ^ g < 1 / 256 := by
    rw [div_lt_div_iff₀ hposq (by norm_num)]
    linarith
  have hsm : ((mods.length : ℚ) + 1) / 2 ^ g =
      (mods.length : ℚ) / 2 ^ g + 1 / 2 ^ g := by ring
  have hinv : (0 : ℚ) < 1 / 2 ^ g := by positivity
  have hmg : (0 : ℚ) ≤ (mods.length : ℚ) / 2 ^ g := by positivity
  have hzq : (z : ℚ) = S - fracSum mods := hz.symm
  obtain ⟨X, hX⟩ : ∃ X : ℤ,
      X = (d.Q + d.U) * 2 ^ (4 * t + g) / (15 * (A : ℤ) * d.Q) := ⟨_, rfl⟩
  obtain ⟨Y, hY⟩ : ∃ Y : ℤ, Y = (mods.map fun cq => cq.1 * 2 ^ g / cq.2).sum := ⟨_, rfl⟩
  rw [← hX] at b1 b2
  rw [← hY] at c1 c2
  rw [← hX, ← hY]
  have eB : (X : ℚ) / 2 ^ g ≤
      (16 : ℚ) ^ t / (15 * A) * (((d.Q + d.U : ℤ) : ℚ) / d.Q) := by
    rw [div_le_iff₀ hposq]
    linarith
  have eB' : (16 : ℚ) ^ t / (15 * A) * (((d.Q + d.U : ℤ) : ℚ) / d.Q) - 1 / 2 ^ g <
      (X : ℚ) / 2 ^ g := by
    rw [lt_div_iff₀ hposq]
    have h1 : (1 : ℚ) / 2 ^ g * 2 ^ g = 1 := by field_simp
    nlinarith
  have eC : (Y : ℚ) / 2 ^ g ≤ fracSum mods := by
    rw [div_le_iff₀ hposq]
    linarith
  have eC' : fracSum mods - (mods.length : ℚ) / 2 ^ g ≤ (Y : ℚ) / 2 ^ g := by
    rw [le_div_iff₀ hposq]
    have h1 : (mods.length : ℚ) / 2 ^ g * 2 ^ g = mods.length := by field_simp
    nlinarith
  have esub : ((X - Y : ℤ) : ℚ) / 2 ^ g = (X : ℚ) / 2 ^ g - (Y : ℚ) / 2 ^ g := by
    rw [Int.cast_sub]
    ring
  rw [esub, hzq, abs_lt]
  constructor
  · linarith
  · linarith

/-! ### The block program -/

/-- The integer correction of a block. -/
def correctionC (A a t v : ℕ) (mods : BlockData) : Cost ℤ := do
  let d ← chosenTreeC A a t v
  roundC A t d mods

theorem correctionC_val (A a t v : ℕ) (mods : BlockData) (z : ℤ) (hA : 0 < A)
    (hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2)
    (hz : blockSum (A : ℚ) (a : ℚ) t - fracSum mods = z) :
    (correctionC A a t v mods).val = z := by
  obtain ⟨hQ, happ⟩ := chosenTreeC_spec A a t v hA
  simp only [correctionC, val_bind]
  exact roundC_exact A t _ mods z hA hQ hrange _ hz happ

/-- The rational of one block: exact when `exact` is set, otherwise the
prime-fraction sum, which differs from it by an integer. -/
def blockC (A a t v : ℕ) (mods : BlockData) (exact : Bool) : Cost (ℤ × ℤ) := do
  let T ← primeTreeC mods
  if exact then do
    let z ← correctionC A a t v mods
    let zd ← mulC z T.den
    let n ← addC T.num zd
    pure (n, T.den)
  else pure (T.num, T.den)

/-- **Exact block reconstruction** (Proposition `prop:block`). -/
theorem blockC_spec (A a t v : ℕ) (mods : BlockData) (exact : Bool) (hA : 0 < A)
    (hvalid : ValidBlockData A a t mods) :
    (blockC A a t v mods exact).val.2 = (mods.map Prod.snd).prod ∧
    0 < (blockC A a t v mods exact).val.2 ∧
    (exact = true → ((blockC A a t v mods exact).val.1 : ℚ) /
      (blockC A a t v mods exact).val.2 = blockSum (A : ℚ) (a : ℚ) t) ∧
    (exact = false → ((blockC A a t v mods exact).val.1 : ℚ) /
      (blockC A a t v mods exact).val.2 = fracSum mods) := by
  have hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2 := fun cq hcq =>
    ⟨(hvalid.range cq hcq).1, (hvalid.range cq hcq).2.1⟩
  obtain ⟨hden, hpos, hT⟩ := primeTreeC_spec mods hrange
  obtain ⟨z, hz⟩ := hvalid.integral
  cases exact with
  | false =>
    simp only [blockC, val_bind, Bool.false_eq_true, if_false, val_pure]
    exact ⟨hden, hpos, by simp, fun _ => hT⟩
  | true =>
    have hzv := correctionC_val A a t v mods z hA hrange hz
    simp only [blockC, val_bind, if_true, val_pure, val_mulC, val_addC, hzv]
    refine ⟨hden, hpos, fun _ => ?_, by simp⟩
    have hd' : ((primeTreeC mods).val.den : ℚ) ≠ 0 := by exact_mod_cast hpos.ne'
    push_cast
    rw [add_div, mul_div_assoc, div_self hd', mul_one, hT]
    linarith

end BBP
