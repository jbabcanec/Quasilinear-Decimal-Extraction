import Mathlib.Data.Nat.Size
import Mathlib.Data.Nat.Log
import Mathlib.Data.Int.Basic
import Mathlib.Algebra.Order.Group.Unbundled.Int
import Mathlib.Algebra.BigOperators.Group.List.Basic
import Mathlib.Tactic

/-!
# A sequential bit-cost model

A program is a value of `Cost α`: a result together with the number of
bit operations charged for producing it. Programs are built from the
charged primitives in this file by monadic composition and structural
recursion, so the cost of a program is the sum of the charges of the
primitives it executes.

The charges are those of Section `sec:model` of the manuscript:

* addition, subtraction, comparison, shifts, copying: linear in the operand
  bit lengths;
* multiplication of `b`-bit operands: `mulCost b = b * size b`, i.e.
  `b log b` up to rounding (Harvey--van der Hoeven);
* division with remainder: the same charge up to a constant
  (Newton iteration).

The model fixes these charges by definition. It does not prove that a
multitape Turing machine attains them; that is the content of the cited
theorems and is the trust boundary of every cost statement below.
-/

namespace BBP

/-- A value together with the bit operations charged to compute it. -/
structure Cost (α : Type) where
  val : α
  cost : ℕ

namespace Cost

variable {α β : Type}

instance : Monad Cost where
  pure x := ⟨x, 0⟩
  bind m f := ⟨(f m.val).val, m.cost + (f m.val).cost⟩

@[simp] theorem val_pure (x : α) : (pure x : Cost α).val = x := rfl
@[simp] theorem cost_pure (x : α) : (pure x : Cost α).cost = 0 := rfl
@[simp] theorem val_bind (m : Cost α) (f : α → Cost β) :
    (m >>= f).val = (f m.val).val := rfl
@[simp] theorem cost_bind (m : Cost α) (f : α → Cost β) :
    (m >>= f).cost = m.cost + (f m.val).cost := rfl
@[simp] theorem val_map (f : α → β) (m : Cost α) : (f <$> m).val = f m.val := rfl
@[simp] theorem cost_map (f : α → β) (m : Cost α) : (f <$> m).cost = m.cost := rfl

/-- Charge `c` bit operations. -/
def tick (c : ℕ) : Cost Unit := ⟨(), c⟩

@[simp] theorem cost_tick (c : ℕ) : (tick c).cost = c := rfl

/-! ### Bit lengths -/

/-- Bit length of a signed integer, including one sign bit. -/
def bits (x : ℤ) : ℕ := x.natAbs.size + 1

theorem bits_pos (x : ℤ) : 0 < bits x := Nat.succ_pos _

theorem natAbs_lt_two_pow_bits (x : ℤ) : x.natAbs < 2 ^ (bits x - 1) := by
  simp only [bits, Nat.add_sub_cancel]
  exact Nat.lt_size_self _

theorem bits_le_of_natAbs_lt {x : ℤ} {e : ℕ} (h : x.natAbs < 2 ^ e) : bits x ≤ e + 1 := by
  simp only [bits]
  exact Nat.succ_le_succ (Nat.size_le.mpr h)

theorem bits_le_of_abs_lt {x : ℤ} {e : ℕ} (h : |x| < 2 ^ e) : bits x ≤ e + 1 := by
  apply bits_le_of_natAbs_lt
  have h1 : (x.natAbs : ℤ) < 2 ^ e := by rwa [Int.natCast_natAbs]
  exact_mod_cast h1

theorem bits_mono {x y : ℤ} (h : x.natAbs ≤ y.natAbs) : bits x ≤ bits y := by
  simp only [bits]
  exact Nat.succ_le_succ (Nat.size_le_size h)

theorem bits_mul_le (x y : ℤ) : bits (x * y) ≤ bits x + bits y := by
  simp only [bits, Int.natAbs_mul]
  have h : (x.natAbs * y.natAbs).size ≤ x.natAbs.size + y.natAbs.size := by
    rw [Nat.size_le, pow_add]
    exact Nat.mul_lt_mul'' (Nat.lt_size_self _) (Nat.lt_size_self _)
  omega

theorem bits_add_le (x y : ℤ) : bits (x + y) ≤ max (bits x) (bits y) + 1 := by
  simp only [bits]
  have h : (x + y).natAbs.size ≤ max x.natAbs.size y.natAbs.size + 1 := by
    rw [Nat.size_le]
    have h1 : (x + y).natAbs ≤ x.natAbs + y.natAbs := Int.natAbs_add_le x y
    have h2 : x.natAbs < 2 ^ max x.natAbs.size y.natAbs.size :=
      lt_of_lt_of_le (Nat.lt_size_self _)
        (Nat.pow_le_pow_right (by norm_num) (le_max_left _ _))
    have h3 : y.natAbs < 2 ^ max x.natAbs.size y.natAbs.size :=
      lt_of_lt_of_le (Nat.lt_size_self _)
        (Nat.pow_le_pow_right (by norm_num) (le_max_right _ _))
    rw [pow_succ]
    omega
  omega

theorem bits_add_le' (x y : ℤ) : bits (x + y) ≤ bits x + bits y := by
  have h := bits_add_le x y
  have hx := bits_pos x
  have hy := bits_pos y
  omega

theorem bits_neg (x : ℤ) : bits (-x) = bits x := by simp [bits]

theorem bits_sub_le' (x y : ℤ) : bits (x - y) ≤ bits x + bits y := by
  rw [sub_eq_add_neg]
  have h := bits_add_le' x (-y)
  rwa [bits_neg] at h

theorem bits_two_pow (k : ℕ) : bits ((2 : ℤ) ^ k) = k + 2 := by
  have h : ((2 : ℤ) ^ k).natAbs = 2 ^ k := by
    rw [Int.natAbs_pow]
    rfl
  simp [bits, h, Nat.size_pow]

theorem bits_natCast_le {n e : ℕ} (h : n < 2 ^ e) : bits (n : ℤ) ≤ e + 1 :=
  bits_le_of_natAbs_lt (by simpa using h)

/-! ### The multiplication charge -/

/-- The charge for multiplying operands of total bit length `b`:
`b * size b`, i.e. `b (⌊log₂ b⌋ + 1)`. -/
def mulCost (b : ℕ) : ℕ := b * b.size

theorem mulCost_mono : Monotone mulCost := by
  intro x y h
  exact Nat.mul_le_mul h (Nat.size_le_size h)

theorem mulCost_superadd (x y : ℕ) : mulCost x + mulCost y ≤ mulCost (x + y) := by
  simp only [mulCost]
  have hx : x.size ≤ (x + y).size := Nat.size_le_size (Nat.le_add_right x y)
  have hy : y.size ≤ (x + y).size := Nat.size_le_size (Nat.le_add_left y x)
  calc x * x.size + y * y.size ≤ x * (x + y).size + y * (x + y).size :=
        Nat.add_le_add (Nat.mul_le_mul_left x hx) (Nat.mul_le_mul_left y hy)
    _ = (x + y) * (x + y).size := by ring

theorem le_mulCost {b : ℕ} (hb : 0 < b) : b ≤ mulCost b := by
  simp only [mulCost]
  exact Nat.le_mul_of_pos_right b (Nat.size_pos.mpr hb)

theorem mulCost_le_of_size {b s : ℕ} (h : b.size ≤ s) : mulCost b ≤ b * s :=
  Nat.mul_le_mul_left b h

/-! ### Charged integer primitives -/

/-- Addition, linear cost. -/
def addC (x y : ℤ) : Cost ℤ := ⟨x + y, bits x + bits y⟩

/-- Subtraction, linear cost. -/
def subC (x y : ℤ) : Cost ℤ := ⟨x - y, bits x + bits y⟩

/-- Multiplication. -/
def mulC (x y : ℤ) : Cost ℤ := ⟨x * y, mulCost (bits x + bits y)⟩

/-- Euclidean quotient; the charge is that of a multiplication of the same
total size, up to the constant absorbed in every `O(·)` statement. -/
def divC (x y : ℤ) : Cost ℤ := ⟨x / y, mulCost (bits x + bits y)⟩

/-- Euclidean remainder, charged like a division. -/
def modC (x y : ℤ) : Cost ℤ := ⟨x % y, mulCost (bits x + bits y)⟩

/-- Left shift by `k` bits. -/
def shlC (x : ℤ) (k : ℕ) : Cost ℤ := ⟨x * 2 ^ k, bits x + k⟩

/-- The power `2^k`, written out bit by bit. -/
def pow2C (k : ℕ) : Cost ℤ := ⟨2 ^ k, k + 2⟩

/-- Strict comparison. -/
def ltC (x y : ℤ) : Cost Bool := ⟨decide (x < y), bits x + bits y⟩

@[simp] theorem val_addC (x y : ℤ) : (addC x y).val = x + y := rfl
@[simp] theorem val_subC (x y : ℤ) : (subC x y).val = x - y := rfl
@[simp] theorem val_mulC (x y : ℤ) : (mulC x y).val = x * y := rfl
@[simp] theorem val_divC (x y : ℤ) : (divC x y).val = x / y := rfl
@[simp] theorem val_modC (x y : ℤ) : (modC x y).val = x % y := rfl
@[simp] theorem val_shlC (x : ℤ) (k : ℕ) : (shlC x k).val = x * 2 ^ k := rfl
@[simp] theorem val_pow2C (k : ℕ) : (pow2C k).val = 2 ^ k := rfl
@[simp] theorem val_ltC (x y : ℤ) : (ltC x y).val = decide (x < y) := rfl

@[simp] theorem cost_addC (x y : ℤ) : (addC x y).cost = bits x + bits y := rfl
@[simp] theorem cost_subC (x y : ℤ) : (subC x y).cost = bits x + bits y := rfl
@[simp] theorem cost_mulC (x y : ℤ) : (mulC x y).cost = mulCost (bits x + bits y) := rfl
@[simp] theorem cost_divC (x y : ℤ) : (divC x y).cost = mulCost (bits x + bits y) := rfl
@[simp] theorem cost_modC (x y : ℤ) : (modC x y).cost = mulCost (bits x + bits y) := rfl
@[simp] theorem cost_shlC (x : ℤ) (k : ℕ) : (shlC x k).cost = bits x + k := rfl
@[simp] theorem cost_pow2C (k : ℕ) : (pow2C k).cost = k + 2 := rfl
@[simp] theorem cost_ltC (x y : ℤ) : (ltC x y).cost = bits x + bits y := rfl

/-! ### Sequential maps -/

/-- Apply a charged function to every element of a list, in order. -/
def mapC (f : α → Cost β) : List α → Cost (List β)
  | [] => pure []
  | x :: xs => do
    let y ← f x
    let ys ← mapC f xs
    pure (y :: ys)

@[simp] theorem val_mapC (f : α → Cost β) (l : List α) :
    (mapC f l).val = l.map fun x => (f x).val := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp [mapC, ih]

@[simp] theorem cost_mapC (f : α → Cost β) (l : List α) :
    (mapC f l).cost = (l.map fun x => (f x).cost).sum := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp [mapC, ih]

/-! ### Level-by-level tree reduction

Adjacent pairs are merged level by level, the way a sequential machine
processes a product tree while keeping only two successive levels. -/

section Tree

variable (mergeC : α → α → Cost α) (e : α)

/-- One level: merge adjacent pairs, keeping an unpaired last element. -/
def pairLevel : List α → Cost (List α)
  | [] => pure []
  | [x] => pure [x]
  | x :: y :: rest => do
    let z ← mergeC x y
    let zs ← pairLevel rest
    pure (z :: zs)

/-- Reduce a list to one element. `fuel` bounds the number of levels; the
list length always suffices. -/
def treeReduce : ℕ → List α → Cost α
  | 0, l => pure (l.headD e)
  | _ + 1, [] => pure e
  | _ + 1, [x] => pure x
  | fuel + 1, x :: y :: rest => do
    let l' ← pairLevel mergeC (x :: y :: rest)
    treeReduce fuel l'

theorem pairLevel_length (l : List α) :
    (pairLevel mergeC l).val.length = (l.length + 1) / 2 := by
  fun_induction pairLevel mergeC l with
  | case1 => simp
  | case2 x => simp
  | case3 x y rest ih =>
    simp only [val_bind, val_pure, List.length_cons, ih]
    omega

/-- Values: with an associative merge and a right identity, level-by-level
reduction computes the ordered fold. -/
theorem pairLevel_foldr (mergeV : α → α → α)
    (hval : ∀ x y, (mergeC x y).val = mergeV x y)
    (hassoc : ∀ x y z, mergeV (mergeV x y) z = mergeV x (mergeV y z))
    (l : List α) :
    (pairLevel mergeC l).val.foldr mergeV e = l.foldr mergeV e := by
  fun_induction pairLevel mergeC l with
  | case1 => rfl
  | case2 x => rfl
  | case3 x y rest ih =>
    simp only [val_bind, val_pure, List.foldr_cons, ih, hval, hassoc]

theorem treeReduce_val (mergeV : α → α → α)
    (hval : ∀ x y, (mergeC x y).val = mergeV x y)
    (hassoc : ∀ x y z, mergeV (mergeV x y) z = mergeV x (mergeV y z))
    (hright : ∀ x, mergeV x e = x)
    (fuel : ℕ) (l : List α) (hfuel : l.length ≤ fuel) :
    (treeReduce mergeC e fuel l).val = l.foldr mergeV e := by
  induction fuel generalizing l with
  | zero =>
    have hl : l = [] := List.length_eq_zero_iff.mp (Nat.le_zero.mp hfuel)
    subst hl
    rfl
  | succ fuel ih =>
    match l, hfuel with
    | [], _ => rfl
    | [x], _ => simp [treeReduce, hright]
    | x :: y :: rest, hfuel =>
      simp only [treeReduce, val_bind]
      rw [ih]
      · exact pairLevel_foldr mergeC e mergeV hval hassoc (x :: y :: rest)
      · rw [pairLevel_length]
        simp only [List.length_cons] at hfuel ⊢
        omega

/-- Costs and sizes for one level, under a merge-stable invariant `Good`
with a subadditive weight `wt` and a superadditive cost bound `F`. -/
theorem pairLevel_spec (Good : α → Prop) (wt : α → ℕ) (F : ℕ → ℕ)
    (hF : ∀ x y, F x + F y ≤ F (x + y))
    (hmerge : ∀ x y, Good x → Good y →
      Good (mergeC x y).val ∧ wt (mergeC x y).val ≤ wt x + wt y ∧
      (mergeC x y).cost ≤ F (wt x + wt y))
    (l : List α) (hl : ∀ x ∈ l, Good x) :
    (∀ x ∈ (pairLevel mergeC l).val, Good x) ∧
    ((pairLevel mergeC l).val.map wt).sum ≤ (l.map wt).sum ∧
    (pairLevel mergeC l).cost ≤ F ((l.map wt).sum) := by
  fun_induction pairLevel mergeC l with
  | case1 => exact ⟨by simp, le_refl _, Nat.zero_le _⟩
  | case2 x => exact ⟨by simpa using hl, le_refl _, Nat.zero_le _⟩
  | case3 x y rest ih =>
    have hx : Good x := hl x (by simp)
    have hy : Good y := hl y (by simp)
    obtain ⟨hg, hw, hc⟩ := hmerge x y hx hy
    obtain ⟨ihg, ihw, ihc⟩ := ih (fun z hz => hl z (by simp [hz]))
    refine ⟨?_, ?_, ?_⟩
    · intro z hz
      simp only [val_bind, val_pure, List.mem_cons] at hz
      rcases hz with rfl | hz
      · exact hg
      · exact ihg z hz
    · simp only [val_bind, val_pure, List.map_cons, List.sum_cons]
      omega
    · simp only [cost_bind, cost_pure, List.map_cons, List.sum_cons, add_zero]
      calc (mergeC x y).cost + (pairLevel mergeC rest).cost
          ≤ F (wt x + wt y) + F ((rest.map wt).sum) := Nat.add_le_add hc ihc
        _ ≤ F (wt x + wt y + (rest.map wt).sum) := hF _ _
        _ = F (wt x + (wt y + (rest.map wt).sum)) := by rw [Nat.add_assoc]

/-- Costs and sizes for the whole reduction: at most `⌈log₂ n⌉` levels,
each within `F` of the total leaf weight. -/
theorem treeReduce_spec (Good : α → Prop) (wt : α → ℕ) (F : ℕ → ℕ)
    (hFm : Monotone F) (hF : ∀ x y, F x + F y ≤ F (x + y))
    (hmerge : ∀ x y, Good x → Good y →
      Good (mergeC x y).val ∧ wt (mergeC x y).val ≤ wt x + wt y ∧
      (mergeC x y).cost ≤ F (wt x + wt y))
    (fuel : ℕ) (l : List α) (hfuel : l.length ≤ fuel) (hne : l ≠ [])
    (hl : ∀ x ∈ l, Good x) :
    Good (treeReduce mergeC e fuel l).val ∧
    wt (treeReduce mergeC e fuel l).val ≤ (l.map wt).sum ∧
    (treeReduce mergeC e fuel l).cost ≤ Nat.clog 2 l.length * F ((l.map wt).sum) := by
  induction fuel generalizing l with
  | zero =>
    exact absurd (List.length_eq_zero_iff.mp (Nat.le_zero.mp hfuel)) hne
  | succ fuel ih =>
    match l, hfuel, hne, hl with
    | [], _, hne, _ => exact absurd rfl hne
    | [x], _, _, hl =>
      refine ⟨by simpa [treeReduce] using hl, by simp [treeReduce], by simp [treeReduce]⟩
    | x :: y :: rest, hfuel, _, hl =>
      obtain ⟨hg, hw, hc⟩ := pairLevel_spec mergeC Good wt F hF hmerge (x :: y :: rest) hl
      have hlen := pairLevel_length mergeC (x :: y :: rest)
      have hne' : (pairLevel mergeC (x :: y :: rest)).val ≠ [] := by
        intro h
        rw [h] at hlen
        simp only [List.length_nil, List.length_cons] at hlen
        omega
      have hfuel' : (pairLevel mergeC (x :: y :: rest)).val.length ≤ fuel := by
        rw [hlen]
        simp only [List.length_cons] at hfuel ⊢
        omega
      obtain ⟨ihg, ihw, ihc⟩ := ih _ hfuel' hne' hg
      have hclog : Nat.clog 2 (x :: y :: rest).length =
          Nat.clog 2 (pairLevel mergeC (x :: y :: rest)).val.length + 1 := by
        have h2 : (x :: y :: rest).length + 2 - 1 = (x :: y :: rest).length + 1 := by
          omega
        rw [hlen, Nat.clog_of_two_le (by norm_num) (by simp), h2]
      refine ⟨by simpa [treeReduce] using ihg, ?_, ?_⟩
      · simp only [treeReduce, val_bind]
        exact ihw.trans hw
      · simp only [treeReduce, cost_bind]
        rw [hclog, Nat.add_mul, Nat.one_mul, Nat.add_comm]
        exact Nat.add_le_add
          (ihc.trans (Nat.mul_le_mul_left _ (hFm hw))) hc

end Tree

end Cost
end BBP
