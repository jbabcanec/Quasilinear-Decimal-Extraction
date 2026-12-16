import Mathlib.NumberTheory.Chebyshev
import Mathlib.Data.Nat.Choose.Factorization
import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.GCDMonoid.FinsetLemmas
import Mathlib.Analysis.Complex.ExponentialBounds

/-!
# The least common denominator of a short arithmetic progression

This file proves Lemma `lem:lcm` of the manuscript. For an odd `A`, a step
`a = 2^s` with `s ≥ 1`, and a length `t ≥ 1`, let

* `blockProd A a t = ∏ j < t, (A + a j)`,
* `blockLcm A a t = lcm_{j < t} (A + a j)`.

The divisibility statement is

`blockLcm A a t * t! ∣ blockProd A a t * lcm(1..t) * 2^t`,

which is the manuscript's `D ∣ (P/F) E` with the powers of two written out
instead of removed. The size statement is

`blockLcm A a t * t^t ≤ B^t * 2^(11 t)`

whenever every denominator is at most `B`; in logarithms,
`log D ≤ t log (B/t) + 11 t`. The uniform corollary used for the block
trees is `blockLcm_le_two_pow`.
-/

namespace BBP

open Finset
open scoped Nat

/-- Product of the denominators of a block. -/
def blockProd (A a t : ℕ) : ℕ := ∏ j ∈ range t, (A + a * j)

/-- Least common multiple of the denominators of a block. -/
def blockLcm (A a t : ℕ) : ℕ := (range t).lcm fun j => A + a * j

/-- A modulus coprime to the step divides some term among any `m`
consecutive indices. -/
theorem exists_index_dvd (A a m : ℕ) (hm : 0 < m) (h : Nat.Coprime a m) :
    ∃ j₀ < m, m ∣ A + a * j₀ := by
  have : NeZero m := ⟨hm.ne'⟩
  refine ⟨(-(A : ZMod m) * (a : ZMod m)⁻¹).val, ZMod.val_lt _, ?_⟩
  rw [← ZMod.natCast_eq_zero_iff]
  push_cast
  rw [ZMod.natCast_zmod_val]
  have hinv := ZMod.coe_mul_inv_eq_one a h
  linear_combination (-(A : ZMod m)) * hinv

/-- At least `⌊t/m⌋` of the first `t` terms are divisible by `m`. -/
theorem div_le_card_dvd (A a m t : ℕ) (hm : 0 < m) (h : Nat.Coprime a m) :
    t / m ≤ #{j ∈ range t | m ∣ A + a * j} := by
  obtain ⟨j₀, hj₀, hdvd⟩ := exists_index_dvd A a m hm h
  have hinj : Set.InjOn (fun i => j₀ + m * i) (range (t / m) : Set ℕ) := by
    intro x _ y _ hxy
    have h1 : m * x = m * y := Nat.add_left_cancel hxy
    exact Nat.eq_of_mul_eq_mul_left hm h1
  calc t / m = #(range (t / m)) := (card_range _).symm
    _ = #((range (t / m)).image fun i => j₀ + m * i) := (card_image_of_injOn hinj).symm
    _ ≤ #{j ∈ range t | m ∣ A + a * j} := by
      apply card_le_card
      intro j hj
      obtain ⟨i, hi, rfl⟩ := mem_image.mp hj
      rw [mem_range] at hi
      rw [mem_filter, mem_range]
      constructor
      · have h1 : m * (i + 1) ≤ m * (t / m) := Nat.mul_le_mul_left m hi
        have h2 : m * (t / m) ≤ t := Nat.mul_div_le t m
        nlinarith
      · have hsplit : A + a * (j₀ + m * i) = (A + a * j₀) + m * (a * i) := by ring
        rw [hsplit]
        exact dvd_add hdvd (dvd_mul_right m _)

/-- The valuation of the block product, counted by prime-power layers. -/
theorem factorization_blockProd (A a t b p : ℕ) (hp : p.Prime) (hA : 0 < A)
    (hb : A + a * t < p ^ b) :
    (blockProd A a t).factorization p =
      ∑ e ∈ Ico 1 b, #{j ∈ range t | p ^ e ∣ A + a * j} := by
  unfold blockProd
  rw [Nat.factorization_prod (fun j _ => by omega), Finsupp.finsetSum_apply]
  have h : ∀ j ∈ range t, (A + a * j).factorization p =
      ∑ e ∈ Ico 1 b, if p ^ e ∣ A + a * j then 1 else 0 := by
    intro j hj
    rw [mem_range] at hj
    have hlt : A + a * j < p ^ b := by
      have h1 : a * j ≤ a * t := Nat.mul_le_mul_left a hj.le
      omega
    rw [Nat.factorization_eq_card_pow_dvd_of_lt hp (by omega) hlt, Finset.card_filter]
  rw [Finset.sum_congr rfl h, Finset.sum_comm]
  refine Finset.sum_congr rfl fun e _ => ?_
  rw [Finset.card_filter]

/-- The valuation inequality behind `D ∣ (P/F) E`, at a prime coprime to
the step. -/
theorem block_valuation_le (A a t p : ℕ) (hp : p.Prime) (hcop : Nat.Coprime a p)
    (hA : 0 < A) (ht : 0 < t) :
    (blockLcm A a t).factorization p + (t !).factorization p ≤
      (blockProd A a t).factorization p + Nat.log p t := by
  have ha : 0 < a := by
    rcases Nat.eq_zero_or_pos a with h | h
    · subst h
      rw [Nat.coprime_zero_left] at hcop
      exact absurd hcop hp.one_lt.ne'
    · exact h
  obtain ⟨b, hbdef⟩ : ∃ b, b = Nat.log p (A + a * t) + 1 := ⟨_, rfl⟩
  have hb1 : A + a * t < p ^ b := by
    rw [hbdef]
    exact Nat.lt_pow_succ_log_self hp.one_lt _
  have hb2 : Nat.log p t < b := by
    have h1 : t ≤ A + a * t := by nlinarith
    rw [hbdef]
    exact Nat.lt_succ_of_le (Nat.log_mono_right h1)
  have hden : ∀ j ∈ range t, 0 < A + a * j ∧ A + a * j < p ^ b := by
    intro j hj
    rw [mem_range] at hj
    constructor
    · omega
    · have h1 : a * j ≤ a * t := Nat.mul_le_mul_left a hj.le
      omega
  obtain ⟨d, hd⟩ : ∃ d, d = (blockLcm A a t).factorization p := ⟨_, rfl⟩
  have hdsup : d = (range t).sup fun j => (A + a * j).factorization p := by
    rw [hd, blockLcm, Finset.factorization_lcm (fun j hj => (hden j hj).1.ne')]
  have hdb : d < b := by
    rw [hdsup, Finset.sup_lt_iff (by rw [Nat.bot_eq_zero]; omega)]
    intro j hj
    have h1 : p ^ (A + a * j).factorization p ≤ A + a * j :=
      Nat.le_of_dvd (hden j hj).1 (Nat.ordProj_dvd _ _)
    exact (Nat.pow_lt_pow_iff_right hp.one_lt).mp (h1.trans_lt (hden j hj).2)
  have hexists : ∀ e, e ≤ d → ∃ j ∈ range t, p ^ e ∣ A + a * j := by
    intro e he
    obtain ⟨j, hj, hjeq⟩ := Finset.exists_mem_eq_sup (range t) ⟨0, mem_range.mpr ht⟩
      (fun j => (A + a * j).factorization p)
    refine ⟨j, hj, ?_⟩
    have h1 : e ≤ (A + a * j).factorization p := by
      rw [← hjeq, ← hdsup]
      exact he
    exact (pow_dvd_pow p h1).trans (Nat.ordProj_dvd _ _)
  rw [← hd, Nat.factorization_factorial hp hb2, factorization_blockProd A a t b p hp hA hb1]
  have hterm : ∀ e ∈ Ico 1 b, t / p ^ e + (if e ≤ d then 1 else 0) ≤
      #{j ∈ range t | p ^ e ∣ A + a * j} + (if e ≤ Nat.log p t then 1 else 0) := by
    intro e _
    have hcount := div_le_card_dvd A a (p ^ e) t (pow_pos hp.pos e)
      (Nat.Coprime.pow_right e hcop)
    by_cases h1 : e ≤ Nat.log p t
    · rw [if_pos h1]
      split_ifs <;> omega
    · rw [if_neg h1]
      have hlt : t < p ^ e := Nat.lt_pow_of_log_lt hp.one_lt (not_le.mp h1)
      rw [Nat.div_eq_of_lt hlt]
      split_ifs with h2
      · obtain ⟨j, hj, hjd⟩ := hexists e h2
        have hpos : 0 < #{j ∈ range t | p ^ e ∣ A + a * j} :=
          Finset.card_pos.mpr ⟨j, mem_filter.mpr ⟨hj, hjd⟩⟩
        omega
      · omega
  have hsum := Finset.sum_le_sum hterm
  rw [Finset.sum_add_distrib, Finset.sum_add_distrib] at hsum
  have hcount : ∀ k, k < b → (∑ e ∈ Ico 1 b, if e ≤ k then 1 else 0) = k := by
    intro k hk
    rw [← Finset.card_filter]
    have hset : {e ∈ Ico 1 b | e ≤ k} = Ico 1 (k + 1) := by
      ext e
      simp only [mem_filter, mem_Ico]
      omega
    rw [hset, Nat.card_Ico]
    omega
  rw [hcount d hdb, hcount _ hb2] at hsum
  omega

/-- **Lemma `lem:lcm`, divisibility.** The powers of two are kept explicit
rather than removed. -/
theorem blockLcm_mul_factorial_dvd (A a s t : ℕ) (hA : Odd A) (hs : 0 < s)
    (ha : a = 2 ^ s) (ht : 0 < t) :
    blockLcm A a t * t ! ∣ blockProd A a t * Nat.lcmUpto t * 2 ^ t := by
  have hApos : 0 < A := hA.pos
  have hodd : ∀ j, ¬ 2 ∣ A + a * j := by
    intro j
    have heven : Even (a * j) := by
      rw [ha]
      exact (Nat.even_pow.mpr ⟨even_two, hs.ne'⟩).mul_right j
    have h1 : Odd (A + a * j) := hA.add_even heven
    rw [Nat.two_dvd_ne_zero]
    exact Nat.odd_iff.mp h1
  have hDne : blockLcm A a t ≠ 0 := by
    rw [blockLcm, Ne, Finset.lcm_eq_zero_iff]
    rintro ⟨j, _, hj⟩
    omega
  have hPne : blockProd A a t ≠ 0 :=
    Finset.prod_ne_zero_iff.mpr fun j _ => by omega
  have hEne := Nat.lcmUpto_ne_zero t
  have h2ne : (2 : ℕ) ^ t ≠ 0 := by positivity
  rw [← Nat.factorization_prime_le_iff_dvd (mul_ne_zero hDne (Nat.factorial_ne_zero t))
    (mul_ne_zero (mul_ne_zero hPne hEne) h2ne)]
  intro p hp
  rw [Nat.factorization_mul hDne (Nat.factorial_ne_zero t),
    Nat.factorization_mul (mul_ne_zero hPne hEne) h2ne, Nat.factorization_mul hPne hEne]
  simp only [Finsupp.coe_add, Pi.add_apply]
  rw [Nat.factorization_lcmUpto t hp]
  by_cases h2 : p = 2
  · subst h2
    have hD0 : (blockLcm A a t).factorization 2 = 0 := by
      rw [blockLcm, Finset.factorization_lcm (fun j _ => by omega)]
      apply Nat.eq_zero_of_le_zero
      exact Finset.sup_le fun j _ =>
        le_of_eq (Nat.factorization_eq_zero_of_not_dvd (hodd j))
    have hF : (t !).factorization 2 ≤ t := by
      have h1 := Nat.factorization_factorial_le_div_pred Nat.prime_two t
      simpa using h1
    have h2t : ((2 : ℕ) ^ t).factorization 2 = t := by
      simp [Nat.factorization_pow, Nat.prime_two.factorization]
    omega
  · have hcop : Nat.Coprime a p := by
      rw [ha]
      exact Nat.Coprime.pow_left s ((Nat.coprime_primes Nat.prime_two hp).mpr (Ne.symm h2))
    have h1 := block_valuation_le A a t p hp hcop hApos ht
    omega

/-- `lcm(1..t) ≤ 2^(8t)`, from Chebyshev's bound in mathlib. -/
theorem lcmUpto_le_two_pow (t : ℕ) : Nat.lcmUpto t ≤ 2 ^ (8 * t) := by
  have hpos : (0 : ℝ) < (Nat.lcmUpto t : ℝ) := by
    exact_mod_cast Nat.lcmUpto_pos t
  have h1 : Real.log (Nat.lcmUpto t : ℝ) ≤ (Real.log 4 + 4) * t := by
    rw [← Chebyshev.psi_eq_log_lcmUpto]
    exact Chebyshev.psi_le_const_mul_self (Nat.cast_nonneg t)
  have h4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]
    norm_num
  have h2 : (Real.log 4 + 4) * t ≤ Real.log ((2 : ℝ) ^ (8 * t)) := by
    rw [Real.log_pow, h4]
    have hl := Real.log_two_gt_d9
    have ht0 : (0 : ℝ) ≤ t := Nat.cast_nonneg t
    push_cast
    nlinarith
  have h3 : (Nat.lcmUpto t : ℝ) ≤ (2 : ℝ) ^ (8 * t) :=
    (Real.log_le_log_iff hpos (by positivity)).mp (h1.trans h2)
  exact_mod_cast h3

/-- `t^t ≤ t! 4^t`, a crude form of Stirling's lower bound. -/
theorem pow_self_le_factorial_mul (t : ℕ) : t ^ t ≤ t ! * 4 ^ t := by
  have h := Real.pow_div_factorial_le_exp (x := (t : ℝ)) (Nat.cast_nonneg t) t
  have hf : (0 : ℝ) < ((t ! : ℕ) : ℝ) := by exact_mod_cast Nat.factorial_pos t
  have he : Real.exp (t : ℝ) ≤ (4 : ℝ) ^ t := by
    have h1 : Real.exp (t : ℝ) = Real.exp 1 ^ t := by
      rw [← Real.exp_nat_mul, mul_one]
    rw [h1]
    exact pow_le_pow_left₀ (Real.exp_pos 1).le (by linarith [Real.exp_one_lt_d9]) t
  have h2 : (t : ℝ) ^ t ≤ ((t ! : ℕ) : ℝ) * (4 : ℝ) ^ t := by
    have h3 := (div_le_iff₀ hf).mp (h.trans he)
    linarith
  exact_mod_cast h2

/-- **Lemma `lem:lcm`, size.** In logarithms:
`log D ≤ t log (B/t) + 11 t`. -/
theorem blockLcm_mul_pow_le (A a s t B : ℕ) (hA : Odd A) (hs : 0 < s) (ha : a = 2 ^ s)
    (ht : 0 < t) (hB : ∀ j < t, A + a * j ≤ B) :
    blockLcm A a t * t ^ t ≤ B ^ t * 2 ^ (11 * t) := by
  have hApos : 0 < A := hA.pos
  have hPpos : 0 < blockProd A a t := Finset.prod_pos fun j _ => by omega
  have hle : blockLcm A a t * t ! ≤ blockProd A a t * Nat.lcmUpto t * 2 ^ t :=
    Nat.le_of_dvd (by have := Nat.lcmUpto_pos t; positivity)
      (blockLcm_mul_factorial_dvd A a s t hA hs ha ht)
  have hP : blockProd A a t ≤ B ^ t := by
    unfold blockProd
    calc ∏ j ∈ range t, (A + a * j) ≤ ∏ _j ∈ range t, B :=
          Finset.prod_le_prod (fun _ _ => Nat.zero_le _)
            (fun j hj => hB j (mem_range.mp hj))
      _ = B ^ t := by rw [Finset.prod_const, card_range]
  have h4 : (4 : ℕ) ^ t = 2 ^ (2 * t) := by
    rw [show (4 : ℕ) = 2 ^ 2 by norm_num, ← pow_mul]
  calc blockLcm A a t * t ^ t ≤ blockLcm A a t * (t ! * 4 ^ t) :=
        Nat.mul_le_mul_left _ (pow_self_le_factorial_mul t)
    _ = blockLcm A a t * t ! * 4 ^ t := by ring
    _ ≤ blockProd A a t * Nat.lcmUpto t * 2 ^ t * 4 ^ t :=
        Nat.mul_le_mul_right _ hle
    _ ≤ B ^ t * 2 ^ (8 * t) * 2 ^ t * 4 ^ t := by
        gcongr
        exact lcmUpto_le_two_pow t
    _ = B ^ t * 2 ^ (11 * t) := by
        rw [h4, mul_assoc, mul_assoc, ← pow_add, ← pow_add]
        congr 2
        ring

theorem pow_le_pow_mul_two_pow (t l : ℕ) (ht : 0 < t) :
    l ^ t ≤ t ^ t * 2 ^ l := by
  have h1 : l < t * (l / t + 1) := Nat.lt_mul_div_succ l ht
  have h2 : l / t + 1 ≤ 2 ^ (l / t) := Nat.lt_two_pow_self
  have h3 : l ≤ t * 2 ^ (l / t) := by nlinarith
  calc l ^ t ≤ (t * 2 ^ (l / t)) ^ t := Nat.pow_le_pow_left h3 t
    _ = t ^ t * 2 ^ (l / t * t) := by rw [mul_pow, ← pow_mul]
    _ ≤ t ^ t * 2 ^ l :=
        Nat.mul_le_mul_left _ (Nat.pow_le_pow_right (by norm_num) (Nat.div_mul_le_self l t))

/-- **Uniform block bound.** If every denominator is at most
`B ≤ l 2^v` and the block has at most `l` terms, its least common
denominator has at most `(v + 12) l` bits. With `l = ⌈N/2^u⌉` and
`B = O(N)` this is the manuscript's `log D = O(ℓ u)`, including
arbitrarily short final blocks. -/
theorem blockLcm_le_two_pow (A a s t B l v : ℕ) (hA : Odd A) (hs : 0 < s) (ha : a = 2 ^ s)
    (ht : 0 < t) (htl : t ≤ l) (hB : ∀ j < t, A + a * j ≤ B) (hBl : B ≤ l * 2 ^ v) :
    blockLcm A a t ≤ 2 ^ ((v + 12) * l) := by
  have h1 := blockLcm_mul_pow_le A a s t B hA hs ha ht hB
  have h2 : B ^ t ≤ t ^ t * 2 ^ l * 2 ^ (v * t) := by
    calc B ^ t ≤ (l * 2 ^ v) ^ t := Nat.pow_le_pow_left hBl t
      _ = l ^ t * 2 ^ (v * t) := by rw [mul_pow, ← pow_mul]
      _ ≤ t ^ t * 2 ^ l * 2 ^ (v * t) :=
          Nat.mul_le_mul_right _ (pow_le_pow_mul_two_pow t l ht)
  have h3 : blockLcm A a t * t ^ t ≤ 2 ^ (l + v * t + 11 * t) * t ^ t := by
    calc blockLcm A a t * t ^ t ≤ B ^ t * 2 ^ (11 * t) := h1
      _ ≤ t ^ t * 2 ^ l * 2 ^ (v * t) * 2 ^ (11 * t) := Nat.mul_le_mul_right _ h2
      _ = 2 ^ (l + v * t + 11 * t) * t ^ t := by
          rw [pow_add, pow_add]
          ring
  have h4 : blockLcm A a t ≤ 2 ^ (l + v * t + 11 * t) :=
    Nat.le_of_mul_le_mul_right h3 (pow_pos ht t)
  refine h4.trans (Nat.pow_le_pow_right (by norm_num) ?_)
  nlinarith

end BBP
