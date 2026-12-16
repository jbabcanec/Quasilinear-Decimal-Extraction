import BBP.FactorValid
import Mathlib.Data.Int.CardIntervalMod
import Mathlib.Data.Nat.Count
import Mathlib.Algebra.Order.BigOperators.Group.List
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-!
# The number of prime incidences in a block

`incidences_le` bounds the number of pairs `(j, p)` with `j < t`, `p` an
odd prime at most `ℓ`, and `p ∣ A + a j`:

`incidences ≤ u t + 2^u + t K`, whenever `u K ≥ size (A + a t)`.

Primes below `2^u` are counted prime by prime: a prime `p` divides at most
`t/p + 1` terms, and `∑_{d < 2^u} ⌊t/d⌋ ≤ u t` by dyadic blocks. Primes
from `2^u` on are counted term by term: their product divides the term, so
there are fewer than `size μ / u` of them. No estimate on the distribution
of primes is used. The manuscript uses the sharper Mertens-type count
`O(t log L)`; the cruder count suffices for the exponent `5/2`.
-/

namespace BBP

open Cost

/-! ### Double counting over lists -/

theorem countP_eq_sum_ite {α : Type} (p : α → Bool) (l : List α) :
    l.countP p = (l.map fun x => if p x then 1 else 0).sum := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    rw [List.countP_cons, ih, List.map_cons, List.sum_cons]
    omega

theorem sum_map_add_nat {α : Type} (f g : α → ℕ) (l : List α) :
    (l.map fun x => f x + g x).sum = (l.map f).sum + (l.map g).sum := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    simp only [List.map_cons, List.sum_cons, ih]
    omega

theorem sum_countP_comm {α β : Type} (l₁ : List α) (l₂ : List β) (Q : α → β → Bool) :
    (l₁.map fun x => l₂.countP (Q x)).sum =
      (l₂.map fun y => l₁.countP fun x => Q x y).sum := by
  induction l₁ with
  | nil => simp
  | cons x xs ih =>
    have h1 : (l₂.map fun y => (x :: xs).countP fun x' => Q x' y) =
        l₂.map fun y => (xs.countP fun x' => Q x' y) + (if Q x y then 1 else 0) := by
      apply List.map_congr_left
      intro y _
      rw [List.countP_cons]
    rw [List.map_cons, List.sum_cons, ih, h1, sum_map_add_nat, countP_eq_sum_ite]
    omega

theorem sum_map_le_sum_map {α : Type} (f g : α → ℕ) (l : List α)
    (h : ∀ x ∈ l, f x ≤ g x) : (l.map f).sum ≤ (l.map g).sum := by
  induction l with
  | nil => simp
  | cons x xs ih =>
    have h1 := h x (by simp)
    have h2 := ih fun y hy => h y (by simp [hy])
    simp only [List.map_cons, List.sum_cons]
    omega

theorem sum_range_map_nat (n : ℕ) (g : ℕ → ℕ) :
    ((List.range n).map g).sum = ∑ i ∈ Finset.range n, g i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [List.range_succ, List.map_append, List.sum_append, ih, Finset.sum_range_succ]
    simp

/-! ### One prime divides few terms -/

/-- A prime different from two divides at most `t/p + 1` of `t`
consecutive terms. -/
theorem countP_dvd_le (A a s t p : ℕ) (ha : a = 2 ^ s) (hp : p.Prime) (hp2 : p ≠ 2) :
    (List.range t).countP (fun j => decide (p ∣ A + a * j)) ≤ t / p + 1 := by
  by_cases hex : ∃ j₀, p ∣ A + a * j₀
  · obtain ⟨j₀, hj₀⟩ := hex
    have hco : Nat.gcd p a = 1 := by
      rw [ha]
      exact Nat.Coprime.pow_right s ((Nat.coprime_primes hp Nat.prime_two).mpr hp2)
    have hmono : (List.range t).countP (fun j => decide (p ∣ A + a * j)) ≤
        (List.range t).countP (fun j => decide (j ≡ j₀ [MOD p])) := by
      apply List.countP_mono_left
      intro j _ hj
      have hjd : p ∣ A + a * j := of_decide_eq_true hj
      apply decide_eq_true
      have h1 : A + a * j ≡ A + a * j₀ [MOD p] := by
        rw [Nat.ModEq, Nat.mod_eq_zero_of_dvd hjd, Nat.mod_eq_zero_of_dvd hj₀]
      exact Nat.ModEq.cancel_left_of_coprime hco (Nat.ModEq.add_left_cancel' A h1)
    have hcount := Nat.count_modEq_card (b := t) hp.pos j₀
    have hdef : Nat.count (fun j => j ≡ j₀ [MOD p]) t =
        (List.range t).countP (fun j => decide (j ≡ j₀ [MOD p])) := rfl
    rw [hdef] at hcount
    rw [hcount] at hmono
    have hle : (if j₀ % p < t % p then 1 else 0) ≤ 1 := by split_ifs <;> norm_num
    exact hmono.trans (Nat.add_le_add_left hle _)
  · have hzero : (List.range t).countP (fun j => decide (p ∣ A + a * j)) = 0 := by
      rw [List.countP_eq_zero]
      intro j _ hj
      exact hex ⟨j, of_decide_eq_true hj⟩
    rw [hzero]
    exact Nat.zero_le _

/-! ### A dyadic harmonic bound -/

theorem harmonic_dyadic (t u : ℕ) : ∑ d ∈ Finset.Ico 1 (2 ^ u), t / d ≤ u * t := by
  induction u with
  | zero => simp
  | succ u ih =>
    have h1 : 1 ≤ 2 ^ u := Nat.one_le_two_pow
    have h2 : 2 ^ u ≤ 2 ^ (u + 1) := Nat.pow_le_pow_right (by norm_num) (Nat.le_succ u)
    rw [← Finset.sum_Ico_consecutive _ h1 h2]
    have h3 : ∑ d ∈ Finset.Ico (2 ^ u) (2 ^ (u + 1)), t / d ≤
        ∑ _d ∈ Finset.Ico (2 ^ u) (2 ^ (u + 1)), t / 2 ^ u := by
      apply Finset.sum_le_sum
      intro d hd
      exact Nat.div_le_div_left (Finset.mem_Ico.mp hd).1 (by positivity)
    have h4 : ∑ _d ∈ Finset.Ico (2 ^ u) (2 ^ (u + 1)), t / 2 ^ u = 2 ^ u * (t / 2 ^ u) := by
      rw [Finset.sum_const, Nat.card_Ico, smul_eq_mul, pow_succ]
      congr 1
      omega
    have h5 : 2 ^ u * (t / 2 ^ u) ≤ t := Nat.mul_div_le t _
    have h6 : (u + 1) * t = u * t + t := by ring
    omega

/-! ### Few large primes divide one term -/

theorem pow_length_le_prod (n : ℕ) : ∀ l : List ℕ, (∀ x ∈ l, n ≤ x) → n ^ l.length ≤ l.prod := by
  intro l
  induction l with
  | nil => intro _; simp
  | cons x xs ih =>
    intro h
    have h1 := h x (by simp)
    have h2 := ih fun y hy => h y (by simp [hy])
    rw [List.length_cons, pow_succ, List.prod_cons, Nat.mul_comm]
    exact Nat.mul_le_mul h1 h2

/-- Fewer than `size μ / u` listed primes from `2^u` on divide `μ`. -/
theorem large_primes_le (ctx : List ℕ) (hctx : ∀ p ∈ ctx, p.Prime) (hnd : ctx.Nodup)
    (u μ : ℕ) (hμ : 0 < μ) :
    u * (ctx.filter fun p => decide (2 ^ u ≤ p) && decide (p ∣ μ)).length < μ.size + 1 := by
  obtain ⟨S, hS⟩ : ∃ S, S = ctx.filter fun p => decide (2 ^ u ≤ p) && decide (p ∣ μ) :=
    ⟨_, rfl⟩
  rw [← hS]
  have hmem : ∀ p ∈ S, p ∈ ctx ∧ 2 ^ u ≤ p ∧ p ∣ μ := by
    intro p hp
    rw [hS, List.mem_filter, Bool.and_eq_true] at hp
    exact ⟨hp.1, of_decide_eq_true hp.2.1, of_decide_eq_true hp.2.2⟩
  have hSnd : S.Nodup := hS ▸ hnd.filter _
  have hpw : S.Pairwise Nat.Coprime := by
    have h1 : S.Pairwise (· ≠ ·) := hSnd
    rw [List.pairwise_iff_forall_sublist] at h1 ⊢
    intro p q hpq
    have hp : p ∈ S := hpq.subset (by simp)
    have hq : q ∈ S := hpq.subset (by simp)
    exact (Nat.coprime_primes (hctx p (hmem p hp).1) (hctx q (hmem q hq).1)).mpr (h1 hpq)
  have hprod : S.prod ∣ μ := prod_dvd_of_pairwise_coprime μ S hpw fun p hp => (hmem p hp).2.2
  have hpow : (2 ^ u) ^ S.length ≤ S.prod := pow_length_le_prod _ S fun p hp => (hmem p hp).2.1
  have hle : 2 ^ (u * S.length) ≤ μ := by
    rw [pow_mul]
    exact hpow.trans (Nat.le_of_dvd hμ hprod)
  have hlt : 2 ^ (u * S.length) < 2 ^ μ.size := lt_of_le_of_lt hle (Nat.lt_size_self μ)
  have := (Nat.pow_lt_pow_iff_right (by norm_num : 1 < 2)).mp hlt
  omega

/-! ### The incidence bound -/

set_option linter.unnecessarySeqFocus false in
theorem countP_split (l : List ℕ) (Y μ : ℕ) :
    l.countP (fun p => decide (p ∣ μ)) =
      l.countP (fun p => decide (p < Y) && decide (p ∣ μ)) +
      l.countP (fun p => decide (Y ≤ p) && decide (p ∣ μ)) := by
  induction l with
  | nil => rfl
  | cons p ps ih =>
    simp only [List.countP_cons, ih]
    by_cases h1 : p < Y
    · have h1' : ¬ Y ≤ p := Nat.not_le.mpr h1
      by_cases h2 : p ∣ μ <;> simp [h1, h1', h2] <;> omega
    · have h1' : Y ≤ p := Nat.le_of_not_lt h1
      by_cases h2 : p ∣ μ <;> simp [h1, h1', h2] <;> omega

set_option maxHeartbeats 1000000 in
/-- **Incidences of a block.** -/
theorem incidences_le (ℓ A a s t u K : ℕ) (hA : Odd A) (ha : a = 2 ^ s)
    (hK : (A + a * t).size + 1 ≤ u * (K + 1)) :
    incidences (oddPrimes ℓ) A a t ≤ u * t + 2 ^ u + t * K := by
  obtain ⟨ctx, hctxdef⟩ : ∃ ctx, ctx = oddPrimes ℓ := ⟨_, rfl⟩
  rw [← hctxdef]
  have hctx : ∀ p ∈ ctx, p.Prime ∧ p ≠ 2 := by
    intro p hp
    rw [hctxdef] at hp
    exact ((mem_oddPrimes ℓ p).mp hp).2
  have hnd : ctx.Nodup := by
    rw [hctxdef]
    exact List.Nodup.filter _ List.nodup_range
  -- split each count into primes below 2^u and the others
  have hsplit : ∀ j, (ctx.filter fun p => p ∣ A + a * j).length =
      ctx.countP (fun p => decide (p < 2 ^ u) && decide (p ∣ A + a * j)) +
      (ctx.filter fun p => decide (2 ^ u ≤ p) && decide (p ∣ A + a * j)).length := by
    intro j
    rw [← List.countP_eq_length_filter, ← List.countP_eq_length_filter]
    exact countP_split ctx (2 ^ u) (A + a * j)
  have hinc : incidences ctx A a t =
      ((List.range t).map fun j =>
        ctx.countP (fun p => decide (p < 2 ^ u) && decide (p ∣ A + a * j))).sum +
      ((List.range t).map fun j =>
        (ctx.filter fun p => decide (2 ^ u ≤ p) && decide (p ∣ A + a * j)).length).sum := by
    rw [incidences, ← sum_map_add_nat]
    exact congrArg List.sum (List.map_congr_left fun j _ => hsplit j)
  -- the large primes, term by term
  have hlarge : ((List.range t).map fun j =>
      (ctx.filter fun p => decide (2 ^ u ≤ p) && decide (p ∣ A + a * j)).length).sum ≤
      t * K := by
    have h1 : ((List.range t).map fun j =>
        (ctx.filter fun p => decide (2 ^ u ≤ p) && decide (p ∣ A + a * j)).length).sum ≤
        ((List.range t).map fun _ => K).sum := by
      apply sum_map_le_sum_map
      intro j hj
      rw [List.mem_range] at hj
      have hpos : 0 < A + a * j := by have := hA.pos; omega
      have hl := large_primes_le ctx (fun p hp => (hctx p hp).1) hnd u (A + a * j) hpos
      have hsize : (A + a * j).size ≤ (A + a * t).size :=
        Nat.size_le_size (by
          have : a * j ≤ a * t := Nat.mul_le_mul_left a hj.le
          omega)
      have h2 : u * (ctx.filter fun p =>
          decide (2 ^ u ≤ p) && decide (p ∣ A + a * j)).length < u * (K + 1) := by omega
      have h3 := Nat.lt_of_mul_lt_mul_left h2
      omega
    have h4 : ((List.range t).map fun _ => K).sum = t * K := by
      simp
    omega
  -- the small primes, prime by prime
  have hsmall : ((List.range t).map fun j =>
      ctx.countP (fun p => decide (p < 2 ^ u) && decide (p ∣ A + a * j))).sum ≤
      u * t + 2 ^ u := by
    rw [sum_countP_comm (List.range t) ctx
      (fun j p => decide (p < 2 ^ u) && decide (p ∣ A + a * j))]
    have h1 : (ctx.map fun p => (List.range t).countP
        fun j => decide (p < 2 ^ u) && decide (p ∣ A + a * j)).sum ≤
        (ctx.map fun p => if 1 ≤ p ∧ p < 2 ^ u then t / p + 1 else 0).sum := by
      apply sum_map_le_sum_map
      intro p hp
      obtain ⟨hpp, hp2⟩ := hctx p hp
      by_cases hlt : p < 2 ^ u
      · rw [if_pos ⟨hpp.one_lt.le, hlt⟩]
        have h2 : ((List.range t).countP
            fun j => decide (p < 2 ^ u) && decide (p ∣ A + a * j)) =
            (List.range t).countP (fun j => decide (p ∣ A + a * j)) := by
          apply List.countP_congr
          intro j _
          simp [hlt]
        rw [h2]
        exact countP_dvd_le A a s t p ha hpp hp2
      · rw [if_neg (fun h => hlt h.2)]
        have h2 : ((List.range t).countP
            fun j => decide (p < 2 ^ u) && decide (p ∣ A + a * j)) = 0 := by
          rw [List.countP_eq_zero]
          intro j _
          simp [hlt]
        omega
    have h2 : (ctx.map fun p => if 1 ≤ p ∧ p < 2 ^ u then t / p + 1 else 0).sum ≤
        ((List.range (ℓ + 1)).map fun p => if 1 ≤ p ∧ p < 2 ^ u then t / p + 1 else 0).sum := by
      rw [hctxdef, oddPrimes]
      exact List.Sublist.sum_le_sum (List.Sublist.map _ List.filter_sublist)
        (fun _ _ => Nat.zero_le _)
    have h3 : ((List.range (ℓ + 1)).map fun p =>
        if 1 ≤ p ∧ p < 2 ^ u then t / p + 1 else 0).sum ≤
        ∑ d ∈ Finset.Ico 1 (2 ^ u), (t / d + 1) := by
      rw [sum_range_map_nat, ← Finset.sum_filter]
      apply Finset.sum_le_sum_of_subset
      intro d hd
      rw [Finset.mem_filter] at hd
      exact Finset.mem_Ico.mpr hd.2
    have h4 : ∑ d ∈ Finset.Ico 1 (2 ^ u), (t / d + 1) ≤ u * t + 2 ^ u := by
      rw [Finset.sum_add_distrib, Finset.sum_const, Nat.card_Ico, smul_eq_mul, mul_one]
      have := harmonic_dyadic t u
      have h5 : 1 ≤ 2 ^ u := Nat.one_le_two_pow
      omega
    omega
  omega

end BBP
