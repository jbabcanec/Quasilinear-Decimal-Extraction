import BBP.Factor
import Mathlib.Data.ZMod.Basic

/-!
# The block sieve and the list of primes

Both are programs over the charged primitives of `Factor.lean`:
natural-number arithmetic, a modular inverse, and routing of records.

* `sieveBlockC ctx A a t` lists, for each index `j < t`, the primes of
  `ctx` dividing `A + a j`. For each prime `p` it computes the first index
  `j₀` with `p ∣ A + a j₀`, writes the records `(j₀ + k p, p)` below `t`,
  and routes all records by index.
* `primesUpToC x` lists the odd primes up to `x`. It writes one record for
  each product `d k ≤ x` with `d, k ≥ 2`, routes the records by value, and
  keeps the numbers from `3` on that received none.

This file proves their values. `SieveCost.lean` bounds their costs.
-/

namespace BBP

open Cost

/-! ### Records of one prime -/

/-- The records `(j, p)`, `(j + p, p)`, … with first component below `t`. -/
def emitC (p t : ℕ) : ℕ → ℕ → Cost (List (ℕ × ℕ))
  | 0, _ => pure []
  | fuel + 1, j => do
    let b ← ltN j t
    if b then do
      let j' ← addN j p
      let rest ← emitC p t fuel j'
      pure ((j, p) :: rest)
    else pure []

theorem emitC_val_of_lt (p t fuel j : ℕ) (h : j < t) :
    (emitC p t (fuel + 1) j).val = (j, p) :: (emitC p t fuel (j + p)).val := by
  simp [emitC, h]

theorem emitC_val_of_not_lt (p t fuel j : ℕ) (h : ¬ j < t) :
    (emitC p t (fuel + 1) j).val = [] := by
  simp [emitC, h]

theorem emitC_cost_of_lt (p t fuel j : ℕ) (h : j < t) :
    (emitC p t (fuel + 1) j).cost =
      j.size + t.size + 2 + (j.size + p.size + 2 + (emitC p t fuel (j + p)).cost) := by
  simp [emitC, h]

theorem emitC_cost_of_not_lt (p t fuel j : ℕ) (h : ¬ j < t) :
    (emitC p t (fuel + 1) j).cost = j.size + t.size + 2 := by
  simp [emitC, h]

/-- The records of one prime that carry a given index. -/
theorem emitC_filter (p t : ℕ) (hp : 0 < p) (x : ℕ) :
    ∀ fuel j : ℕ, t ≤ j + fuel * p →
      ((emitC p t fuel j).val.filter fun r => r.1 = x).map Prod.snd =
        if j ≤ x ∧ x < t ∧ p ∣ x - j then [p] else [] := by
  intro fuel
  induction fuel with
  | zero =>
    intro j hj
    have hjt : t ≤ j := by simpa using hj
    have hfalse : ¬ (j ≤ x ∧ x < t ∧ p ∣ x - j) := fun h => by omega
    rw [if_neg hfalse]
    rfl
  | succ fuel ih =>
    intro j hj
    by_cases hlt : j < t
    · have hfuel : t ≤ j + p + fuel * p := by
        have e : (fuel + 1) * p = fuel * p + p := by ring
        omega
      rw [emitC_val_of_lt p t fuel j hlt]
      have ih' := ih (j + p) hfuel
      by_cases hx : j = x
      · subst hx
        have hrest : ¬ (j + p ≤ j ∧ j < t ∧ p ∣ j - (j + p)) := fun h => by omega
        rw [List.filter_cons_of_pos (by simp), List.map_cons, ih', if_neg hrest,
          if_pos ⟨le_refl j, hlt, by simp⟩]
      · rw [List.filter_cons_of_neg (by simpa using hx), ih']
        have hiff : (j + p ≤ x ∧ x < t ∧ p ∣ x - (j + p)) ↔ (j ≤ x ∧ x < t ∧ p ∣ x - j) := by
          constructor
          · rintro ⟨h1, h2, c, hc⟩
            exact ⟨by omega, h2, c + 1, by rw [Nat.mul_add, Nat.mul_one]; omega⟩
          · rintro ⟨h1, h2, c, hc⟩
            have hc0 : c ≠ 0 := by
              rintro rfl
              rw [Nat.mul_zero] at hc
              omega
            obtain ⟨c', rfl⟩ := Nat.exists_eq_succ_of_ne_zero hc0
            rw [Nat.mul_succ] at hc
            exact ⟨by omega, h2, c', by omega⟩
        by_cases hc : j ≤ x ∧ x < t ∧ p ∣ x - j
        · rw [if_pos (hiff.mpr hc), if_pos hc]
        · rw [if_neg (fun h => hc (hiff.mp h)), if_neg hc]
    · rw [emitC_val_of_not_lt p t fuel j hlt]
      have hfalse : ¬ (j ≤ x ∧ x < t ∧ p ∣ x - j) := fun h => by omega
      rw [if_neg hfalse]
      rfl

theorem emitC_mem (p t : ℕ) :
    ∀ fuel j : ℕ, ∀ r ∈ (emitC p t fuel j).val, r.1 < t ∧ r.2 = p := by
  intro fuel
  induction fuel with
  | zero =>
    intro j r hr
    exact absurd hr (by simp [emitC])
  | succ fuel ih =>
    intro j r hr
    by_cases hlt : j < t
    · rw [emitC_val_of_lt p t fuel j hlt] at hr
      rcases List.mem_cons.mp hr with rfl | hr
      · exact ⟨hlt, rfl⟩
      · exact ih (j + p) r hr
    · rw [emitC_val_of_not_lt p t fuel j hlt] at hr
      exact absurd hr (by simp)

/-! ### The first index of a prime -/

/-- The least `j₀` with `p ∣ A + a j₀`, when `a` is invertible modulo `p`:
`j₀ = (-A) a⁻¹ mod p`. -/
def firstIndexC (A a p : ℕ) : Cost ℕ := do
  let r ← modN A p
  let a' ← modN a p
  let i ← invModN a' p
  let n ← subN p r
  let x ← mulN n i
  modN x p

theorem firstIndexC_val (A a p : ℕ) :
    (firstIndexC A a p).val = (p - A % p) * natInv (a % p) p % p := rfl

/-- Solving `A + a x ≡ 0` modulo `p` with an inverse `i` of `a`. -/
theorem firstIndex_iff (A a p i x : ℕ) (hp : 0 < p) (hi : (a % p * i) % p = 1 % p) :
    p ∣ A + a * x ↔ x % p = (p - A % p) * i % p := by
  have hai : (a : ZMod p) * (i : ZMod p) = 1 := by
    have h1 : (((a % p * i : ℕ)) : ZMod p) = ((1 : ℕ) : ZMod p) :=
      (ZMod.natCast_eq_natCast_iff' _ _ _).mpr hi
    rw [Nat.cast_mul, ZMod.natCast_mod, Nat.cast_one] at h1
    exact h1
  have hneg : (((p - A % p : ℕ)) : ZMod p) = -(A : ZMod p) := by
    rw [Nat.cast_sub (Nat.mod_lt _ hp).le, ZMod.natCast_self, zero_sub, ZMod.natCast_mod]
  have hmod : x % p = (p - A % p) * i % p ↔ (x : ZMod p) = -(A : ZMod p) * (i : ZMod p) := by
    rw [← ZMod.natCast_eq_natCast_iff', Nat.cast_mul, hneg]
  have hdvd : p ∣ A + a * x ↔ (A : ZMod p) + (a : ZMod p) * (x : ZMod p) = 0 := by
    rw [← ZMod.natCast_eq_zero_iff, Nat.cast_add, Nat.cast_mul]
  rw [hmod, hdvd]
  constructor
  · intro h
    linear_combination (i : ZMod p) * h - (x : ZMod p) * hai
  · intro h
    rw [h]
    linear_combination (-(A : ZMod p)) * hai

theorem mod_eq_iff_sub (p x j₀ : ℕ) (hj : j₀ < p) : (j₀ ≤ x ∧ p ∣ x - j₀) ↔ x % p = j₀ := by
  constructor
  · rintro ⟨h1, c, hc⟩
    have hx : x = j₀ + p * c := by omega
    rw [hx, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hj]
  · intro h
    have hdm := Nat.mod_add_div x p
    exact ⟨by omega, x / p, by omega⟩

/-- The records of one prime that carry the index `x < t`: the prime itself
if it divides the term, nothing otherwise. -/
theorem emitC_first_filter (A a s t p x : ℕ) (ha : a = 2 ^ s) (hp : p.Prime) (hp2 : p ≠ 2)
    (hx : x < t) :
    ((emitC p t t (firstIndexC A a p).val).val.filter fun r => r.1 = x).map Prod.snd =
      if p ∣ A + a * x then [p] else [] := by
  have hpos := hp.pos
  have hpa : Nat.Coprime p a := by
    rw [ha]
    exact Nat.Coprime.pow_right s ((Nat.coprime_primes hp Nat.prime_two).mpr hp2)
  have hco : Nat.Coprime (a % p) p := by
    rw [Nat.Coprime, ← Nat.gcd_rec]
    exact hpa
  obtain ⟨hinv, _⟩ := natInv_spec (a % p) p hco hpos
  have hiff := firstIndex_iff A a p (natInv (a % p) p) x hpos hinv
  rw [← firstIndexC_val] at hiff
  obtain ⟨j₀, hj₀⟩ : ∃ j₀, j₀ = (firstIndexC A a p).val := ⟨_, rfl⟩
  rw [← hj₀] at hiff ⊢
  have hj₀lt : j₀ < p := by
    rw [hj₀, firstIndexC_val]
    exact Nat.mod_lt _ hpos
  have hfuel : t ≤ j₀ + t * p := by
    have := Nat.le_mul_of_pos_right t hpos
    omega
  rw [emitC_filter p t hpos x t j₀ hfuel]
  have hcond : (j₀ ≤ x ∧ x < t ∧ p ∣ x - j₀) ↔ p ∣ A + a * x := by
    rw [hiff, ← mod_eq_iff_sub p x j₀ hj₀lt]
    constructor
    · rintro ⟨h1, _, h3⟩
      exact ⟨h1, h3⟩
    · rintro ⟨h1, h3⟩
      exact ⟨h1, hx, h3⟩
  by_cases hd : p ∣ A + a * x
  · rw [if_pos hd, if_pos (hcond.mpr hd)]
  · rw [if_neg hd, if_neg (fun h => hd (hcond.mp h))]

/-! ### All records of a block -/

/-- The incidence records `(j, p)` of a block, prime by prime. -/
def sieveRecsC (A a t : ℕ) : List ℕ → Cost (List (ℕ × ℕ))
  | [] => pure []
  | p :: ps => do
    let j₀ ← firstIndexC A a p
    let recs ← emitC p t t j₀
    let rest ← sieveRecsC A a t ps
    pure (recs ++ rest)

theorem sieveRecsC_cons_val (A a t p : ℕ) (ps : List ℕ) :
    (sieveRecsC A a t (p :: ps)).val =
      (emitC p t t (firstIndexC A a p).val).val ++ (sieveRecsC A a t ps).val := rfl

theorem sieveRecsC_cons_cost (A a t p : ℕ) (ps : List ℕ) :
    (sieveRecsC A a t (p :: ps)).cost =
      (firstIndexC A a p).cost + ((emitC p t t (firstIndexC A a p).val).cost +
        ((sieveRecsC A a t ps).cost + 0)) := rfl

theorem sieveRecsC_filter (A a s t x : ℕ) (ha : a = 2 ^ s) (hx : x < t) :
    ∀ ctx : List ℕ, (∀ p ∈ ctx, p.Prime ∧ p ≠ 2) →
      ((sieveRecsC A a t ctx).val.filter fun r => r.1 = x).map Prod.snd =
        ctx.filter fun p => p ∣ A + a * x := by
  intro ctx
  induction ctx with
  | nil =>
    intro _
    rfl
  | cons p ps ih =>
    intro h
    obtain ⟨hp, hp2⟩ := h p (by simp)
    have ih' := ih fun q hq => h q (by simp [hq])
    rw [sieveRecsC_cons_val, List.filter_append, List.map_append,
      emitC_first_filter A a s t p x ha hp hp2 hx, ih', List.filter_cons]
    by_cases hd : p ∣ A + a * x
    · simp [hd]
    · simp [hd]

theorem sieveRecsC_mem (A a t : ℕ) :
    ∀ ctx : List ℕ, ∀ r ∈ (sieveRecsC A a t ctx).val, r.1 < t ∧ r.2 ∈ ctx := by
  intro ctx
  induction ctx with
  | nil =>
    intro r hr
    exact absurd hr (by simp [sieveRecsC])
  | cons p ps ih =>
    intro r hr
    rw [sieveRecsC_cons_val] at hr
    rcases List.mem_append.mp hr with hr | hr
    · obtain ⟨h1, h2⟩ := emitC_mem p t t _ r hr
      exact ⟨h1, by rw [h2]; exact List.mem_cons_self⟩
    · obtain ⟨h1, h2⟩ := ih r hr
      exact ⟨h1, List.mem_cons_of_mem _ h2⟩

/-! ### The block sieve -/

/-- The block sieve: for each index `j < t`, the listed primes dividing
`A + a j`, in the order of the list. -/
def sieveBlockC (ctx : List ℕ) (A a t : ℕ) : Cost (List (List ℕ)) := do
  let recs ← sieveRecsC A a t ctx
  routeC t Nat.size recs

theorem sieveBlockC_val (ctx : List ℕ) (A a s t : ℕ) (ha : a = 2 ^ s)
    (hctx : ∀ p ∈ ctx, p.Prime ∧ p ≠ 2) :
    (sieveBlockC ctx A a t).val =
      (List.range t).map fun j => ctx.filter fun p => p ∣ A + a * j := by
  simp only [sieveBlockC, val_bind, val_routeC]
  apply List.map_congr_left
  intro j hj
  exact sieveRecsC_filter A a s t j ha (List.mem_range.mp hj) ctx hctx

/-! ### The list of primes -/

/-- The products `d k` with `2 ≤ k ≤ x / d`, as records without a value. -/
def multiplesC (x d : ℕ) : Cost (List (ℕ × Unit)) :=
  if d < 2 then pure [] else do
    let q ← divN x d
    mapC (fun k => do
      let m ← mulN d k
      pure (m, ())) (List.range' 2 (q - 1))

theorem multiplesC_val (x d : ℕ) :
    (multiplesC x d).val =
      if d < 2 then [] else (List.range' 2 (x / d - 1)).map fun k => (d * k, ()) := by
  unfold multiplesC
  split_ifs with h
  · rfl
  · simp

/-- A number carries a record exactly when it is a product `d k ≤ x` with
both factors at least two. -/
theorem mem_composites (x m : ℕ) :
    (∃ r ∈ ((List.range (x + 1)).map fun d => (multiplesC x d).val).flatten, r.1 = m) ↔
      ∃ d k, 2 ≤ d ∧ d ≤ x ∧ 2 ≤ k ∧ k ≤ x / d ∧ d * k = m := by
  constructor
  · rintro ⟨r, hr, rfl⟩
    obtain ⟨l, hl, hrl⟩ := List.mem_flatten.mp hr
    obtain ⟨d, hd, rfl⟩ := List.mem_map.mp hl
    rw [List.mem_range] at hd
    rw [multiplesC_val] at hrl
    by_cases h2 : d < 2
    · rw [if_pos h2] at hrl
      exact absurd hrl (by simp)
    · rw [if_neg h2] at hrl
      obtain ⟨k, hk, rfl⟩ := List.mem_map.mp hrl
      rw [List.mem_range'_1] at hk
      exact ⟨d, k, by omega, by omega, hk.1, by omega, rfl⟩
  · rintro ⟨d, k, h2d, hdx, h2k, hkq, rfl⟩
    refine ⟨(d * k, ()), List.mem_flatten.mpr ⟨(multiplesC x d).val,
      List.mem_map.mpr ⟨d, List.mem_range.mpr (by omega), rfl⟩, ?_⟩, rfl⟩
    rw [multiplesC_val, if_neg (by omega)]
    exact List.mem_map.mpr ⟨k, List.mem_range'_1.mpr ⟨h2k, by omega⟩, rfl⟩

/-- A number from `3` to `x` carries no record exactly when it is prime. -/
theorem no_record_iff (x m : ℕ) (h3 : 3 ≤ m) (hm : m ≤ x) :
    (∀ r ∈ ((List.range (x + 1)).map fun d => (multiplesC x d).val).flatten, r.1 ≠ m) ↔
      m.Prime := by
  constructor
  · intro h
    by_contra hnp
    obtain ⟨d, ⟨k, hk⟩, h2d, hdm⟩ := (Nat.not_prime_iff_exists_dvd_lt (by omega)).mp hnp
    have hk2 : 2 ≤ k := by
      by_contra hk2
      have hk1 : k ≤ 1 := by omega
      have : d * k ≤ d * 1 := Nat.mul_le_mul_left d hk1
      omega
    have hkq : k ≤ x / d := by
      rw [Nat.le_div_iff_mul_le (by omega)]
      have : k * d = m := by rw [Nat.mul_comm]; exact hk.symm
      omega
    obtain ⟨r, hr, hrm⟩ := (mem_composites x m).mpr ⟨d, k, h2d, by omega, hk2, hkq, hk.symm⟩
    exact h r hr hrm
  · intro hprime r hr hrm
    obtain ⟨d, k, h2d, _, h2k, _, hdk⟩ := (mem_composites x m).mp ⟨r, hr, hrm⟩
    have hlt : d < m := by
      have : d * 2 ≤ d * k := Nat.mul_le_mul_left d h2k
      omega
    exact (Nat.not_prime_iff_exists_dvd_lt (by omega)).mpr
      ⟨d, ⟨k, hdk.symm⟩, h2d, hlt⟩ hprime

theorem getD_map_range {β : Type} (f : ℕ → β) (n m : ℕ) (hm : m < n) (d : β) :
    ((List.range n).map f).getD m d = f m := by
  simp [List.getD_eq_getElem?_getD, hm]

/-- The odd primes up to `x`, in increasing order. -/
def primesUpToC (x : ℕ) : Cost (List ℕ) := do
  let ls ← mapC (multiplesC x) (List.range (x + 1))
  let buckets ← routeC (x + 1) (fun _ => 0) ls.flatten
  let _ ← tick ((x + 1) * (x.size + 2))
  pure ((List.range (x + 1)).filter fun m => decide (3 ≤ m) && (buckets.getD m []).isEmpty)

theorem primesUpToC_val (x : ℕ) :
    (primesUpToC x).val = (List.range (x + 1)).filter fun m => m.Prime ∧ m ≠ 2 := by
  simp only [primesUpToC, val_bind, val_pure, val_routeC, val_mapC]
  apply List.filter_congr
  intro m hm
  rw [List.mem_range] at hm
  rw [getD_map_range _ _ _ hm, Bool.eq_iff_iff]
  simp only [Bool.and_eq_true, decide_eq_true_eq, List.isEmpty_iff, List.map_eq_nil_iff,
    List.filter_eq_nil_iff]
  constructor
  · rintro ⟨h3, hno⟩
    refine ⟨(no_record_iff x m h3 (by omega)).mp fun r hr hrm => hno r hr hrm, by omega⟩
  · rintro ⟨hp, hne⟩
    have h3 : 3 ≤ m := by
      have := hp.two_le
      omega
    exact ⟨h3, fun r hr hrm => (no_record_iff x m h3 (by omega)).mpr hp r hr hrm⟩

end BBP
