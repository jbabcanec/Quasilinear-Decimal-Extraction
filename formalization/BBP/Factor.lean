import BBP.Family
import Mathlib.Data.Nat.GCD.Basic
import Mathlib.Data.Int.GCD
import Mathlib.Data.Nat.Prime.Basic

/-!
# Prime-fraction data of a block: programs and values

This file contains the word-level programs of Section `sec:routing` of the
manuscript in a form adapted to the block reconstruction of this
development, and the proof that their output is valid prime-fraction data
(`ValidBlockData`).

For a block `μ_j = A + a j`, `j < t`:

1. the block sieve lists, for each `j`, the odd primes `p ≤ ℓ` dividing
   `μ_j`;
2. for each `j`, the residue `ρ_j = 16^(t-1-j) mod μ_j` is computed and
   the fraction `ρ_j/μ_j` is split, prime by prime, into fractions with
   prime-power denominators and a remaining fraction with denominator
   `M_j`, the part of `μ_j` free of the sieved primes (`peelC`);
3. the prime-power fractions are routed by prime and added over the
   largest power present (`smallOfC`).

The returned list consists of one fraction per prime, with denominator the
local maximum power, and the fractions with denominators `M_j > 1`.

Charged primitives added here: natural-number arithmetic, a modular
inverse at the cost of a fast extended gcd, and routing of records at the
cost of a sort. Their values are stated exactly; their charges are part of
the cost model. Every other program of the factorizer, including the block
sieve and the list of primes (`Sieve.lean`), is built from them.
-/

namespace BBP

open Cost

theorem size_mul_le (x y : ℕ) : (x * y).size ≤ x.size + y.size := by
  rw [Nat.size_le, pow_add]
  rcases Nat.eq_zero_or_pos x with rfl | hx
  · simp
  · rcases Nat.eq_zero_or_pos y with rfl | hy
    · simp
    · exact Nat.mul_lt_mul'' (Nat.lt_size_self x) (Nat.lt_size_self y)

theorem size_le_of_lt_pow {x e : ℕ} (h : x < 2 ^ e) : x.size ≤ e := Nat.size_le.mpr h

namespace Cost

/-! ### Natural-number primitives -/

def mulN (x y : ℕ) : Cost ℕ := ⟨x * y, mulCost (x.size + y.size + 2)⟩
def divN (x y : ℕ) : Cost ℕ := ⟨x / y, mulCost (x.size + y.size + 2)⟩
def modN (x y : ℕ) : Cost ℕ := ⟨x % y, mulCost (x.size + y.size + 2)⟩
def addN (x y : ℕ) : Cost ℕ := ⟨x + y, x.size + y.size + 2⟩

/-- Truncated subtraction, linear cost. -/
def subN (x y : ℕ) : Cost ℕ := ⟨x - y, x.size + y.size + 2⟩

/-- Strict comparison, linear cost. -/
def ltN (x y : ℕ) : Cost Bool := ⟨decide (x < y), x.size + y.size + 2⟩

@[simp] theorem val_mulN (x y : ℕ) : (mulN x y).val = x * y := rfl
@[simp] theorem val_divN (x y : ℕ) : (divN x y).val = x / y := rfl
@[simp] theorem val_modN (x y : ℕ) : (modN x y).val = x % y := rfl
@[simp] theorem val_addN (x y : ℕ) : (addN x y).val = x + y := rfl
@[simp] theorem val_subN (x y : ℕ) : (subN x y).val = x - y := rfl
@[simp] theorem val_ltN (x y : ℕ) : (ltN x y).val = decide (x < y) := rfl
@[simp] theorem cost_mulN (x y : ℕ) : (mulN x y).cost = mulCost (x.size + y.size + 2) := rfl
@[simp] theorem cost_divN (x y : ℕ) : (divN x y).cost = mulCost (x.size + y.size + 2) := rfl
@[simp] theorem cost_modN (x y : ℕ) : (modN x y).cost = mulCost (x.size + y.size + 2) := rfl
@[simp] theorem cost_addN (x y : ℕ) : (addN x y).cost = x.size + y.size + 2 := rfl
@[simp] theorem cost_subN (x y : ℕ) : (subN x y).cost = x.size + y.size + 2 := rfl
@[simp] theorem cost_ltN (x y : ℕ) : (ltN x y).cost = x.size + y.size + 2 := rfl

/-- The least nonnegative Bezout coefficient of `x` modulo `m`. -/
def natInv (x m : ℕ) : ℕ := (Nat.gcdA x m % (m : ℤ)).toNat

theorem natInv_spec (x m : ℕ) (h : Nat.Coprime x m) (hm : 0 < m) :
    (x * natInv x m) % m = 1 % m ∧ natInv x m < m := by
  have hm' : (0 : ℤ) < m := by exact_mod_cast hm
  have hnn : 0 ≤ Nat.gcdA x m % (m : ℤ) := Int.emod_nonneg _ hm'.ne'
  have hlt : Nat.gcdA x m % (m : ℤ) < m := Int.emod_lt_of_pos _ hm'
  have hcast : ((natInv x m : ℕ) : ℤ) = Nat.gcdA x m % (m : ℤ) := Int.toNat_of_nonneg hnn
  have hbez := Nat.gcd_eq_gcd_ab x m
  rw [h] at hbez
  constructor
  · have h1 : ((x * natInv x m : ℕ) : ℤ) % m = (1 : ℤ) % m := by
      push_cast
      rw [hcast, Int.mul_emod, Int.emod_emod_of_dvd _ (dvd_refl _), ← Int.mul_emod]
      have h2 : (x : ℤ) * Nat.gcdA x m = 1 - m * Nat.gcdB x m := by
        push_cast at hbez
        linarith
      rw [h2, Int.sub_mul_emod_self_left]
    have h3 : (((x * natInv x m) % m : ℕ) : ℤ) = ((1 % m : ℕ) : ℤ) := by
      push_cast
      exact h1
    exact_mod_cast h3
  · have h4 : ((natInv x m : ℕ) : ℤ) < m := by rw [hcast]; exact hlt
    exact_mod_cast h4

theorem natInv_lt (x m : ℕ) (hm : 0 < m) : natInv x m < m := by
  have hm' : (0 : ℤ) < m := by exact_mod_cast hm
  have hnn : 0 ≤ Nat.gcdA x m % (m : ℤ) := Int.emod_nonneg _ hm'.ne'
  have hlt : Nat.gcdA x m % (m : ℤ) < m := Int.emod_lt_of_pos _ hm'
  have hcast : ((natInv x m : ℕ) : ℤ) = Nat.gcdA x m % (m : ℤ) := Int.toNat_of_nonneg hnn
  have h4 : ((natInv x m : ℕ) : ℤ) < m := by rw [hcast]; exact hlt
  exact_mod_cast h4

/-- Modular inverse, charged as a fast extended gcd. -/
def invModN (x m : ℕ) : Cost ℕ :=
  ⟨natInv x m, mulCost (x.size + m.size + 2) * (x.size + m.size + 2).size⟩

@[simp] theorem val_invModN (x m : ℕ) : (invModN x m).val = natInv x m := rfl
@[simp] theorem cost_invModN (x m : ℕ) :
    (invModN x m).cost = mulCost (x.size + m.size + 2) * (x.size + m.size + 2).size := rfl

/-- Route records to their keys: for each key `k < n`, the values carrying
that key, in their original order. `width` gives the bit length of a value.
The charge is that of a merge sort of the records, followed by one pass
that writes the `n` groups: the total bit length of the records, plus `n`,
times the bit length of the number of records and groups. -/
def routeC {α : Type} (n : ℕ) (width : α → ℕ) (recs : List (ℕ × α)) : Cost (List (List α)) :=
  ⟨(List.range n).map fun k => (recs.filter fun r => r.1 = k).map Prod.snd,
    ((recs.map fun r => r.1.size + width r.2 + 2).sum + n) * (recs.length + n).size⟩

@[simp] theorem val_routeC {α : Type} (n : ℕ) (width : α → ℕ) (recs : List (ℕ × α)) :
    (routeC n width recs).val =
      (List.range n).map fun k => (recs.filter fun r => r.1 = k).map Prod.snd := rfl

theorem cost_routeC {α : Type} (n : ℕ) (width : α → ℕ) (recs : List (ℕ × α)) :
    (routeC n width recs).cost =
      ((recs.map fun r => r.1.size + width r.2 + 2).sum + n) * (recs.length + n).size := rfl

/-- Routing records of at most `sz` bits each. -/
theorem cost_routeC_le {α : Type} (n : ℕ) (width : α → ℕ) (recs : List (ℕ × α)) (sz : ℕ)
    (h : ∀ r ∈ recs, r.1.size + width r.2 + 2 ≤ sz) :
    (routeC n width recs).cost ≤ (recs.length * sz + n) * (recs.length + n).size := by
  have hsum : (recs.map fun r => r.1.size + width r.2 + 2).sum ≤ recs.length * sz := by
    induction recs with
    | nil => simp
    | cons r rs ih =>
      have h1 := h r (by simp)
      have h2 := ih fun x hx => h x (by simp [hx])
      simp only [List.map_cons, List.sum_cons, List.length_cons]
      have e : (rs.length + 1) * sz = rs.length * sz + sz := by ring
      omega
  rw [cost_routeC]
  exact Nat.mul_le_mul_right _ (Nat.add_le_add_right hsum n)

/-- Number of incidences of a block sieve: the pairs `(j, p)` with `j < t`,
`p` a listed prime, and `p ∣ A + a j`. -/
def incidences (ctx : List ℕ) (A a t : ℕ) : ℕ :=
  ((List.range t).map fun j => (ctx.filter fun p => p ∣ A + a * j).length).sum

end Cost

/-! ### Modular powering -/

def powModFuelC (b m : ℕ) : ℕ → ℕ → Cost ℕ
  | 0, _ => pure (1 % m)
  | fuel + 1, e =>
    if e = 0 then pure (1 % m) else do
      let h ← powModFuelC b m fuel (e / 2)
      let s0 ← mulN h h
      let s ← modN s0 m
      if e % 2 = 1 then do
        let x ← mulN s b
        modN x m
      else pure s

/-- `b^e mod m` by repeated squaring. -/
def powModC (b m e : ℕ) : Cost ℕ := powModFuelC b m e e

theorem powModFuelC_val (b m : ℕ) :
    ∀ fuel e : ℕ, e ≤ fuel → (powModFuelC b m fuel e).val = b ^ e % m := by
  intro fuel
  induction fuel with
  | zero =>
    intro e he
    have h0 : e = 0 := Nat.le_zero.mp he
    subst h0
    simp [powModFuelC]
  | succ fuel ih =>
    intro e he
    by_cases h0 : e = 0
    · subst h0
      simp [powModFuelC]
    · have hhalf : e / 2 ≤ fuel := by omega
      by_cases hodd : e % 2 = 1
      · simp only [powModFuelC, if_neg h0, val_bind, if_pos hodd, val_mulN, val_modN,
          ih _ hhalf]
        have he2 : e = e / 2 + e / 2 + 1 := by omega
        conv_rhs => rw [he2]
        rw [pow_succ, pow_add, Nat.mul_mod, Nat.mul_mod (b ^ (e / 2) * b ^ (e / 2)) b m,
          Nat.mul_mod (b ^ (e / 2)) (b ^ (e / 2)) m]
        simp
      · simp only [powModFuelC, if_neg h0, val_bind, if_neg hodd, val_mulN, val_modN,
          val_pure, ih _ hhalf]
        have he2 : e = e / 2 + e / 2 := by omega
        conv_rhs => rw [he2]
        rw [pow_add]
        exact (Nat.mul_mod _ _ _).symm

@[simp] theorem powModC_val (b m e : ℕ) : (powModC b m e).val = b ^ e % m :=
  powModFuelC_val b m e e (le_refl e)

/-! ### Removing a prime from a denominator -/

/-- Divide `μ` by `p` while possible. Returns `(p^v, μ / p^v)`. -/
def stripFuelC (p : ℕ) : ℕ → ℕ → Cost (ℕ × ℕ)
  | 0, μ => pure (1, μ)
  | fuel + 1, μ => do
    let r ← modN μ p
    if r = 0 then do
      let μ1 ← divN μ p
      let res ← stripFuelC p fuel μ1
      let q ← mulN p res.1
      pure (q, res.2)
    else pure (1, μ)

theorem stripFuelC_spec (p : ℕ) (hp : 2 ≤ p) :
    ∀ fuel μ : ℕ, 1 ≤ μ → μ < 2 ^ fuel →
      (stripFuelC p fuel μ).val.1 * (stripFuelC p fuel μ).val.2 = μ ∧
      ¬ p ∣ (stripFuelC p fuel μ).val.2 ∧
      (∃ v : ℕ, (stripFuelC p fuel μ).val.1 = p ^ v) ∧
      1 ≤ (stripFuelC p fuel μ).val.2 ∧
      (p ∣ μ → p ∣ (stripFuelC p fuel μ).val.1) := by
  intro fuel
  induction fuel with
  | zero =>
    intro μ h1 h2
    simp only [pow_zero] at h2
    omega
  | succ fuel ih =>
    intro μ h1 h2
    by_cases hr : μ % p = 0
    · have hdvd : p ∣ μ := Nat.dvd_of_mod_eq_zero hr
      have hple : p ≤ μ := Nat.le_of_dvd h1 hdvd
      have hμ1 : 1 ≤ μ / p := Nat.div_pos hple (by omega)
      have hμ1lt : μ / p < 2 ^ fuel := by
        have h3 : μ / p ≤ μ / 2 := Nat.div_le_div_left hp (by norm_num)
        have h4 : μ / 2 < 2 ^ fuel := by
          rw [Nat.div_lt_iff_lt_mul (by norm_num)]
          rw [pow_succ] at h2
          exact h2
        omega
      obtain ⟨i1, i2, ⟨v, i3⟩, i4, _⟩ := ih (μ / p) hμ1 hμ1lt
      have hval : (stripFuelC p (fuel + 1) μ).val =
          (p * (stripFuelC p fuel (μ / p)).val.1, (stripFuelC p fuel (μ / p)).val.2) := by
        simp only [stripFuelC, val_bind, val_modN, hr, if_true, val_divN, val_mulN, val_pure]
      rw [hval]
      refine ⟨?_, i2, ⟨v + 1, ?_⟩, i4, fun _ => dvd_mul_right p _⟩
      · show p * (stripFuelC p fuel (μ / p)).val.1 * (stripFuelC p fuel (μ / p)).val.2 = μ
        rw [Nat.mul_assoc, i1]
        exact Nat.mul_div_cancel' hdvd
      · show p * (stripFuelC p fuel (μ / p)).val.1 = p ^ (v + 1)
        rw [i3, pow_succ]
        ring
    · have hval : (stripFuelC p (fuel + 1) μ).val = (1, μ) := by
        simp only [stripFuelC, val_bind, val_modN, hr, if_false, val_pure]
      rw [hval]
      have hnd : ¬ p ∣ μ := fun hd => hr (Nat.mod_eq_zero_of_dvd hd)
      exact ⟨Nat.one_mul μ, hnd, ⟨0, (pow_zero p).symm⟩, h1, fun hd => absurd hd hnd⟩

/-! ### Splitting one fraction -/

/-- Two-factor partial fractions modulo the integers. -/
theorem bezout2 (q m ρ i1 i2 : ℕ) (hq : 0 < q) (hm : 0 < m) (hcop : Nat.Coprime q m)
    (h1 : (m * i1) % q = 1 % q) (h2 : (q * i2) % m = 1 % m) :
    ∃ z : ℤ, (ρ : ℚ) / ((q : ℚ) * m) - (((ρ * i1 % q : ℕ) : ℚ)) / q -
      (((ρ * i2 % m : ℕ) : ℚ)) / m = z := by
  have hq' : (q : ℤ) ∣ (m : ℤ) * i1 - 1 := by
    have h3 : ((m * i1 : ℕ) : ℤ) ≡ ((1 : ℕ) : ℤ) [ZMOD (q : ℤ)] :=
      (Int.natCast_modEq_iff).mpr h1
    have h4 := (Int.modEq_iff_dvd.mp h3.symm)
    push_cast at h4
    exact h4
  have hm' : (m : ℤ) ∣ (q : ℤ) * i2 - 1 := by
    have h3 : ((q * i2 : ℕ) : ℤ) ≡ ((1 : ℕ) : ℤ) [ZMOD (m : ℤ)] :=
      (Int.natCast_modEq_iff).mpr h2
    have h4 := (Int.modEq_iff_dvd.mp h3.symm)
    push_cast at h4
    exact h4
  obtain ⟨k1, hk1⟩ := hq'
  obtain ⟨k2, hk2⟩ := hm'
  have ha : ((ρ * i1 % q : ℕ) : ℤ) = (ρ : ℤ) * i1 - q * ((ρ * i1 / q : ℕ) : ℤ) := by
    have h3 := Nat.mod_add_div (ρ * i1) q
    have h4 : ((ρ * i1 % q + q * (ρ * i1 / q) : ℕ) : ℤ) = ((ρ * i1 : ℕ) : ℤ) := by
      rw [h3]
    push_cast at h4 ⊢
    linarith
  have hb : ((ρ * i2 % m : ℕ) : ℤ) = (ρ : ℤ) * i2 - m * ((ρ * i2 / m : ℕ) : ℤ) := by
    have h3 := Nat.mod_add_div (ρ * i2) m
    have h4 : ((ρ * i2 % m + m * (ρ * i2 / m) : ℕ) : ℤ) = ((ρ * i2 : ℕ) : ℤ) := by
      rw [h3]
    push_cast at h4 ⊢
    linarith
  -- the numerator
  have hNq : (q : ℤ) ∣ (ρ : ℤ) - ((ρ * i1 % q : ℕ) : ℤ) * m - ((ρ * i2 % m : ℕ) : ℤ) * q := by
    refine ⟨-(ρ : ℤ) * k1 + ((ρ * i1 / q : ℕ) : ℤ) * m - ((ρ * i2 % m : ℕ) : ℤ), ?_⟩
    rw [ha]
    linear_combination (-(ρ : ℤ)) * hk1
  have hNm : (m : ℤ) ∣ (ρ : ℤ) - ((ρ * i1 % q : ℕ) : ℤ) * m - ((ρ * i2 % m : ℕ) : ℤ) * q := by
    refine ⟨-(ρ : ℤ) * k2 + ((ρ * i2 / m : ℕ) : ℤ) * q - ((ρ * i1 % q : ℕ) : ℤ), ?_⟩
    rw [hb]
    linear_combination (-(ρ : ℤ)) * hk2
  have hco : IsCoprime (q : ℤ) (m : ℤ) := Nat.isCoprime_iff_coprime.mpr hcop
  obtain ⟨z, hz⟩ := hco.mul_dvd hNq hNm
  refine ⟨z, ?_⟩
  have hqq : (q : ℚ) ≠ 0 := by exact_mod_cast hq.ne'
  have hmq : (m : ℚ) ≠ 0 := by exact_mod_cast hm.ne'
  have hzq : (ρ : ℚ) - ((ρ * i1 % q : ℕ) : ℚ) * m - ((ρ * i2 % m : ℕ) : ℚ) * q =
      (q : ℚ) * m * z := by
    have h := congrArg (Int.cast : ℤ → ℚ) hz
    simpa only [Int.cast_sub, Int.cast_mul, Int.cast_natCast] using h
  field_simp
  linarith

/-- Split the fraction `ρ/μ` along a list of primes. Returns the remaining
fraction `(ρ', μ')` and one record `(p, (p^v, α))` per prime. -/
def peelC : List ℕ → ℕ → ℕ → Cost ((ℕ × ℕ) × List (ℕ × (ℕ × ℕ)))
  | [], ρ, μ => pure ((ρ, μ), [])
  | p :: ps, ρ, μ => do
    let st ← stripFuelC p μ.size μ
    let i1 ← invModN st.2 st.1
    let x1 ← mulN ρ i1
    let α ← modN x1 st.1
    let i2 ← invModN st.1 st.2
    let x2 ← mulN ρ i2
    let ρ' ← modN x2 st.2
    let rest ← peelC ps ρ' st.2
    pure (rest.1, (p, (st.1, α)) :: rest.2)

/-- Sum of the fractions `α/q` of a list of records. -/
def recSum (recs : List (ℕ × (ℕ × ℕ))) : ℚ :=
  (recs.map fun r => (r.2.2 : ℚ) / r.2.1).sum

theorem peelC_spec : ∀ (ps : List ℕ) (ρ μ : ℕ), 1 ≤ μ → ρ < μ → ps.Nodup →
    (∀ p ∈ ps, p.Prime ∧ p ∣ μ) →
    (1 ≤ (peelC ps ρ μ).val.1.2 ∧ (peelC ps ρ μ).val.1.2 ∣ μ ∧
      (peelC ps ρ μ).val.1.1 < (peelC ps ρ μ).val.1.2 ∧
      ∀ p ∈ ps, ¬ p ∣ (peelC ps ρ μ).val.1.2) ∧
    ((peelC ps ρ μ).val.2.map Prod.fst = ps) ∧
    (∀ r ∈ (peelC ps ρ μ).val.2, r.1.Prime ∧ (∃ v : ℕ, 1 ≤ v ∧ r.2.1 = r.1 ^ v) ∧
      r.2.1 ∣ μ ∧ r.2.2 < r.2.1) ∧
    ∃ z : ℤ, (ρ : ℚ) / μ - recSum (peelC ps ρ μ).val.2 -
      ((peelC ps ρ μ).val.1.1 : ℚ) / (peelC ps ρ μ).val.1.2 = z := by
  intro ps
  induction ps with
  | nil =>
    intro ρ μ hμ hρ _ _
    refine ⟨⟨hμ, dvd_refl μ, hρ, by simp⟩, rfl, by simp [peelC], 0, ?_⟩
    simp [peelC, recSum]
  | cons p ps ih =>
    intro ρ μ hμ hρ hnd hps
    obtain ⟨hpp, hpd⟩ := hps p (by simp)
    obtain ⟨s1, s2, ⟨v, s3⟩, s4, s5⟩ :=
      stripFuelC_spec p hpp.two_le μ.size μ hμ (Nat.lt_size_self μ)
    obtain ⟨q, hq⟩ : ∃ q, q = (stripFuelC p μ.size μ).val.1 := ⟨_, rfl⟩
    obtain ⟨μ', hμ'⟩ : ∃ μ', μ' = (stripFuelC p μ.size μ).val.2 := ⟨_, rfl⟩
    rw [← hq] at s1 s3 s5
    rw [← hμ'] at s1 s2 s4
    have hv1 : 1 ≤ v := by
      by_contra hc
      have hv0 : v = 0 := by omega
      rw [hv0, pow_zero] at s3
      have := s5 hpd
      rw [s3] at this
      exact hpp.one_lt.ne' (Nat.dvd_one.mp this)
    have hqpos : 0 < q := by
      rw [s3]
      exact pow_pos hpp.pos v
    have hq2 : 2 ≤ q := by
      rw [s3]
      calc 2 ≤ p := hpp.two_le
        _ = p ^ 1 := (pow_one p).symm
        _ ≤ p ^ v := Nat.pow_le_pow_right hpp.pos hv1
    have hcop : Nat.Coprime q μ' := by
      rw [s3]
      exact Nat.Coprime.pow_left v ((Nat.Prime.coprime_iff_not_dvd hpp).mpr s2)
    obtain ⟨n1, n1lt⟩ := natInv_spec μ' q hcop.symm hqpos
    obtain ⟨n2, _⟩ := natInv_spec q μ' hcop s4
    obtain ⟨α, hα⟩ : ∃ α, α = ρ * natInv μ' q % q := ⟨_, rfl⟩
    obtain ⟨ρ', hρ'⟩ : ∃ ρ', ρ' = ρ * natInv q μ' % μ' := ⟨_, rfl⟩
    have hαlt : α < q := by
      rw [hα]
      exact Nat.mod_lt _ hqpos
    have hρ'lt : ρ' < μ' := by
      rw [hρ']
      exact Nat.mod_lt _ s4
    have hval : (peelC (p :: ps) ρ μ).val =
        ((peelC ps ρ' μ').val.1, (p, (q, α)) :: (peelC ps ρ' μ').val.2) := by
      rw [hρ', hα, hq, hμ']
      simp only [peelC, val_bind, val_invModN, val_mulN, val_modN, val_pure]
    have hnd' : ps.Nodup := (List.nodup_cons.mp hnd).2
    have hpnot : p ∉ ps := (List.nodup_cons.mp hnd).1
    have hps' : ∀ p' ∈ ps, p'.Prime ∧ p' ∣ μ' := by
      intro p' hp'
      obtain ⟨hp'p, hp'd⟩ := hps p' (by simp [hp'])
      refine ⟨hp'p, ?_⟩
      have hne : p' ≠ p := fun h => hpnot (h ▸ hp')
      have hco : Nat.Coprime p' q := by
        rw [s3]
        exact Nat.Coprime.pow_right v ((Nat.coprime_primes hp'p hpp).mpr hne)
      rw [← s1] at hp'd
      exact hco.dvd_of_dvd_mul_left hp'd
    obtain ⟨⟨c1, c2, c3, c4⟩, c5, c6, z', hz'⟩ := ih ρ' μ' s4 hρ'lt hnd' hps'
    obtain ⟨z0, hz0⟩ := bezout2 q μ' ρ (natInv μ' q) (natInv q μ') hqpos s4 hcop n1 n2
    rw [← hα, ← hρ'] at hz0
    have hμ'dvd : μ' ∣ μ := ⟨q, by rw [← s1]; ring⟩
    rw [hval]
    refine ⟨⟨c1, c2.trans hμ'dvd, c3, ?_⟩, ?_, ?_, z0 + z', ?_⟩
    · intro p' hp'
      rcases List.mem_cons.mp hp' with rfl | hp'
      · exact fun hd => s2 (hd.trans c2)
      · exact c4 p' hp'
    · simp only [List.map_cons, c5]
    · intro r hr
      rcases List.mem_cons.mp hr with rfl | hr
      · exact ⟨hpp, ⟨v, hv1, s3⟩, ⟨μ', s1.symm⟩, hαlt⟩
      · obtain ⟨r1, r2, r3, r4⟩ := c6 r hr
        exact ⟨r1, r2, r3.trans hμ'dvd, r4⟩
    · have hμcast : (μ : ℚ) = (q : ℚ) * μ' := by exact_mod_cast s1.symm
      simp only [recSum, List.map_cons, List.sum_cons] at hz' ⊢
      rw [hμcast]
      push_cast
      linarith

end BBP
