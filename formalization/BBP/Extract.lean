import BBP.Family
import BBP.BBPIdentity
import BBP.Pipeline

/-!
# The certified extractor

`passC fz N w G` runs one pass with guard parameter `G`:

1. the four denominator families of the BBP sum up to the integer cutoff
   are assembled as rationals (`familyC`), correct up to integer multiples
   of `2^m`, where `m = 4K + 1 - n` is the largest negative binary exponent;
2. they are combined into one rational `num/den`;
3. `U = (5^n num) mod (den 2^m)` and `Q = den 2^m` give the fractional part
   `U/Q` of the shifted finite sum;
4. the integer stopping test of the manuscript decides whether the window
   `⌊10^w U / Q⌋` is certified.

`extract` doubles `G` until a pass is certified. `extract_correct` proves
that it returns `⌊10^w frac(10^(N-1) π)⌋` for every `N ≥ 1`, with no
hypothesis on `π`. `first_pass_certified` shows that the first pass already
succeeds once an exponent-eight rational-approximation bound for `π` holds
at `10^(N-1+w)`; that bound is the only place where a published result on
`π` is assumed.
-/

namespace BBP

open Cost Series

/-! ### Parameters -/

/-- Bit length of the position. -/
def Lpar (N : ℕ) : ℕ := Nat.size N

/-- The balance parameter `u`, with `(u - 1)^2 ≤ L < u^2`. -/
def upar (N : ℕ) : ℕ := Nat.sqrt (Lpar N) + 1

/-- The block length `⌊N / 2^u⌋ + 1`. -/
def ellpar (N : ℕ) : ℕ := N / 2 ^ upar N + 1

/-- Bits gained per term of the transformed series in the first attempt. -/
def vpar (N : ℕ) : ℕ := max 1 (upar N / 2)

theorem ellpar_pos (N : ℕ) : 0 < ellpar N := Nat.succ_pos _

/-- The cutoff index of a pass. -/
def Kof (N G : ℕ) : ℕ := cutoff (N - 1) G

/-- The largest negative binary exponent of a pass. -/
def mof (N G : ℕ) : ℕ := 4 * Kof N G + 1 - (N - 1)

theorem le_Kof (N G : ℕ) : N - 1 + 2 ≤ Kof N G := by
  simp only [Kof, cutoff]
  omega

/-! ### Binary powering -/

def powFuelC (b : ℤ) : ℕ → ℕ → Cost ℤ
  | 0, _ => pure 1
  | fuel + 1, n =>
    if n = 0 then pure 1 else do
      let h ← powFuelC b fuel (n / 2)
      let s ← mulC h h
      if n % 2 = 1 then mulC s b else pure s

/-- `b^n` by repeated squaring. -/
def powC (b : ℤ) (n : ℕ) : Cost ℤ := powFuelC b n n

theorem powFuelC_val (b : ℤ) : ∀ fuel n : ℕ, n ≤ fuel → (powFuelC b fuel n).val = b ^ n := by
  intro fuel
  induction fuel with
  | zero =>
    intro n hn
    have h0 : n = 0 := Nat.le_zero.mp hn
    subst h0
    simp [powFuelC]
  | succ fuel ih =>
    intro n hn
    by_cases h0 : n = 0
    · subst h0
      simp [powFuelC]
    · have hhalf : n / 2 ≤ fuel := by omega
      by_cases hodd : n % 2 = 1
      · simp only [powFuelC, if_neg h0, val_bind, if_pos hodd, val_mulC, ih _ hhalf]
        have hn2 : n = n / 2 + n / 2 + 1 := by omega
        conv_rhs => rw [hn2]
        rw [pow_succ, pow_add]
      · simp only [powFuelC, if_neg h0, val_bind, if_neg hodd, val_mulC, val_pure, ih _ hhalf]
        have hn2 : n = n / 2 + n / 2 := by omega
        conv_rhs => rw [hn2]
        rw [pow_add]

@[simp] theorem powC_val (b : ℤ) (n : ℕ) : (powC b n).val = b ^ n :=
  powFuelC_val b n n (le_refl n)

/-! ### Combining the four families -/

/-- `8 f₁ - f₂ - 2 f₃ - f₄` as one fraction. -/
def combineC (f1 f2 f3 f4 : ℤ × ℤ) : Cost (ℤ × ℤ) := do
  let a1 ← mulC f1.1 f2.2
  let a2 ← shlC a1 3
  let a3 ← mulC f2.1 f1.2
  let n12 ← subC a2 a3
  let d12 ← mulC f1.2 f2.2
  let b1 ← mulC f3.1 f4.2
  let b2 ← shlC b1 1
  let b3 ← mulC f4.1 f3.2
  let n34 ← addC b2 b3
  let d34 ← mulC f3.2 f4.2
  let c1 ← mulC n12 d34
  let c2 ← mulC n34 d12
  let num ← subC c1 c2
  let den ← mulC d12 d34
  pure (num, den)

theorem combineC_val (f1 f2 f3 f4 : ℤ × ℤ) :
    (combineC f1 f2 f3 f4).val =
      ((f1.1 * f2.2 * 2 ^ 3 - f2.1 * f1.2) * (f3.2 * f4.2) -
        (f3.1 * f4.2 * 2 ^ 1 + f4.1 * f3.2) * (f1.2 * f2.2),
        f1.2 * f2.2 * (f3.2 * f4.2)) := rfl

theorem combineC_spec (f1 f2 f3 f4 : ℤ × ℤ) (h1 : 0 < f1.2) (h2 : 0 < f2.2)
    (h3 : 0 < f3.2) (h4 : 0 < f4.2) :
    0 < (combineC f1 f2 f3 f4).val.2 ∧
    ((combineC f1 f2 f3 f4).val.1 : ℚ) / (combineC f1 f2 f3 f4).val.2 =
      8 * ((f1.1 : ℚ) / f1.2) - (f2.1 : ℚ) / f2.2 - 2 * ((f3.1 : ℚ) / f3.2) -
        (f4.1 : ℚ) / f4.2 := by
  rw [combineC_val]
  have q1 : (f1.2 : ℚ) ≠ 0 := by exact_mod_cast h1.ne'
  have q2 : (f2.2 : ℚ) ≠ 0 := by exact_mod_cast h2.ne'
  have q3 : (f3.2 : ℚ) ≠ 0 := by exact_mod_cast h3.ne'
  have q4 : (f4.2 : ℚ) ≠ 0 := by exact_mod_cast h4.ne'
  refine ⟨by positivity, ?_⟩
  push_cast
  field_simp
  ring

/-! ### The fractional part and the stopping test -/

def finishC (num den : ℤ) (n w G m : ℕ) : Cost (Option ℤ) := do
  let X ← powC 5 n
  let Q ← shlC den m
  let XN ← mulC X num
  let U ← modC XN Q
  let tw ← powC 10 w
  let tU ← mulC tw U
  let d ← divC tU Q
  let r ← modC tU Q
  let lhs ← mulC tw Q
  let tG ← pow2C G
  let r1 ← mulC tG r
  let qr ← subC Q r
  let r2 ← mulC tG qr
  let c1 ← ltC lhs r1
  let c2 ← ltC lhs r2
  pure (if c1 && c2 then some d else none)

theorem finishC_val (num den : ℤ) (n w G m : ℕ) :
    (finishC num den n w G m).val =
      if (decide (10 ^ w * (den * 2 ^ m) <
            2 ^ G * (10 ^ w * (5 ^ n * num % (den * 2 ^ m)) % (den * 2 ^ m))) &&
          decide (10 ^ w * (den * 2 ^ m) <
            2 ^ G * (den * 2 ^ m - 10 ^ w * (5 ^ n * num % (den * 2 ^ m)) % (den * 2 ^ m))))
      then some (10 ^ w * (5 ^ n * num % (den * 2 ^ m)) / (den * 2 ^ m)) else none := by
  simp only [finishC, val_bind, val_pure, powC_val, val_shlC, val_mulC, val_modC, val_divC,
    val_pow2C, val_subC, val_ltC]
  rfl

/-- The integer data of the stopping test represent the shifted finite sum. -/
theorem finish_repr (num den : ℤ) (n w m : ℕ) (hden : 0 < den) (x : ℝ) (Z : ℤ)
    (hrep : x = ((5 ^ n * num : ℤ) : ℝ) / ((den * 2 ^ m : ℤ) : ℝ) + Z) :
    0 < den * 2 ^ m ∧
    0 ≤ 5 ^ n * num % (den * 2 ^ m) ∧
    5 ^ n * num % (den * 2 ^ m) < den * 2 ^ m ∧
    x = ((5 ^ n * num / (den * 2 ^ m) + Z : ℤ) : ℝ) +
      ((5 ^ n * num % (den * 2 ^ m) : ℤ) : ℝ) / ((den * 2 ^ m : ℤ) : ℝ) ∧
    (10 : ℤ) ^ w * (5 ^ n * num % (den * 2 ^ m)) =
      (10 ^ w * (5 ^ n * num % (den * 2 ^ m)) / (den * 2 ^ m)) * (den * 2 ^ m) +
        10 ^ w * (5 ^ n * num % (den * 2 ^ m)) % (den * 2 ^ m) ∧
    0 ≤ 10 ^ w * (5 ^ n * num % (den * 2 ^ m)) % (den * 2 ^ m) ∧
    10 ^ w * (5 ^ n * num % (den * 2 ^ m)) % (den * 2 ^ m) < den * 2 ^ m := by
  have hQ : 0 < den * 2 ^ m := by positivity
  have hQr : (0 : ℝ) < ((den * 2 ^ m : ℤ) : ℝ) := by exact_mod_cast hQ
  refine ⟨hQ, Int.emod_nonneg _ hQ.ne', Int.emod_lt_of_pos _ hQ, ?_, ?_,
    Int.emod_nonneg _ hQ.ne', Int.emod_lt_of_pos _ hQ⟩
  · rw [hrep]
    have hdiv : (5 ^ n * num : ℤ) =
        (den * 2 ^ m) * (5 ^ n * num / (den * 2 ^ m)) + 5 ^ n * num % (den * 2 ^ m) :=
      (Int.mul_ediv_add_emod _ _).symm
    have hdivr : ((5 ^ n * num : ℤ) : ℝ) =
        ((den * 2 ^ m : ℤ) : ℝ) * ((5 ^ n * num / (den * 2 ^ m) : ℤ) : ℝ) +
          ((5 ^ n * num % (den * 2 ^ m) : ℤ) : ℝ) := by
      exact_mod_cast hdiv
    have hfrac : ((5 ^ n * num : ℤ) : ℝ) / ((den * 2 ^ m : ℤ) : ℝ) =
        ((5 ^ n * num / (den * 2 ^ m) : ℤ) : ℝ) +
          ((5 ^ n * num % (den * 2 ^ m) : ℤ) : ℝ) / ((den * 2 ^ m : ℤ) : ℝ) := by
      rw [div_eq_iff hQr.ne', add_mul, div_mul_cancel₀ _ hQr.ne']
      linarith
    rw [hfrac, Int.cast_add]
    ring
  · have h := (Int.mul_ediv_add_emod (10 ^ w * (5 ^ n * num % (den * 2 ^ m))) (den * 2 ^ m)).symm
    linarith

/-- **Soundness of the stopping test.** -/
theorem finishC_sound (num den : ℤ) (n w G m : ℕ) (hden : 0 < den) (Z : ℤ)
    (hrep : (10 : ℝ) ^ n * ∑ k ∈ Finset.range (cutoff n G + 1), bbpTerm k =
      ((5 ^ n * num : ℤ) : ℝ) / ((den * 2 ^ m : ℤ) : ℝ) + Z)
    (d : ℤ) (hres : (finishC num den n w G m).val = some d) :
    Int.floor ((10 : ℝ) ^ w * Int.fract ((10 : ℝ) ^ n * Real.pi)) = d := by
  obtain ⟨hQ, hU0, hUQ, hx, hdiv, hr0, hrQ⟩ := finish_repr num den n w m hden _ Z hrep
  rw [finishC_val] at hres
  split at hres
  · rename_i hc
    rw [Bool.and_eq_true] at hc
    have hleft := of_decide_eq_true hc.1
    have hright := of_decide_eq_true hc.2
    have hd : 10 ^ w * (5 ^ n * num % (den * 2 ^ m)) / (den * 2 ^ m) = d :=
      Option.some.inj hres
    rw [← hd]
    exact certified_bbp_window bbp_hasSum n w G _ _ _ _ _ hQ hU0 hUQ hx hdiv hr0 hrQ
      hleft hright
  · exact absurd hres (by simp)

/-- **Completeness of the stopping test**: it passes whenever the integer
inequalities hold for the data it computes. -/
theorem finishC_isSome (num den : ℤ) (n w G m : ℕ)
    (hleft : 10 ^ w * (den * 2 ^ m) <
      2 ^ G * (10 ^ w * (5 ^ n * num % (den * 2 ^ m)) % (den * 2 ^ m)))
    (hright : 10 ^ w * (den * 2 ^ m) <
      2 ^ G * (den * 2 ^ m - 10 ^ w * (5 ^ n * num % (den * 2 ^ m)) % (den * 2 ^ m))) :
    (finishC num den n w G m).val.isSome = true := by
  rw [finishC_val, if_pos]
  · rfl
  · rw [Bool.and_eq_true]
    exact ⟨decide_eq_true hleft, decide_eq_true hright⟩

/-! ### The shifted finite BBP sum as four block sums -/

theorem bbpTerm_cast (k : ℕ) :
    bbpTerm k = (((1 / 16 : ℚ) ^ k *
      (4 / (8 * (k : ℚ) + 1) - 2 / (8 * (k : ℚ) + 4) - 1 / (8 * (k : ℚ) + 5) -
        1 / (8 * (k : ℚ) + 6)) : ℚ) : ℝ) := by
  simp [bbpTerm]

theorem bbp_partial_blockSum (K : ℕ) :
    ∑ k ∈ Finset.range (K + 1), (1 / 16 : ℚ) ^ k *
      (4 / (8 * (k : ℚ) + 1) - 2 / (8 * (k : ℚ) + 4) - 1 / (8 * (k : ℚ) + 5) -
        1 / (8 * (k : ℚ) + 6)) =
      1 / (2 * 16 ^ K) * (8 * blockSum 1 8 (K + 1) - blockSum 1 2 (K + 1) -
        2 * blockSum 5 8 (K + 1) - blockSum 3 4 (K + 1)) := by
  simp only [blockSum, Finset.mul_sum, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun j hj => ?_
  have hjK : j ≤ K := Nat.lt_succ_iff.mp (Finset.mem_range.mp hj)
  have hexp : K + 1 - 1 - j = K - j := by omega
  have hpow : (16 : ℚ) ^ K = 16 ^ (K - j) * 16 ^ j := by
    rw [← pow_add, Nat.sub_add_cancel hjK]
  have hj0 : (0 : ℚ) ≤ j := Nat.cast_nonneg j
  rw [hexp, hpow, one_div_pow]
  have h16 : (0 : ℚ) < 16 ^ j := by positivity
  have h16' : (0 : ℚ) < 16 ^ (K - j) := by positivity
  field_simp
  ring

/-- The shifted finite sum, in terms of the four family sums. -/
theorem shifted_partial_eq (n K : ℕ) (hK : n ≤ 4 * K + 1) :
    (10 : ℝ) ^ n * ∑ k ∈ Finset.range (K + 1), bbpTerm k =
      (((5 : ℚ) ^ n / 2 ^ (4 * K + 1 - n) *
        (8 * blockSum 1 8 (K + 1) - blockSum 1 2 (K + 1) -
          2 * blockSum 5 8 (K + 1) - blockSum 3 4 (K + 1)) : ℚ) : ℝ) := by
  have hsum : ∑ k ∈ Finset.range (K + 1), bbpTerm k =
      ((1 / (2 * 16 ^ K) * (8 * blockSum 1 8 (K + 1) - blockSum 1 2 (K + 1) -
        2 * blockSum 5 8 (K + 1) - blockSum 3 4 (K + 1)) : ℚ) : ℝ) := by
    rw [← bbp_partial_blockSum]
    push_cast
    exact Finset.sum_congr rfl fun k _ => by rw [bbpTerm_cast]; push_cast; ring
  rw [hsum]
  have hpow : (2 : ℚ) * 16 ^ K = 2 ^ (4 * K + 1 - n) * 2 ^ n := by
    rw [← pow_add, Nat.sub_add_cancel hK, pow_succ, pow_mul]
    norm_num
    ring
  have h10 : (10 : ℚ) ^ n = 5 ^ n * 2 ^ n := by
    rw [← mul_pow]
    norm_num
  have hq : ((10 : ℚ) ^ n * (1 / (2 * 16 ^ K) * (8 * blockSum 1 8 (K + 1) -
      blockSum 1 2 (K + 1) - 2 * blockSum 5 8 (K + 1) - blockSum 3 4 (K + 1)))) =
      (5 : ℚ) ^ n / 2 ^ (4 * K + 1 - n) * (8 * blockSum 1 8 (K + 1) -
        blockSum 1 2 (K + 1) - 2 * blockSum 5 8 (K + 1) - blockSum 3 4 (K + 1)) := by
    rw [hpow, h10]
    have h2 : (0 : ℚ) < 2 ^ n := by positivity
    have h2' : (0 : ℚ) < 2 ^ (4 * K + 1 - n) := by positivity
    field_simp
  rw [← hq]
  push_cast
  ring

/-! ### One pass -/

def passC (fz : BlockFactorizer) (N w G : ℕ) : Cost (Option ℤ) := do
  let ctx ← fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)
  let f1 ← familyC fz ctx 1 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)
  let f2 ← familyC fz ctx 1 2 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)
  let f3 ← familyC fz ctx 5 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)
  let f4 ← familyC fz ctx 3 4 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)
  let c ← combineC f1 f2 f3 f4
  finishC c.1 c.2 (N - 1) w G (mof N G)

/-- The rational assembled by a pass represents the shifted finite sum up
to an integer. -/
theorem passC_repr (fz : BlockFactorizer) (hfz : fz.Valid) (N w G : ℕ) :
    ∃ num den Z : ℤ, 0 < den ∧
      (passC fz N w G).val = (finishC num den (N - 1) w G (mof N G)).val ∧
      (10 : ℝ) ^ (N - 1) * ∑ k ∈ Finset.range (cutoff (N - 1) G + 1), bbpTerm k =
        ((5 ^ (N - 1) * num : ℤ) : ℝ) / ((den * 2 ^ mof N G : ℤ) : ℝ) + Z := by
  have hℓ := ellpar_pos N
  obtain ⟨p1, Z1, e1⟩ := familyC_spec fz hfz (ellpar N) (8 * (Kof N G + 1) + 8) hℓ 1 8 3
    (vpar N) (mof N G) (Kof N G + 1) (by decide) (by norm_num) (by norm_num) (by omega)
  obtain ⟨p2, Z2, e2⟩ := familyC_spec fz hfz (ellpar N) (8 * (Kof N G + 1) + 8) hℓ 1 2 1
    (vpar N) (mof N G) (Kof N G + 1) (by decide) (by norm_num) (by norm_num) (by omega)
  obtain ⟨p3, Z3, e3⟩ := familyC_spec fz hfz (ellpar N) (8 * (Kof N G + 1) + 8) hℓ 5 8 3
    (vpar N) (mof N G) (Kof N G + 1) (by decide) (by norm_num) (by norm_num) (by omega)
  obtain ⟨p4, Z4, e4⟩ := familyC_spec fz hfz (ellpar N) (8 * (Kof N G + 1) + 8) hℓ 3 4 2
    (vpar N) (mof N G) (Kof N G + 1) (by decide) (by norm_num) (by norm_num) (by omega)
  obtain ⟨f1, hf1⟩ : ∃ f1, f1 = (familyC fz (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).val
    1 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val := ⟨_, rfl⟩
  obtain ⟨f2, hf2⟩ : ∃ f2, f2 = (familyC fz (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).val
    1 2 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val := ⟨_, rfl⟩
  obtain ⟨f3, hf3⟩ : ∃ f3, f3 = (familyC fz (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).val
    5 8 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val := ⟨_, rfl⟩
  obtain ⟨f4, hf4⟩ : ∃ f4, f4 = (familyC fz (fz.prepare (ellpar N) (8 * (Kof N G + 1) + 8)).val
    3 4 (ellpar N) (vpar N) (mof N G) (Kof N G + 1)).val := ⟨_, rfl⟩
  rw [← hf1] at p1 e1
  rw [← hf2] at p2 e2
  rw [← hf3] at p3 e3
  rw [← hf4] at p4 e4
  obtain ⟨pc, ec⟩ := combineC_spec f1 f2 f3 f4 p1 p2 p3 p4
  obtain ⟨c, hc⟩ : ∃ c, c = (combineC f1 f2 f3 f4).val := ⟨_, rfl⟩
  rw [← hc] at pc ec
  refine ⟨c.1, c.2, 5 ^ (N - 1) * (8 * Z1 - Z2 - 2 * Z3 - Z4), pc, ?_, ?_⟩
  · subst hc hf1 hf2 hf3 hf4
    simp only [passC, val_bind]
  · have hK : N - 1 ≤ 4 * Kof N G + 1 := by
      have := le_Kof N G
      omega
    have hsh := shifted_partial_eq (N - 1) (Kof N G) hK
    have hm : mof N G = 4 * Kof N G + 1 - (N - 1) := rfl
    have hKof : cutoff (N - 1) G = Kof N G := rfl
    rw [hKof, hsh, ← hm]
    simp only [Nat.cast_ofNat, Nat.cast_one] at e1 e2 e3 e4
    have hc2 : (c.2 : ℚ) ≠ 0 := by exact_mod_cast pc.ne'
    have hS : (8 * blockSum 1 8 (Kof N G + 1) - blockSum 1 2 (Kof N G + 1) -
        2 * blockSum 5 8 (Kof N G + 1) - blockSum 3 4 (Kof N G + 1) : ℚ) =
        (c.1 : ℚ) / c.2 + 2 ^ mof N G * ((8 * Z1 - Z2 - 2 * Z3 - Z4 : ℤ) : ℚ) := by
      rw [ec]
      push_cast
      linear_combination 8 * e1 - e2 - 2 * e3 - e4
    have hq : ((5 : ℚ) ^ (N - 1) / 2 ^ mof N G *
        (8 * blockSum 1 8 (Kof N G + 1) - blockSum 1 2 (Kof N G + 1) -
          2 * blockSum 5 8 (Kof N G + 1) - blockSum 3 4 (Kof N G + 1))) =
        ((5 ^ (N - 1) * c.1 : ℤ) : ℚ) / ((c.2 * 2 ^ mof N G : ℤ) : ℚ) +
          ((5 ^ (N - 1) * (8 * Z1 - Z2 - 2 * Z3 - Z4) : ℤ) : ℚ) := by
      rw [hS]
      have h2 : (0 : ℚ) < 2 ^ mof N G := by positivity
      push_cast
      field_simp
    rw [hq]
    push_cast
    ring

/-- **Soundness of a pass.** -/
theorem passC_sound (fz : BlockFactorizer) (hfz : fz.Valid) (N w G : ℕ) (d : ℤ)
    (h : (passC fz N w G).val = some d) :
    Int.floor ((10 : ℝ) ^ w * Int.fract ((10 : ℝ) ^ (N - 1) * Real.pi)) = d := by
  obtain ⟨num, den, Z, hden, hval, hrep⟩ := passC_repr fz hfz N w G
  rw [hval] at h
  exact finishC_sound num den (N - 1) w G (mof N G) hden Z hrep d h

/-- A pass is certified as soon as `G` is large enough. -/
theorem passC_eventually (fz : BlockFactorizer) (hfz : fz.Valid) (N w : ℕ) :
    ∃ G₀ : ℕ, ∀ G : ℕ, G₀ ≤ G → (passC fz N w G).val.isSome = true := by
  obtain ⟨G₀, hG₀⟩ := shifted_pi_eventual_decimal_certificate (N - 1) w
  refine ⟨G₀, fun G hG => ?_⟩
  obtain ⟨num, den, Z, hden, hval, hrep⟩ := passC_repr fz hfz N w G
  obtain ⟨hQ, _, _, hx, hdiv, hr0, hrQ⟩ :=
    finish_repr num den (N - 1) w (mof N G) hden _ Z hrep
  have happ := shifted_bbp_cutoff bbp_hasSum (N - 1) G
  rw [hx] at happ
  obtain ⟨hl, hr⟩ := hG₀ G hG _ _ _ _ _ hQ hdiv hr0 hrQ happ
  rw [hval]
  exact finishC_isSome num den (N - 1) w G (mof N G) hl hr

/-- The exponent-eight rational-approximation bound at one denominator. -/
def ApproxBound (q : ℕ) : Prop :=
  ∀ p : ℤ, 1 / ((q : ℝ)) ^ 8 < |Real.pi - (p : ℝ) / q|

/-- With the approximation bound at `10^(N-1+w)`, the first pass is certified. -/
theorem first_pass_certified (fz : BlockFactorizer) (hfz : fz.Valid) (N w : ℕ)
    (hquant : ApproxBound (10 ^ (N - 1 + w))) :
    (passC fz N w (initialGuard (N - 1) w)).val.isSome = true := by
  obtain ⟨num, den, Z, hden, hval, hrep⟩ := passC_repr fz hfz N w (initialGuard (N - 1) w)
  obtain ⟨hQ, hU0, hUQ, hx, hdiv, hr0, hrQ⟩ :=
    finish_repr num den (N - 1) w (mof N (initialGuard (N - 1) w)) hden _ Z hrep
  have hq : ∀ p : ℤ, 1 / ((10 : ℝ) ^ (N - 1 + w)) ^ 8 <
      |Real.pi - (p : ℝ) / (10 : ℝ) ^ (N - 1 + w)| := by
    intro p
    have h := hquant p
    push_cast at h
    exact h
  obtain ⟨⟨hl, hr⟩, _⟩ := initial_pass_certified_bbp_window bbp_hasSum (N - 1) w _ _ _ _ _
    hq hQ hU0 hUQ hx hdiv hr0 hrQ
  rw [hval]
  exact finishC_isSome num den (N - 1) w _ _ hl hr

/-! ### The adaptive loop -/

/-- The guard of attempt `i`. -/
def guardOf (N w i : ℕ) : ℕ := initialGuard (N - 1) w * 2 ^ i

/-- Run passes `i, i+1, …`, at most `fuel + 1` of them. -/
def extractFuelC (fz : BlockFactorizer) (N w : ℕ) : ℕ → ℕ → Cost (Option ℤ)
  | 0, i => passC fz N w (guardOf N w i)
  | fuel + 1, i => do
    let r ← passC fz N w (guardOf N w i)
    match r with
    | some d => pure (some d)
    | none => extractFuelC fz N w fuel (i + 1)

theorem extractFuelC_sound (fz : BlockFactorizer) (hfz : fz.Valid) (N w : ℕ) :
    ∀ fuel i : ℕ, ∀ d : ℤ, (extractFuelC fz N w fuel i).val = some d →
      Int.floor ((10 : ℝ) ^ w * Int.fract ((10 : ℝ) ^ (N - 1) * Real.pi)) = d := by
  intro fuel
  induction fuel with
  | zero =>
    intro i d h
    exact passC_sound fz hfz N w _ d h
  | succ fuel ih =>
    intro i d h
    simp only [extractFuelC, val_bind] at h
    cases hr : (passC fz N w (guardOf N w i)).val with
    | some d' =>
      rw [hr] at h
      simp only [val_pure] at h
      rw [← Option.some.inj h]
      exact passC_sound fz hfz N w _ d' hr
    | none =>
      rw [hr] at h
      exact ih (i + 1) d h

theorem extractFuelC_isSome (fz : BlockFactorizer) (N w : ℕ) :
    ∀ fuel i : ℕ, (passC fz N w (guardOf N w (i + fuel))).val.isSome = true →
      (extractFuelC fz N w fuel i).val.isSome = true := by
  intro fuel
  induction fuel with
  | zero =>
    intro i h
    simpa [extractFuelC] using h
  | succ fuel ih =>
    intro i h
    simp only [extractFuelC, val_bind]
    cases hr : (passC fz N w (guardOf N w i)).val with
    | some d' => rfl
    | none =>
      have h' : (passC fz N w (guardOf N w (i + 1 + fuel))).val.isSome = true := by
        have he : i + 1 + fuel = i + (fuel + 1) := by omega
        rw [he]
        exact h
      exact ih (i + 1) h'

/-- If the first pass is certified, the loop costs exactly that pass. -/
theorem extractFuelC_first (fz : BlockFactorizer) (N w fuel : ℕ)
    (h : (passC fz N w (guardOf N w 0)).val.isSome = true) :
    (extractFuelC fz N w fuel 0).cost = (passC fz N w (guardOf N w 0)).cost := by
  cases fuel with
  | zero => rfl
  | succ fuel =>
    simp only [extractFuelC, cost_bind]
    cases hr : (passC fz N w (guardOf N w 0)).val with
    | some d' => simp
    | none =>
      rw [hr] at h
      exact absurd h (by simp)

/-- Some attempt is certified. This uses only the irrationality of `π`. -/
theorem exists_certified (fz : BlockFactorizer) (hfz : fz.Valid) (N w : ℕ) :
    ∃ i : ℕ, (passC fz N w (guardOf N w i)).val.isSome = true := by
  obtain ⟨G₀, hG₀⟩ := passC_eventually fz hfz N w
  refine ⟨G₀, hG₀ _ ?_⟩
  have h1 : G₀ < 2 ^ G₀ := Nat.lt_two_pow_self
  have h2 : 1 ≤ initialGuard (N - 1) w := by
    simp only [initialGuard]
    omega
  calc G₀ ≤ 2 ^ G₀ := h1.le
    _ = 1 * 2 ^ G₀ := (Nat.one_mul _).symm
    _ ≤ initialGuard (N - 1) w * 2 ^ G₀ := Nat.mul_le_mul_right _ h2

/-- **The certified extractor.** It doubles the guard until the integer
stopping test passes. -/
def extract (fz : BlockFactorizer) (hfz : fz.Valid) (N w : ℕ) : Cost ℤ :=
  ⟨((extractFuelC fz N w (Nat.find (exists_certified fz hfz N w)) 0).val).getD 0,
    (extractFuelC fz N w (Nat.find (exists_certified fz hfz N w)) 0).cost⟩

/-- **Correctness for every position**, with no hypothesis on `π`. -/
theorem extract_correct (fz : BlockFactorizer) (hfz : fz.Valid) (N w : ℕ) :
    (extract fz hfz N w).val =
      Int.floor ((10 : ℝ) ^ w * Int.fract ((10 : ℝ) ^ (N - 1) * Real.pi)) := by
  have hsome := extractFuelC_isSome fz N w (Nat.find (exists_certified fz hfz N w)) 0
    (by simpa using Nat.find_spec (exists_certified fz hfz N w))
  obtain ⟨d, hd⟩ := Option.isSome_iff_exists.mp hsome
  have hsound := extractFuelC_sound fz hfz N w _ 0 d hd
  simp only [extract, hd, Option.getD_some]
  exact hsound.symm

/-- If the first pass is certified, the extractor costs one pass. -/
theorem extract_cost_first (fz : BlockFactorizer) (hfz : fz.Valid) (N w : ℕ)
    (h : (passC fz N w (initialGuard (N - 1) w)).val.isSome = true) :
    (extract fz hfz N w).cost = (passC fz N w (initialGuard (N - 1) w)).cost := by
  have h0 : guardOf N w 0 = initialGuard (N - 1) w := by simp [guardOf]
  have h' : (passC fz N w (guardOf N w 0)).val.isSome = true := by rwa [h0]
  have := extractFuelC_first fz N w (Nat.find (exists_certified fz hfz N w)) h'
  simp only [extract, this, h0]

end BBP
