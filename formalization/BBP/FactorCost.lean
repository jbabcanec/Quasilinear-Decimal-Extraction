import BBP.SieveCost
import BBP.PassCost

/-!
# Bit cost of the block factorizer

Explicit cost bounds for the programs of `Factor.lean`, `FactorGroup.lean`
and `FactorValid.lean`, in terms of

* `lam`, a bound on the bit length of the denominators of the block,
* the number of incidences `I` of the block sieve.

`blockFactorC_cost` is the resulting bound for one block.
-/

namespace BBP

open Cost

/-! ### Modular powering -/

theorem powModFuelC_cost (b m β : ℕ) (hm : 0 < m) (hb : b.size ≤ β) :
    ∀ fuel e : ℕ, e ≤ fuel →
      (powModFuelC b m fuel e).cost ≤ e.size * (4 * mulCost (3 * m.size + β + 2)) := by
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
      have ihc := ih (e / 2) hhalf
      have hsize := size_half_lt e (Nat.pos_of_ne_zero h0)
      have hval := powModFuelC_val b m fuel (e / 2) hhalf
      obtain ⟨h, hh⟩ : ∃ h, h = b ^ (e / 2) % m := ⟨_, rfl⟩
      rw [← hh] at hval
      have hhlt : h < m := hh ▸ Nat.mod_lt _ hm
      have s1 : h.size ≤ m.size := Nat.size_le_size hhlt.le
      have s2 : (h * h).size ≤ 2 * m.size := by
        have := size_mul_le h h
        omega
      have s3 : (h * h % m).size ≤ m.size := Nat.size_le_size (Nat.mod_lt _ hm).le
      have s4 : (h * h % m * b).size ≤ m.size + β := by
        have := size_mul_le (h * h % m) b
        omega
      obtain ⟨X, hX⟩ : ∃ X, X = mulCost (3 * m.size + β + 2) := ⟨_, rfl⟩
      rw [← hX] at ihc ⊢
      have m1 : mulCost (h.size + h.size + 2) ≤ X := hX ▸ mulCost_mono (by omega)
      have m2 : mulCost ((h * h).size + m.size + 2) ≤ X := hX ▸ mulCost_mono (by omega)
      have m3 : mulCost ((h * h % m).size + b.size + 2) ≤ X := hX ▸ mulCost_mono (by omega)
      have m4 : mulCost ((h * h % m * b).size + m.size + 2) ≤ X :=
        hX ▸ mulCost_mono (by omega)
      have hexp : (e / 2).size * (4 * X) + 4 * X ≤ e.size * (4 * X) := by
        have h1 : ((e / 2).size + 1) * (4 * X) ≤ e.size * (4 * X) :=
          Nat.mul_le_mul_right _ hsize
        rw [Nat.add_mul, Nat.one_mul] at h1
        exact h1
      by_cases hodd : e % 2 = 1
      · simp only [powModFuelC, if_neg h0, cost_bind, if_pos hodd, cost_mulN, cost_modN,
          val_mulN, val_modN, hval]
        omega
      · simp only [powModFuelC, if_neg h0, cost_bind, if_neg hodd, cost_mulN, cost_modN,
          val_mulN, cost_pure, hval]
        omega

theorem powModC_cost (b m β e : ℕ) (hm : 0 < m) (hb : b.size ≤ β) :
    (powModC b m e).cost ≤ e.size * (4 * mulCost (3 * m.size + β + 2)) :=
  powModFuelC_cost b m β hm hb e e (le_refl e)

/-! ### Removing a prime -/

/-- Cost of stripping a prime, in potential form: each successful division
lowers the bit length of the remaining factor. `lam` bounds the bit
lengths of the prime and of the number. -/
theorem stripFuelC_cost (p X lam : ℕ) (hp : 2 ≤ p) (hpl : p.size ≤ lam)
    (hX : mulCost (2 * lam + 2) ≤ X) :
    ∀ fuel μ : ℕ, 1 ≤ μ → μ < 2 ^ fuel → μ.size ≤ lam →
      (stripFuelC p fuel μ).cost + (stripFuelC p fuel μ).val.2.size * (3 * X) ≤
        (μ.size + 1) * (3 * X) := by
  intro fuel
  induction fuel with
  | zero =>
    intro μ h1 h2 _
    simp only [pow_zero] at h2
    omega
  | succ fuel ih =>
    intro μ h1 h2 hμl
    have m1 : mulCost (μ.size + p.size + 2) ≤ X := (mulCost_mono (by omega)).trans hX
    by_cases hr : μ % p = 0
    · have hdvd : p ∣ μ := Nat.dvd_of_mod_eq_zero hr
      have hple : p ≤ μ := Nat.le_of_dvd h1 hdvd
      have hμ1 : 1 ≤ μ / p := Nat.div_pos hple (by omega)
      have hle2 : μ / p ≤ μ / 2 := Nat.div_le_div_left hp (by norm_num)
      have hμ1lt : μ / p < 2 ^ fuel := by
        have h4 : μ / 2 < 2 ^ fuel := by
          rw [Nat.div_lt_iff_lt_mul (by norm_num)]
          rw [pow_succ] at h2
          exact h2
        omega
      have hsz : (μ / p).size + 1 ≤ μ.size :=
        (Nat.succ_le_succ (Nat.size_le_size hle2)).trans (size_half_lt μ h1)
      have ihc := ih (μ / p) hμ1 hμ1lt (by omega)
      obtain ⟨i1, _, _, i4, _⟩ := stripFuelC_spec p hp fuel (μ / p) hμ1 hμ1lt
      have hres1 : (stripFuelC p fuel (μ / p)).val.1 ≤ μ / p := by
        calc (stripFuelC p fuel (μ / p)).val.1
            ≤ (stripFuelC p fuel (μ / p)).val.1 * (stripFuelC p fuel (μ / p)).val.2 :=
              Nat.le_mul_of_pos_right _ i4
          _ = μ / p := i1
      have sr : (stripFuelC p fuel (μ / p)).val.1.size ≤ lam :=
        (Nat.size_le_size (hres1.trans (Nat.div_le_self _ _))).trans hμl
      have m2 : mulCost (p.size + (stripFuelC p fuel (μ / p)).val.1.size + 2) ≤ X :=
        (mulCost_mono (by omega)).trans hX
      have hval2 : (stripFuelC p (fuel + 1) μ).val.2 = (stripFuelC p fuel (μ / p)).val.2 := by
        simp only [stripFuelC, val_bind, val_modN, hr, if_true, val_divN, val_mulN, val_pure]
      have hcost : (stripFuelC p (fuel + 1) μ).cost =
          mulCost (μ.size + p.size + 2) + (mulCost (μ.size + p.size + 2) +
            ((stripFuelC p fuel (μ / p)).cost +
              (mulCost (p.size + (stripFuelC p fuel (μ / p)).val.1.size + 2) + 0))) := by
        simp only [stripFuelC, cost_bind, cost_modN, val_modN, hr, if_true, cost_divN,
          val_divN, cost_mulN, cost_pure]
      rw [hval2, hcost]
      have hmul : ((μ / p).size + 1) * (3 * X) + 3 * X ≤ (μ.size + 1) * (3 * X) := by
        have h3 : ((μ / p).size + 1 + 1) * (3 * X) ≤ (μ.size + 1) * (3 * X) :=
          Nat.mul_le_mul_right _ (by omega)
        rw [Nat.add_mul _ 1, Nat.one_mul] at h3
        exact h3
      omega
    · have hval2 : (stripFuelC p (fuel + 1) μ).val.2 = μ := by
        simp only [stripFuelC, val_bind, val_modN, hr, if_false, val_pure]
      have hcost : (stripFuelC p (fuel + 1) μ).cost = mulCost (μ.size + p.size + 2) + 0 := by
        simp only [stripFuelC, cost_bind, cost_modN, val_modN, hr, if_false, cost_pure]
      rw [hval2, hcost]
      have hmul : (μ.size + 1) * (3 * X) = μ.size * (3 * X) + 3 * X := by ring
      omega

/-! ### Splitting one fraction -/

theorem peelC_length : ∀ (ps : List ℕ) (ρ μ : ℕ), (peelC ps ρ μ).val.2.length = ps.length := by
  intro ps
  induction ps with
  | nil => intro ρ μ; rfl
  | cons p ps ih =>
    intro ρ μ
    simp only [peelC, val_bind, val_pure, List.length_cons, ih]

theorem invCharge_mono {x y : ℕ} (h : x ≤ y) :
    mulCost x * x.size ≤ mulCost y * y.size :=
  Nat.mul_le_mul (mulCost_mono h) (Nat.size_le_size h)

set_option maxHeartbeats 1000000 in
theorem peelC_cost (lam X Y : ℕ) (hX : mulCost (3 * lam + 2) ≤ X)
    (hY : mulCost (2 * lam + 2) * (2 * lam + 2).size ≤ Y) :
    ∀ (ps : List ℕ) (ρ μ : ℕ), 1 ≤ μ → ρ < μ → μ.size ≤ lam → ps.Nodup →
      (∀ p ∈ ps, p.Prime ∧ p ∣ μ) →
      (peelC ps ρ μ).cost + (peelC ps ρ μ).val.1.2.size * (3 * X) ≤
        (μ.size + ps.length) * (3 * X) + ps.length * (2 * Y + 4 * X) := by
  have hX2 : mulCost (2 * lam + 2) ≤ X := (mulCost_mono (by omega)).trans hX
  intro ps
  induction ps with
  | nil =>
    intro ρ μ _ _ _ _ _
    simp [peelC]
  | cons p ps ih =>
    intro ρ μ hμ hρ hμl hnd hps
    obtain ⟨hpp, hpd⟩ := hps p (by simp)
    have hple : p ≤ μ := Nat.le_of_dvd hμ hpd
    have hpl : p.size ≤ lam := (Nat.size_le_size hple).trans hμl
    obtain ⟨s1, s2, ⟨v, s3⟩, s4, s5⟩ :=
      stripFuelC_spec p hpp.two_le μ.size μ hμ (Nat.lt_size_self μ)
    have hsc := stripFuelC_cost p X lam hpp.two_le hpl hX2 μ.size μ hμ (Nat.lt_size_self μ) hμl
    obtain ⟨q, hq⟩ : ∃ q, q = (stripFuelC p μ.size μ).val.1 := ⟨_, rfl⟩
    obtain ⟨μ', hμ'⟩ : ∃ μ', μ' = (stripFuelC p μ.size μ).val.2 := ⟨_, rfl⟩
    rw [← hq] at s1 s3 s5
    rw [← hμ'] at s1 s2 s4 hsc
    have hqpos : 0 < q := by
      rw [s3]
      exact pow_pos hpp.pos v
    have hqle : q ≤ μ := by
      rw [← s1]
      exact Nat.le_mul_of_pos_right q s4
    have hμ'le : μ' ≤ μ := by
      rw [← s1]
      exact Nat.le_mul_of_pos_left μ' hqpos
    have sq : q.size ≤ lam := (Nat.size_le_size hqle).trans hμl
    have sμ' : μ'.size ≤ lam := (Nat.size_le_size hμ'le).trans hμl
    have sρ : ρ.size ≤ lam := (Nat.size_le_size hρ.le).trans hμl
    have si1 : (natInv μ' q).size ≤ lam :=
      (Nat.size_le_size (natInv_lt μ' q hqpos).le).trans sq
    have si2 : (natInv q μ').size ≤ lam :=
      (Nat.size_le_size (natInv_lt q μ' s4).le).trans sμ'
    have sx1 := size_mul_le ρ (natInv μ' q)
    have sx2 := size_mul_le ρ (natInv q μ')
    obtain ⟨ρ', hρ'⟩ : ∃ ρ', ρ' = ρ * natInv q μ' % μ' := ⟨_, rfl⟩
    have hρ'lt : ρ' < μ' := hρ' ▸ Nat.mod_lt _ s4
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
    have ihc := ih ρ' μ' s4 hρ'lt sμ' hnd' hps'
    have hval : (peelC (p :: ps) ρ μ).val.1 = (peelC ps ρ' μ').val.1 := by
      rw [hρ', hμ', hq]
      simp only [peelC, val_bind, val_invModN, val_mulN, val_modN, val_pure]
    have hcost : (peelC (p :: ps) ρ μ).cost =
        (stripFuelC p μ.size μ).cost +
        (mulCost (μ'.size + q.size + 2) * (μ'.size + q.size + 2).size +
        (mulCost (ρ.size + (natInv μ' q).size + 2) +
        (mulCost ((ρ * natInv μ' q).size + q.size + 2) +
        (mulCost (q.size + μ'.size + 2) * (q.size + μ'.size + 2).size +
        (mulCost (ρ.size + (natInv q μ').size + 2) +
        (mulCost ((ρ * natInv q μ').size + μ'.size + 2) +
        ((peelC ps ρ' μ').cost + 0))))))) := by
      rw [hρ', hμ', hq]
      simp only [peelC, cost_bind, cost_invModN, cost_mulN, cost_modN, cost_pure,
        val_invModN, val_mulN, val_modN]
    rw [hval, hcost]
    have y1 : mulCost (μ'.size + q.size + 2) * (μ'.size + q.size + 2).size ≤ Y :=
      (invCharge_mono (by omega)).trans hY
    have y2 : mulCost (q.size + μ'.size + 2) * (q.size + μ'.size + 2).size ≤ Y :=
      (invCharge_mono (by omega)).trans hY
    have x1 : mulCost (ρ.size + (natInv μ' q).size + 2) ≤ X :=
      (mulCost_mono (by omega)).trans hX
    have x2 : mulCost ((ρ * natInv μ' q).size + q.size + 2) ≤ X :=
      (mulCost_mono (by omega)).trans hX
    have x3 : mulCost (ρ.size + (natInv q μ').size + 2) ≤ X :=
      (mulCost_mono (by omega)).trans hX
    have x4 : mulCost ((ρ * natInv q μ').size + μ'.size + 2) ≤ X :=
      (mulCost_mono (by omega)).trans hX
    have e1 : (μ.size + 1) * (3 * X) = μ.size * (3 * X) + 3 * X := by ring
    have e2 : (μ'.size + ps.length) * (3 * X) = μ'.size * (3 * X) + ps.length * (3 * X) := by
      ring
    have e3 : (μ.size + (p :: ps).length) * (3 * X) =
        μ.size * (3 * X) + ps.length * (3 * X) + 3 * X := by
      simp only [List.length_cons]
      ring
    have e4 : (p :: ps).length * (2 * Y + 4 * X) =
        ps.length * (2 * Y + 4 * X) + (2 * Y + 4 * X) := by
      simp only [List.length_cons]
      ring
    rw [e1] at hsc
    rw [e2] at ihc
    rw [e3, e4]
    omega

/-! ### The per-index stage -/

theorem stage1C_cost (ctx : List ℕ) (A a s t lam X X1 Y : ℕ) (hA : Odd A) (ha : a = 2 ^ s)
    (hs : 0 < s) (hctx : ∀ p ∈ ctx, p.Prime) (hnd : ctx.Nodup)
    (hlam : (A + a * t).size ≤ lam)
    (hX : mulCost (3 * lam + 2) ≤ X) (hX1 : mulCost (3 * lam + 7) ≤ X1)
    (hY : mulCost (2 * lam + 2) * (2 * lam + 2).size ≤ Y) :
    ∀ n j₀ : ℕ, j₀ + n ≤ t →
      (stage1C A a t j₀ ((List.range' j₀ n).map fun j =>
          ctx.filter fun p => p ∣ A + a * j)).cost ≤
        n * (4 * lam + 4 + t.size * (4 * X1) + lam * (3 * X)) +
          ((List.range' j₀ n).map fun j =>
            (ctx.filter fun p => p ∣ A + a * j).length).sum * (7 * X + 2 * Y) ∧
      (stage1C A a t j₀ ((List.range' j₀ n).map fun j =>
          ctx.filter fun p => p ∣ A + a * j)).val.2.length =
        ((List.range' j₀ n).map fun j => (ctx.filter fun p => p ∣ A + a * j).length).sum := by
  intro n
  induction n with
  | zero =>
    intro j₀ _
    simp [stage1C]
  | succ n ih =>
    intro j₀ hj
    obtain ⟨ihc, ihl⟩ := ih (j₀ + 1) (by omega)
    obtain ⟨μ, hμ⟩ : ∃ μ, μ = A + a * j₀ := ⟨_, rfl⟩
    obtain ⟨P, hP⟩ : ∃ P, P = ctx.filter fun p => p ∣ A + a * j₀ := ⟨_, rfl⟩
    have hodd : Odd μ := by
      rw [hμ]
      have heven : Even (a * j₀) := by
        rw [ha]
        exact (Nat.even_pow.mpr ⟨even_two, hs.ne'⟩).mul_right j₀
      exact hA.add_even heven
    have hμ1 : 1 ≤ μ := hodd.pos
    have hμl : μ.size ≤ lam := by
      rw [hμ]
      refine (Nat.size_le_size ?_).trans hlam
      have : a * j₀ ≤ a * t := Nat.mul_le_mul_left a (by omega)
      omega
    obtain ⟨ρ, hρ⟩ : ∃ ρ, ρ = 16 ^ (t - 1 - j₀) % μ := ⟨_, rfl⟩
    have hρlt : ρ < μ := hρ ▸ Nat.mod_lt _ hμ1
    have hPnd : P.Nodup := hP ▸ hnd.filter _
    have hPmem : ∀ p ∈ P, p.Prime ∧ p ∣ μ := by
      intro p hp
      rw [hP, List.mem_filter] at hp
      exact ⟨hctx p hp.1, by rw [hμ]; exact of_decide_eq_true hp.2⟩
    have hpeel := peelC_cost lam X Y hX hY P ρ μ hμ1 hρlt hμl hPnd hPmem
    have hpow := powModC_cost 16 μ 5 (t - 1 - j₀) hμ1 (by decide)
    have hlist : (List.range' j₀ (n + 1)).map (fun j => ctx.filter fun p => p ∣ A + a * j) =
        P :: (List.range' (j₀ + 1) n).map fun j => ctx.filter fun p => p ∣ A + a * j := by
      rw [List.range'_succ, List.map_cons, hP]
    have hsumlist : ((List.range' j₀ (n + 1)).map fun j =>
        (ctx.filter fun p => p ∣ A + a * j).length).sum =
        P.length + ((List.range' (j₀ + 1) n).map fun j =>
          (ctx.filter fun p => p ∣ A + a * j).length).sum := by
      rw [List.range'_succ, List.map_cons, List.sum_cons, hP]
    have hcost : (stage1C A a t j₀ (P :: (List.range' (j₀ + 1) n).map fun j =>
        ctx.filter fun p => p ∣ A + a * j)).cost =
        4 * μ.size + 4 + ((powModC 16 μ (t - 1 - j₀)).cost + ((peelC P ρ μ).cost +
          ((stage1C A a t (j₀ + 1) ((List.range' (j₀ + 1) n).map fun j =>
            ctx.filter fun p => p ∣ A + a * j)).cost + 0))) := by
      rw [hρ, hμ]
      simp only [stage1C, cost_bind, cost_tick, cost_pure, powModC_val]
    have hlen : (stage1C A a t j₀ (P :: (List.range' (j₀ + 1) n).map fun j =>
        ctx.filter fun p => p ∣ A + a * j)).val.2.length =
        P.length + (stage1C A a t (j₀ + 1) ((List.range' (j₀ + 1) n).map fun j =>
          ctx.filter fun p => p ∣ A + a * j)).val.2.length := by
      rw [stage1C_cons, List.length_append, peelC_length]
    rw [hlist, hsumlist, hcost, hlen, ihl]
    refine ⟨?_, rfl⟩
    have hsz : (t - 1 - j₀).size ≤ t.size := Nat.size_le_size (by omega)
    have hpowX : (t - 1 - j₀).size * (4 * mulCost (3 * μ.size + 5 + 2)) ≤ t.size * (4 * X1) :=
      Nat.mul_le_mul hsz (Nat.mul_le_mul_left 4 ((mulCost_mono (by omega)).trans hX1))
    have hpe : (peelC P ρ μ).cost ≤ lam * (3 * X) + P.length * (7 * X + 2 * Y) := by
      have h1 : (μ.size + P.length) * (3 * X) + P.length * (2 * Y + 4 * X) ≤
          lam * (3 * X) + P.length * (7 * X + 2 * Y) := by
        have h2 : μ.size * (3 * X) ≤ lam * (3 * X) := Nat.mul_le_mul_right _ hμl
        have h3 : (μ.size + P.length) * (3 * X) = μ.size * (3 * X) + P.length * (3 * X) := by
          ring
        have h4 : P.length * (7 * X + 2 * Y) = P.length * (3 * X) + P.length * (2 * Y + 4 * X) := by
          ring
        omega
      omega
    have e1 : (n + 1) * (4 * lam + 4 + t.size * (4 * X1) + lam * (3 * X)) =
        n * (4 * lam + 4 + t.size * (4 * X1) + lam * (3 * X)) +
          (4 * lam + 4 + t.size * (4 * X1) + lam * (3 * X)) := by ring
    have e2 : (P.length + ((List.range' (j₀ + 1) n).map fun j =>
        (ctx.filter fun p => p ∣ A + a * j).length).sum) * (7 * X + 2 * Y) =
        P.length * (7 * X + 2 * Y) + ((List.range' (j₀ + 1) n).map fun j =>
          (ctx.filter fun p => p ∣ A + a * j).length).sum * (7 * X + 2 * Y) := by ring
    rw [e1, e2]
    omega

/-! ### One prime -/

theorem sumN_cost (e M : ℕ) (l : List ℕ) (hl : ∀ x ∈ l, x < 2 ^ e) (hM : l.length ≤ M) :
    (sumN l).cost ≤ l.length * (2 * e + M.size + 2) ∧ l.sum < l.length * 2 ^ e + 1 := by
  induction l with
  | nil => simp [sumN]
  | cons x xs ih =>
    have hx := hl x (by simp)
    have hlen : xs.length + 1 ≤ M := by simpa using hM
    obtain ⟨ihc, ihs⟩ := ih (fun y hy => hl y (by simp [hy])) (by omega)
    have hp : 1 ≤ 2 ^ e := Nat.one_le_two_pow
    have bx : x.size ≤ e := size_le_of_lt_pow hx
    have bs : xs.sum.size ≤ e + M.size := by
      apply size_le_of_lt_pow
      have hM' : M < 2 ^ M.size := Nat.lt_size_self M
      have h1 : xs.length * 2 ^ e + 1 ≤ M * 2 ^ e := by
        have h2 : (xs.length + 1) * 2 ^ e ≤ M * 2 ^ e := Nat.mul_le_mul_right _ hlen
        rw [Nat.add_mul, Nat.one_mul] at h2
        omega
      calc xs.sum < xs.length * 2 ^ e + 1 := ihs
        _ ≤ M * 2 ^ e := h1
        _ < 2 ^ M.size * 2 ^ e := Nat.mul_lt_mul_of_pos_right hM' (by positivity)
        _ = 2 ^ (e + M.size) := by rw [← pow_add, Nat.add_comm]
    constructor
    · simp only [sumN, cost_bind, cost_addN, val_sumN, List.length_cons]
      have hexp : (xs.length + 1) * (2 * e + M.size + 2) =
          xs.length * (2 * e + M.size + 2) + (2 * e + M.size + 2) := by ring
      omega
    · simp only [List.sum_cons, List.length_cons]
      have hexp : (xs.length + 1) * 2 ^ e = xs.length * 2 ^ e + 2 ^ e := by ring
      omega

/-- The per-record charge of the grouping step. -/
def groupCharge (lam Isz : ℕ) : ℕ :=
  4 * lam + Isz + 4 + 2 * mulCost (2 * lam + 2) + mulCost (2 * lam + Isz + 2)

set_option maxHeartbeats 1000000 in
theorem smallOfC_cost (lam Isz : ℕ) (g : List (ℕ × ℕ))
    (hg : ∀ x ∈ g, 0 < x.1 ∧ x.1 < 2 ^ lam ∧ x.2 < x.1) (hI : g.length.size ≤ Isz) :
    (smallOfC g).cost ≤ g.length * groupCharge lam Isz := by
  cases g with
  | nil => simp [smallOfC]
  | cons r rs =>
    obtain ⟨g, hgdef⟩ : ∃ g, g = r :: rs := ⟨_, rfl⟩
    rw [← hgdef] at hg hI ⊢
    have hne : g ≠ [] := by rw [hgdef]; exact List.cons_ne_nil _ _
    obtain ⟨q, hq⟩ : ∃ q, q = listMax (g.map Prod.fst) := ⟨_, rfl⟩
    have hqmem : q ∈ g.map Prod.fst := hq ▸ listMax_mem _ (by simpa using hne)
    obtain ⟨y, hy, hyq⟩ := List.mem_map.mp hqmem
    have hqlt : q < 2 ^ lam := by rw [← hyq]; exact (hg y hy).2.1
    have hqpos : 0 < q := by rw [← hyq]; exact (hg y hy).1
    have sq : q.size ≤ lam := size_le_of_lt_pow hqlt
    have hle : ∀ x ∈ g, x.1 ≤ q := fun x hx => hq ▸ le_listMax _ x.1 (List.mem_map_of_mem hx)
    obtain ⟨terms, hterms⟩ : ∃ terms, terms = g.map fun x => x.2 * (q / x.1) := ⟨_, rfl⟩
    have htermlt : ∀ z ∈ terms, z < 2 ^ lam := by
      intro z hz
      rw [hterms] at hz
      obtain ⟨x, hx, rfl⟩ := List.mem_map.mp hz
      obtain ⟨h0, _, h2⟩ := hg x hx
      have h3 : x.2 * (q / x.1) ≤ x.1 * (q / x.1) := Nat.mul_le_mul_right _ h2.le
      have h4 : x.1 * (q / x.1) ≤ q := Nat.mul_div_le q x.1
      omega
    have htlen : terms.length = g.length := by rw [hterms, List.length_map]
    obtain ⟨sc, ss⟩ := sumN_cost lam g.length terms htermlt (by omega)
    rw [htlen] at sc ss
    have hmapcost : (mapC (fun x : ℕ × ℕ => do
        let s ← divN q x.1
        mulN x.2 s) g).cost ≤ g.length * (2 * mulCost (2 * lam + 2)) := by
      rw [cost_mapC]
      have h1 : (g.map fun x : ℕ × ℕ => ((do
          let s ← divN q x.1
          mulN x.2 s) : Cost ℕ).cost).sum ≤
          (g.map fun _ => 2 * mulCost (2 * lam + 2)).sum := by
        apply sum_map_le_sum_map
        intro x hx
        obtain ⟨h0, h1, h2⟩ := hg x hx
        have s1 : x.1.size ≤ lam := size_le_of_lt_pow h1
        have s2 : x.2.size ≤ lam := (Nat.size_le_size h2.le).trans s1
        have s3 : (q / x.1).size ≤ lam := (Nat.size_le_size (Nat.div_le_self _ _)).trans sq
        have m1 : mulCost (q.size + x.1.size + 2) ≤ mulCost (2 * lam + 2) :=
          mulCost_mono (by omega)
        have m2 : mulCost (x.2.size + (q / x.1).size + 2) ≤ mulCost (2 * lam + 2) :=
          mulCost_mono (by omega)
        show mulCost (q.size + x.1.size + 2) + mulCost (x.2.size + (q / x.1).size + 2) ≤
          2 * mulCost (2 * lam + 2)
        omega
      have h2 : (g.map fun _ => 2 * mulCost (2 * lam + 2)).sum =
          g.length * (2 * mulCost (2 * lam + 2)) := by simp
      omega
    have hnsize : g.length < 2 ^ g.length.size := Nat.lt_size_self _
    have stot : terms.sum.size ≤ lam + Isz := by
      apply size_le_of_lt_pow
      have hp : 1 ≤ 2 ^ lam := Nat.one_le_two_pow
      have hpowI : 2 ^ g.length.size ≤ 2 ^ Isz := Nat.pow_le_pow_right (by norm_num) hI
      calc terms.sum < g.length * 2 ^ lam + 1 := ss
        _ ≤ 2 ^ g.length.size * 2 ^ lam := by nlinarith
        _ ≤ 2 ^ Isz * 2 ^ lam := Nat.mul_le_mul_right _ hpowI
        _ = 2 ^ (lam + Isz) := by rw [← pow_add, Nat.add_comm]
    have hglen : 1 ≤ g.length := by
      rw [hgdef]
      simp
    have hcost : (smallOfC g).cost =
        g.length * (2 * q.size + 2) + ((mapC (fun x : ℕ × ℕ => do
          let s ← divN q x.1
          mulN x.2 s) g).cost + ((sumN terms).cost +
            (mulCost (terms.sum.size + q.size + 2) + 0))) := by
      rw [hterms, hq, hgdef]
      simp only [smallOfC, cost_bind, cost_tick, cost_pure, cost_modN, val_mapC, val_sumN,
        val_mulN, val_divN, val_bind]
    rw [hcost]
    have m3 : mulCost (terms.sum.size + q.size + 2) ≤ mulCost (2 * lam + Isz + 2) :=
      mulCost_mono (by omega)
    have hszle : g.length.size ≤ Isz := hI
    have e1 : g.length * groupCharge lam Isz =
        g.length * (4 * lam + Isz + 4) + g.length * (2 * mulCost (2 * lam + 2)) +
          g.length * mulCost (2 * lam + Isz + 2) := by
      simp only [groupCharge]
      ring
    have e2 : mulCost (2 * lam + Isz + 2) ≤ g.length * mulCost (2 * lam + Isz + 2) :=
      Nat.le_mul_of_pos_left _ hglen
    have e3 : g.length * (2 * q.size + 2) + g.length * (2 * lam + g.length.size + 2) ≤
        g.length * (4 * lam + Isz + 4) := by
      rw [← Nat.mul_add]
      exact Nat.mul_le_mul_left _ (by omega)
    rw [e1]
    omega

/-! ### Routing does not create records -/

theorem sum_range_ite_le (n c : ℕ) :
    ((List.range n).map fun k => if c = k then 1 else 0).sum ≤ 1 := by
  rw [sum_range_map_nat, Finset.sum_ite_eq]
  split_ifs <;> omega

theorem route_length_le {β : Type} (n : ℕ) (recs : List (ℕ × β)) :
    ((List.range n).map fun k =>
      ((recs.filter fun r => r.1 = k).map Prod.snd).length).sum ≤ recs.length := by
  induction recs with
  | nil => simp
  | cons r rs ih =>
    have hstep : ((List.range n).map fun k =>
        (((r :: rs).filter fun x => x.1 = k).map Prod.snd).length) =
        (List.range n).map fun k => (if r.1 = k then 1 else 0) +
          ((rs.filter fun x => x.1 = k).map Prod.snd).length := by
      apply List.map_congr_left
      intro k _
      by_cases hk : r.1 = k
      · simp [hk]
        omega
      · simp [hk]
    rw [hstep, sum_map_add_nat, List.length_cons]
    have := sum_range_ite_le n r.1
    omega

/-! ### The block -/

/-- The explicit cost bound of the block factorizer, for `I` incidences, a
block of `t ≤ ℓ` terms, `c` listed primes, and numbers of at most `lam`
bits. -/
def factorBound (c I t ℓ lam : ℕ) : ℕ :=
  sieveBound c I t lam +
  (t * (4 * lam + 4 + t.size * (4 * mulCost (3 * lam + 7)) +
      lam * (3 * mulCost (3 * lam + 2))) +
    I * (7 * mulCost (3 * lam + 2) + 2 * (mulCost (2 * lam + 2) * (2 * lam + 2).size))) +
  (I * (6 * lam + 6) + (ℓ + 1)) * (I + (ℓ + 1)).size +
  I * groupCharge lam I.size

set_option maxHeartbeats 2000000 in
/-- **Cost of the block factorizer**, for any `lam` bounding the bit lengths
of the denominators and of the block length. -/
theorem blockFactorC_cost (ℓ A a s t lam : ℕ) (hA : Odd A) (ha : a = 2 ^ s) (hs : 0 < s)
    (ht : 0 < t) (htl : t ≤ ℓ) (hlam : (A + a * t).size ≤ lam) (hℓ : ℓ.size ≤ lam) :
    (blockFactorC ℓ (oddPrimes ℓ) A a t).cost ≤
      factorBound (oddPrimes ℓ).length (incidences (oddPrimes ℓ) A a t) t ℓ lam := by
  obtain ⟨I, hI⟩ : ∃ I, I = incidences (oddPrimes ℓ) A a t := ⟨_, rfl⟩
  rw [← hI]
  have hctx : ∀ p ∈ oddPrimes ℓ, p.Prime := fun p hp => ((mem_oddPrimes ℓ p).mp hp).2.1
  have hctx2 : ∀ p ∈ oddPrimes ℓ, p.Prime ∧ p ≠ 2 :=
    fun p hp => ((mem_oddPrimes ℓ p).mp hp).2
  have hnd : (oddPrimes ℓ).Nodup := List.Nodup.filter _ List.nodup_range
  have hcomplete : ∀ r : ℕ, r.Prime → r ≠ 2 → r < t → r ∈ oddPrimes ℓ :=
    fun r hr h2 hrt => (mem_oddPrimes ℓ r).mpr ⟨by omega, hr, h2⟩
  have hApos := hA.pos
  have hapos : 0 < a := by rw [ha]; positivity
  have hpowlam : 2 ^ (A + a * t).size ≤ 2 ^ lam := Nat.pow_le_pow_right (by norm_num) hlam
  obtain ⟨_, R2, _, _⟩ := stage1C_spec (oddPrimes ℓ) A a s t hA ha hs hctx hnd hcomplete t 0
    (by omega)
  obtain ⟨sc, sl⟩ := stage1C_cost (oddPrimes ℓ) A a s t lam (mulCost (3 * lam + 2))
    (mulCost (3 * lam + 7)) (mulCost (2 * lam + 2) * (2 * lam + 2).size) hA ha hs hctx hnd
    hlam (le_refl _) (le_refl _) (le_refl _) t 0 (by omega)
  rw [← List.range_eq_range'] at R2 sc sl
  have hIdef : ((List.range t).map fun j =>
      ((oddPrimes ℓ).filter fun p => p ∣ A + a * j).length).sum = I := by
    rw [hI]
    rfl
  rw [hIdef] at sc sl
  obtain ⟨out, hout⟩ : ∃ out, out = (stage1C A a t 0 ((List.range t).map fun j =>
      (oddPrimes ℓ).filter fun p => p ∣ A + a * j)).val := ⟨_, rfl⟩
  rw [← hout] at R2 sl
  obtain ⟨grp, hgrpdef⟩ : ∃ grp : ℕ → List (ℕ × ℕ),
      grp = fun k => (out.2.filter fun r => r.1 = k).map Prod.snd := ⟨_, rfl⟩
  have hgk : ∀ k, grp k = (out.2.filter fun r => r.1 = k).map Prod.snd :=
    fun k => by rw [hgrpdef]
  -- every record consists of three numbers below `2^lam`
  have hrec : ∀ r ∈ out.2, 0 < r.2.1 ∧ r.2.1 < 2 ^ lam ∧ r.2.2 < r.2.1 ∧ r.1 ≤ r.2.1 := by
    intro r hrm
    obtain ⟨r1, ⟨v, hv1, hv⟩, r3, j, hj, hjd⟩ := R2 r hrm
    have hpos : 0 < r.2.1 := by
      rw [hv]
      exact pow_pos (hctx r.1 r1).pos v
    have hle : r.2.1 ≤ A + a * t := by
      have h1 : r.2.1 ≤ A + a * j := Nat.le_of_dvd (by omega) hjd
      have h2 : a * j ≤ a * t := Nat.mul_le_mul_left a hj.le
      omega
    have hlt : r.2.1 < 2 ^ lam :=
      lt_of_le_of_lt hle (lt_of_lt_of_le (Nat.lt_size_self _) hpowlam)
    have hkey : r.1 ≤ r.2.1 := by
      rw [hv]
      exact Nat.le_self_pow (by omega) _
    exact ⟨hpos, hlt, r3, hkey⟩
  -- cost of the grouping step
  have hgrplen : ∀ k, (grp k).length ≤ I := by
    intro k
    rw [hgk k, List.length_map, ← sl]
    exact List.length_filter_le _ _
  have hgrpcost : ∀ k, (smallOfC (grp k)).cost ≤ (grp k).length * groupCharge lam I.size := by
    intro k
    apply smallOfC_cost lam I.size (grp k) _ (Nat.size_le_size (hgrplen k))
    intro x hx
    rw [hgk k] at hx
    obtain ⟨r, hr, rfl⟩ := List.mem_map.mp hx
    obtain ⟨hrm, _⟩ := List.mem_filter.mp hr
    obtain ⟨hpos, hlt, r3, _⟩ := hrec r hrm
    exact ⟨hpos, hlt, r3⟩
  have hsmall : (mapC smallOfC ((List.range (ℓ + 1)).map grp)).cost ≤
      I * groupCharge lam I.size := by
    rw [cost_mapC, List.map_map]
    have h1 : ((List.range (ℓ + 1)).map ((fun x => (smallOfC x).cost) ∘ grp)).sum ≤
        ((List.range (ℓ + 1)).map fun k => (grp k).length * groupCharge lam I.size).sum :=
      sum_map_le_sum_map _ _ _ fun k _ => hgrpcost k
    have h2 : ((List.range (ℓ + 1)).map fun k => (grp k).length * groupCharge lam I.size).sum =
        ((List.range (ℓ + 1)).map fun k => (grp k).length).sum * groupCharge lam I.size := by
      rw [List.sum_map_mul_right]
    have h3 : ((List.range (ℓ + 1)).map fun k => (grp k).length).sum ≤ I := by
      have h4 := route_length_le (ℓ + 1) out.2
      rw [sl] at h4
      have h5 : ((List.range (ℓ + 1)).map fun k => (grp k).length) =
          (List.range (ℓ + 1)).map fun k =>
            ((out.2.filter fun r => r.1 = k).map Prod.snd).length :=
        List.map_congr_left fun k _ => by rw [hgk k]
      rw [h5]
      exact h4
    have h6 : ((List.range (ℓ + 1)).map fun k => (grp k).length).sum * groupCharge lam I.size ≤
        I * groupCharge lam I.size := Nat.mul_le_mul_right _ h3
    omega
  -- cost of routing the records by prime
  have hroute := cost_routeC_le (ℓ + 1) (fun x : ℕ × ℕ => x.1.size + x.2.size) out.2
    (6 * lam + 6) (by
      intro r hrm
      obtain ⟨_, hlt, r3, hkey⟩ := hrec r hrm
      have s1 : r.2.1.size ≤ lam := size_le_of_lt_pow hlt
      have s2 : r.2.2.size ≤ lam := (Nat.size_le_size r3.le).trans s1
      have s3 : r.1.size ≤ lam := (Nat.size_le_size hkey).trans s1
      omega)
  rw [sl] at hroute
  -- cost of the sieve
  have hsieve := sieveBlockC_cost (oddPrimes ℓ) A a s t lam ha hctx2
    (fun p hp => (Nat.size_le_size ((mem_oddPrimes ℓ p).mp hp).1).trans hℓ)
    ((Nat.size_le_size (Nat.le_add_right A (a * t))).trans hlam)
    ((Nat.size_le_size (by
      have := Nat.le_mul_of_pos_right a ht
      omega)).trans hlam)
    ((Nat.size_le_size (by
      have := Nat.le_mul_of_pos_left t hapos
      omega)).trans hlam)
  rw [← hI] at hsieve
  have hcost : (blockFactorC ℓ (oddPrimes ℓ) A a t).cost =
      (sieveBlockC (oddPrimes ℓ) A a t).cost +
      ((stage1C A a t 0 ((List.range t).map fun j =>
          (oddPrimes ℓ).filter fun p => p ∣ A + a * j)).cost +
      ((routeC (ℓ + 1) (fun x : ℕ × ℕ => x.1.size + x.2.size) out.2).cost +
      ((mapC smallOfC ((List.range (ℓ + 1)).map grp)).cost + 0))) := by
    rw [hgrpdef, hout]
    simp only [blockFactorC, cost_bind, val_routeC, cost_pure,
      sieveBlockC_val (oddPrimes ℓ) A a s t ha hctx2]
  rw [hcost]
  simp only [factorBound]
  omega

end BBP
