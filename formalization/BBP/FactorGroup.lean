import BBP.Factor
import Mathlib.Algebra.BigOperators.Group.List.Lemmas
import Mathlib.Algebra.BigOperators.Intervals

/-!
# Grouping prime-power fractions by prime

Helpers for the block factorizer:

* `route_sum`: routing records by key does not change the sum of a
  quantity attached to the records;
* `smallOfC`: the fractions of one prime are added over the largest power
  present, giving one fraction that is congruent to their sum modulo the
  integers;
* `prod_dvd_of_pairwise_coprime`, `rough_coprime`: the divisibility facts
  that make the moduli of a block multiply to a divisor of its least
  common denominator.
-/

namespace BBP

open Cost

theorem sum_range_map (n : ℕ) (g : ℕ → ℚ) :
    ((List.range n).map g).sum = ∑ i ∈ Finset.range n, g i := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [List.range_succ, List.map_append, List.sum_append, ih, Finset.sum_range_succ]
    simp

/-- Routing by key preserves sums. -/
theorem route_sum {β : Type} (n : ℕ) (f : β → ℚ) (recs : List (ℕ × β))
    (hkey : ∀ r ∈ recs, r.1 < n) :
    (recs.map fun r => f r.2).sum =
      ∑ k ∈ Finset.range n, ((recs.filter fun r => r.1 = k).map fun r => f r.2).sum := by
  induction recs with
  | nil => simp
  | cons r rs ih =>
    have hr : r.1 < n := hkey r (by simp)
    have ih' := ih fun x hx => hkey x (by simp [hx])
    have hstep : ∀ k, (((r :: rs).filter fun x => x.1 = k).map fun x => f x.2).sum =
        (if r.1 = k then f r.2 else 0) +
          ((rs.filter fun x => x.1 = k).map fun x => f x.2).sum := by
      intro k
      by_cases hk : r.1 = k
      · simp [hk]
      · simp [hk]
    simp only [List.map_cons, List.sum_cons, hstep, Finset.sum_add_distrib, ← ih']
    rw [Finset.sum_ite_eq (Finset.range n) r.1 fun _ => f r.2, if_pos (Finset.mem_range.mpr hr)]

/-! ### The largest element of a list -/

def listMax : List ℕ → ℕ
  | [] => 0
  | x :: xs => max x (listMax xs)

theorem le_listMax (l : List ℕ) : ∀ x ∈ l, x ≤ listMax l := by
  induction l with
  | nil => simp
  | cons y ys ih =>
    intro x hx
    rcases List.mem_cons.mp hx with rfl | hx
    · exact le_max_left _ _
    · exact (ih x hx).trans (le_max_right _ _)

theorem listMax_mem (l : List ℕ) (hne : l ≠ []) : listMax l ∈ l := by
  induction l with
  | nil => exact absurd rfl hne
  | cons y ys ih =>
    by_cases hys : ys = []
    · subst hys
      simp [listMax]
    · have h := ih hys
      simp only [listMax]
      rcases max_choice y (listMax ys) with h1 | h1
      · rw [h1]
        exact List.mem_cons_self
      · rw [h1]
        exact List.mem_cons_of_mem _ h

/-! ### One fraction per prime -/

def sumN : List ℕ → Cost ℕ
  | [] => pure 0
  | x :: xs => do
    let s ← sumN xs
    addN x s

@[simp] theorem val_sumN (l : List ℕ) : (sumN l).val = l.sum := by
  induction l with
  | nil => rfl
  | cons x xs ih => simp [sumN, ih]

/-- Add the fractions `α/pv` of one prime over the largest power `q`. -/
def smallOfC (g : List (ℕ × ℕ)) : Cost (List (ℕ × ℕ)) :=
  match g with
  | [] => pure []
  | r :: rs => do
    let _ ← tick ((r :: rs).length * (2 * (listMax ((r :: rs).map Prod.fst)).size + 2))
    let terms ← mapC (fun x => do
      let s ← divN (listMax ((r :: rs).map Prod.fst)) x.1
      mulN x.2 s) (r :: rs)
    let total ← sumN terms
    let c ← modN total (listMax ((r :: rs).map Prod.fst))
    pure [(c, listMax ((r :: rs).map Prod.fst))]

theorem smallOfC_nil : (smallOfC []).val = [] := rfl

theorem smallOfC_val (g : List (ℕ × ℕ)) (hne : g ≠ []) :
    (smallOfC g).val =
      [((g.map fun x => x.2 * (listMax (g.map Prod.fst) / x.1)).sum %
          listMax (g.map Prod.fst), listMax (g.map Prod.fst))] := by
  cases g with
  | nil => exact absurd rfl hne
  | cons r rs =>
    simp only [smallOfC, val_bind, val_pure, val_mapC, val_sumN, val_modN, val_mulN, val_divN]

/-- A sum of fractions whose denominators divide `q` is the fraction with
the scaled numerators over `q`. -/
theorem scaled_sum (q : ℕ) (hq : 0 < q) (g : List (ℕ × ℕ)) (hdvd : ∀ x ∈ g, x.1 ∣ q)
    (hpos : ∀ x ∈ g, 0 < x.1) :
    (g.map fun x => (x.2 : ℚ) / x.1).sum =
      (((g.map fun x => x.2 * (q / x.1)).sum : ℕ) : ℚ) / q := by
  induction g with
  | nil => simp
  | cons x xs ih =>
    have ih' := ih (fun y hy => hdvd y (by simp [hy])) (fun y hy => hpos y (by simp [hy]))
    have hx : x.1 ∣ q := hdvd x (by simp)
    have hx0 : 0 < x.1 := hpos x (by simp)
    have hqq : (q : ℚ) ≠ 0 := by exact_mod_cast hq.ne'
    have hxq : (x.1 : ℚ) ≠ 0 := by exact_mod_cast hx0.ne'
    have hdiv : ((q / x.1 : ℕ) : ℚ) = (q : ℚ) / x.1 := by
      rw [Nat.cast_div hx hxq]
    simp only [List.map_cons, List.sum_cons, ih']
    push_cast
    rw [hdiv]
    field_simp

/-- **One prime.** If every record of a nonempty group is a power of the
same prime, the single returned fraction has the largest power as its
denominator and is congruent to the sum of the group modulo the integers. -/
theorem smallOfC_spec (p : ℕ) (hp : p.Prime) (g : List (ℕ × ℕ)) (hne : g ≠ [])
    (hg : ∀ x ∈ g, (∃ v : ℕ, 1 ≤ v ∧ x.1 = p ^ v) ∧ x.2 < x.1) :
    ∃ c q : ℕ, (smallOfC g).val = [(c, q)] ∧ c < q ∧ 2 ≤ q ∧
      (∃ v : ℕ, 1 ≤ v ∧ q = p ^ v) ∧ q ∈ g.map Prod.fst ∧
      ∃ z : ℤ, (g.map fun x => (x.2 : ℚ) / x.1).sum - (c : ℚ) / q = z := by
  obtain ⟨q, hq⟩ : ∃ q, q = listMax (g.map Prod.fst) := ⟨_, rfl⟩
  have hmapne : g.map Prod.fst ≠ [] := by simpa using hne
  have hqmem : q ∈ g.map Prod.fst := hq ▸ listMax_mem _ hmapne
  obtain ⟨y, hy, hyq⟩ := List.mem_map.mp hqmem
  obtain ⟨⟨vq, hvq1, hvq⟩, _⟩ := hg y hy
  have hqpow : q = p ^ vq := by rw [← hyq, hvq]
  have hq2 : 2 ≤ q := by
    rw [hqpow]
    calc 2 ≤ p := hp.two_le
      _ = p ^ 1 := (pow_one p).symm
      _ ≤ p ^ vq := Nat.pow_le_pow_right hp.pos hvq1
  have hqpos : 0 < q := by omega
  have hdvd : ∀ x ∈ g, x.1 ∣ q := by
    intro x hx
    obtain ⟨⟨v, _, hv⟩, _⟩ := hg x hx
    have hle : x.1 ≤ q := hq ▸ le_listMax _ x.1 (List.mem_map_of_mem hx)
    rw [hv, hqpow] at hle ⊢
    exact Nat.pow_dvd_pow p ((Nat.pow_le_pow_iff_right hp.one_lt).mp hle)
  have hpos : ∀ x ∈ g, 0 < x.1 := by
    intro x hx
    obtain ⟨⟨v, _, hv⟩, _⟩ := hg x hx
    rw [hv]
    exact pow_pos hp.pos v
  obtain ⟨total, htotal⟩ : ∃ total, total = (g.map fun x => x.2 * (q / x.1)).sum := ⟨_, rfl⟩
  refine ⟨total % q, q, ?_, Nat.mod_lt _ hqpos, hq2, ⟨vq, hvq1, hqpow⟩, hqmem, ?_⟩
  · rw [smallOfC_val g hne, ← hq, ← htotal]
  · refine ⟨((total / q : ℕ) : ℤ), ?_⟩
    rw [scaled_sum q hqpos g hdvd hpos, ← htotal]
    have hqq : (q : ℚ) ≠ 0 := by exact_mod_cast hqpos.ne'
    have hdm : (total : ℚ) = ((total % q : ℕ) : ℚ) + (q : ℚ) * ((total / q : ℕ) : ℚ) := by
      have h := Nat.mod_add_div total q
      exact_mod_cast h.symm
    rw [hdm, Int.cast_natCast]
    field_simp
    ring

/-! ### Divisibility helpers -/

theorem prod_dvd_of_pairwise_coprime (D : ℕ) :
    ∀ l : List ℕ, l.Pairwise Nat.Coprime → (∀ x ∈ l, x ∣ D) → l.prod ∣ D := by
  intro l
  induction l with
  | nil => intro _ _; simp
  | cons x xs ih =>
    intro hpw hdvd
    obtain ⟨hx, hxs⟩ := List.pairwise_cons.mp hpw
    have h1 : x ∣ D := hdvd x (by simp)
    have h2 : xs.prod ∣ D := ih hxs fun y hy => hdvd y (by simp [hy])
    have hco : Nat.Coprime x xs.prod := Nat.coprime_list_prod_right_iff.mpr hx
    rw [List.prod_cons]
    exact hco.mul_dvd_of_dvd_of_dvd h1 h2

/-- Parts of two different denominators of a block that are free of the
sieved primes are coprime. -/
theorem rough_coprime (ctx : List ℕ) (A a s t i j M M' : ℕ) (hA : Odd A) (ha : a = 2 ^ s)
    (hs : 0 < s) (hcomplete : ∀ r : ℕ, r.Prime → r ≠ 2 → r < t → r ∈ ctx)
    (hj : j < t) (hij : i < j)
    (hM : M ∣ A + a * i) (hM' : M' ∣ A + a * j) (hfree : ∀ p ∈ ctx, ¬ p ∣ M) :
    Nat.Coprime M M' := by
  apply Nat.coprime_of_dvd
  intro r hr hrM hrM'
  have hri : r ∣ A + a * i := hrM.trans hM
  have hrj : r ∣ A + a * j := hrM'.trans hM'
  have heven : Even (a * i) := by
    rw [ha]
    exact (Nat.even_pow.mpr ⟨even_two, hs.ne'⟩).mul_right i
  have hodd : Odd (A + a * i) := hA.add_even heven
  have hr2 : r ≠ 2 := by
    rintro rfl
    exact (Nat.not_even_iff_odd.mpr hodd) (even_iff_two_dvd.mpr hri)
  have hdiff : r ∣ a * (j - i) := by
    have h1 : A + a * j = (A + a * i) + a * (j - i) := by
      have h2 : a * j = a * i + a * (j - i) := by
        rw [← Nat.mul_add]
        congr 1
        omega
      omega
    rw [h1] at hrj
    exact (Nat.dvd_add_right hri).mp hrj
  have hco : Nat.Coprime r a := by
    rw [ha]
    exact Nat.Coprime.pow_right s ((Nat.coprime_primes hr Nat.prime_two).mpr hr2)
  have hrd : r ∣ j - i := hco.dvd_of_dvd_mul_left hdiff
  have hle : r ≤ j - i := Nat.le_of_dvd (by omega) hrd
  exact hfree r (hcomplete r hr hr2 (by omega)) hrM

end BBP
