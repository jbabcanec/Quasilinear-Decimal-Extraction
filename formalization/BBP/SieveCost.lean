import BBP.Incidence

/-!
# Bit cost of the block sieve and of the list of primes

`sieveBlockC_cost` bounds the block sieve by one first-index computation
per listed prime, a linear charge per incidence record, and one sort of the
records. `primesUpToC_cost` bounds the list of the primes up to `x` by
`O(x s³)` for any `s ≥ size x`. Both programs are defined in `Sieve.lean`.
-/

namespace BBP

open Cost

/-! ### Routing keeps every record -/

theorem sum_range_ite_eq (n c : ℕ) (hc : c < n) :
    ((List.range n).map fun k => if c = k then 1 else 0).sum = 1 := by
  rw [sum_range_map_nat, Finset.sum_ite_eq, if_pos (Finset.mem_range.mpr hc)]

theorem route_length_eq {β : Type} (n : ℕ) (recs : List (ℕ × β))
    (hkey : ∀ r ∈ recs, r.1 < n) :
    ((List.range n).map fun k =>
      ((recs.filter fun r => r.1 = k).map Prod.snd).length).sum = recs.length := by
  induction recs with
  | nil => simp
  | cons r rs ih =>
    have hr := hkey r (by simp)
    have ih' := ih fun x hx => hkey x (by simp [hx])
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
    rw [hstep, sum_map_add_nat, List.length_cons, ih', sum_range_ite_eq n r.1 hr]
    omega

/-! ### Records of one prime -/

theorem emitC_cost (p t lam : ℕ) (hp : p.size ≤ lam) (ht : t.size ≤ lam) :
    ∀ fuel j : ℕ, j.size ≤ lam + 1 →
      (emitC p t fuel j).cost ≤
        (emitC p t fuel j).val.length * (4 * lam + 5) + (2 * lam + 3) := by
  intro fuel
  induction fuel with
  | zero =>
    intro j _
    simp [emitC]
  | succ fuel ih =>
    intro j hj
    by_cases hlt : j < t
    · have hjs : j.size ≤ lam := (Nat.size_le_size hlt.le).trans ht
      have hnext : (j + p).size ≤ lam + 1 := by
        apply size_le_of_lt_pow
        have h1 : j < 2 ^ lam := Nat.size_le.mp hjs
        have h2 : p < 2 ^ lam := Nat.size_le.mp hp
        rw [pow_succ]
        omega
      have ih' := ih (j + p) hnext
      rw [emitC_cost_of_lt p t fuel j hlt, emitC_val_of_lt p t fuel j hlt, List.length_cons]
      have e : ((emitC p t fuel (j + p)).val.length + 1) * (4 * lam + 5) =
          (emitC p t fuel (j + p)).val.length * (4 * lam + 5) + (4 * lam + 5) := by ring
      omega
    · rw [emitC_cost_of_not_lt p t fuel j hlt, emitC_val_of_not_lt p t fuel j hlt]
      simp only [List.length_nil, Nat.zero_mul, Nat.zero_add]
      omega

/-! ### The first index -/

/-- The charge for the first index of one prime. -/
def firstCharge (lam : ℕ) : ℕ :=
  3 * mulCost (2 * lam + 2) + mulCost (3 * lam + 2) +
    mulCost (2 * lam + 2) * (2 * lam + 2).size + (2 * lam + 2)

theorem firstIndexC_cost (A a p lam : ℕ) (hp0 : 0 < p) (hA : A.size ≤ lam)
    (ha : a.size ≤ lam) (hp : p.size ≤ lam) : (firstIndexC A a p).cost ≤ firstCharge lam := by
  have hcost : (firstIndexC A a p).cost =
      mulCost (A.size + p.size + 2) + (mulCost (a.size + p.size + 2) +
        (mulCost ((a % p).size + p.size + 2) * ((a % p).size + p.size + 2).size +
          (p.size + (A % p).size + 2 +
            (mulCost ((p - A % p).size + (natInv (a % p) p).size + 2) +
              mulCost (((p - A % p) * natInv (a % p) p).size + p.size + 2))))) := rfl
  rw [hcost]
  have s1 : (a % p).size ≤ lam := (Nat.size_le_size (Nat.mod_lt a hp0).le).trans hp
  have s2 : (A % p).size ≤ lam := (Nat.size_le_size (Nat.mod_lt A hp0).le).trans hp
  have s3 : (p - A % p).size ≤ lam := (Nat.size_le_size (Nat.sub_le _ _)).trans hp
  have s4 : (natInv (a % p) p).size ≤ lam :=
    (Nat.size_le_size (natInv_lt _ p hp0).le).trans hp
  have s5 : ((p - A % p) * natInv (a % p) p).size ≤ 2 * lam := by
    have := size_mul_le (p - A % p) (natInv (a % p) p)
    omega
  have m1 : mulCost (A.size + p.size + 2) ≤ mulCost (2 * lam + 2) := mulCost_mono (by omega)
  have m2 : mulCost (a.size + p.size + 2) ≤ mulCost (2 * lam + 2) := mulCost_mono (by omega)
  have m3 : mulCost ((a % p).size + p.size + 2) * ((a % p).size + p.size + 2).size ≤
      mulCost (2 * lam + 2) * (2 * lam + 2).size :=
    Nat.mul_le_mul (mulCost_mono (by omega)) (Nat.size_le_size (by omega))
  have m4 : mulCost ((p - A % p).size + (natInv (a % p) p).size + 2) ≤
      mulCost (2 * lam + 2) := mulCost_mono (by omega)
  have m5 : mulCost (((p - A % p) * natInv (a % p) p).size + p.size + 2) ≤
      mulCost (3 * lam + 2) := mulCost_mono (by omega)
  simp only [firstCharge]
  omega

/-! ### All records of a block -/

theorem sieveRecsC_cost (A a t lam : ℕ) (hA : A.size ≤ lam) (ha : a.size ≤ lam)
    (ht : t.size ≤ lam) :
    ∀ ctx : List ℕ, (∀ p ∈ ctx, 0 < p ∧ p.size ≤ lam) →
      (sieveRecsC A a t ctx).cost ≤
        ctx.length * (firstCharge lam + (2 * lam + 3)) +
          (sieveRecsC A a t ctx).val.length * (4 * lam + 5) := by
  intro ctx
  induction ctx with
  | nil =>
    intro _
    simp [sieveRecsC]
  | cons p ps ih =>
    intro h
    obtain ⟨hp0, hp⟩ := h p (by simp)
    have ih' := ih fun q hq => h q (by simp [hq])
    have hfirst := firstIndexC_cost A a p lam hp0 hA ha hp
    have hj : (firstIndexC A a p).val.size ≤ lam + 1 := by
      have h1 : (firstIndexC A a p).val < p := by
        rw [firstIndexC_val]
        exact Nat.mod_lt _ hp0
      have := (Nat.size_le_size h1.le).trans hp
      omega
    have hemit := emitC_cost p t lam hp ht t (firstIndexC A a p).val hj
    rw [sieveRecsC_cons_cost, sieveRecsC_cons_val, List.length_append, List.length_cons]
    have e1 : (ps.length + 1) * (firstCharge lam + (2 * lam + 3)) =
        ps.length * (firstCharge lam + (2 * lam + 3)) + (firstCharge lam + (2 * lam + 3)) := by
      ring
    have e2 : ((emitC p t t (firstIndexC A a p).val).val.length +
        (sieveRecsC A a t ps).val.length) * (4 * lam + 5) =
        (emitC p t t (firstIndexC A a p).val).val.length * (4 * lam + 5) +
          (sieveRecsC A a t ps).val.length * (4 * lam + 5) := by ring
    rw [e1, e2]
    omega

/-- The sieve writes one record per incidence. -/
theorem sieveRecsC_length (A a s t : ℕ) (ha : a = 2 ^ s) (ctx : List ℕ)
    (hctx : ∀ p ∈ ctx, p.Prime ∧ p ≠ 2) :
    (sieveRecsC A a t ctx).val.length = incidences ctx A a t := by
  have hkeys : ∀ r ∈ (sieveRecsC A a t ctx).val, r.1 < t :=
    fun r hr => (sieveRecsC_mem A a t ctx r hr).1
  rw [← route_length_eq t _ hkeys, incidences]
  apply congrArg List.sum
  apply List.map_congr_left
  intro j hj
  rw [sieveRecsC_filter A a s t j ha (List.mem_range.mp hj) ctx hctx]

/-! ### The block sieve -/

/-- The cost bound of the block sieve for `c` listed primes, `I` incidences,
`t` terms, and numbers of at most `lam` bits. -/
def sieveBound (c I t lam : ℕ) : ℕ :=
  c * (firstCharge lam + (2 * lam + 3)) + I * (4 * lam + 5) +
    (I * (2 * lam + 2) + t) * (I + t).size

theorem sieveBlockC_cost (ctx : List ℕ) (A a s t lam : ℕ) (ha : a = 2 ^ s)
    (hctx : ∀ p ∈ ctx, p.Prime ∧ p ≠ 2) (hsz : ∀ p ∈ ctx, p.size ≤ lam)
    (hA : A.size ≤ lam) (hasz : a.size ≤ lam) (ht : t.size ≤ lam) :
    (sieveBlockC ctx A a t).cost ≤ sieveBound ctx.length (incidences ctx A a t) t lam := by
  have hlen := sieveRecsC_length A a s t ha ctx hctx
  have hrecs := sieveRecsC_cost A a t lam hA hasz ht ctx
    fun p hp => ⟨(hctx p hp).1.pos, hsz p hp⟩
  have hroute := cost_routeC_le t Nat.size (sieveRecsC A a t ctx).val (2 * lam + 2) (by
    intro r hr
    obtain ⟨h1, h2⟩ := sieveRecsC_mem A a t ctx r hr
    have s1 : r.1.size ≤ lam := (Nat.size_le_size h1.le).trans ht
    have s2 := hsz r.2 h2
    omega)
  rw [hlen] at hrecs hroute
  have hcost : (sieveBlockC ctx A a t).cost =
      (sieveRecsC A a t ctx).cost + (routeC t Nat.size (sieveRecsC A a t ctx).val).cost := rfl
  rw [hcost]
  simp only [sieveBound]
  omega

/-! ### The list of primes -/

theorem multiplesC_length (x d : ℕ) :
    (multiplesC x d).val.length = if d < 2 then 0 else x / d - 1 := by
  rw [multiplesC_val]
  split_ifs <;> simp

theorem multiplesC_cost_eq (x d : ℕ) (h : ¬ d < 2) :
    (multiplesC x d).cost = mulCost (x.size + d.size + 2) +
      ((List.range' 2 (x / d - 1)).map fun k => mulCost (d.size + k.size + 2)).sum := by
  unfold multiplesC
  rw [if_neg h]
  simp only [cost_bind, cost_divN, val_divN, cost_mapC, cost_mulN, cost_pure, Nat.add_zero]

theorem multiplesC_cost (x d s : ℕ) (hs : x.size ≤ s) (hd : d ≤ x) :
    (multiplesC x d).cost ≤ ((multiplesC x d).val.length + 1) * mulCost (2 * s + 2) := by
  by_cases h : d < 2
  · have h0 : (multiplesC x d).cost = 0 := by
      unfold multiplesC
      rw [if_pos h]
      rfl
    rw [h0]
    exact Nat.zero_le _
  · have hds : d.size ≤ s := (Nat.size_le_size hd).trans hs
    rw [multiplesC_cost_eq x d h, multiplesC_length, if_neg h]
    have h1 : mulCost (x.size + d.size + 2) ≤ mulCost (2 * s + 2) := mulCost_mono (by omega)
    have h2 : ((List.range' 2 (x / d - 1)).map fun k => mulCost (d.size + k.size + 2)).sum ≤
        ((List.range' 2 (x / d - 1)).map fun _ => mulCost (2 * s + 2)).sum := by
      apply sum_map_le_sum_map
      intro k hk
      rw [List.mem_range'_1] at hk
      have hkx : k ≤ x := by
        have := Nat.div_le_self x d
        omega
      have hks : k.size ≤ s := (Nat.size_le_size hkx).trans hs
      exact mulCost_mono (by omega)
    have h3 : ((List.range' 2 (x / d - 1)).map fun _ => mulCost (2 * s + 2)).sum =
        (x / d - 1) * mulCost (2 * s + 2) := by simp
    have e : (x / d - 1 + 1) * mulCost (2 * s + 2) =
        (x / d - 1) * mulCost (2 * s + 2) + mulCost (2 * s + 2) := by ring
    rw [e]
    omega

/-- The prime sieve writes at most `s x` records. -/
theorem composites_length_le (x s : ℕ) (hs : x.size ≤ s) :
    ((List.range (x + 1)).map fun d => (multiplesC x d).val.length).sum ≤ s * x := by
  have hx : x < 2 ^ s := Nat.size_le.mp hs
  have h1 : ((List.range (x + 1)).map fun d => (multiplesC x d).val.length).sum ≤
      ((List.range (x + 1)).map fun d => if 1 ≤ d ∧ d < 2 ^ s then x / d else 0).sum := by
    apply sum_map_le_sum_map
    intro d hd
    rw [List.mem_range] at hd
    rw [multiplesC_length]
    by_cases h2 : d < 2
    · rw [if_pos h2]
      exact Nat.zero_le _
    · rw [if_neg h2, if_pos ⟨by omega, by omega⟩]
      exact Nat.sub_le _ _
  have h2 : ((List.range (x + 1)).map fun d => if 1 ≤ d ∧ d < 2 ^ s then x / d else 0).sum ≤
      ∑ d ∈ Finset.Ico 1 (2 ^ s), x / d := by
    rw [sum_range_map_nat, ← Finset.sum_filter]
    apply Finset.sum_le_sum_of_subset
    intro d hd
    rw [Finset.mem_filter] at hd
    exact Finset.mem_Ico.mpr hd.2
  exact h1.trans (h2.trans (harmonic_dyadic x s))

/-- **Cost of the list of primes**, for any `s ≥ size x`. -/
theorem primesUpToC_cost (x s : ℕ) (hs : x.size ≤ s) :
    (primesUpToC x).cost ≤
      (s * x + (x + 1)) * mulCost (2 * s + 2) +
        (s * x * (s + 2) + (x + 1)) * (s * x + (x + 1)).size + (x + 1) * (x.size + 2) := by
  obtain ⟨recs, hrecs⟩ : ∃ recs,
      recs = ((List.range (x + 1)).map fun d => (multiplesC x d).val).flatten := ⟨_, rfl⟩
  have hcost : (primesUpToC x).cost =
      ((List.range (x + 1)).map fun d => (multiplesC x d).cost).sum +
        ((routeC (x + 1) (fun _ : Unit => 0) recs).cost + ((x + 1) * (x.size + 2) + 0)) := by
    rw [hrecs]
    simp only [primesUpToC, cost_bind, cost_mapC, val_mapC, cost_tick, cost_pure]
  have hR : recs.length =
      ((List.range (x + 1)).map fun d => (multiplesC x d).val.length).sum := by
    rw [hrecs, List.length_flatten, List.map_map]
    rfl
  have hRle : recs.length ≤ s * x := by
    rw [hR]
    exact composites_length_le x s hs
  have hmult : ((List.range (x + 1)).map fun d => (multiplesC x d).cost).sum ≤
      (recs.length + (x + 1)) * mulCost (2 * s + 2) := by
    have h1 : ((List.range (x + 1)).map fun d => (multiplesC x d).cost).sum ≤
        ((List.range (x + 1)).map fun d =>
          ((multiplesC x d).val.length + 1) * mulCost (2 * s + 2)).sum :=
      sum_map_le_sum_map _ _ _ fun d hd =>
        multiplesC_cost x d s hs (by have := List.mem_range.mp hd; omega)
    have h2 : ((List.range (x + 1)).map fun d =>
          ((multiplesC x d).val.length + 1) * mulCost (2 * s + 2)).sum =
        (((List.range (x + 1)).map fun d => (multiplesC x d).val.length).sum + (x + 1)) *
          mulCost (2 * s + 2) := by
      rw [List.sum_map_mul_right, sum_map_add_nat]
      simp
    rw [hR]
    omega
  have hroute := cost_routeC_le (x + 1) (fun _ : Unit => 0) recs (s + 2) (by
    intro r hr
    rw [hrecs] at hr
    obtain ⟨d, k, _, _, _, hkq, hdk⟩ := (mem_composites x r.1).mp ⟨r, hr, rfl⟩
    have h1 : k * d ≤ x := Nat.mul_le_of_le_div d k x hkq
    have h2 : r.1 ≤ x := by
      rw [← hdk, Nat.mul_comm]
      exact h1
    have h3 : r.1.size ≤ s := (Nat.size_le_size h2).trans hs
    omega)
  have r1 : recs.length * (s + 2) ≤ s * x * (s + 2) := Nat.mul_le_mul_right _ hRle
  have r2 : (recs.length + (x + 1)).size ≤ (s * x + (x + 1)).size :=
    Nat.size_le_size (by omega)
  have r3 : (recs.length * (s + 2) + (x + 1)) * (recs.length + (x + 1)).size ≤
      (s * x * (s + 2) + (x + 1)) * (s * x + (x + 1)).size :=
    Nat.mul_le_mul (Nat.add_le_add_right r1 _) r2
  have r4 : (recs.length + (x + 1)) * mulCost (2 * s + 2) ≤
      (s * x + (x + 1)) * mulCost (2 * s + 2) := Nat.mul_le_mul_right _ (by omega)
  rw [hcost]
  omega

end BBP
