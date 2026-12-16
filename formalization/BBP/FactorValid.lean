import BBP.FactorGroup
import BBP.Sieve

/-!
# The block factorizer and its correctness

`blockFactorC` assembles the programs of `Factor.lean` and
`FactorGroup.lean`; `sieveFactorizer` packages it as a `BlockFactorizer`.
`sieveFactorizer_valid` proves that its output is valid prime-fraction
data for every block the extractor uses. With it, `extract_correct`
applies to a fully specified program.
-/

namespace BBP

open Cost

/-- For each index `j` with its list of primes: the residue of the weight,
the split of `ρ_j/μ_j`, and the collected records. Returns the fractions
with the unsieved denominators `M_j > 1` and the prime-power records. -/
def stage1C (A a t : ℕ) : ℕ → List (List ℕ) →
    Cost (List (ℕ × ℕ) × List (ℕ × (ℕ × ℕ)))
  | _, [] => pure ([], [])
  | j, P :: Ps => do
    let _ ← tick (4 * (A + a * j).size + 4)
    let ρ ← powModC 16 (A + a * j) (t - 1 - j)
    let pr ← peelC P ρ (A + a * j)
    let rest ← stage1C A a t (j + 1) Ps
    pure ((if 1 < pr.1.2 then [pr.1] else []) ++ rest.1, pr.2 ++ rest.2)

/-- Sum of a list of fractions given as pairs. -/
def pairSum (l : List (ℕ × ℕ)) : ℚ := (l.map fun x => (x.1 : ℚ) / x.2).sum

theorem stage1C_cons (A a t j : ℕ) (P : List ℕ) (Ps : List (List ℕ)) :
    (stage1C A a t j (P :: Ps)).val =
      ((if 1 < (peelC P (16 ^ (t - 1 - j) % (A + a * j)) (A + a * j)).val.1.2 then
          [(peelC P (16 ^ (t - 1 - j) % (A + a * j)) (A + a * j)).val.1] else []) ++
        (stage1C A a t (j + 1) Ps).val.1,
       (peelC P (16 ^ (t - 1 - j) % (A + a * j)) (A + a * j)).val.2 ++
        (stage1C A a t (j + 1) Ps).val.2) := by
  simp only [stage1C, val_bind, val_pure, powModC_val]

theorem stage1C_spec (ctx : List ℕ) (A a s t : ℕ) (hA : Odd A) (ha : a = 2 ^ s)
    (hs : 0 < s) (hctx : ∀ p ∈ ctx, p.Prime) (hnd : ctx.Nodup)
    (hcomplete : ∀ r : ℕ, r.Prime → r ≠ 2 → r < t → r ∈ ctx) :
    ∀ n j₀ : ℕ, j₀ + n ≤ t →
      (∀ bm ∈ (stage1C A a t j₀ ((List.range' j₀ n).map fun j =>
          ctx.filter fun p => p ∣ A + a * j)).val.1,
        bm.1 < bm.2 ∧ 2 ≤ bm.2 ∧ ∃ j, j₀ ≤ j ∧ j < j₀ + n ∧ bm.2 ∣ A + a * j ∧
          ∀ p ∈ ctx, ¬ p ∣ bm.2) ∧
      (∀ r ∈ (stage1C A a t j₀ ((List.range' j₀ n).map fun j =>
          ctx.filter fun p => p ∣ A + a * j)).val.2,
        r.1 ∈ ctx ∧ (∃ v : ℕ, 1 ≤ v ∧ r.2.1 = r.1 ^ v) ∧ r.2.2 < r.2.1 ∧
          ∃ j, j < t ∧ r.2.1 ∣ A + a * j) ∧
      (∃ z : ℤ, ((List.range' j₀ n).map fun j =>
          ((16 ^ (t - 1 - j) % (A + a * j) : ℕ) : ℚ) / ((A + a * j : ℕ) : ℚ)).sum -
        recSum (stage1C A a t j₀ ((List.range' j₀ n).map fun j =>
          ctx.filter fun p => p ∣ A + a * j)).val.2 -
        pairSum (stage1C A a t j₀ ((List.range' j₀ n).map fun j =>
          ctx.filter fun p => p ∣ A + a * j)).val.1 = z) ∧
      (stage1C A a t j₀ ((List.range' j₀ n).map fun j =>
          ctx.filter fun p => p ∣ A + a * j)).val.1.Pairwise
        fun x y => Nat.Coprime x.2 y.2 := by
  intro n
  induction n with
  | zero =>
    intro j₀ _
    refine ⟨by simp [stage1C], by simp [stage1C], ⟨0, by simp [stage1C, recSum, pairSum]⟩,
      by simp [stage1C]⟩
  | succ n ih =>
    intro j₀ hj
    obtain ⟨ih1, ih2, ⟨z', hz'⟩, ih4⟩ := ih (j₀ + 1) (by omega)
    obtain ⟨μ, hμ⟩ : ∃ μ, μ = A + a * j₀ := ⟨_, rfl⟩
    obtain ⟨P, hP⟩ : ∃ P, P = ctx.filter fun p => p ∣ A + a * j₀ := ⟨_, rfl⟩
    have hodd : Odd μ := by
      rw [hμ]
      have heven : Even (a * j₀) := by
        rw [ha]
        exact (Nat.even_pow.mpr ⟨even_two, hs.ne'⟩).mul_right j₀
      exact hA.add_even heven
    have hμ1 : 1 ≤ μ := hodd.pos
    obtain ⟨ρ, hρ⟩ : ∃ ρ, ρ = 16 ^ (t - 1 - j₀) % μ := ⟨_, rfl⟩
    have hρlt : ρ < μ := hρ ▸ Nat.mod_lt _ hμ1
    have hPnd : P.Nodup := hP ▸ hnd.filter _
    have hPmem : ∀ p ∈ P, p.Prime ∧ p ∣ μ := by
      intro p hp
      rw [hP, List.mem_filter] at hp
      exact ⟨hctx p hp.1, by rw [hμ]; exact of_decide_eq_true hp.2⟩
    obtain ⟨⟨c1, c2, c3, c4⟩, c5, c6, z1, hz1⟩ := peelC_spec P ρ μ hμ1 hρlt hPnd hPmem
    have hlist : (List.range' j₀ (n + 1)).map (fun j => ctx.filter fun p => p ∣ A + a * j) =
        P :: (List.range' (j₀ + 1) n).map fun j => ctx.filter fun p => p ∣ A + a * j := by
      rw [List.range'_succ, List.map_cons, hP]
    have hval := stage1C_cons A a t j₀ P
      ((List.range' (j₀ + 1) n).map fun j => ctx.filter fun p => p ∣ A + a * j)
    rw [← hμ, ← hρ] at hval
    rw [hlist, hval]
    obtain ⟨pr, hpr⟩ : ∃ pr, pr = (peelC P ρ μ).val := ⟨_, rfl⟩
    rw [← hpr] at c1 c2 c3 c4 c5 c6 hz1 ⊢
    have hfree : ∀ p ∈ ctx, ¬ p ∣ pr.1.2 := by
      intro p hp hd
      by_cases hpμ : p ∣ μ
      · have hpP : p ∈ P := by
          rw [hP, List.mem_filter]
          exact ⟨hp, decide_eq_true (by rw [← hμ]; exact hpμ)⟩
        exact c4 p hpP hd
      · exact hpμ (hd.trans c2)
    refine ⟨?_, ?_, ?_, ?_⟩
    · intro bm hbm
      rcases List.mem_append.mp hbm with h | h
      · by_cases hM : 1 < pr.1.2
        · rw [if_pos hM] at h
          have hbmeq : bm = pr.1 := List.mem_singleton.mp h
          rw [hbmeq]
          exact ⟨c3, hM, j₀, le_refl _, by omega, by rw [← hμ]; exact c2, hfree⟩
        · rw [if_neg hM] at h
          exact absurd h (by simp)
      · obtain ⟨b1, b2, j, hj1, hj2, b3, b4⟩ := ih1 bm h
        exact ⟨b1, b2, j, by omega, by omega, b3, b4⟩
    · intro r hr
      rcases List.mem_append.mp hr with h | h
      · obtain ⟨_, r2, r3, r4⟩ := c6 r h
        have hr1 : r.1 ∈ P := by
          rw [← c5]
          exact List.mem_map_of_mem h
        have hrc : r.1 ∈ ctx := by
          rw [hP, List.mem_filter] at hr1
          exact hr1.1
        exact ⟨hrc, r2, r4, j₀, by omega, by rw [← hμ]; exact r3⟩
      · exact ih2 r h
    · refine ⟨z1 + z', ?_⟩
      have hsum : ((List.range' j₀ (n + 1)).map fun j =>
          ((16 ^ (t - 1 - j) % (A + a * j) : ℕ) : ℚ) / ((A + a * j : ℕ) : ℚ)).sum =
          (ρ : ℚ) / μ + ((List.range' (j₀ + 1) n).map fun j =>
            ((16 ^ (t - 1 - j) % (A + a * j) : ℕ) : ℚ) / ((A + a * j : ℕ) : ℚ)).sum := by
        rw [List.range'_succ, List.map_cons, List.sum_cons, hρ, hμ]
      have hrec : recSum (pr.2 ++ (stage1C A a t (j₀ + 1) ((List.range' (j₀ + 1) n).map
          fun j => ctx.filter fun p => p ∣ A + a * j)).val.2) =
          recSum pr.2 + recSum (stage1C A a t (j₀ + 1) ((List.range' (j₀ + 1) n).map
            fun j => ctx.filter fun p => p ∣ A + a * j)).val.2 := by
        simp only [recSum, List.map_append, List.sum_append]
      have hpair : pairSum ((if 1 < pr.1.2 then [pr.1] else []) ++
          (stage1C A a t (j₀ + 1) ((List.range' (j₀ + 1) n).map
            fun j => ctx.filter fun p => p ∣ A + a * j)).val.1) =
          (pr.1.1 : ℚ) / pr.1.2 + pairSum (stage1C A a t (j₀ + 1)
            ((List.range' (j₀ + 1) n).map
              fun j => ctx.filter fun p => p ∣ A + a * j)).val.1 := by
        by_cases hM : 1 < pr.1.2
        · simp only [pairSum, if_pos hM, List.map_append, List.sum_append, List.map_cons,
            List.map_nil, List.sum_cons, List.sum_nil, add_zero]
        · have hM1 : pr.1.2 = 1 := by omega
          have hβ0 : pr.1.1 = 0 := by omega
          simp only [pairSum, if_neg hM, List.nil_append, hβ0, Nat.cast_zero, zero_div,
            zero_add]
      rw [hsum, hrec, hpair, Int.cast_add]
      linarith
    · rw [List.pairwise_append]
      refine ⟨?_, ih4, ?_⟩
      · by_cases hM : 1 < pr.1.2
        · rw [if_pos hM]
          exact List.pairwise_singleton _ _
        · rw [if_neg hM]
          exact List.Pairwise.nil
      · intro x hx y hy
        by_cases hM : 1 < pr.1.2
        · rw [if_pos hM] at hx
          have hxeq : x = pr.1 := List.mem_singleton.mp hx
          obtain ⟨_, _, j, hj1, hj2, hyd, _⟩ := ih1 y hy
          rw [hxeq]
          exact rough_coprime ctx A a s t j₀ j pr.1.2 y.2 hA ha hs hcomplete (by omega)
            (by omega) (by rw [← hμ]; exact c2) hyd hfree
        · rw [if_neg hM] at hx
          exact absurd hx (by simp)

/-- The prime-fraction data of a block. -/
def blockFactorC (ℓ : ℕ) (ctx : List ℕ) (A a t : ℕ) : Cost BlockData := do
  let groups ← sieveBlockC ctx A a t
  let s1 ← stage1C A a t 0 groups
  let g2 ← routeC (ℓ + 1) (fun x => x.1.size + x.2.size) s1.2
  let small ← mapC smallOfC g2
  pure ((small.flatten ++ s1.1).map fun cq => ((cq.1 : ℤ), (cq.2 : ℤ)))

/-- The odd primes up to `ℓ`. -/
def oddPrimes (ℓ : ℕ) : List ℕ := (List.range (ℓ + 1)).filter fun m => m.Prime ∧ m ≠ 2

/-- The block factorizer: the primes up to the block length are listed
once; each block is then sieved, split and regrouped. -/
def sieveFactorizer : BlockFactorizer where
  Ctx := ℕ × List ℕ
  prepare ℓ _ := do
    let ps ← primesUpToC ℓ
    pure (ℓ, ps)
  run ctx A a t := blockFactorC ctx.1 ctx.2 A a t

theorem mem_oddPrimes (ℓ p : ℕ) : p ∈ oddPrimes ℓ ↔ p ≤ ℓ ∧ p.Prime ∧ p ≠ 2 := by
  simp only [oddPrimes, List.mem_filter, List.mem_range, decide_eq_true_eq]
  constructor
  · rintro ⟨h1, h2, h3⟩
    exact ⟨by omega, h2, h3⟩
  · rintro ⟨h1, h2, h3⟩
    exact ⟨by omega, h2, h3⟩

/-- The block sum and the sum of its residue fractions differ by an integer. -/
theorem blockSum_residue (A a t : ℕ) (hA : 0 < A) :
    ∃ z : ℤ, blockSum (A : ℚ) (a : ℚ) t -
      ((List.range t).map fun j =>
        ((16 ^ (t - 1 - j) % (A + a * j) : ℕ) : ℚ) / ((A + a * j : ℕ) : ℚ)).sum = z := by
  refine ⟨∑ j ∈ Finset.range t, ((16 ^ (t - 1 - j) / (A + a * j) : ℕ) : ℤ), ?_⟩
  rw [sum_range_map, blockSum, ← Finset.sum_sub_distrib, Int.cast_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  have hμ : (0 : ℚ) < ((A + a * j : ℕ) : ℚ) := by
    exact_mod_cast (show 0 < A + a * j by omega)
  have hdm : ((16 ^ (t - 1 - j) : ℕ) : ℚ) =
      ((16 ^ (t - 1 - j) % (A + a * j) : ℕ) : ℚ) +
        ((A + a * j : ℕ) : ℚ) * ((16 ^ (t - 1 - j) / (A + a * j) : ℕ) : ℚ) := by
    have h := Nat.mod_add_div (16 ^ (t - 1 - j)) (A + a * j)
    exact_mod_cast h.symm
  have hcast : (A : ℚ) + (a : ℚ) * (j : ℚ) = ((A + a * j : ℕ) : ℚ) := by push_cast; ring
  have h16 : (16 : ℚ) ^ (t - 1 - j) = ((16 ^ (t - 1 - j) : ℕ) : ℚ) := by push_cast; ring
  rw [hcast, h16, hdm, Int.cast_natCast]
  field_simp
  ring

theorem pairSum_append (l₁ l₂ : List (ℕ × ℕ)) :
    pairSum (l₁ ++ l₂) = pairSum l₁ + pairSum l₂ := by
  simp only [pairSum, List.map_append, List.sum_append]

theorem fracSum_cast (l : List (ℕ × ℕ)) :
    fracSum (l.map fun cq => ((cq.1 : ℤ), (cq.2 : ℤ))) = pairSum l := by
  induction l with
  | nil => rfl
  | cons x xs ih =>
    simp only [fracSum, pairSum, List.map_cons, List.sum_cons] at ih ⊢
    rw [ih]
    simp

theorem pairSum_flatten_range (n : ℕ) (G : ℕ → List (ℕ × ℕ)) :
    pairSum ((List.range n).map G).flatten = ∑ k ∈ Finset.range n, pairSum (G k) := by
  simp only [pairSum]
  rw [List.map_flatten, List.sum_flatten, List.map_map, List.map_map, sum_range_map]
  exact Finset.sum_congr rfl fun k _ => rfl

set_option maxHeartbeats 1000000 in
/-- **The block factorizer returns valid prime-fraction data.** -/
theorem blockFactorC_valid (ℓ A a s t : ℕ) (hA : Odd A) (ha : a = 2 ^ s) (hs : 0 < s)
    (htl : t ≤ ℓ) :
    ValidBlockData A a t (blockFactorC ℓ (oddPrimes ℓ) A a t).val := by
  have hctx : ∀ p ∈ oddPrimes ℓ, p.Prime := fun p hp => ((mem_oddPrimes ℓ p).mp hp).2.1
  have hnd : (oddPrimes ℓ).Nodup := List.Nodup.filter _ List.nodup_range
  have hctx2 : ∀ p ∈ oddPrimes ℓ, p.Prime ∧ p ≠ 2 := fun p hp => ((mem_oddPrimes ℓ p).mp hp).2
  have hcomplete : ∀ r : ℕ, r.Prime → r ≠ 2 → r < t → r ∈ oddPrimes ℓ :=
    fun r hr h2 hrt => (mem_oddPrimes ℓ r).mpr ⟨by omega, hr, h2⟩
  obtain ⟨R1, R2, ⟨z1, hz1⟩, R4⟩ := stage1C_spec (oddPrimes ℓ) A a s t hA ha hs hctx hnd
    hcomplete t 0 (by omega)
  rw [← List.range_eq_range'] at R1 R2 hz1 R4
  obtain ⟨out, hout⟩ : ∃ out, out = (stage1C A a t 0 ((List.range t).map fun j =>
      (oddPrimes ℓ).filter fun p => p ∣ A + a * j)).val := ⟨_, rfl⟩
  rw [← hout] at R1 R2 hz1 R4
  obtain ⟨grp, hgrpdef⟩ : ∃ grp : ℕ → List (ℕ × ℕ),
      grp = fun k => (out.2.filter fun r => r.1 = k).map Prod.snd := ⟨_, rfl⟩
  obtain ⟨G, hGdef⟩ : ∃ G : ℕ → List (ℕ × ℕ), G = fun k => (smallOfC (grp k)).val :=
    ⟨_, rfl⟩
  have hGk : ∀ k, G k = (smallOfC (grp k)).val := fun k => by rw [hGdef]
  have hval : (blockFactorC ℓ (oddPrimes ℓ) A a t).val =
      ((((List.range (ℓ + 1)).map G).flatten ++ out.1).map
        fun cq => ((cq.1 : ℤ), (cq.2 : ℤ))) := by
    rw [hGdef, hgrpdef, hout]
    simp only [blockFactorC, val_bind, val_pure, val_routeC, val_mapC, List.map_map,
      sieveBlockC_val (oddPrimes ℓ) A a s t ha hctx2]
    rfl
  -- facts about one group
  have hgrp : ∀ k, ∀ x ∈ grp k, k ∈ oddPrimes ℓ ∧ (∃ v : ℕ, 1 ≤ v ∧ x.1 = k ^ v) ∧
      x.2 < x.1 ∧ ∃ j, j < t ∧ x.1 ∣ A + a * j := by
    intro k x hx
    rw [hgrpdef] at hx
    obtain ⟨r, hr, rfl⟩ := List.mem_map.mp hx
    obtain ⟨hrm, hrk⟩ := List.mem_filter.mp hr
    have hk : r.1 = k := of_decide_eq_true hrk
    obtain ⟨r1, r2, r3, r4⟩ := R2 r hrm
    rw [hk] at r1 r2
    exact ⟨r1, r2, r3, r4⟩
  have hG : ∀ k, ∀ cq ∈ G k, cq.1 < cq.2 ∧ 2 ≤ cq.2 ∧ k ∈ oddPrimes ℓ ∧
      (∃ v : ℕ, 1 ≤ v ∧ cq.2 = k ^ v) ∧ ∃ j, j < t ∧ cq.2 ∣ A + a * j := by
    intro k cq hcq
    rw [hGk k] at hcq
    by_cases hne : grp k = []
    · simp only [hne, smallOfC_nil] at hcq
      exact absurd hcq (by simp)
    · obtain ⟨x0, hx0⟩ := List.exists_mem_of_ne_nil _ hne
      have hk := (hgrp k x0 hx0).1
      obtain ⟨c, q, hcq', hc, hq2, hqpow, hqmem, _⟩ := smallOfC_spec k (hctx k hk) (grp k) hne
        (fun x hx => ⟨(hgrp k x hx).2.1, (hgrp k x hx).2.2.1⟩)
      rw [hcq'] at hcq
      have hcqeq : cq = (c, q) := List.mem_singleton.mp hcq
      obtain ⟨y, hy, hyq⟩ := List.mem_map.mp hqmem
      obtain ⟨j, hj, hjd⟩ := (hgrp k y hy).2.2.2
      rw [hcqeq]
      exact ⟨hc, hq2, hk, hqpow, j, hj, by rw [← hyq]; exact hjd⟩
  have hGsingle : ∀ k, (G k).Pairwise fun x y => Nat.Coprime x.2 y.2 := by
    intro k
    rw [hGk k]
    by_cases hne : grp k = []
    · simp only [hne, smallOfC_nil]
      exact List.Pairwise.nil
    · obtain ⟨x0, hx0⟩ := List.exists_mem_of_ne_nil _ hne
      have hk := (hgrp k x0 hx0).1
      obtain ⟨c, q, hcq', _⟩ := smallOfC_spec k (hctx k hk) (grp k) hne
        (fun x hx => ⟨(hgrp k x hx).2.1, (hgrp k x hx).2.2.1⟩)
      simp only [hcq']
      exact List.pairwise_singleton _ _
  obtain ⟨SM, hSM⟩ : ∃ SM, SM = ((List.range (ℓ + 1)).map G).flatten := ⟨_, rfl⟩
  have hSMmem : ∀ cq ∈ SM, ∃ k, cq ∈ G k := by
    intro cq hcq
    rw [hSM] at hcq
    obtain ⟨l, hl, hcql⟩ := List.mem_flatten.mp hcq
    obtain ⟨k, _, rfl⟩ := List.mem_map.mp hl
    exact ⟨k, hcql⟩
  rw [← hSM] at hval
  rw [hval]
  refine ⟨?_, ?_, ?_⟩
  · -- range
    intro cq hcq
    obtain ⟨x, hx, rfl⟩ := List.mem_map.mp hcq
    rcases List.mem_append.mp hx with h | h
    · obtain ⟨k, hk⟩ := hSMmem x h
      obtain ⟨g1, g2, _⟩ := hG k x hk
      refine ⟨Int.natCast_nonneg _, ?_, ?_⟩
      · show (x.1 : ℤ) < (x.2 : ℤ)
        exact_mod_cast g1
      · show (2 : ℤ) ≤ (x.2 : ℤ)
        exact_mod_cast g2
    · obtain ⟨b1, b2, _⟩ := R1 x h
      refine ⟨Int.natCast_nonneg _, ?_, ?_⟩
      · show (x.1 : ℤ) < (x.2 : ℤ)
        exact_mod_cast b1
      · show (2 : ℤ) ≤ (x.2 : ℤ)
        exact_mod_cast b2
  · -- the product of the moduli divides the least common denominator
    have hμdvd : ∀ j, j < t → A + a * j ∣ blockLcm A a t := by
      intro j hj
      exact Finset.dvd_lcm (Finset.mem_range.mpr hj)
    have hpw : (SM ++ out.1).Pairwise fun x y => Nat.Coprime x.2 y.2 := by
      rw [List.pairwise_append]
      refine ⟨?_, R4, ?_⟩
      · rw [hSM, List.pairwise_flatten]
        refine ⟨?_, ?_⟩
        · intro l hl
          obtain ⟨k, _, rfl⟩ := List.mem_map.mp hl
          exact hGsingle k
        · rw [List.pairwise_map]
          refine List.Pairwise.imp ?_ List.nodup_range
          intro k₁ k₂ hne x hx y hy
          obtain ⟨_, _, hk1, ⟨v1, _, hv1⟩, _⟩ := hG k₁ x hx
          obtain ⟨_, _, hk2, ⟨v2, _, hv2⟩, _⟩ := hG k₂ y hy
          rw [hv1, hv2]
          exact Nat.Coprime.pow v1 v2 ((Nat.coprime_primes (hctx k₁ hk1) (hctx k₂ hk2)).mpr hne)
      · intro x hx y hy
        obtain ⟨k, hk⟩ := hSMmem x hx
        obtain ⟨_, _, hkc, ⟨v, _, hv⟩, _⟩ := hG k x hk
        obtain ⟨_, _, _, _, _, _, hfree⟩ := R1 y hy
        rw [hv]
        exact Nat.Coprime.pow_left v
          ((Nat.Prime.coprime_iff_not_dvd (hctx k hkc)).mpr (hfree k hkc))
    have hdvdall : ∀ q ∈ (SM ++ out.1).map Prod.snd, q ∣ blockLcm A a t := by
      intro q hq
      obtain ⟨x, hx, rfl⟩ := List.mem_map.mp hq
      rcases List.mem_append.mp hx with h | h
      · obtain ⟨k, hk⟩ := hSMmem x h
        obtain ⟨_, _, _, _, j, hj, hjd⟩ := hG k x hk
        exact hjd.trans (hμdvd j hj)
      · obtain ⟨_, _, j, _, hj, hjd, _⟩ := R1 x h
        exact hjd.trans (hμdvd j (by omega))
    have hprod := prod_dvd_of_pairwise_coprime (blockLcm A a t) ((SM ++ out.1).map Prod.snd)
      (List.pairwise_map.mpr hpw) hdvdall
    have hcast : (((SM ++ out.1).map fun cq => ((cq.1 : ℤ), (cq.2 : ℤ))).map Prod.snd).prod =
        ((((SM ++ out.1).map Prod.snd).prod : ℕ) : ℤ) := by
      rw [Nat.cast_list_prod, List.map_map, List.map_map]
      rfl
    rw [hcast]
    exact Int.natCast_dvd_natCast.mpr hprod
  · -- integrality
    obtain ⟨z0, hz0⟩ := blockSum_residue A a t hA.pos
    have hkeys : ∀ r ∈ out.2, r.1 < ℓ + 1 := by
      intro r hr
      have h1 := ((mem_oddPrimes ℓ r.1).mp (R2 r hr).1).1
      omega
    have hroute := route_sum (ℓ + 1) (fun x : ℕ × ℕ => (x.2 : ℚ) / x.1) out.2 hkeys
    have hgrpsum : ∀ k, ((out.2.filter fun r => r.1 = k).map
        fun r => (fun x : ℕ × ℕ => (x.2 : ℚ) / x.1) r.2).sum =
        ((grp k).map fun x => (x.2 : ℚ) / x.1).sum := by
      intro k
      rw [hgrpdef, List.map_map]
      rfl
    have hper : ∀ k, ∃ zk : ℤ,
        ((grp k).map fun x => (x.2 : ℚ) / x.1).sum - pairSum (G k) = zk := by
      intro k
      rw [hGk k]
      by_cases hne : grp k = []
      · exact ⟨0, by simp [hne, smallOfC_nil, pairSum]⟩
      · obtain ⟨x0, hx0⟩ := List.exists_mem_of_ne_nil _ hne
        have hk := (hgrp k x0 hx0).1
        obtain ⟨c, q, hcq', _, _, _, _, z, hz⟩ := smallOfC_spec k (hctx k hk) (grp k) hne
          (fun x hx => ⟨(hgrp k x hx).2.1, (hgrp k x hx).2.2.1⟩)
        refine ⟨z, ?_⟩
        simp only [hcq', pairSum, List.map_cons, List.map_nil, List.sum_cons, List.sum_nil,
          add_zero]
        exact hz
    choose zf hzf using hper
    refine ⟨z0 + z1 + ∑ k ∈ Finset.range (ℓ + 1), zf k, ?_⟩
    have hrecsum : recSum out.2 = ∑ k ∈ Finset.range (ℓ + 1),
        ((grp k).map fun x => (x.2 : ℚ) / x.1).sum := by
      have h1 : recSum out.2 = (out.2.map fun r => (fun x : ℕ × ℕ => (x.2 : ℚ) / x.1) r.2).sum :=
        rfl
      rw [h1, hroute]
      exact Finset.sum_congr rfl fun k _ => hgrpsum k
    have hsmall : pairSum SM = ∑ k ∈ Finset.range (ℓ + 1), pairSum (G k) := by
      rw [hSM]
      exact pairSum_flatten_range (ℓ + 1) G
    have hdiff : recSum out.2 - pairSum SM =
        ((∑ k ∈ Finset.range (ℓ + 1), zf k : ℤ) : ℚ) := by
      rw [hrecsum, hsmall, ← Finset.sum_sub_distrib, Int.cast_sum]
      exact Finset.sum_congr rfl fun k _ => hzf k
    rw [fracSum_cast, pairSum_append]
    push_cast
    push_cast at hdiff
    linarith

/-- The factorizer runs `blockFactorC` on the odd primes up to `ℓ`. -/
theorem sieve_run_eq (ℓ B A a t : ℕ) :
    (sieveFactorizer.run (sieveFactorizer.prepare ℓ B).val A a t) =
      blockFactorC ℓ (oddPrimes ℓ) A a t := by
  show blockFactorC ℓ (primesUpToC ℓ).val A a t = blockFactorC ℓ (oddPrimes ℓ) A a t
  rw [primesUpToC_val]
  rfl

/-- **Validity of the block factorizer** on every block of the extractor. -/
theorem sieveFactorizer_valid : sieveFactorizer.Valid := by
  intro ℓ B A a t s hA ha hs _ htl _
  rw [sieve_run_eq]
  exact blockFactorC_valid ℓ A a s t hA ha hs htl

end BBP
