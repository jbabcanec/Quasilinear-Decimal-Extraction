import BBP.RegimeBlock

/-!
# The complexity theorem

`extract_cost` bounds the cost of the certified extractor by
`C N L² u` bit operations for all sufficiently large `N`, where
`L = size N` is the bit length of the position and `u = ⌊√L⌋ + 1`.
Since `u ≤ √L + 1`, this is `O(N log^(5/2) N)`; `ComplexityReal.lean`
states it in that form.

Hypotheses:

* `fz.Valid`: the block factorizer returns correct prime-fraction data;
* `fz.CostBounded w`: its total cost in a first pass is `O(N L² u)`;
* an exponent-eight rational-approximation bound for `π` at all large
  denominators, which makes the first pass succeed.

The charges of `CostModel.lean` are part of the statement: they are the
model in which the cost is counted.
-/

namespace BBP

open Cost Series

/-- A uniform bound on the cost of producing the prime-fraction data of
one block of the first pass. -/
def RunBounded (fz : BlockFactorizer) (N w RunB : ℕ) : Prop :=
  ∀ A a t s : ℕ, Odd A → a = 2 ^ s → 0 < s → 0 < t → t ≤ ellpar N → A + a * t ≤ BOf N w →
    (fz.run (fz.prepare (ellpar N) (BOf N w)).val A a t).cost ≤ RunB

/-- The factorizer's total cost in a first pass is `O(N L² u)`. -/
def BlockFactorizer.CostBounded (fz : BlockFactorizer) (w : ℕ) : Prop :=
  ∃ Cf Nf : ℕ, ∀ N : ℕ, Nf ≤ N → ∃ RunB : ℕ, RunBounded fz N w RunB ∧
    (fz.prepare (ellpar N) (BOf N w)).cost +
      4 * (((Kof N (initialGuard (N - 1) w) + 1) / ellpar N + 1) * RunB) ≤
      Cf * (N * Lpar N ^ 2 * upar N)

set_option maxHeartbeats 4000000 in
/-- Uniform cost, invariant and weight of every block leaf of the first
pass in the large range, for one family. -/
theorem regime_block_aux (fz : BlockFactorizer) (hfz : fz.Valid) (N w RunB : ℕ)
    (h : Large N w) (hrun : RunBounded fz N w RunB) (A₀ a s : ℕ) (hA₀ : Odd A₀)
    (ha : a = 2 ^ s) (hs : 0 < s) (ha8 : a ≤ 8) (hA8 : A₀ ≤ 8) (lo rem : ℕ)
    (hrem : 0 < rem) (hT : lo + rem = Kof N (initialGuard (N - 1) w) + 1) :
    (blockLeafC fz (fz.prepare (ellpar N) (BOf N w)).val (A₀ + a * lo) a
      (min (ellpar N) rem) (vpar N)
      (decide (4 * (rem - min (ellpar N) rem) < mof N (initialGuard (N - 1) w)))).cost +
        (4 * (A₀ + a * (lo + rem)).size + 4) ≤
      RunB + 400 * (LamOf N ^ 2 * SOf N w) + 5 * LamOf N + 5 ∧
    Asm.Good (blockLeafC fz (fz.prepare (ellpar N) (BOf N w)).val (A₀ + a * lo) a
      (min (ellpar N) rem) (vpar N)
      (decide (4 * (rem - min (ellpar N) rem) < mof N (initialGuard (N - 1) w)))).val ∧
    Asm.wt (blockLeafC fz (fz.prepare (ellpar N) (BOf N w)).val (A₀ + a * lo) a
      (min (ellpar N) rem) (vpar N)
      (decide (4 * (rem - min (ellpar N) rem) < mof N (initialGuard (N - 1) w)))).val ≤
      HbOf N + 4 * ellpar N + LamOf N + 4 := by
  obtain ⟨t, htdef⟩ : ∃ t, t = min (ellpar N) rem := ⟨_, rfl⟩
  obtain ⟨A, hAdef⟩ : ∃ A, A = A₀ + a * lo := ⟨_, rfl⟩
  obtain ⟨ex, hexdef⟩ : ∃ ex : Bool, ex = decide (4 * (rem - min (ellpar N) rem) <
      mof N (initialGuard (N - 1) w)) := ⟨_, rfl⟩
  rw [← hexdef, ← htdef, ← hAdef]
  have hℓ := ellpar_pos N
  have ht0 : 0 < t := by
    rw [htdef]
    exact lt_min hℓ hrem
  have htl : t ≤ ellpar N := htdef ▸ min_le_left _ _
  have htr : t ≤ rem := htdef ▸ min_le_right _ _
  have hAodd : Odd A := by
    rw [hAdef]
    have heven : Even (a * lo) := by
      rw [ha]
      exact (Nat.even_pow.mpr ⟨even_two, hs.ne'⟩).mul_right lo
    exact hA₀.add_even heven
  have hApos : 0 < A := hAodd.pos
  have hapos : 0 < a := by
    rw [ha]
    positivity
  have hBval : BOf N w = 8 * (lo + rem) + 8 := by
    rw [BOf, hT]
  have hAT : A₀ + a * (lo + rem) ≤ BOf N w := by
    have h1 : a * (lo + rem) ≤ 8 * (lo + rem) := Nat.mul_le_mul_right _ ha8
    omega
  have hAB : A + a * t ≤ BOf N w := by
    have h1 : a * (lo + t) ≤ a * (lo + rem) := Nat.mul_le_mul_left a (by omega)
    have h2 : a * (lo + t) = a * lo + a * t := by ring
    omega
  have hvalid := hfz (ellpar N) (BOf N w) A a t s hAodd ha hs ht0 htl hAB
  have hrunc := hrun A a t s hAodd ha hs ht0 htl hAB
  obtain ⟨mods, hmods⟩ : ∃ mods, mods = (fz.run (fz.prepare (ellpar N) (BOf N w)).val
      A a t).val := ⟨_, rfl⟩
  rw [← hmods] at hvalid
  have hrange : ∀ cq ∈ mods, 0 ≤ cq.1 ∧ cq.1 < cq.2 := fun cq hcq =>
    ⟨(hvalid.range cq hcq).1, (hvalid.range cq hcq).2.1⟩
  have hBj : ∀ j < t, A + a * j ≤ BOf N w := by
    intro j hj
    have h1 : a * j ≤ a * t := Nat.mul_le_mul_left a hj.le
    omega
  obtain ⟨hlen, hlw⟩ := valid_weight A a s t (BOf N w) (ellpar N) (upar N + 7) mods hvalid
    hAodd hs ha ht0 htl hBj (regime_B N w h)
  have he19 : upar N + 7 + 12 = upar N + 19 := by ring
  rw [he19] at hlen hlw
  have hH : leafWeight mods ≤ HbOf N := hlw
  have hm : mods.length ≤ HbOf N := by
    rw [HbOf]
    omega
  obtain ⟨hΛ16, hlamΛ, hΛ⟩ := regime_Lam N w h
  obtain ⟨hv1, _, _⟩ := vpar_bounds N (by have := h.1; omega)
  have hR : (4 * t + 6) / vpar N + 1 ≤ RbOf N := by
    rw [RbOf]
    exact Nat.succ_le_succ (Nat.div_le_div_right (by omega))
  obtain ⟨R, hRdef⟩ : ∃ R, R = (4 * t + 6) / vpar N + 1 := ⟨_, rfl⟩
  have hR1 : 1 ≤ R := by
    rw [hRdef]
    exact Nat.le_add_left 1 _
  have hlam : leafBits A a ((4 * t + 6) / vpar N + 1) ≤ lamOf N w := by
    rw [← hRdef] at hR ⊢
    simp only [lamOf, leafBits]
    apply bits_le_of_le (by positivity)
    have h1 : A + a * R ≤ BOf N w + 8 * RbOf N := by
      have h2 : a * R ≤ 8 * RbOf N := Nat.mul_le_mul ha8 hR
      have h3 : A ≤ BOf N w := by omega
      omega
    have h4 : ((A + a * R : ℕ) : ℤ) ≤ ((BOf N w + 8 * RbOf N : ℕ) : ℤ) := by
      exact_mod_cast h1
    push_cast at h4 ⊢
    linarith
  have hok : ex = true → (realTestC A a t ((4 * t + 6) / vpar N + 1)
      (realTreeC A a ((4 * t + 6) / vpar N + 1)).val).val = true := by
    intro hex
    rw [hexdef] at hex
    have hlt := of_decide_eq_true hex
    have hexact := regime_exact N w h lo rem hT hlt
    rw [← hRdef] at hR ⊢
    apply realTest_passes A a t R (vpar N) hApos hR1
    · have h1 := Nat.lt_mul_div_succ (4 * t + 6) hv1
      rw [← hRdef] at h1
      have h2 : vpar N * R = R * vpar N := Nat.mul_comm _ _
      omega
    · have h1 : R * 2 ^ vpar N ≤ RbOf N * 2 ^ vpar N := Nat.mul_le_mul_right _ hR
      have h2 : a * (R * 2 ^ vpar N) ≤ a * (15 * lo) := Nat.mul_le_mul_left a (h1.trans hexact)
      have h3 : a * R * 2 ^ vpar N = a * (R * 2 ^ vpar N) := Nat.mul_assoc _ _ _
      have h4 : a * (15 * lo) = 15 * (a * lo) := by ring
      omega
  have hblk := blockC_cost_uniform A a t (vpar N) (ellpar N) (HbOf N) (RbOf N) (lamOf N w)
    (LamOf N) mods ex hApos hapos htl hrange hH hm hR hlam hlamΛ hΛ16 hΛ hok
  have hSdef : HbOf N + RbOf N * lamOf N w + ellpar N + 1 = SOf N w := rfl
  rw [hSdef] at hblk
  obtain ⟨hspec_den, hspec_pos, _, _⟩ := blockC_spec A a t (vpar N) mods ex hApos hvalid
  obtain ⟨hb0, hb1, hb2⟩ := blockC_bounds A a t (vpar N) mods ex hApos hvalid
  have hS1 : 1 ≤ SOf N w := (regime_S N w h).2
  have hmS : mods.length ≤ SOf N w := by
    rw [← hSdef]
    omega
  have hSΛ : SOf N w ≤ SOf N w * LamOf N := Nat.le_mul_of_pos_right _ (by omega)
  have hmsize : mods.length.size ≤ LamOf N := size_le_of_lt (by omega)
  have hsizeA : (A₀ + a * (lo + rem)).size ≤ LamOf N := by
    apply size_le_of_lt
    apply lt_two_pow_Lam N w h
    obtain ⟨_, _, _, hB128⟩ := regime_T N w h
    obtain ⟨hN1, h16, _, _⟩ := large_basic N w h
    have hu := h.1
    have h1 : 1 * N ≤ Lpar N * N := Nat.mul_le_mul_right N (by omega)
    omega
  have hcost : (blockLeafC fz (fz.prepare (ellpar N) (BOf N w)).val A a t (vpar N) ex).cost =
      (fz.run (fz.prepare (ellpar N) (BOf N w)).val A a t).cost +
        ((blockC A a t (vpar N) mods ex).cost + (mods.length.size + 1 + 0)) := by
    rw [hmods]
    simp only [blockLeafC, cost_bind, cost_tick, cost_pure]
  have hval : (blockLeafC fz (fz.prepare (ellpar N) (BOf N w)).val A a t (vpar N) ex).val =
      ⟨(blockC A a t (vpar N) mods ex).val.1, (blockC A a t (vpar N) mods ex).val.2, t,
        mods.length.size + 1⟩ := by
    rw [hmods]
    simp only [blockLeafC, val_bind, val_pure]
  refine ⟨?_, ?_, ?_⟩
  · rw [hcost]
    omega
  · rw [hval]
    exact ⟨hspec_pos, hb0, hb1, Nat.le_add_left 1 _⟩
  · rw [hval]
    simp only [Asm.wt]
    omega

/-- The uniform block hypothesis of `passC_cost`, in the large range. -/
theorem regime_block (fz : BlockFactorizer) (hfz : fz.Valid) (N w RunB : ℕ)
    (h : Large N w) (hrun : RunBounded fz N w RunB) :
    ∀ A₀ a : ℕ, (A₀, a) ∈ [(1, 8), (1, 2), (5, 8), (3, 4)] →
      ∀ lo rem : ℕ, 0 < rem → lo + rem = Kof N (initialGuard (N - 1) w) + 1 →
      (blockLeafC fz (fz.prepare (ellpar N)
          (8 * (Kof N (initialGuard (N - 1) w) + 1) + 8)).val (A₀ + a * lo) a
        (min (ellpar N) rem) (vpar N)
        (decide (4 * (rem - min (ellpar N) rem) <
          mof N (initialGuard (N - 1) w)))).cost +
          (4 * (A₀ + a * (lo + rem)).size + 4) ≤
        RunB + 400 * (LamOf N ^ 2 * SOf N w) + 5 * LamOf N + 5 ∧
      Asm.Good (blockLeafC fz (fz.prepare (ellpar N)
          (8 * (Kof N (initialGuard (N - 1) w) + 1) + 8)).val (A₀ + a * lo) a
        (min (ellpar N) rem) (vpar N)
        (decide (4 * (rem - min (ellpar N) rem) <
          mof N (initialGuard (N - 1) w)))).val ∧
      Asm.wt (blockLeafC fz (fz.prepare (ellpar N)
          (8 * (Kof N (initialGuard (N - 1) w) + 1) + 8)).val (A₀ + a * lo) a
        (min (ellpar N) rem) (vpar N)
        (decide (4 * (rem - min (ellpar N) rem) <
          mof N (initialGuard (N - 1) w)))).val ≤
        HbOf N + 4 * ellpar N + LamOf N + 4 := by
  intro A₀ a hmem lo rem hrem hT
  simp only [List.mem_cons, Prod.mk.injEq, List.not_mem_nil, or_false] at hmem
  rcases hmem with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
  · exact regime_block_aux fz hfz N w RunB h hrun 1 8 3 (by decide) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) lo rem hrem hT
  · exact regime_block_aux fz hfz N w RunB h hrun 1 2 1 (by decide) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) lo rem hrem hT
  · exact regime_block_aux fz hfz N w RunB h hrun 5 8 3 (by decide) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) lo rem hrem hT
  · exact regime_block_aux fz hfz N w RunB h hrun 3 4 2 (by decide) (by norm_num)
      (by norm_num) (by norm_num) (by norm_num) lo rem hrem hT

/-- The final summation, as a statement about natural numbers. -/
theorem final_sum (N L u nb S Wb Λ RunB Prep Cf c M1 M2 sz M3 W0 M4 Wfin : ℕ)
    (hΛ : Λ = 3 * L) (hL : 1 ≤ L) (hu : 1 ≤ u) (hu2 : u * u ≤ 2 * L)
    (hnbS : nb * S ≤ 451 * (u * N)) (hnb : nb ≤ 11 * N)
    (hnbW : nb * Wb ≤ 165 * (u * N)) (hc : c ≤ u + 4)
    (hM1 : M1 ≤ 3 * (nb * Wb) * Λ) (hM2 : M2 ≤ (12 * (nb * Wb) + 8) * Λ)
    (hsz : sz ≤ L) (hM3 : M3 ≤ (6 * N + 8) * Λ) (hW0 : W0 ≤ N) (hM4 : M4 ≤ Wfin * Λ)
    (hWfin : Wfin ≤ 4067 * (u * N)) (hN : 8 ≤ N)
    (hfz : Prep + 4 * (nb * RunB) ≤ Cf * (N * L ^ 2 * u)) :
    Prep + 4 * (nb * (RunB + 400 * (Λ ^ 2 * S) + 5 * Λ + 5) + c * (5 * M1)) + 12 * M2 +
      (sz * (2 * M3) + W0 + 12 * M4) ≤ (8000000 + Cf) * (N * L ^ 2 * u) := by
  obtain ⟨Z, hZ⟩ : ∃ Z, Z = N * L ^ 2 * u := ⟨_, rfl⟩
  rw [← hZ] at hfz ⊢
  obtain ⟨a, ha⟩ : ∃ a, a = u * N := ⟨_, rfl⟩
  rw [← ha] at hnbS hnbW hWfin
  have hZa : Z = a * L ^ 2 := by rw [hZ, ha]; ring
  have hLL : L ≤ L ^ 2 := by nlinarith
  have haN : N ≤ a := by rw [ha]; exact Nat.le_mul_of_pos_left N hu
  have haLZ : a * L ≤ Z := by
    rw [hZa]
    exact Nat.mul_le_mul_left a hLL
  have hNL2 : N * L ^ 2 ≤ Z := by
    rw [hZa]
    exact Nat.mul_le_mul_right _ haN
  have hNZ : N ≤ Z := by
    have h1 : N * 1 ≤ N * L ^ 2 := Nat.mul_le_mul_left N (by nlinarith)
    omega
  have hNLZ : N * L ≤ Z := (Nat.mul_le_mul_left N hLL).trans hNL2
  -- the block reconstructions
  have e1 : nb * (400 * (Λ ^ 2 * S)) ≤ 1623600 * Z := by
    have h1 : nb * (400 * (Λ ^ 2 * S)) = 400 * (Λ ^ 2 * (nb * S)) := by ring
    have h2 : Λ ^ 2 * (nb * S) ≤ Λ ^ 2 * (451 * a) := Nat.mul_le_mul_left _ hnbS
    have h3 : Λ ^ 2 * (451 * a) = 4059 * (a * L ^ 2) := by rw [hΛ]; ring
    rw [h1, hZa]
    omega
  have e2 : nb * (5 * Λ + 5) ≤ 220 * Z := by
    have h1 : nb * (5 * Λ + 5) ≤ 11 * N * (20 * L) := Nat.mul_le_mul hnb (by omega)
    have h2 : 11 * N * (20 * L) = 220 * (N * L) := by ring
    omega
  -- the assembly trees
  have e3 : c * (5 * M1) ≤ 74250 * Z := by
    have h1 : M1 ≤ 3 * (165 * a) * (3 * L) := by
      rw [hΛ] at hM1
      exact hM1.trans (Nat.mul_le_mul_right _ (Nat.mul_le_mul_left 3 hnbW))
    have h2 : c * (5 * M1) ≤ (5 * u) * (5 * (3 * (165 * a) * (3 * L))) :=
      Nat.mul_le_mul (by omega) (Nat.mul_le_mul_left 5 h1)
    have h3 : (5 * u) * (5 * (3 * (165 * a) * (3 * L))) = 37125 * ((u * u) * (N * L)) := by
      rw [ha]
      ring
    have h4 : (u * u) * (N * L) ≤ (2 * L) * (N * L) := Nat.mul_le_mul_right _ hu2
    have h5 : (2 * L) * (N * L) = 2 * (N * L ^ 2) := by ring
    omega
  -- the combination
  have e4 : 12 * M2 ≤ 71568 * Z := by
    have h1 : M2 ≤ (12 * (165 * a) + 8) * (3 * L) := by
      rw [hΛ] at hM2
      exact hM2.trans (Nat.mul_le_mul_right _ (by omega))
    have h2 : (12 * (165 * a) + 8) * (3 * L) ≤ (1988 * a) * (3 * L) :=
      Nat.mul_le_mul_right _ (by omega)
    have h3 : (1988 * a) * (3 * L) = 5964 * (a * L) := by ring
    omega
  -- the final step
  have e5 : sz * (2 * M3) ≤ 42 * Z := by
    have h1 : M3 ≤ (7 * N) * (3 * L) := by
      rw [hΛ] at hM3
      exact hM3.trans (Nat.mul_le_mul_right _ (by omega))
    have h2 : sz * (2 * M3) ≤ L * (2 * ((7 * N) * (3 * L))) :=
      Nat.mul_le_mul hsz (Nat.mul_le_mul_left 2 h1)
    have h3 : L * (2 * ((7 * N) * (3 * L))) = 42 * (N * L ^ 2) := by ring
    omega
  have e7 : 12 * M4 ≤ 146412 * Z := by
    have h1 : M4 ≤ (4067 * a) * (3 * L) := by
      rw [hΛ] at hM4
      exact hM4.trans (Nat.mul_le_mul_right _ hWfin)
    have h2 : (4067 * a) * (3 * L) = 12201 * (a * L) := by ring
    omega
  have hexp : nb * (RunB + 400 * (Λ ^ 2 * S) + 5 * Λ + 5) =
      nb * RunB + nb * (400 * (Λ ^ 2 * S)) + nb * (5 * Λ + 5) := by ring
  have hC : (8000000 + Cf) * Z = 8000000 * Z + Cf * Z := by ring
  rw [hexp, hC]
  omega

/-- The exponent-eight rational-approximation bound for `π` at all large
denominators. It follows from the irrationality measure bound
`μ(π) ≤ 7.1032…` of Zeilberger and Zudilin, which is not formalized here. -/
def IrrationalityMeasureEight : Prop := ∃ q₀ : ℕ, ∀ q : ℕ, q₀ ≤ q → ApproxBound q

/-- The threshold `2^1521`, kept opaque to arithmetic tactics. -/
def bigBase : ℕ := 2 ^ 1521

set_option exponentiation.threshold 2000 in
theorem large_of_le (N w : ℕ) (hN : bigBase + 64 * w + 1000 ≤ N) : Large N w := by
  constructor
  · have hb : bigBase ≤ N := by omega
    have h1 : 2 ^ 1521 ≤ N := by
      unfold bigBase at hb
      exact hb
    have h2 : 1521 < Lpar N := Nat.lt_size.mpr h1
    have h3 : 39 ≤ Nat.sqrt (Lpar N) := Nat.le_sqrt.mpr (by omega)
    simp only [upar]
    omega
  · omega

set_option maxHeartbeats 4000000 in
/-- **The complexity theorem.** For every fixed width `w`, the certified
extractor uses at most `C N L² u` bit operations for all large `N`, where
`L = size N` and `u = ⌊√L⌋ + 1`. -/
theorem extract_cost (fz : BlockFactorizer) (hfz : fz.Valid) (w : ℕ)
    (hfc : fz.CostBounded w) (hirr : IrrationalityMeasureEight) :
    ∃ C N₀ : ℕ, ∀ N : ℕ, N₀ ≤ N →
      (extract fz hfz N w).cost ≤ C * (N * Lpar N ^ 2 * upar N) := by
  obtain ⟨Cf, Nf, hf⟩ := hfc
  obtain ⟨q₀, hq⟩ := hirr
  refine ⟨8000000 + Cf,
    bigBase + 64 * w + 1000 + w.size * (2 * mulCost (8 * w + 9)) + Nf + q₀ + 1,
    fun N hN => ?_⟩
  have hlarge : Large N w := large_of_le N w (by omega)
  obtain ⟨hN1, h16, hu2, _⟩ := large_basic N w hlarge
  have hu := hlarge.1
  have hNw := hlarge.2
  -- the first pass is certified
  have hq' : ApproxBound (10 ^ (N - 1 + w)) := by
    apply hq
    have h1 : N - 1 + w < 10 ^ (N - 1 + w) := Nat.lt_pow_self (by norm_num)
    omega
  have hfirst := first_pass_certified fz hfz N w hq'
  rw [extract_cost_first fz hfz N w hfirst]
  obtain ⟨RunB, hrun, hprep⟩ := hf N (by omega)
  have hpass := passC_cost fz hfz N w (initialGuard (N - 1) w)
    (RunB + 400 * (LamOf N ^ 2 * SOf N w) + 5 * LamOf N + 5)
    (HbOf N + 4 * ellpar N + LamOf N + 4) (regime_block fz hfz N w RunB hlarge hrun)
  refine hpass.trans ?_
  -- parameter facts
  obtain ⟨hnbl, hnbN, hclog⟩ := regime_nb N w hlarge
  obtain ⟨hS, _⟩ := regime_S N w hlarge
  obtain ⟨_, _, hlN, hlu⟩ := large_ell N w hlarge
  obtain ⟨_, hLu⟩ := upar_sq N
  obtain ⟨hG, hK, hm⟩ := first_pass_values N w hN1
  obtain ⟨nb, hnb⟩ : ∃ nb, nb = (Kof N (initialGuard (N - 1) w) + 1) / ellpar N + 1 :=
    ⟨_, rfl⟩
  obtain ⟨Wb, hWb⟩ : ∃ Wb, Wb = HbOf N + 4 * ellpar N + LamOf N + 4 := ⟨_, rfl⟩
  rw [← hnb] at hnbl hnbN hclog hprep
  rw [← hnb, ← hWb]
  obtain ⟨ul, hul⟩ : ∃ ul, ul = upar N * ellpar N := ⟨_, rfl⟩
  obtain ⟨uN, huN⟩ : ∃ uN, uN = upar N * N := ⟨_, rfl⟩
  rw [← hul] at hS
  have hNuN : N ≤ uN := by
    rw [huN]
    exact Nat.le_mul_of_pos_left N (by omega)
  have hnbul : nb * ul ≤ 11 * uN := by
    have h1 : nb * ul = upar N * (nb * ellpar N) := by rw [hul]; ring
    have h2 : upar N * (nb * ellpar N) ≤ upar N * (11 * N) := Nat.mul_le_mul_left _ hnbl
    have h3 : upar N * (11 * N) = 11 * uN := by rw [huN]; ring
    omega
  have hnbS : nb * SOf N w ≤ 451 * uN := by
    have h1 : nb * SOf N w ≤ nb * (41 * ul) := Nat.mul_le_mul_left _ hS
    have h2 : nb * (41 * ul) = 41 * (nb * ul) := by ring
    omega
  have hWbul : Wb ≤ 15 * ul := by
    have h1 : (upar N + 19) * ellpar N ≤ 2 * upar N * ellpar N :=
      Nat.mul_le_mul_right _ (by omega)
    have h2 : 2 * upar N * ellpar N = 2 * ul := by rw [hul]; ring
    have h3 : 4 * ellpar N ≤ upar N * ellpar N := Nat.mul_le_mul_right _ (by omega)
    have h4 : upar N * (1024 * upar N) ≤ upar N * ellpar N := Nat.mul_le_mul_left _ hlu
    have h5 : upar N * (1024 * upar N) = 1024 * (upar N * upar N) := by ring
    rw [hWb, HbOf, LamOf]
    rw [← hul] at h3 h4
    omega
  have hnbW : nb * Wb ≤ 165 * uN := by
    have h1 : nb * Wb ≤ nb * (15 * ul) := Nat.mul_le_mul_left _ hWbul
    have h2 : nb * (15 * ul) = 15 * (nb * ul) := by ring
    omega
  have huNLN : uN ≤ Lpar N * N := by
    rw [huN]
    exact Nat.mul_le_mul_right N (by omega)
  -- sizes below 2^Λ
  have hM1 : mulCost (3 * (nb * Wb)) ≤ 3 * (nb * Wb) * LamOf N :=
    mulCost_le_mul (lt_two_pow_Lam N w hlarge _ (by omega))
  have hM2 : mulCost (12 * (nb * Wb) + 8) ≤ (12 * (nb * Wb) + 8) * LamOf N :=
    mulCost_le_mul (lt_two_pow_Lam N w hlarge _ (by omega))
  have hsz : (N - 1).size ≤ Lpar N := Nat.size_le_size (Nat.sub_le N 1)
  have hM3 : mulCost (6 * (N - 1) + 8) ≤ (6 * N + 8) * LamOf N := by
    have h1 : mulCost (6 * (N - 1) + 8) ≤ (6 * (N - 1) + 8) * LamOf N :=
      mulCost_le_mul (lt_two_pow_Lam N w hlarge _ (by omega))
    exact h1.trans (Nat.mul_le_mul_right _ (by omega))
  have hWfin : finishWeight (N - 1) w (initialGuard (N - 1) w)
      (mof N (initialGuard (N - 1) w)) (12 * (nb * Wb) + 8) ≤ 4067 * uN := by
    rw [finishWeight, hm, hG]
    omega
  have hM4 : mulCost (finishWeight (N - 1) w (initialGuard (N - 1) w)
      (mof N (initialGuard (N - 1) w)) (12 * (nb * Wb) + 8)) ≤
      finishWeight (N - 1) w (initialGuard (N - 1) w)
        (mof N (initialGuard (N - 1) w)) (12 * (nb * Wb) + 8) * LamOf N :=
    mulCost_le_mul (lt_two_pow_Lam N w hlarge _ (by omega))
  rw [huN] at hnbS hnbW hWfin
  exact final_sum N (Lpar N) (upar N) nb (SOf N w) Wb (LamOf N) RunB _ Cf _ _ _ _ _ _ _ _
    rfl (by omega) (by omega) hu2 hnbS hnbN hnbW hclog hM1 hM2 hsz hM3 (by omega) hM4 hWfin
    (by omega) hprep

end BBP
