import BBP.FactorCost
import BBP.Complexity

/-!
# The block factorizer in the large range

`sieveFactorizer_costBounded` shows that the block factorizer satisfies
the cost hypothesis of `extract_cost`: in a first pass its total cost is
`O(N L² u)`. The count of incidences is the crude `O(u ℓ)` per block of
`Incidence.lean`; the sorting charge then gives `O(ℓ u L²)` per block.
-/

namespace BBP

open Cost

theorem sq_le_two_pow (k : ℕ) (hk : 40 ≤ k) : 16 * (k * k) ≤ 2 ^ k := by
  induction k, hk using Nat.le_induction with
  | base => norm_num
  | succ k hk ih =>
    rw [pow_succ]
    nlinarith

theorem groupCharge_mono {lam lam' Isz Isz' : ℕ} (h1 : lam ≤ lam') (h2 : Isz ≤ Isz') :
    groupCharge lam Isz ≤ groupCharge lam' Isz' := by
  simp only [groupCharge]
  have m1 : mulCost (2 * lam + 2) ≤ mulCost (2 * lam' + 2) := mulCost_mono (by omega)
  have m2 : mulCost (2 * lam + Isz + 2) ≤ mulCost (2 * lam' + Isz' + 2) :=
    mulCost_mono (by omega)
  omega

/-- The block bound is monotone in the numbers of primes, incidences and
terms. -/
theorem factorBound_mono {c c' I I' t t' ℓ lam : ℕ} (hc : c ≤ c') (hI : I ≤ I')
    (ht : t ≤ t') :
    factorBound c I t ℓ lam ≤ factorBound c' I' t' ℓ lam := by
  simp only [factorBound, sieveBound]
  have a0 : c * (firstCharge lam + (2 * lam + 3)) ≤ c' * (firstCharge lam + (2 * lam + 3)) :=
    Nat.mul_le_mul_right _ hc
  have a1 : I * (4 * lam + 5) ≤ I' * (4 * lam + 5) := Nat.mul_le_mul_right _ hI
  have a2 : (I * (2 * lam + 2) + t) * (I + t).size ≤
      (I' * (2 * lam + 2) + t') * (I' + t').size :=
    Nat.mul_le_mul (Nat.add_le_add (Nat.mul_le_mul_right _ hI) ht)
      (Nat.size_le_size (by omega))
  have a3 : t * (4 * lam + 4 + t.size * (4 * mulCost (3 * lam + 7)) +
      lam * (3 * mulCost (3 * lam + 2))) ≤
      t' * (4 * lam + 4 + t'.size * (4 * mulCost (3 * lam + 7)) +
        lam * (3 * mulCost (3 * lam + 2))) := by
    apply Nat.mul_le_mul ht
    have b1 : t.size * (4 * mulCost (3 * lam + 7)) ≤ t'.size * (4 * mulCost (3 * lam + 7)) :=
      Nat.mul_le_mul_right _ (Nat.size_le_size ht)
    omega
  have a4 : I * (7 * mulCost (3 * lam + 2) +
      2 * (mulCost (2 * lam + 2) * (2 * lam + 2).size)) ≤
      I' * (7 * mulCost (3 * lam + 2) +
        2 * (mulCost (2 * lam + 2) * (2 * lam + 2).size)) :=
    Nat.mul_le_mul_right _ hI
  have a5 : (I * (6 * lam + 6) + (ℓ + 1)) * (I + (ℓ + 1)).size ≤
      (I' * (6 * lam + 6) + (ℓ + 1)) * (I' + (ℓ + 1)).size :=
    Nat.mul_le_mul (Nat.add_le_add (Nat.mul_le_mul_right _ hI) (le_refl _))
      (Nat.size_le_size (by omega))
  have a6 : I * groupCharge lam I.size ≤ I' * groupCharge lam I'.size :=
    Nat.mul_le_mul hI (groupCharge_mono (le_refl _) (Nat.size_le_size hI))
  omega

/-- The uniform bound on the factorizer's cost for one block of the first
pass. -/
def RunBOf (N w : ℕ) : ℕ :=
  factorBound (ellpar N + 1) (4 * (upar N * ellpar N)) (ellpar N) (ellpar N) (BOf N w).size

theorem regime_Bsize (N w : ℕ) (h : Large N w) : (BOf N w).size ≤ Lpar N + 7 := by
  obtain ⟨hN1, _, _, _⟩ := large_basic N w h
  obtain ⟨_, _, _, hB⟩ := regime_T N w h
  obtain ⟨hNlt, _⟩ := size_bounds N hN1
  apply size_le_of_lt_pow
  rw [pow_add]
  have h7 : (2 : ℕ) ^ 7 = 128 := by norm_num
  omega

/-- Every block of the first pass costs at most `RunBOf`. -/
theorem runBounded_sieve (N w : ℕ) (h : Large N w) :
    RunBounded sieveFactorizer N w (RunBOf N w) := by
  intro A a t s hA ha hs ht htl hAB
  rw [sieve_run_eq]
  have hu := h.1
  obtain ⟨_, hLu⟩ := upar_sq N
  obtain ⟨hbig, _, hlN, _⟩ := large_ell N w h
  have hBsz := regime_Bsize N w h
  have hlamle : (A + a * t).size ≤ (BOf N w).size := Nat.size_le_size hAB
  have hℓsz : (ellpar N).size ≤ (BOf N w).size := by
    apply Nat.size_le_size
    have hK := le_Kof N (initialGuard (N - 1) w)
    simp only [BOf]
    omega
  have hcost := blockFactorC_cost (ellpar N) A a s t (BOf N w).size hA ha hs ht htl hlamle hℓsz
  refine hcost.trans ?_
  have hlen : (oddPrimes (ellpar N)).length ≤ ellpar N + 1 := by
    have h1 : (oddPrimes (ellpar N)).length ≤ (List.range (ellpar N + 1)).length :=
      List.length_filter_le _ _
    rwa [List.length_range] at h1
  have hinc : incidences (oddPrimes (ellpar N)) A a t ≤ 4 * (upar N * ellpar N) := by
    have hK : (A + a * t).size + 1 ≤ upar N * (upar N + 1 + 1) := by
      have h1 : upar N * (upar N + 1 + 1) = upar N * upar N + 2 * upar N := by ring
      omega
    have h1 := incidences_le (ellpar N) A a s t (upar N) (upar N + 1) hA ha hK
    have h2 : upar N * t ≤ upar N * ellpar N := Nat.mul_le_mul_left _ htl
    have h3 : t * (upar N + 1) ≤ ellpar N * (upar N + 1) := Nat.mul_le_mul_right _ htl
    have h4 : ellpar N * (upar N + 1) = upar N * ellpar N + ellpar N := by ring
    have h5 : ellpar N ≤ upar N * ellpar N := Nat.le_mul_of_pos_left _ (by omega)
    have h6 : 2 ^ upar N ≤ ellpar N := by
      have : 2 ^ upar N ≤ 1024 * 2 ^ upar N := Nat.le_mul_of_pos_left _ (by norm_num)
      omega
    omega
  exact factorBound_mono hlen hinc htl

set_option maxHeartbeats 2000000 in
/-- The block bound is `O(u ℓ L²)`. -/
theorem RunBOf_le (N w : ℕ) (h : Large N w) :
    RunBOf N w ≤ 400 * (upar N * ellpar N * Lpar N ^ 2) := by
  obtain ⟨hN1, h16, hu2, _⟩ := large_basic N w h
  have hu := h.1
  obtain ⟨_, hLu⟩ := upar_sq N
  obtain ⟨_, _, hlN, hlu⟩ := large_ell N w h
  obtain ⟨hNlt, _⟩ := size_bounds N hN1
  have hul := regime_ul N w h
  have hBsz := regime_Bsize N w h
  have hpow := sq_le_two_pow (upar N) hu
  have hℓpos := ellpar_pos N
  simp only [RunBOf, factorBound, sieveBound, firstCharge]
  generalize Lpar N = L at *
  generalize upar N = u at *
  generalize ellpar N = ℓ at *
  generalize (BOf N w).size = lam at *
  obtain ⟨Ib, hIb⟩ : ∃ Ib, Ib = 4 * (u * ℓ) := ⟨_, rfl⟩
  rw [← hIb]
  obtain ⟨ul, hulm⟩ : ∃ ul, ul = u * ℓ := ⟨_, rfl⟩
  rw [← hulm] at hIb hul
  obtain ⟨P, hP⟩ : ∃ P, P = ul * L ^ 2 := ⟨_, rfl⟩
  have hPdef : u * ℓ * L ^ 2 = P := by rw [hP, hulm]
  rw [hPdef]
  have hL640 : 640 ≤ L := by omega
  have hℓul : ℓ ≤ ul := by rw [hulm]; exact Nat.le_mul_of_pos_left _ (by omega)
  -- small sizes are below 2^u
  have hsmallpow : ∀ x, x ≤ 8 * L + 32 → x.size ≤ u := by
    intro x hx
    apply size_le_of_lt_pow
    omega
  have hmc : ∀ x, x ≤ 8 * L + 32 → mulCost x ≤ x * u :=
    fun x hx => Nat.mul_le_mul_left x (hsmallpow x hx)
  -- sizes of quantities bounded by N
  have hbigsize : ∀ x, x ≤ N → x.size ≤ L := fun x hx =>
    size_le_of_lt_pow (lt_of_le_of_lt hx hNlt)
  have hIbN : Ib + (ℓ + 1) ≤ N := by omega
  have s_a := hbigsize (Ib + ℓ) (by omega)
  have s_b := hbigsize (Ib + (ℓ + 1)) hIbN
  have s_c := hbigsize ℓ (by omega)
  have s_d := hbigsize Ib (by omega)
  -- products
  have hLL : L * L = L ^ 2 := by ring
  have hulL : ul * (L * L) = P := by rw [hP]; ring
  have hLu_le : L * u ≤ L * L := Nat.mul_le_mul_left L (by omega)
  have hLuu : L * (u * u) ≤ 2 * (L * L) := by
    have := Nat.mul_le_mul_left L hu2
    have e : L * (2 * L) = 2 * (L * L) := by ring
    omega
  have hℓLL : ℓ * (L * L) ≤ P := by
    rw [← hulL]
    exact Nat.mul_le_mul_right _ hℓul
  -- charges
  have c37 : mulCost (3 * lam + 7) ≤ 4 * (L * u) := by
    have h1 := hmc (3 * lam + 7) (by omega)
    have h2 : (3 * lam + 7) * u ≤ (4 * L) * u := Nat.mul_le_mul_right _ (by omega)
    have h3 : (4 * L) * u = 4 * (L * u) := by ring
    omega
  have c32 : mulCost (3 * lam + 2) ≤ 4 * (L * u) := by
    have h1 := hmc (3 * lam + 2) (by omega)
    have h2 : (3 * lam + 2) * u ≤ (4 * L) * u := Nat.mul_le_mul_right _ (by omega)
    have h3 : (4 * L) * u = 4 * (L * u) := by ring
    omega
  have c22 : mulCost (2 * lam + 2) ≤ 3 * (L * u) := by
    have h1 := hmc (2 * lam + 2) (by omega)
    have h2 : (2 * lam + 2) * u ≤ (3 * L) * u := Nat.mul_le_mul_right _ (by omega)
    have h3 : (3 * L) * u = 3 * (L * u) := by ring
    omega
  have c22s : mulCost (2 * lam + 2) * (2 * lam + 2).size ≤ 6 * (L * L) := by
    have h2 := hsmallpow (2 * lam + 2) (by omega)
    have h3 : mulCost (2 * lam + 2) * (2 * lam + 2).size ≤ 3 * (L * u) * u :=
      Nat.mul_le_mul c22 h2
    have h5 : 3 * (L * u) * u = 3 * (L * (u * u)) := by ring
    omega
  have cg : groupCharge lam Ib.size ≤ 16 * (L * u) := by
    simp only [groupCharge]
    have h1 := hmc (2 * lam + Ib.size + 2) (by omega)
    have h2 : (2 * lam + Ib.size + 2) * u ≤ (4 * L) * u := Nat.mul_le_mul_right _ (by omega)
    have h3 : (4 * L) * u = 4 * (L * u) := by ring
    have h4 : L ≤ L * u := Nat.le_mul_of_pos_right L (by omega)
    omega
  -- the six terms
  have t1 : (ℓ + 1) * (3 * mulCost (2 * lam + 2) + mulCost (3 * lam + 2) +
      mulCost (2 * lam + 2) * (2 * lam + 2).size + (2 * lam + 2) + (2 * lam + 3)) ≤ 40 * P := by
    have h0 : 4 * lam + 5 ≤ L * L := by
      have : 640 * L ≤ L * L := Nat.mul_le_mul_right L hL640
      omega
    have h1 : 3 * mulCost (2 * lam + 2) + mulCost (3 * lam + 2) +
        mulCost (2 * lam + 2) * (2 * lam + 2).size + (2 * lam + 2) + (2 * lam + 3) ≤
        20 * (L * L) := by omega
    have h2 : (ℓ + 1) * (3 * mulCost (2 * lam + 2) + mulCost (3 * lam + 2) +
        mulCost (2 * lam + 2) * (2 * lam + 2).size + (2 * lam + 2) + (2 * lam + 3)) ≤
        (2 * ℓ) * (20 * (L * L)) := Nat.mul_le_mul (by omega) h1
    have h3 : (2 * ℓ) * (20 * (L * L)) = 40 * (ℓ * (L * L)) := by ring
    omega
  have t1' : Ib * (4 * lam + 5) ≤ P := by
    have h1 : Ib * (4 * lam + 5) ≤ (4 * ul) * (5 * L) := Nat.mul_le_mul (by omega) (by omega)
    have h2 : (4 * ul) * (5 * L) = ul * (20 * L) := by ring
    have h3 : ul * (20 * L) ≤ ul * (L * L) :=
      Nat.mul_le_mul_left ul (Nat.mul_le_mul_right L (by omega))
    omega
  have t2 : (Ib * (2 * lam + 2) + ℓ) * (Ib + ℓ).size ≤ 13 * P := by
    have h1 : Ib * (2 * lam + 2) + ℓ ≤ 13 * (ul * L) := by
      have h2 : Ib * (2 * lam + 2) ≤ (4 * ul) * (3 * L) :=
        Nat.mul_le_mul (by omega) (by omega)
      have h3 : (4 * ul) * (3 * L) = 12 * (ul * L) := by ring
      have h4 : ul ≤ ul * L := Nat.le_mul_of_pos_right _ (by omega)
      omega
    have h5 : (Ib * (2 * lam + 2) + ℓ) * (Ib + ℓ).size ≤ 13 * (ul * L) * L :=
      Nat.mul_le_mul h1 s_a
    have h6 : 13 * (ul * L) * L = 13 * (ul * (L * L)) := by ring
    omega
  have t3 : ℓ * (4 * lam + 4 + ℓ.size * (4 * mulCost (3 * lam + 7)) +
      lam * (3 * mulCost (3 * lam + 2))) ≤ 45 * P := by
    have h1 : ℓ.size * (4 * mulCost (3 * lam + 7)) ≤ L * (16 * (L * u)) :=
      Nat.mul_le_mul s_c (by omega)
    have h2 : lam * (3 * mulCost (3 * lam + 2)) ≤ (2 * L) * (12 * (L * u)) :=
      Nat.mul_le_mul (by omega) (by omega)
    have h3 : L * (16 * (L * u)) + (2 * L) * (12 * (L * u)) = 40 * (u * (L * L)) := by ring
    have h4 : 4 * lam + 4 ≤ 5 * (u * (L * L)) := by
      have h5 : L ≤ u * (L * L) := by
        have : 1 ≤ u * L := Nat.one_le_iff_ne_zero.mpr (by
          have : 0 < u * L := Nat.mul_pos (by omega) (by omega)
          omega)
        calc L = 1 * L := (Nat.one_mul L).symm
          _ ≤ (u * L) * L := Nat.mul_le_mul_right L this
          _ = u * (L * L) := by ring
      omega
    have h6 : ℓ * (4 * lam + 4 + ℓ.size * (4 * mulCost (3 * lam + 7)) +
        lam * (3 * mulCost (3 * lam + 2))) ≤ ℓ * (45 * (u * (L * L))) :=
      Nat.mul_le_mul_left ℓ (by omega)
    have h7 : ℓ * (45 * (u * (L * L))) = 45 * (ul * (L * L)) := by rw [hulm]; ring
    omega
  have t4 : Ib * (7 * mulCost (3 * lam + 2) +
      2 * (mulCost (2 * lam + 2) * (2 * lam + 2).size)) ≤ 160 * P := by
    have h1 : 7 * mulCost (3 * lam + 2) + 2 * (mulCost (2 * lam + 2) * (2 * lam + 2).size) ≤
        40 * (L * L) := by omega
    have h2 : Ib * (7 * mulCost (3 * lam + 2) +
        2 * (mulCost (2 * lam + 2) * (2 * lam + 2).size)) ≤ (4 * ul) * (40 * (L * L)) :=
      Nat.mul_le_mul (by omega) h1
    have h3 : (4 * ul) * (40 * (L * L)) = 160 * (ul * (L * L)) := by ring
    omega
  have t5 : (Ib * (6 * lam + 6) + (ℓ + 1)) * (Ib + (ℓ + 1)).size ≤ 30 * P := by
    have h1 : Ib * (6 * lam + 6) + (ℓ + 1) ≤ 30 * (ul * L) := by
      have h2 : Ib * (6 * lam + 6) ≤ (4 * ul) * (7 * L) :=
        Nat.mul_le_mul (by omega) (by omega)
      have h3 : (4 * ul) * (7 * L) = 28 * (ul * L) := by ring
      have h4 : ul ≤ ul * L := Nat.le_mul_of_pos_right _ (by omega)
      omega
    have h5 : (Ib * (6 * lam + 6) + (ℓ + 1)) * (Ib + (ℓ + 1)).size ≤ 30 * (ul * L) * L :=
      Nat.mul_le_mul h1 s_b
    have h6 : 30 * (ul * L) * L = 30 * (ul * (L * L)) := by ring
    omega
  have t6 : Ib * groupCharge lam Ib.size ≤ 64 * P := by
    have h1 : Ib * groupCharge lam Ib.size ≤ (4 * ul) * (16 * (L * u)) :=
      Nat.mul_le_mul (by omega) cg
    have h2 : (4 * ul) * (16 * (L * u)) = 64 * (ul * (L * u)) := by ring
    have h3 : ul * (L * u) ≤ ul * (L * L) := Nat.mul_le_mul_left ul hLu_le
    omega
  omega

set_option maxHeartbeats 1000000 in
/-- **The block factorizer meets the cost hypothesis of `extract_cost`.** -/
theorem sieveFactorizer_costBounded (w : ℕ) : sieveFactorizer.CostBounded w := by
  refine ⟨18000, bigBase + 64 * w + 1000, fun N hN => ?_⟩
  have hlarge : Large N w := large_of_le N w hN
  refine ⟨RunBOf N w, runBounded_sieve N w hlarge, ?_⟩
  obtain ⟨hN1, h16, hu2, _⟩ := large_basic N w hlarge
  have hu := hlarge.1
  obtain ⟨_, hLu⟩ := upar_sq N
  obtain ⟨hnbl, _, _⟩ := regime_nb N w hlarge
  have hul := regime_ul N w hlarge
  have hrun := RunBOf_le N w hlarge
  obtain ⟨hNlt, _⟩ := size_bounds N hN1
  obtain ⟨_, _, hlN, _⟩ := large_ell N w hlarge
  have hprep : (sieveFactorizer.prepare (ellpar N) (BOf N w)).cost =
      (primesUpToC (ellpar N)).cost + 0 := rfl
  rw [hprep]
  have hsz : (ellpar N).size ≤ Lpar N :=
    size_le_of_lt_pow (lt_of_le_of_lt (by omega) hNlt)
  have hprimes := primesUpToC_cost (ellpar N) (Lpar N) hsz
  have hpow := sq_le_two_pow (upar N) hu
  have hℓpos := ellpar_pos N
  generalize (primesUpToC (ellpar N)).cost = PC at *
  generalize (Kof N (initialGuard (N - 1) w) + 1) / ellpar N + 1 = nb at *
  generalize Lpar N = L at *
  generalize upar N = u at *
  generalize ellpar N = ℓ at *
  generalize RunBOf N w = RB at *
  obtain ⟨Z, hZ⟩ : ∃ Z, Z = N * L ^ 2 * u := ⟨_, rfl⟩
  rw [← hZ]
  have hL640 : 640 ≤ L := by omega
  have hLsz : L.size ≤ u := size_le_of_lt_pow (by omega)
  have h2sz : (2 * L + 2).size ≤ u := size_le_of_lt_pow (by omega)
  -- the preparation: the list of primes costs `O(ℓ L³)`
  have p2 : ℓ * L ^ 3 = (ℓ * L) * L ^ 2 := by ring
  have p3 : ℓ * L ≤ ℓ * (u * u) := Nat.mul_le_mul_left ℓ hLu.le
  have p4 : ℓ * (u * u) = u * (u * ℓ) := by ring
  have p5 : u * (u * ℓ) ≤ u * N := Nat.mul_le_mul_left u (by omega)
  have p6 : (ℓ * L) * L ^ 2 ≤ (u * N) * L ^ 2 := Nat.mul_le_mul_right _ (by omega)
  have p7 : (u * N) * L ^ 2 = Z := by rw [hZ]; ring
  have hW3 : ℓ * L ^ 3 ≤ Z := by omega
  have hWu : ℓ * L ^ 2 * u ≤ Z := by
    rw [hZ]
    exact Nat.mul_le_mul_right _ (Nat.mul_le_mul_right _ (by omega))
  have hLℓ : ℓ + 1 ≤ L * ℓ := by
    have : 2 * ℓ ≤ L * ℓ := Nat.mul_le_mul_right ℓ (by omega)
    omega
  have q1 : (L * ℓ + (ℓ + 1)) * mulCost (2 * L + 2) ≤ 6 * Z := by
    have h1 : mulCost (2 * L + 2) ≤ (2 * L + 2) * u := mulCost_le_of_size h2sz
    have h2 : (2 * L + 2) * u ≤ (3 * L) * u := Nat.mul_le_mul_right u (by omega)
    have h3 : (L * ℓ + (ℓ + 1)) * mulCost (2 * L + 2) ≤ (2 * (L * ℓ)) * ((3 * L) * u) :=
      Nat.mul_le_mul (by omega) (by omega)
    have h4 : (2 * (L * ℓ)) * ((3 * L) * u) = 6 * (ℓ * L ^ 2 * u) := by ring
    omega
  have q2 : (L * ℓ * (L + 2) + (ℓ + 1)) * (L * ℓ + (ℓ + 1)).size ≤ 4 * Z := by
    have hs1 : (L * ℓ + (ℓ + 1)).size ≤ 2 * L := by
      have h1 : (L * ℓ + (ℓ + 1)).size ≤ (2 * (L * ℓ)).size := Nat.size_le_size (by omega)
      have h2 := size_mul_le 2 (L * ℓ)
      have h3 := size_mul_le L ℓ
      have h4 : (2 : ℕ).size ≤ 2 := size_le_of_lt_pow (by norm_num)
      omega
    have h5 : L * ℓ * (L + 2) = ℓ * (L * L) + 2 * (L * ℓ) := by ring
    have h6 : ℓ * (3 * L) ≤ ℓ * (L * L) :=
      Nat.mul_le_mul_left ℓ (Nat.mul_le_mul_right L (by omega))
    have h7 : ℓ * (3 * L) = 3 * (L * ℓ) := by ring
    have h8 : L * ℓ * (L + 2) + (ℓ + 1) ≤ 2 * (ℓ * (L * L)) := by omega
    have h9 : (L * ℓ * (L + 2) + (ℓ + 1)) * (L * ℓ + (ℓ + 1)).size ≤
        (2 * (ℓ * (L * L))) * (2 * L) := Nat.mul_le_mul h8 hs1
    have h10 : (2 * (ℓ * (L * L))) * (2 * L) = 4 * (ℓ * L ^ 3) := by ring
    omega
  have q3 : (ℓ + 1) * (ℓ.size + 2) ≤ 4 * Z := by
    have h1 : (ℓ + 1) * (ℓ.size + 2) ≤ (2 * ℓ) * (2 * L) := Nat.mul_le_mul (by omega) (by omega)
    have h2 : (2 * ℓ) * (2 * L) = 4 * (ℓ * L) := by ring
    have h3 : ℓ * L ≤ ℓ * L ^ 3 := Nat.mul_le_mul_left ℓ (Nat.le_self_pow (by norm_num) L)
    omega
  -- the blocks
  have r1 : nb * RB ≤ nb * (400 * (u * ℓ * L ^ 2)) := Nat.mul_le_mul_left _ hrun
  have r2 : nb * (400 * (u * ℓ * L ^ 2)) = 400 * (u * L ^ 2) * (nb * ℓ) := by ring
  have r3 : 400 * (u * L ^ 2) * (nb * ℓ) ≤ 400 * (u * L ^ 2) * (11 * N) :=
    Nat.mul_le_mul_left _ hnbl
  have r4 : 400 * (u * L ^ 2) * (11 * N) = 4400 * Z := by rw [hZ]; ring
  omega

end BBP
