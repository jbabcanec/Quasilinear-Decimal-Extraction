# other-fields-coreless: widening the coreless pool beyond linear Gaussian arguments

Agent slug `other-fields-coreless`, 18 December 2026. Everything is in this folder. No repository
file was modified and nothing was committed.

**Verdict: DEAD for the other fields, with a proved obstruction. DEAD for nearly balanced
bases, which are a reparametrisation. Higher-degree arguments are DEAD as a speed route: they
are not ruled out, but they make nothing cheaper.**

* For K = Q(√−D) with D ≠ 1, every coreless series computes **π/Im(ω)**, never π. Examples
  are 2π/√3, π/√2 and 2π/√7. This is a theorem (§M1), and I demonstrate it by extracting
  certified digits of 2π/√7 and 2π/√3.
* A base X = 2^a·5^c is exactly the power-of-ten candidate 10^max(a,c) − d′ with the same α.
  It is never better or worse than that candidate (§M3).
* Quadratic arguments F(10^b) over Z[i] do enlarge the pool. They lower the minimum Σα from
  0.739 to 0.721. But every identity they enter sits at b = 1, and there it costs 5–10×
  FLINT π (§M2).

No field and no family comes near the bar. The bar is R ≲ 0.8 in the floors-and-loopholes
κ-model, and ≲ 0.3–0.5 in the measured or harness models.

## Idea

The coreless mechanism expands arg(z) for z = 10^b − d. The aim was to enlarge the pool in
which few-term, small-α relations could exist, in three ways:

1. other class-number-one imaginary quadratic fields;
2. arguments z = F(10^b) with F monic of degree 2 over Z[i], equivalently 10^b − ρ with ρ in
   a CM extension;
3. nearly balanced bases 2^a·5^c.

## Why it is not a closed door

The repo's search (`validation/gaussian_expansion_search.py`) used only Z[i], linear arguments
and d ∈ {i, ±1+i}. Borwein–Galway–Borwein Theorem 7 excludes only pure base-b arctan
formulas. None of the three extensions had been examined.

## Mathematics

**M1. The √D obstruction (theorem).** Write O_K = Z[ω], with ω = √−D or (1+√−D)/2. Then
Im(x + yω) = y·s with s = Im ω, and s = √D or √D/2. So s is irrational for every D ≠ 1.

For z = 10^b − d,

  arg z = −Σ_m Im(d^m)/(m 10^{bm}) = −s·Σ_m y_m/(m 10^{bm}),

where y_m ∈ Z is the ω-coordinate of d^m. A relation Σ c_j arg z_j = (t/q)·π therefore gives
a rational base-10 series Y with Y = (t/q)·π/s. The head residues give frac(10^n·Y), and so
digits of π/s.

To get π = s·(q/t)·Y, you need frac(s·10^n·Y). That depends on the whole integer part of
10^n·Y, which has n digits, so it costs a full computation.

The compositum Q(i, √−D) does not escape this. An element of K has a *real* relative norm to
Q(i), because σ acts as complex conjugation on K. Hence K contributes no angle to any Q(i)
relation. What survives in the compositum are elements of Q(i) given by relative norms of
genuine extension elements, and those are exactly family 2.

For completeness:

* The arguments are rational multiples of π in units of π/4 in Q(i), π/6 in Q(√−3), and π/2
  in the other fields.
* Splitting of small primes:
  * 2 ramifies in Q(i) and Q(√−2), splits in Q(√−7), and is inert in the rest.
  * 5 splits in Q(i), Q(√−11) and Q(√−19), and is inert elsewhere.
* The smallest non-real |d| is √((D+1)/4). It equals 3.3, 4.1 and 6.4 for D = 43, 67 and 163,
  which gives α ≥ 0.52/b, 0.62/b and 0.81/b.

See `field_survey.py`.

**Where splitting matters (for π/s; it does not rescue π).**

* Q(√−7) is the only class-number-one field in which 2 splits. An ideal of norm 2 gives the
  densest S-unit lattice near the real axis and a large lever arm. With p_min = 2, the
  Hadamard bound on the coefficients grows like (2·log₂10·b)^{k−1}.
* This produces a **2-term** relation with Σα = 0.545:

  −13·arg(11 − ω) + 4·arg(1001 − 11ω) = π/2.

  Here 11 − ω = unit·√−7·π̄₂⁴ and 1001 − 11ω = 11·π̄₂¹³. The relation is better than the
  best Gaussian Σα (Machin, 0.739), but it computes 2π/√7.
* Q(√−3) has α = 0 terms at b = 1 with smooth norms: 10 ∓ ω has norm 91 = 7·13 or
  111 = 3·37. Its minimum Σα is 0.663 (3 terms).
* Fields where 2 and 5 are inert and the first split prime is ≥ 11 have pools 3–9× smaller.
  They give no relations under the caps.

**M2. Higher-degree arguments over Z[i].**

Let z = F(10^b) with F = t² + a·t + c irreducible over Z[i]. Then

  arg z = −Im Σ_m p_m/(m 10^{bm}),

where p_m = ρ₁^m + ρ₂^m ∈ Z[i] satisfies p_{m+1} = −a·p_m − c·p_{m−1}.

* **Head:** p_m mod m comes from a powmod of t^m mod (F, m), so each step costs about four
  Gaussian modmuls. The tail is the same 2-term recurrence at precision α_max·n.
* **Per-root α:** α = log₁₀|ρ_i|/b.
* **Pool size:** at fixed (b, α) the pool is R⁶ instead of R². But the norms are 10^{4b}
  instead of 10^{2b}. For a fixed small factor base, the expected number of S-unit candidates
  scales like 10^{(k(k+1)α−2k)b} against 10^{(2α−2)b} for linear arguments. Degree k helps
  only if α > 2/(k+2), which means α > 0.5 for quadratics. That is the regime where tails are
  already too expensive.
* **Measured:** the quadratic pool is far larger at small α. Restricting to primes ≤ 2000 and
  α ≤ 0.3, at b = 2 it has 909 candidates against 13 linear ones (`pool_stats.py`). Yet every
  relation it enters uses the quadratic at b = 1. There, z = 108 + 20i equals 100 + (1+2i)·10 − 2.
  This candidate has α = 0.344 as a quadratic in 10, against 0.67 as a linear candidate at
  100. So the gain is real only at b = 1, where the κ-factor is worst.

**M3. Nearly balanced bases (exact equivalence).**

* If c ≥ a, then 2^{c−a}·(X − d) = 10^c − 2^{c−a}·d.
* If a > c, then 5^{a−c}·(X − d) = 10^a − 5^{a−c}·d.

The argument is unchanged. The head length n/max(a,c) is the same. α_eff is exactly
log₁₀|d′|/max(a,c). One extra 5 costs +log₁₀2/b in α, and one extra 2 costs +log₁₀5/b.
`unbalanced_equivalence.py` checks all 636 candidates of the old 2^a·5^c pool. For example,
arctan(1/5) at X = 5 is 10 + 2i at 10, with α = 0.301.

The only "extra" thing such a candidate offers is a guaranteed free factor of 2^k or 5^k in
the norm. A search over all |d| ≤ R at powers of ten already contains it.

## Complexity

Model: tail_j/π ≈ α_j·κ_j, where κ_j ≈ 4.73/(b_j(1−α_j)) is the floors-and-loopholes model,
written as R = Σ 4.73·α/(b(1−α)). The harness's fitted `costmodel.py` gives c·κ·α + head.

I adapted the harness model as follows (`predict.py`):

* A quadratic member pays 2× the tail per root (rank-4 operands) and 4× the Gaussian head.
* A D ≠ 1 member uses the Gaussian complex form and head unchanged, because O_K arithmetic
  has two coordinates.

The dominant term is the b = 1 or b = 4–5 tail with α ≈ 0.3–0.45. All the routes below are
constant-factor only: the exponent is unchanged.

The table covers the pools b ≤ 8, |d| ≤ min(10^{0.6b}, 300), with split primes ≤ 2000 in the
relation search. The searches are exhaustive within each pool under the closure condition
(`reldfs.cpp`). "—" means no relation exists under the cap: R ≤ 2.5 or Σα ≤ 1.0 with ≤ 4 terms.

| Field | Target | min Σα, ≤ 2 / 3 / 4 terms | min R, ≤ 4 terms | Harness model at 10⁷ (best) |
|---|---|---|---|---|
| Q(i) linear | π | 0.739 / 0.739 / 0.739 | 1.748 | 1.33× (the repo's three-term identity, at powers of ten) |
| Q(i) + quadratic | π | 0.739 / **0.721** / 0.721 | 1.748 (no quadratic member) | 9.7× (Σα = 0.721 identity) |
| Q(√−2) | π/√2 | 0.991 / 0.991 / 0.991 | — | — |
| Q(√−3) | 2π/√3 | 0.724 / 0.663 / 0.663 | 1.687 | 2.77× |
| Q(√−7) | 2π/√7 | **0.545** / 0.545 / 0.545 | 1.864 | 3.09× |
| Q(√−11) | 2π/√11 | – / 0.953 / 0.953 | — | — |
| Q(√−19) | 2π/√19 | 0.849 / 0.849 / 0.849 | — | — |
| Q(√−43), Q(√−67), Q(√−163) | 2π/√D | — | — | — |

Allowing ≤ 6 terms changes no minimum, with Σα ≤ 0.85 and the logs in `data/relA_*_s6.log`.
The Q(√−3) run with ≤ 6 terms completed and also gives 0.663.

Even ignoring the √D obstruction, no field gets under R ≈ 0.8, let alone the measured bar
Σ(ακ + η/b) ≲ 0.3.

## Prototype and verification

`extractor.py` is a certified window extractor for any O_K and for degree 1 or 2 arguments:

* the head uses residues mod turns·m, computed with an O_K or polynomial powmod;
* the tail uses a fixed-point recurrence at about αn + B bits with a rigorous error bound;
* the carry check retries with more guard bits.

`verify.py` does two checks:

* an exact check that A = Π z^{c} · conj(Π z^{−c}) satisfies A = e^{2iφ}·Ā in O_K;
* a 1000-digit numerical check.

```
python3 verify.py identities/qi_min_alpha.json        # +arg(99-i) -arg(108+20i) +3arg(10-2i) = -pi/4 : exact OK, 1000 digits OK
python3 verify.py identities/qi_quadratic_3term.json  # +4arg(99-i) -4arg(108+20i) +3arg(10038-42i) = -pi/4 : OK, OK
python3 verify.py identities/d7_two_term.json         # -13arg(11-w) +4arg(1001-11w) = pi/2 (D=7) : OK, OK
python3 verify.py identities/d3_best_R.json           # D=3, 4 terms = 2pi/6 : OK, OK
python3 extractor.py identities/qi_min_alpha.json 10000 12    -> 856672279661 MATCH (pi, reference file)
python3 extractor.py identities/qi_min_alpha.json 54321 12    -> 212353637182 MATCH
python3 extractor.py identities/qi_min_alpha.json 200000 12   -> 852020727860 MATCH (15.5 s, Python)
python3 extractor.py identities/qi_quadratic_3term.json 100000 12 -> 641260024379 MATCH
python3 extractor.py identities/qi_quadratic.json 50001 12    -> 300936918892 MATCH
python3 extractor.py identities/d7_two_term.json 54321 12     -> 253577521207 MATCH (digits of 2pi/sqrt7, mpmath reference)
python3 extractor.py identities/d3_best_R.json 10000 12       -> 319666623081 MATCH (digits of 2pi/sqrt3)
python3 predict.py identities/qi_min_alpha.json 1 1e6 1e7     -> 8.56x / 9.71x FLINT pi (quadratic b=1 tail 8.4x)
python3 unbalanced_equivalence.py                              -> 636 candidates: identical arg, head, alpha
```

Pipeline:

1. `candidates.py`: an O_K lattice sieve (`oksieve.c`) followed by exact factorisation, the
   signed split-prime vectors and the angle quantum.
2. `relsearch.py` with `reldfs.cpp`: the closure DFS, with exact kernels from FLINT.

The run scripts are `run_fields.sh`, `run_kappa_fields.sh` and `run_alpha_fields.sh`. Logs and
JSON are in `data/`. The candidate pools are stored gzipped (`data/*.jsonl.gz`), so run
`gunzip data/*.jsonl.gz` before `relsearch.py`.

## Verdict

**DEAD.**

* *Other fields:* the obstruction is the irrational Im(ω). Their identities extract π/Im(ω),
  and converting to π needs the full integer part. They are not structurally better for π.
  For Σα alone, Q(√−7) (where 2 splits) is better: 0.545 against 0.739.
* *Unbalanced bases:* an exact reparametrisation of power-of-ten candidates.
* *Quadratic arguments:* a real but tiny Σα gain (0.721), confined to b = 1 and too expensive
  (≈ 10× π).

## Next steps

None recommended inside this family. The κ ∝ 1/b² penalty makes any identity whose angle is
carried at b ≤ 2 uncompetitive. A field-independent argument (angle capacity plus Hadamard)
shows that some term must have 10^{b(1−α)} ≲ (k/θ_min)·Π_{i≠j}(2·log_{p_min}10·b_i), so a
"fat" term at small b is unavoidable with few terms.
