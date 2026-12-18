# Coreless harness: certified HEAD / REAL-TAIL extraction for arg-identities

Agent slug `coreless-harness`, 18 December 2026. Everything here lives in
`experiments/left-field/coreless-harness/`. No repository file was modified.

**Verdict.** For the three-term identity this is **DEAD** as a speed route.
On one thread it is 1.24 to 1.41 times slower than FLINT 3.0.1's pi plus the
window, and 1.16 to 1.40 times slower than the repo's exact-core engine on the
same machine. The obstruction is the 1/m denominators in the tail binary
splitting. The tail operands are 9 to 10 times its precision, against about 6.7
for Chudnovsky, so a tail digit costs 1.2 to 2.1 times a digit of pi.

The mechanism itself is **LIVE-CONSTANT, conditional**. An identity wins only
if `head/pi + Σ_j alpha_j·rel_j < 1`. The harness and `costmodel.py` measure
or predict `rel_j` for any (X, d). For X = 10^4 to 10^6 with small d, `rel` is
0.5 to 0.7, so terms of that shape would be cheap if an identity made only of
them existed.

## Idea

Take an exact identity `lhs·pi = Σ_j c_j arg(X_j − d_j)` with
`X_j = 2^a 5^e`. Expand each argument as `arg(X − d) = −Im Σ_m d^m/(m X^m)`
and multiply by 10^n:

* **Head.** Term m is `−C Im(G_m)/m` with `G_m = 10^n d^m/X^m` a Gaussian
  integer. Its fractional part comes from residues modulo `K = den(C)·m`.
* **Tail.** The remaining terms equal `−C Im(G_H·S)`, where
  `S = Σ_{t≥1} y^t/(H+t)` and `y = d/X`. This is one real number of size
  `|G_H| = 10^(alpha n)`. It is evaluated to precision `log2|G_H| + B` bits
  with a rigorous error, and no exact 2-adic or 5-adic core is kept.

The harness takes the identity as data, certifies the window and retries when
the window is near a carry. Its costs are measured against full computation.

## Why it is not a closed door

This is the BRIEF's "coreless expansion" lead, built and measured. It is not
a base-10 BBP formula: the tail is a genuine real computation. It is not tree
rearrangement either. What the real tail buys is freedom of representation:
any convergent form of S may be used, and the exact-core approach cannot do
that. The Pfaff form below is the first payoff.

## Mathematics

**Head criterion.** Write `d = (1+i)^s 5^u d'`. Then `G_m ∈ Z[i]` exactly
when both of these hold:

* `A(m) = n − a m + ⌊s m/2⌋ ≥ 0`
* `B(m) = n − e m + u m ≥ 0`

H is the largest such m. The integer content of d^m extends the head: for
41 + i at 40 it runs to m = 0.4n instead of n/3. For a unit d' the head term is
`±2^A(m) 5^B(m)`. Otherwise one Gaussian modular power is needed.

**Tail size.** `log2|G_H| = n log2 10 + H log2(|d|/X)`. For the three-term
identity at all measured n this is **1.0000 n, 1.3932 n and 0.2500 n bits**:
alpha = 0.3010, 0.4194 and 0.0753, the BRIEF's values once the extended head
of the 41 series is used.

**Grouping.** When `d^r` is real for some r in {1, 2, 4}, put
`t = ρ + r v` and `z = y^r = p/q`. Then

    Im(G S) = Σ_ρ Im(G d^ρ) X^−ρ · S_ρ,   S_ρ = Σ_v z^v/(A_ρ + r v),

which gives r − 1 nonzero real series. For other d, one Gaussian series is
used.

**Pfaff form.** Applying Pfaff's transformation to `₂F₁(1, A/r; A/r+1; z)`
gives

    S_ρ = q/((q−p)A) · Σ_k k! w^k/(A/r+1)_k,   w = z/(z−1).

For z = −1/25 this is w = 1/26. Each term then gains
`log2 26 + log2((A/r + k)/k)` bits instead of log2 25 bits. It is a different
rational from any partial sum of the original series, so the exact-core
approach cannot use it. The harness estimates the operand size of both forms
and picks the smaller.

**Binary splitting.** The plain form keeps (N, Bm) with
`V = N/(Bm q^(len−1))`. The Pfaff form uses the standard P/Q/T recursion.
Leaf blocks of 16 terms are evaluated sequentially.

**Rigour**

* *Head.* FMA modular multiplication in doubles, exact for K < 2^30. 22-bit
  limbs of R/K are summed exactly in doubles, since every partial sum stays
  below 2^53. The truncation error lies in `[0, count·2^−22L)`.
* *Tail.* The truncation bounds are geometric, with a 4-bit margin:
  * plain: `|z|^V/((1−|z|)A)`
  * Gaussian: `|y|^T/((1−|y|)(H+1))`
  * Pfaff: `t_(K+1)/(1−w)`, with t computed through lgamma.

  Each bound is added to the arb ball radius. Every later step is done in arb
  ball arithmetic.
* *Certification.* The window is returned only if
  `floor(lo·10^w) == floor(hi·10^w)` over the total ball. Otherwise 3 more limbs
  (66 bits) are added and the whole computation is repeated. The retry path was
  exercised by starting at 22 bits.

## Complexity

The model counts bit operations, with M(n) = O(n log n).

* **Head.** About n/b terms, each with O(log n) word modular multiplications.
  This is O(n log n) word operations, so quasi-linear.
* **Tail.** Binary splitting over `T ≈ P/g` terms, where `P = alpha·n·log2 10`
  and `g = log2(q/|p|)` (or `log2(X/|d|)`). The top operands are `κ·P` bits,
  with `κ ≈ r'(2 log2 H + log2 q)/g` for the plain form, and κ grows like
  log n. The cost is O(M(κP) log T) = **O(alpha·n log^3 n)**.

So the exponent is **k = 3**, the same as Chudnovsky binary splitting. The
whole question is the constant `Σ_j alpha_j κ_j` against Chudnovsky's operand
factor of about 6–7, and that factor grows more slowly with n than κ does.
Measured: the relative cost of a tail digit rose 10–35% from 1e6 to 1e7.

A smaller exponent would need alpha → 0 as n grows. That would require
identities whose expansion points grow with N, and none is known.

## Prototype and verification

Files:

| File | What it is |
| --- | --- |
| `harness.py` | Python reference, generic complex and grouped tails, exact rationals. Also the CLI, with `--engine c` to run the C binary on a JSON identity |
| `coreless.c` | FLINT/GMP C engine with an AVX-512 head |
| `flint_pi_window.c` | Baseline: `arb_const_pi`, one multiplication by 10^n, certified window |
| `identities/*.json` | The four identities tested |
| `costmodel.py` | Cost predictor for any identity |
| `validate.py`, `validate_c.py` | Correctness sweeps |
| `bench.py` | Interleaved timing |
| `kappa_sweep.py` | Cost of a tail digit per (X, d) |
| `gcd_reduction_sizes.py`, `lcm_vs_product.py` | Operand-size experiments |

Build and use:

```
gcc -O3 -march=native -ffp-contract=off coreless.c -lflint -lgmp -lm -o coreless
gcc -O3 -march=native flint_pi_window.c -lflint -lgmp -lm -o flint_pi_window
python3 harness.py --identity identities/three_term.json --N 100000 --w 12             # Python reference
python3 harness.py --identity identities/three_term.json --N 1000000 --w 12 --engine c # C engine
./coreless 1000000 12 16/1:5:0:-1 -4/1:40:-1:-1 8/1:100:1:-1   # series C:X:dr:di, pi = Σ C arg(X − d)
python3 costmodel.py --identity identities/three_term.json --N 10000000
```

An identity file has the fields
`{"lhs_pi": "1/4", "series": [{"c": 4, "z": [5,1], "X": 5}, ...]}`, meaning
`lhs·pi = Σ c arg(z)` expanded at X. You may give `"d"` in place of `"z"`. The
identity is checked exactly (as a Gaussian product) and numerically before use.

**Correctness.** All windows were compared with the 2M-digit reference.

* `python3 validate.py`: `TOTAL 620 windows, 0 mismatches`. This covers the
  three-term, Machin (239 at 250, d = 11 − i), Euler (2 and 4) and Hutton
  (5 with d = 2 − i, 10 with d = 3 − i) identities. Positions 1–60, 40 random
  ones up to 1e4 and 7 up to 1e5 were checked in both tail modes, plus forced
  retries, all of which certified on the second try.
* `python3 validate_c.py`: `TOTAL 1608 windows, 0 mismatches`. The same four
  identities were checked in every C tail form (auto, plain, Pfaff, Gaussian,
  FLINT hypgeom), at positions up to 1,999,988, plus forced retries.
* At 1e7 every program returns `725915133612`: coreless, FLINT and the repo
  engine.

**Timing.** These are medians of the CPU time (user + sys, taken from `wait4`)
for one thread, from interleaved runs with 7, 5 and 3 repetitions at the
three sizes. Commands: `python3 bench.py`, output in `bench_output.txt` and
`bench_results.json`. Machine: Xeon at 2.1 GHz with AVX-512, 4 cores shared
with about 6 other agents (load 4–6), FLINT 3.0.1, GMP 6.3.0, gcc 13.3.

| N | FLINT 3.0.1 pi + window | coreless (auto: Pfaff 5) | head | tail | coreless (plain only) | repo exact-core engine (`decimal_extract_three_term.cpp`, 1 thread) |
| --- | --- | --- | --- | --- | --- | --- |
| 1e5 | 0.021 | 0.027 | 0.005 | 0.020 | 0.036 | 0.023 |
| 1e6 | 0.390 | 0.484 | 0.051 | 0.429 | 0.692 | 0.416 |
| 1e7 | 6.21 | 8.78 | 0.57 | 8.20 | 10.55 | 6.27 |

The cost of printing only the window, once pi is known, is small: 0.0012,
0.016 and 0.22 s at the three sizes.

**Each series at 1e7 (auto mode, median times).** "Top" is the sum of the
binary-splitting top operands, in bits.

| Series | Form | Tail precision (bits) | Terms | Top (bits) | κ = top/precision | Binary splitting (s) | Finish (s) |
| --- | --- | --- | --- | --- | --- | --- | --- |
| arctan(1/5) at 5 | Pfaff | 10,000,001 = 1.000 n | 1,195,025 | 90.8 M | 9.08 | 2.38 | 0.10 |
| arctan(1/41) at 40 | plain ×3 | 13,931,571 = 1.393 n | 2,166,927 | 138.7 M | 9.96 | 4.25 | 0.85 |
| arctan(1/99) at 100 | plain ×3 | 2,500,004 = 0.250 n | 305,198 | 21.1 M | 8.45 | 0.41 | 0.09 |

The Pfaff form cut the 5-series splitting from 3.77 s to 2.38 s and its top
operands from 111 M to 91 M bits.

**Cost of a tail digit.** Command: `python3 kappa_sweep.py`, output in
`kappa_output.txt`. The column "rel" is (tail seconds per tail digit) divided
by (FLINT pi seconds per digit). The total tail cost relative to pi is
Σ alpha·rel.

| (X, d) | Form | alpha | κ (1e7) | rel at 1e6 | rel at 1e7 |
| --- | --- | --- | --- | --- | --- |
| 5, −i | Pfaff | 0.301 | 9.08 | 1.07 | 1.33 |
| 40, −1−i | plain ×3 | 0.419 | 9.96 | 1.83 | 2.08 |
| 100, 1−i | plain ×3 | 0.075 | 8.45 | 0.93 | 1.16 |
| 250, 11−i (Machin's 239) | Gaussian | 0.548 | 16.2 (1e6) | 6.27 | n/a |
| 10^3, 1+i | plain ×3 | 0.050 | 6.44 | 0.63 | 1.08 |
| 10^4, 1+i | plain ×3 | 0.038 | 5.50 | 0.56 | 0.67 |
| 10^6, 1+i | plain ×3 | 0.025 | 4.60 | 0.38 | 0.54 |
| 10^3, 2+i | Gaussian | 0.117 | 9.68 | 2.00 | 2.08 |
| 10^6, 7+3i | Gaussian | 0.147 | 6.01 | 1.22 | 1.35 |
| 10^6, 300+200i | Gaussian | 0.139 | 9.09 | 2.09 | 2.02 |

The fitted model is `rel ≈ c·κ`, with `c ≈ 0.15·sqrt(κ/8)` for the real forms
and `c ≈ 0.22·(κ/6)^0.25` for the Gaussian form. FLINT pi corresponds to
`κ ≈ 1/0.15 ≈ 6.7`. `costmodel.py` predicts the measured totals to within
about 10%: 0.45 s against 0.48 s (three-term, 1e6), 1.17 s against 1.21 s
(Machin), 8.7 s against 8.4 s (Hutton).

**Real tail against exact core.** Here "same machine" means the repo engine
was rebuilt here, unmodified.

* *Same range.* The repo's core ranges are exactly my tail ranges, with
  215,366, 216,711 and 30,534 terms at 1e6.
* *Precision against core size.* The real tail needs only 1.00 N, 1.39 N and
  0.25 N bits of precision, against the repo's reduced core denominators of
  2.27 N, 1.65 N and 0.42 N. I reproduced 2.24 N for the 5-series with
  `gcd_reduction_sizes.py`.
* *Time follows the operands.* The time goes into the unreduced
  binary-splitting operands: 9 to 14 N bits at the top, against roughly 1.2 N
  for the LCM of the denominators (`lcm_vs_product.py`: 5-series product
  4.35 N against LCM 1.24 N at 1e6). With LCM merges, the repo engine is faster
  on the same machine: 6.27 s against 8.78 s at 1e7.
* *Ceiling of full gcd reduction.* `gcd_reduction_sizes.py`: full reduction
  would shrink the Pfaff 5-series operands from 8.62 n to 2.63 n bits at 1e6.
  For the 41 sub-series it gains almost nothing (4.14 n against 3.68 n),
  because there the precision itself dominates: each of the three sub-series
  carries the full 1.39 n bits. The arctan(1/41) tail at 40 alone costs about
  0.8 of pi. So the three-term identity cannot beat FLINT pi on one thread
  even with perfect reduction.
* **Answer.** Treating the cores as real tails needs less information but is
  not cheaper in time. Its only real gain is the freedom to transform the tail,
  such as the Pfaff form.

**Baseline caveat.** The repo reports that the same exact-core engine is 1.95
times slower than FLINT 3.6.0's pi on its workstation. Here it ties with FLINT
3.0.1's pi. So the pi in FLINT 3.0.1 is about 1.9 times weaker than a current
FLINT, and against a modern baseline coreless three-term is about 2.5 times
behind.

## Verdict

* **Three-term identity, and Machin, Euler and Hutton.** DEAD. The obstruction
  is the cost of the tail binary splitting. The 1/m denominators add
  2 log2 H bits per term, so a tail digit costs 1.1 to 2.1 times a digit of pi.
  With Σ alpha = 0.795, the identity cannot win. Generic-d tails are 1.5 times
  worse again because of the complex arithmetic. Machin's 239 at 250 has
  rel = 6.3.
* **The coreless mechanism.** LIVE-CONSTANT, conditional on an identity
  existing with
  `Σ_j alpha_j·rel_j + head < 1` (about 0.5 against a modern FLINT). Each term
  needs a large `log2(X_j/|d_j|)` and a small alpha_j. Terms like (10^4..10^6,
  small d) have rel of about 0.5 to 0.7 and alpha of about 0.03, which would be
  very cheap. Whether such identities exist is for the identity-search agents.
* **Not LIVE-EXPONENT.** k = 3 for any fixed identity.

## Next steps

1. Rank candidate identities from the sibling agents with
   `python3 costmodel.py --identity cand.json --N 1e7`, then confirm with
   `harness.py --engine c` at 1e6. Look for `Σ alpha_j c κ_j ≲ 0.5`.
2. Factored gcd removal (Xue style) in the Pfaff P/Q tree. This would shrink
   operands up to 3.3 times for series like the 5-series, but it does not help
   tails whose precision dominates, like the 41 series.
3. Tails are independent and parallelise trivially. The repo already sees the
   three-term identity win with 16 threads. Under the BRIEF's total-work cost
   model this does not change the verdict.
