# Tail and exponent: the real tail of the coreless expansion

Agent slug `tail-and-exponent`, 18 December 2026. All files are in this folder. No
repository file was modified and nothing was committed.

**Verdict: DEAD for the exponent. Constant: LIVE only conditionally, and no known
identity reaches the bar.**

* The tail is a computation-type residual. My fastest evaluator, a Pfaff-transformed
  factorial series (the real analogue of attack-log §18c), costs κ ≈ 0.5–3 times FLINT's
  π per digit for d = 1−i.
* Within the coreless family, α → 0 is impossible over any fixed prime set. This is a
  theorem: the subspace theorem gives α → 1, and Baker gives an effective form. For
  growing prime sets, θ = Σα_j grows (heuristic). The real-precision fraction is
  therefore bounded below by a constant, and the exponent cannot drop.
* Prime grouping, including the weighted prime-CRT of §18b, does not reach the tail.
  The tail *is* the §18b integer correction, taken modulo 10^{αn/(1−α)}.

---

## Idea

In the coreless scheme of the BRIEF, the head is near-linear and the tail
T = −Im[G·S] costs real work, with

* G = d^{m0}·2^{n−a·m0}·5^{n−c·m0}, an exact Gaussian integer;
* S = Σ_{j≥1} z^j/(m0+j), with z = d/X, X = 2^a·5^c and m0 = ⌊n/max(a,c)⌋.

The mission has three parts:

1. Evaluate S to P = αn + O(1) digits as cheaply as possible when m0 is huge, and
   measure it.
2. Decide whether any family of identities makes α → 0.
3. Look for any other way to make the expensive precision sublinear.

## Why it is not a closed door

The BRIEF lists the coreless expansion as an open lead whose tail had never been
measured or bounded. Three points:

* The tail evaluators are new code.
* The α → 0 question is the S-unit question "larger d has not been searched".
* Prime grouping (§18a, and Theorem F in floors-and-loopholes) is examined only to show
  how far it reaches.

The Pfaff transform used here is not new to the repo. It is the real-tail version of
§18c's Newton finite-difference identity, which the repo already applies to the 2-adic
core. The `coreless-harness` agent also found it independently.

## Mathematics

### 1. Tail evaluators

**(A) Direct binary splitting.**

* Form: S_J = T/(B·X^J).
* Merge rule: T = T_L·X^{len_R}·B_R + d^{len_L}·B_L·T_R, with B = Π(m0+j).
* Arithmetic: Gaussian with 3-multiplication products. Powers of d and of 5^c are
  cached by length.
* Terms: J ≈ (αn + w + g)/(b(1−α)).

Each leaf carries log₂m0 + log₂X bits but gains only log₂(X/|d|) bits, so the top size
is about αn·(3.32 + log₂(n/b)/b)/(1−α) bits. That is an inflation of
1 + log₂(n/b)/(3.32b). For fixed b it is Θ(log n): this is the third log, the "harmonic
product".

**(B) Pfaff / factorial series.** Put a = m0+1, w = z/(z−1) = d/(d−X) and e = d−X. Then

  Σ_{j≥1} z^j/(m0+j) = z·Φ(z,1,a) = z/(a(1−z))·₂F₁(1,1;a+1;w) = −d/(a·e)·Σ_{k≥0} k!/(a+1)_k·w^k.

* Term k gains log₂(X/|d|) + log₂((a+k)/(k+1)) bits. While k ≪ m0, that is about
  log₂(m0/k) + 1.44 more bits than (A), for the same log₂m0-bit leaf.
* It converges for Re z < 1/2.
* Binary splitting uses p(i) = (i+1)·d and q(i) = (a+1+i)·e.
* (A) and (B) agree to better than 10^−39 in every test.

**(C) Alternatives examined and rejected.**

| Approach | Outcome |
|---|---|
| Laplace/asymptotic in 1/m0: Φ = ∫e^{−at}/(1−ze^{−t})dt → Σc_k k!/a^{k+1} | Divergent, because there are poles at t = log z + 2πik. Optimal truncation reaches only (1−α)n digits, so it is usable only if α < 1/2. It needs as many terms as (A). 1/(1−ze^{−t}) has infinitely many poles, so it is **not D-finite**: there is no recurrence for c_k and no binary splitting, and computing them directly is quadratic. |
| Euler–Maclaurin in j | z^j is geometric, not slowly varying. Summation by parts reproduces the divergent series above. |
| Chebyshev/quadrature on z∫₀¹x^{m0}/(1−zx)dx | About αn/log(1/α) nodes at M(P) each. Quadratic. |
| tail = −log(1−z) − head | Circular. The head is known only mod 1, so the log is needed to n digits. The cost is exponent 2 via AGM, which is the same as computing π. |
| Exact d^{m0} | Used. It costs O(M(P)), 0.02 s at 10^7. |
| Combining s series of the same base | The precision becomes max_j α_j, but E_m = Σc_j d_j^m is an order-s recurrence. The s integrals ∫t^{m0+i}/B(t) dt (i < s) are independent, so the work stays at s tails. |
| Cancelling tails with n-dependent c_j | The vector (c_j·d_j^{m0}) must lie near the kernel of a Vandermonde system. Integrality forces \|c_j·d_j^{m0}\| ≳ \|d\|^{m0}, so the gain is only R·log₁₀(m0/R) digits. |
| Reducing mod 10^K inside the tree (10-adic) | Only the top log₂(inflation) levels shrink. Every lower level still carries J·log₂m0 bits. |

### 2. Can α → 0? (coreless family)

Notation:

* The identity is Σ_j c_j·arg(z_j) = kπ/4, with z_j = 10^{b_j} − d_j.
* α_j = log₁₀|d_j|/b_j. The term log₁₀|c_j|/n is negligible. θ = Σ_j α_j.
* φ(z_j) ∈ Z^t is the vector of ord_ϖ − ord_ϖ̄ over the split primes p = ϖϖ̄.
* The identity holds iff the φ(z_j) are linearly dependent.

**(i) Fixed prime set ⇒ α → 1. This is a theorem, though ineffective.**

* If z = 10^b − d is an S-unit, then ξ = z/10^b is an S′-unit, with
  S′ = S ∪ {1+i, 2±i}.
* The p-adic subspace theorem (Ridout-type bound for S-units; Evertse 1984) gives
  |1−ξ| ≥ H(ξ)^{−ε} for all but finitely many ξ. Since H(ξ) = 10^{O(b)}, this means
  |d| ≥ 10^{b(1−O(ε))}.
* Baker–Wüstholz gives an effective version, α ≥ 1 − C(S)·log b/b.

**(ii) Growing prime sets. This is a heuristic.**

* The model: the primitive part of z is a random Gaussian integer of norm at least
  10^{2b(1−α)}. The content g divides d.
* The expected supply at (b, α) with smoothness bound y is about
  10^{2αb}·ρ(2b·ln10/ln y).
* In the de Bruijn range (u = 2b·ln10/ln y), supply ≥ 1 requires **α ≥ ln u/ln y**.
* In the few-primes range (t split primes of mean log size ln p̄), it requires
  **α ≥ 1 − λ·ln(e/λ)/ln p̄ ≥ 1 − 1/ln p̄**, where λ = 2t·ln p̄/(2b·ln10).
* A generic relation needs **s ≥ t+1** terms. So θ ≥ (t+1)·ln u/ln y_t with
  y_t ≈ 2t·ln t, and this grows like t/log t.

So θ is small only for small identities (b ≲ 4, t ≲ 3), and those are a finite search.
Every infinite family has either α → 1 (bounded t) or θ → ∞ (growing t). This supports
the conjecture in floors-and-loopholes that inf θ = θ* > 0. It also rules out choosing
b ~ log n to remove the inflation: no identities exist there with α bounded away
from 1.

**(iii) Consequence for the exponent.**

* The cost is Õ(n) for the head plus Σ_j C_tail(α_j·n).
* C_tail(D) = Θ(D log³D) by binary splitting. The only route to O(D log²D) is the
  circular one with D = n.
* Since θ ≥ θ* > 0, the family has the exponent of computation.

It **can** give only a constant factor, R = h + Σ_j α_jκ_j. It **cannot** reach k < 2:
that would need θ = O(1/log n), which (i) and (ii) exclude.

### 3. Prime grouping, the §18b lever, and other mechanisms

**The CRT split.** Write a tail term as t_m = A_m/(m·10^k), with k = bm − n > 0,
A_m = −Im(d^m), and m = m′·2^e·5^f. Then

  frac(t_m) = frac(A_m·u_m/m′) + frac(A_m·v_m/(2^{k+e}·5^{k+f})).

* The **word part** (first term) is head-like and can be grouped by prime.
* The **10-adic part** (second term), summed over the J tail terms, is one residue
  modulo 2^K·5^K, with K ≈ bJ ≈ αn/(1−α) + O(1).
* That residue contains J = Θ(n/b) inverses of log₂n-bit integers at Θ(n)-digit
  precision. Its only primes are 2 and 5, so grouping by prime makes a single group,
  and that group is the whole computation.

`crt_split.py` checks this decomposition exactly.

**The §18b weighted prime-CRT.** For Σ_j w_j/(m0+j) with w_j = d^j·X^{J−j}, prime CRT
gives Z_w + Σ_p c_p/q_p, where the c_p are word residues.

* Since |G|/X^J ≤ 10^{−(α²n+w+g)/(1−α)}, the term G·(Σc_p/q_p)/X^J is negligible.
* What remains is frac(T) = frac(−Im(G·(Z_w mod X^J))/X^J).
* So the tail is exactly the §18b integer correction taken mod 10^{bJ}: Θ(N) digits.
  It is equivalent to the top P digits of the real sum.

§18a works for the *unweighted* harmonic atom only because there Z is O(log K) bits.
With exponential weights, prime CRT moves the harmonic denominators into Z_w instead of
removing them. **Removing them cheaply is equivalent to the decimal tail problem
itself.** It is not a separate lever.

For d = 1−i the factor d^{m0} absorbs the 2-part. What is left is a 5-adic core of
about 0.699·αn/(1−α) ≈ 0.057n digits, against 0.075n real digits. That is a 1.3×
constant at best.

**Other ideas, all DEAD:**

* *Tail-of-tail.* G is a generic exact integer, so frac(G·S) is a convolution of all
  digits of S.
* *Binary routing through d = 1−i.* Since d^4 = −4, the tail becomes binary digits of a
  series with 25^j denominators. The 5-adic core returns.
* *Number-field d with small house.* An integral linear functional sees max|σ(d)|.
  Kronecker and Dobrowolski keep that above 1. The subspace theorem in K gives the same
  α → 1. This overlaps with `other-fields-coreless`.

## Complexity

Bit model, M(n) = n log n, b and d fixed, D = αn.

| Part | Cost |
|---|---|
| Head, naive (this code) | (n/b)·O(log n) word operations |
| Head, prime-grouped | O(n log log n) word operations |
| G = d^{m0}·10^r | O(M(D)) |
| Tail, direct binary splitting | O(M(D·(1+log₂(n/b)/(3.32b)))·log D) = O(D log³D) |
| Tail, Pfaff binary splitting | O(D log³D), with top size 0.5–0.8× that of the direct splitting |
| Finish | O(M(D)) |

The tail has the exponent of Chudnovsky. Only the constant changes.

## Prototype and verification (exact commands and output)

Build:

```
gcc -O2 -o coreless coreless.c -lflint -lgmp -lmpfr -lm
gcc -O2 -o pi_ref pi_ref.c -lflint -lgmp -lmpfr
```

Everything ran on one thread under `nice -n 10`, with FLINT 3.0.1, on a shared machine
at load 3–5.

**Reference.** `./pi_ref n` (arb_const_pi) took 0.022 s at 10^5, 0.296 s at 10^6, and
5.13–5.27 s at 10^7.

**Agreement and single-series checks.**

* `./coreless agree a c dr di n`: for (2,2,1,−1), (4,4,3,2), (1,1,0,−2) and (3,1,−1,−1)
  at n = 1000–20000, the two evaluators differ by less than 6e−40.
* `./coreless arg a c dr di n 1` compares head + tail with arb atan2 at full precision.
  All five cases match to 30 digits: 100−(1−i) at 1000 and 54321, 10^4−(3+2i),
  10+2i, and 40−(−1−i).

**π digits from the whole coreless pipeline, certified, checked against `pi_2M.txt`.**

The three-term identity 16·arctan(1/5) − 4·arctan(1/41) + 8·arctan(1/99), with all
tails real, run as `./coreless pi N 12 1`:

```
N=1 141592653589  N=2 415926535897  N=50 058209749445  N=1000 938095257201
N=4000 666557309254  N=12345 624053460372  N=99991 549362464641  N=250000 676441524695
N=1000000 w=12 digits=130927562832 certified=1 match_ref=1  total 2.179s (heads 1.152s, tails 1.026s)
```

At 10^6 the three tails took 0.308 s, 0.673 s and 0.045 s.

Machin as a coreless identity, run as
`./coreless pi N 12 1 16 1 1 0 -2 -4 4 4 -38 -42`. This is
16·arg(10+2i) − 4·arg(10^4 − (−38−42i)), with θ = 0.739.

* It certified and matched at N = 1, 777, 31415, 200000 and 10^6.
* At 10^6 its tails took 0.40 s + 0.70 s, against 0.315 s for π in the same session.

**Tail cost per digit at n = 10^7** (`kappa_scan_1e7.txt`).

* κ = t_tail/(α·t_π), with t_π ≈ 5.2 s. Gaussian arithmetic is included.
* "Wildcards" is that agent's κ for the same d.

| b | d | α | κ direct | κ Pfaff | wildcards | model 4.73/(b(1−α)) |
|---|---|---|---|---|---|---|
| 1 | 1−i | 0.151 | 7.12 | **2.88** | 6.2 | 5.57 |
| 2 | 1−i | 0.075 | 2.50 | **1.67** | 2.6 | 2.56 |
| 3 | 1−i | 0.050 | 1.53 | **1.31** | 1.4 | 1.66 |
| 4 | 1−i | 0.038 | 1.25 | 1.20 | 1.0 | 1.23 |
| 6 | 1−i | 0.025 | **0.74** | 0.90 | 0.71 | 0.81 |
| 8 | 1−i | 0.019 | **0.52** | 0.77 | 0.48 | 0.60 |
| 1 | −2i | 0.301 | 13.4 | 6.25 | – | 6.77 |
| 2 | 2i | 0.151 | 4.53 | 3.54 | – | 2.78 |
| 2 | 2+i | 0.175 | 5.89 | 3.16 | – | 2.87 |
| 4 | 3+2i | 0.139 | 1.92 | 1.82 | – | 1.37 |
| 6 | 30i | 0.246 | 1.63 | 1.97 | – | 1.05 |
| 8 | 3+2i | 0.070 | 0.94 | 1.31 | – | 0.64 |

* **Against the wildcards numbers:** Pfaff beats them by 2.2× at b = 1 and 1.6× at
  b = 2. It ties at b = 3. At b ≥ 4 my numbers equal theirs within noise, because the
  Pfaff gain log₂(m0/k) is small next to 3.32b.
* **Against the model κ ≈ 4.73/(b(1−α)) from floors-and-loopholes:** it is confirmed in
  form, to within a factor of 2 either way. The model is beaten for |d| = √2 at b ≤ 3.
  It is exceeded by 1.2–1.9× for |d| ≥ 2 and for Gaussian d at b ≥ 4, because of
  Gaussian overhead and because κ grows with α at fixed b.
* **Growth from 10^6 to 10^7** was 17–21× for the tails and 17.5× for π.

**CRT split** (`python3 crt_split.py`, output in `crt_split_output.txt`). The exact
identity holds in all four cases. The 10-adic modulus is about αn/(1−α) digits, plus the
truncation margin:

```
n=1000 b=2 d=1-1i  m0=500 J=63  frac(tail) == frac(word+10adic): True   10-adic modulus 2^126 5^126 = 126 digits
n=3000 b=4 d=3+2i  m0=750 J=133 frac(tail) == frac(word+10adic): True   10-adic modulus 2^532 5^532 = 532 digits
```

**Identity supply and minimum θ** (`identity_search_output.txt`,
`circuits2_theta060_output.txt`).

The sieve `./sunit_sieve 9 100000 0.5 2000` ran in 15 s. It found 899,628 values
z = 10^b − d with b ≤ 9, |d| ≤ min(10^{b/2}, 2000), and a 10^5-smooth primitive
part. The 58 MB file is in the scratchpad, and the same command regenerates it.

Candidates left after pruning:

| α ≤ | candidates | primes |
|---|---|---|
| 0.15 | 13 | 20 |
| 0.20 | 55 | 59 |
| 0.25 | 322 | 267 |
| 0.30 | 8,938 | 3,500 |

Search results:

* **s = 2, exhaustive to θ ≤ 1** (`pairs.py`). Only two identities: Machin at
  θ = 0.739, and arctan(5/99) + 3·arctan(1/4) = π/4 at θ = 0.805.
* **s ≤ 4, exhaustive to θ ≤ 0.6** (`circuits2.py`, completed): **none**.
* **s = 3, 4 up to θ ≤ 0.8**: nothing below Machin.
* **s ≤ 5 with every α_j ≤ 0.30, and s ≤ 6 with every α_j ≤ 0.25:** no identity with
  θ ≤ 1.
* Known gap: a 4-term circuit whose first two members have identical support would be
  missed.

`gaussian-coreless-search` covers the broader space.

## Verdict

**DEAD for the exponent.** The obstruction is a positive decimal residual of
computation type:

* (a) Over a fixed prime set, α → 1 (subspace theorem; Baker gives an effective form).
  Over growing prime sets, θ grows like t/log t (smooth-number heuristic).
* (b) The tail is not D-finite in 1/m0. Its D-finite forms carry log₂m0-bit leaves, and
  those give the third log.
* (c) Prime grouping and §18b weighted CRT only rename the tail. It becomes the
  integer correction Z_w mod 10^{αn/(1−α)}.

**Constant: LIVE only conditionally.** Single tails are cheap. At 10^7 the
(b = 2, d = 1−i) tail costs 1/8 of FLINT π. A win would need
Σ_j α_jκ_j + h ≲ 0.8, but no identity with s ≤ 4 and θ ≤ 0.6 exists in the searched
pool. The best one, Machin at θ = 0.739, runs about 3.5× slower than π in tails alone.

## Next steps

1. Any identity from `gaussian-coreless-search` can be plugged into
   `./coreless pi N w 1 c a c dr di …`. Use Pfaff at b ≤ 3 and direct at b ≥ 6.
2. Replace the naive head (about 1 µs per term) with the repo's prime-grouped word
   phase.
3. The only open lever is an evaluator for Φ(d/10^b, 1, a), with a ≈ n/b and D = αn,
   costing o(M(D)·log²D) without the full-precision log. This is the same as computing
   the §18b integer correction Z_w.
