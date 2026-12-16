# One decimal index and a shared denominator for three arctangents

14 December 2026

The [split extractor](../decimal_extract_cyclotomic_split.cpp) evaluates a
12-digit decimal window from scratch. The [earlier direct loop](../decimal_extract_cyclotomic.cpp)
uses the same identity. In the split version one exact rational tree replaces
the individual large divisions after the word terms. No table of digits or
previously computed coefficients is needed.

## Identity

The Gaussian product

    (5+i)^2 (11+i) (97+30i) = 20618 (1+i)

has argument π/4. The sum of the positive angles is below
2/5+1/11+30/97 < 1, so

    π/4 = 2 atan(1/5) + atan(1/11) + atan(30/97).

The three factors can be evaluated as polynomials at X=10, respectively
X+2i, X+1+i and X²+3iX−3. The first differs from 5+i by a positive
real factor. The last polynomial has roots of modulus √3 and arguments
−π/3 and −2π/3. Taking the imaginary part of the logarithmic expansions
of the factors gives

    π/4 = Σ_{m≥1} [f_m + g_m + t_m] / (m·10^m)

    f_m = 2^(m+1) χ₄(m)
    g_m = 2^floor(m/2) φ(m)
    t_m = [m odd] 3^ceil(m/2) χ₋₃(m).

Here χ₄ has period four with values (0,1,0,−1), φ has period eight
with values (0,1,−1,1,0,−1,1,−1), and χ₋₃ has period three with values
(0,1,−1). Each list starts at residue zero. In particular

    atan(30/97) = Σ_{j≥0} (27/10^6)^j
                    (3/(10(6j+1)) − 27/(10^5(6j+5))).

## Cutoffs and certification

Let n be the requested one-based position minus one and G the guard in
bits. The absolute weights are at most c·b^(m/2) with (b,c) equal to
(4,2), (2,1), (3,2). Including the outside 4 and the shift, the geometric
tail bound after M is 5c·10^n (√b/10)^(M+1). Use

    M = n + floor((u n + 200000 (G+6))/(664384 − u)),

where u is 200000, 100000 or 158497 respectively. The integer inequalities
10^100000 > 2^332192 and 3^100000 < 2^158497 imply

    (M+1−n) log₂(10) − (M+1) log₂(√b) > G+6.

Thus each shifted tail is below 2^(−G−2). Denote the three cutoffs
by A, B, C in the order f, g, t. They satisfy n < B ≤ C ≤ A.

For m ≤ n, take the three weights together modulo m and multiply by
4·10^(n−m) modulo m. The m=1 term is an integer and multiples of four
vanish. At most one floor at scale 2^G is charged for each other early
index. Charge one more floor for the entire residual tree below and one
unit for all three tails. If the interval of that radius around the
computed residue fails to fit strictly in one decimal cell, double G
and recompute. The command rejects a guard above 1,000,000 bits.

## Shared split

For a node [l,h) inside [n+1,A+1), put

    a = h−1,   b = min(a,B),   c = min(a,C),   u(m) = ceil(m/2).

The [core header](../decimal_cyclotomic_core.hpp) stores D, F, G₁ and T.
At a normalized node D is the LCM of odd m in the interval together with
m/2 at m ≡ 2 mod 4 up to B. Empty sets give one. The three invariants are

    F/D  = Σ_{l≤m≤a} χ₄(m) 5^(a−m)/m
    G₁/D = Σ_{l≤m≤b} 2 φ(m) 2^(u(b)−u(m)) 5^(b−m)/m
    T/D  = Σ_{l≤m≤c, m odd} χ₋₃(m) 3^(u(m)−u(l)) 10^(c−m)/m.

The leading 2 in G₁ handles the only even denominators. Each merge
aligns the two child intervals by the changes in their exponents and
scales both numerators by their missing LCM factors. At the root the
shifted residual is exactly

    4 [ 2^(C+1) F
        + 2^(C−B+floor(B/2)−1) 5^(A−B) G₁
        + 3^u(n+1) 5^(A−C) T ]
       / [D · 2^(C−n) 5^(A−n)].

The code reduces this signed numerator modulo the denominator, then
computes its single directed floor.

Up to eight indices fit in a signed 128-bit leaf when h ≤ 10^6.
There are at most six active denominators and each weight is at most
2·10^7, giving a numerator below 6·2·10^7·(10^6)^5 < 2^127.
Larger indices use at most four slots, hence at most three denominators
below 2^30 and weights at most 2·10^3. Below a block of 128 slots the
tree can use products instead of LCMs. The final short block is normalized
even when it fits a single leaf.

For an odd prime power q count hits among odd m and among the odd m/2
values separately. At a raw block remove one factor of the underlying
prime for each hit beyond the first. At a merge remove one such factor
if both children have a hit. This is precisely the product-to-LCM or
shared-GCD correction by prime valuations. Two hits imply q divides the
difference of two original indices, so q is smaller than the interval
width. A single odd prime sieve to A−n suffices.

## Size and limits

For fixed G the number of distinct residual denominators is
(A−n)/2+(B−n)/4+O(1), about 0.260n. All three weighted streams still
need arithmetic. The count alone makes no prediction about wall time.

For width w, D divides the LCM of w consecutive integers ending at h−1.
That LCM divides binom(h−1,w)·lcm(1,…,w). Indeed, after removing the
entry of maximal p-adic valuation from the product, at least floor(w/q)−1
hits remain for each prime power q ≤ w. The Chebyshev bound and the
size of the geometric weights give O(w log(2+(n+G)/w)) bits per component.
With O(s log(s+2)) multiplication and division on s-bit integers, a
conservative bound on the balanced split at fixed G is O(n log³(n+2))
bit operations. This includes balanced construction of the common factors.
The depth-first arithmetic needs O(n) bits plus multiplication workspace,
with the odd sieve and list also of linear bit size. The early modular
powers take O(n log(n+2)) word operations. These estimates are per pass.
The single-threaded prototype checks an arithmetic range limit of
500,000,000. Running time and available memory may impose lower limits.

## Reproduction

From the repository root using MSYS2 UCRT64 and GMP,

    g++ -std=c++17 -O3 -march=native -Wall -Wextra decimal_extract_cyclotomic_split.cpp -lgmpxx -lgmp -o extract_cyclotomic_split.exe
    python validation/check_cyclotomic_split.py
    g++ -std=c++17 -O3 -march=native -Wall -Wextra validation/check_cyclotomic_core.cpp -lgmpxx -lgmp -o check_cyclotomic_core.exe
    ./check_cyclotomic_core.exe

The [window checks](check_cyclotomic_split.py) passed all 24 archived
cases through position 100,000, 14 block-boundary windows with an
independent complex recurrence, two guard tests, plain output and nine
invalid inputs. The [local checks](check_cyclotomic_core.cpp) passed
196 synthetic intervals, including both sides of the packing threshold
and short intervals at absolute indices up to 720,001,027.
