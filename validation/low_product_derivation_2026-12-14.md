# A decimal window from two separately rounded factors

14 December 2026. The [experiments](windows_native_2026-12-14.md) compare
two implementations. Both use high-precision auxiliary quantities. The
distinction matters under the [project definition](../decimal_extraction_paper.tex)
of extraction. Neither path computes a high-precision value of π or the
integer part of its decimal shift. Both do arithmetic on the scale of
the whole position. There is no saved table and no sublinear cost claim.

## One projection for two identities

Let N ≥ 1 be the first requested digit after the decimal point, n = N−1,
and C = 10¹². The target is floor(C frac(10ⁿπ)). In
[decimal_extract_window.cpp](../decimal_extract_window.cpp), set

    D = ceil(3321929 n / 1000000)
    h = 64 ceil((D + 2G + 16)/128)
    P = 2h − G
    β = 2^h.

Thus P ≥ n log₂ 10 + G + 16. Start at G = 96 unless overridden.
Choose U,V with UV equal or very close to π. Round the two factors
independently to integers x,y satisfying

    |x − 2^P U| ≤ 1,        |y − 2^G 10ⁿ V| ≤ 1.

Arb tracks the enclosure of each scaled value. Require a finite ball of
radius at most 1/2 and round its midpoint to nearest. Reject a wider
enclosure. Writing x = x₀ + β x₁ and y = y₀ + β y₁, compute only

    r = (x₀ y₀ + β ((x₁ y₀ + x₀ y₁) mod β)) mod β²
    f = floor(r / 2^P).

The omitted high-high product contributes an exact multiple of β².
Since β² = 2^(P+G), f is the low G bits of floor(xy / 2^P).
The error from rounding the factors, in units of the last retained bit, is

    |xy / 2^P − 2^G 10ⁿ UV| ≤ |U| + 2^(−16) |V| + 2^(−P).

The final floor costs less than one more unit. In both constructions
below, f is within three units of 2^G frac(10ⁿπ) on the circle modulo
2^G. Write C f = d 2^G + r₀. If min(r₀, 2^G − r₀) > 3 C, the interval
around f stays strictly inside a single decimal cell, including at the
wraparound. Print d padded to 12 digits. Otherwise double G and redo
the whole pass. If the next G exceeds 4096 the program returns an error.
The CLI supports N through 500 million subject to available memory.

This is elementary truncation into three half-size products. Each of
the two cross products is computed in full before discarding its high
part. [Harvey's truncated multiplication](https://arxiv.org/abs/1703.00640)
is relevant to improving that step. No specific FFT speedup follows
from counting these three products.

## Chudnovsky factors and error

Use the [Chudnovsky identity](https://arxiv.org/abs/2003.06668).
With A = 13591409, B = 545140134 and R = 640320,

    S_K = Σ_{0≤k<K} (−1)^k (A+Bk) (6k)! / ((3k)! (k!)³ R^(3k))
    π = 426880 √10005 / S_∞
    U = 426880 / S_K,      V = √10005,      K = ceil((P+64)/47).

The ratio of successive factorial coefficients before division by R³ is
24(6k−5)(2k−1)(6k−1)/k³ < 1728 for k ≥ 1. Since R³/1728 = 53360³ > 2^47,
even after multiplying by (A+Bk)/(A+B(k−1)) < 42 the terms decrease
in magnitude. The alternating remainder is at most (A+BK) 2^(−47K).
For this CLI range A+BK < 2^55. Both sums exceed 10⁷ by the first two
terms. Consequently the error in UV after scaling by 2^G 10ⁿ is less
than one unit. For larger asymptotic positions the extra tail allowance
can grow logarithmically. Here U < 0.043 and V < 101, so the rounding
bound is also less than one. Together with flooring this proves the
three-unit bound.

### Cancelling factors inside the exact rational sum

[decimal_window_split.hpp](../decimal_window_split.hpp) computes S_K as T/Q.
There are m = K−1 nonconstant terms. For k ≥ 1 use

    p_k = (6k−5)(2k−1)(6k−1)
    q_k = k³ R³ / 24 = k³ 2^15 (10005³ / 3)
    t_k = (−1)^k (A+Bk) p_k.

For consecutive left and right intervals multiply the p and q components,
and combine t as t_L q_R + p_L t_R. A common factor of p_L and q_R
can be cancelled before this combination. It divides both contributions
and the two products. Equivalently, every summand uses the earlier
numerator hit, the later denominator hit, or both. This property also
permits cancelling a whole small subtree at once.

For a prime power q with prime p > 3, each block ending at a multiple
of q has three numerator hits at ceil(q/6), ceil(q/2) and ceil(5q/6)
relative to the preceding multiple. This follows by substituting q ≡ ±1
mod 6. At q = 5 the last hit and denominator coincide. For powers of
3 only the middle factor can hit. Pair each hit with one of the three
copies of the next multiple in k³, allowing equality. Only q ≤ 6w
can give a complete pair inside an interval of w indices, since even
the last hit has floor(q/6) places to the multiple. The tree counts
each pair exactly where it first fits. The implementation combines all
leaves of a small subtree before dividing, including coincident hits
at q = 5. Because tiles have power-of-two sizes of at least 64 with
only the initial tile possibly shorter, the only singleton that can
bypass small-subtree division is k = 1. It has no coincident hit.

After cancelling, the odd part from the factorial is 3^(2ν₃(m!)).
Use 2ν₃(m!) = m − s₃(m) and ν₂(m!) = m − s₂(m), where s denotes
digit sum in the indicated base. Restoring the constant factors gives

    Q = 2^(18m−3s₂(m)) 10005^(3m) / 3^s₃(m).

The tree keeps binary shifts implicit and reconstructs Q at the root.
Add the k = 0 intercept A Q to T at the end. A separate task can build
the denominator while the lower tree runs. This follows the general
idea of [removing common factors during binary splitting](https://arxiv.org/abs/cs/0701151).
The [exact test](check_window_split.cpp) uses the original six-factor
multinomial recurrence and independent factorial valuations.

For fixed parallelism, a conservative estimate for the arithmetic is
O(M(N log N) log N) bit operations with O(N log N) live bits plus
arithmetic workspace. At width w the uncancelled components fit
O(w log N) bits. There are O(N/w) nodes at each of O(log N) levels.
The prime-power scans visit O(w) candidates per node. The product of
the cancellation factors at a merge has O(w) bits by the prime-power
sum bound, and building it by a product tree also fits the estimate.
This uses fast multiplication and division, word indexing and a fixed
small-subtree cutoff. It gives an O(N log³ N) upper estimate when
M(b) = O(b log b). Actual GMP/FLINT timings are implementation dependent.

## AGM factors and error

Use the [Gauss–Legendre iteration](https://arxiv.org/abs/1802.07558) with
a₀ = 1, b₀ = 1/√2, t₀ = 1/4. At iteration k compute

    c_k = (a_k − b_k)/2
    a_(k+1) = a_k − c_k
    b_(k+1) = √(a_k b_k)
    t_(k+1) = t_k − 2^k c_k².

If M is the common mean and T the limiting t, π = M²/T. Use U = M²
and V = 1/T. The code scales and rounds M² and computes a separate
scaled reciprocal of T. It never divides M² by T.

We have c₀ < 1/4 and c_(k+1) = c_k² / (2(a_(k+1) + b_(k+1))) ≤ c_k².
Thus c_k < 2^(−E) for E = 2^(k+1). Since b_k ≤ M ≤ a_k ≤ 1,
the error in replacing M² by a_k² is at most 4·2^(−E).
Successive subtractions from t have ratio at most 2 c_k² < 1/8.
The remaining tail is below 2^(k+1−2E), and T > 1/8. Stop at
E ≥ P+8, widen the computed balls by these two explicit errors before
scaling or inverting, then apply the common radius check. U ≤ 1 and
V < 8 give a rounding error below two units. Flooring accounts for
the third.

One pass uses O(log N) iterations at O(N) bits. Assuming square root
and division cost O(M(N)), the work is O(M(N) log N), hence
O(N log² N) under quasilinear multiplication. Live operands use O(N)
bits plus library workspace at fixed parallelism. This is a bound for
a pass with logarithmic guard, independent of the earlier grouped-prime
proposal. The actual number of full-precision square roots matters for
speed. The 10M case used 24 iterations.

