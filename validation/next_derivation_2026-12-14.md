# Faster exact arithmetic for a window of π

[Implementation](../decimal_extract_next.cpp) · [Benchmarks](next_2026-12-14.md) ·
[Previous cyclic residuals](cpu_derivation_2026-12-14.md) ·
[Two-half identity and error bounds](halves_derivation_2026-12-14.md)

## Problem and retained precision

Position N counts from 1 after the decimal point. Write n = N−1.
The program requests 12 digits. With guard G and binary precision P it
forms approximations to 2^P · 426880/S and 2^G · 10^n · √10005.
Here S is the Chudnovsky series. The [diagonal band](band_derivation_2026-12-14.md)
takes only the required part of the product. Neither the decimal
prefix nor a full-precision π value is assembled.

The [new split](../decimal_next_split.hpp) uses 64 equal intervals
above the local cells. Round the number of nonconstant terms up to
64 ceil((P+256)/(47·64)) in the two-half calculation. The tail and
quadratic error arguments only require an even count with 47 times
the count at least P+256. Both still hold. Small requests use the
existing direct rational path. The four-unit final error allowance and
the retry on an ambiguous decimal cell are unchanged.

## Allocate canceled factors to the terms that still need them

Consider a prime power q = p^e. A numerator hit at index i and its
denominator at j ≥ i contribute a p to term k for i ≤ k and another
for k < j. All terms have at least one p. Canceling that common
factor leaves one p exactly on i ≤ k < j. The same argument applies
independently at every prime power, with the special 2 and 3 factors
handled as in the earlier split.

The [tile algorithm](../decimal_tile_next.hpp) groups up to 512 terms
per cell and handles the two endpoint cells locally. It assigns p to
a disjoint cover of the intervening complete cells by maximal nodes
of the binary tree. Each affected term receives exactly one extra p.
A numerator whose denominator lies beyond the tile contributes to
the later siblings on its path. For an entire group of three numerator
hits preceding the tile, carry the cube root of the corresponding
denominator product to earlier siblings. For primes larger than six
times the tile width the two endpoints cannot both lie in the tile.
The odd multiples of those primes identify numerator hits, and their
ordinary multiples identify denominator hits. The implementation
reconstructs only what the next merge consumes.

## Convert the integer to residues with two modular products

Each of the eight FLINT 3.6.0 transform primes on the tested system
has the form p = K·B+1, where B = 2^41 and p < 2^50. These properties
are checked at initialization. A transform digit has at most 192 bits.
Split it into five base-B chunks c₀ through c₄, padding with zeros.
Because −KB ≡ 1 modulo p, the digit is congruent to

    c₀ + B²(c₂ − Kc₁) + B⁴(c₄ − Kc₃)   (mod p).

The two inner differences are exact integers with magnitudes below p,
so binary64 represents them exactly. Only two modular products with
the existing powers of two are needed. The [converter](../decimal_next_radix.h)
uses the standard FLINT path for incomplete input blocks. The
[initialization](../decimal_next_scratch.h) retains the installed
converter if the prime conditions fail. No powers or digits are
loaded from a previous run.

## Keep the working rows together

The [fused transform](../decimal_next_fft.c) uses the same modular
butterflies and the same pointwise scaling as FLINT. For larger products
it performs the column transforms, then finishes both forward transforms,
the pointwise product and the inverse for each full row before advancing.
The last partial row requires the inverse of the rightmost columns first.
Only the requested transform entries participate in the pointwise step.

## Reconstruct each coefficient with one estimated quotient

Let L be the product of d transform primes, 4 ≤ d ≤ 8. Each scaled
residue is less than its prime, so the unreduced CRT sum S satisfies
0 ≤ S < dL. The [reduction](../decimal_next_crt.h) uses the leading
32 bits D of L. For e = bit_length(L)−32, let H = floor(S/2^e).
It estimates the quotient by

    q = floor((H+1) ceil(2^64/D) / 2^64).

The real expression inside the floor is at least S/L. Since D ≥ 2^31
and H < d(D+1), its excess over S/L is less than
(d+1)/D + (H+1)/2^64 < 1. Thus q is either exact or one too large.
The table 0, L, …, dL suffices even for the one-too-large case. These
prime profiles leave enough high bits in the coefficient for the top
bit of S−qL to distinguish underflow. If it is set, add L back once.
The [boundary tests](check_next_crt.c) hit values immediately below,
at and above each attainable multiple.

## Reuse an operand and reconstruct only the needed high bits

The [quotient and root](../decimal_next_quotient.hpp) each reuse a
transform of a common operand built during the current calculation.
For the quotient this is the reciprocal. For the root it is the
signed Newton error. The [high-product routine](../decimal_next_quotient.c)
can skip low reconstructed coefficients. It verifies the missing carry
before trusting the result.

Let w denote the digit width, a the first input length in digits and
J the first reconstructed coefficient. The contribution skipped below J
is less than a·2^(Jw+w+1), by bounding each diagonal by a·2^(2w)
and summing a geometric progression. For a shift c, the guard limb is
g = floor(c/64)−1. The code chooses J with Jw+w+64 ≤ 64g and the
input size guarantees a < 2^63. Thus the discarded amount is below
2^(64g). At most one unit can enter the guard limb. A retained limb
strictly between 0 and 2^64−1 proves no carry above that limb and
a nonzero discarded tail. A negative product therefore rounds down
to the negative of the magnitude floor minus one. Ambiguous cases
use the exact full product.

The first root correction also needs the bit length of its unshifted
product V. A conservative lower bound on the product length gives a
common discard count b no larger than either required shift. From
v = floor(V/2^b), recover the length as bit_length(v)+b, except when
V is negative, |v| is a power of two and the discarded tail is nonzero.
Subtract one in that case. The sum of the two operand 2-adic valuations
decides whether the tail is nonzero. All subsequent shifts therefore
match the earlier iteration.

## Complexity

The calculation still uses Θ(N) series terms. With fixed parallelism,
logarithmic guard and quasi-linear multiplication M(t) = O(t log t),
the conservative growing-index estimate remains O(M(N log N) log N),
or O(N log³ N) bit work per pass. Live operands use O(N log N) bits
plus arithmetic workspace. The shortened diagonal projection alone
costs O(N log N) in the indexed model.

This model keeps the upper tree depth bounded. The executable accepts
N through 500 million. Within that range a tile contains at most
2,048 cells. In a growing-index generalization, increase the cell width
by powers of two as necessary to preserve that bound and use the usual
cancellation split below the cells. An unbounded tree of fixed 512-term
cells would need a separate analysis of the prime interval assignments.
The optimizations here target elapsed time and the amount of arithmetic
at practical sizes. There is no new asymptotic exponent.

