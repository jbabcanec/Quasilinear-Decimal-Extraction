# CPU extraction by cyclic residuals

[Program](../decimal_extract_cpu.cpp) · [Reproduction](README.md#cpu-only-comparison) · [Baseline proof](halves_derivation_2026-12-14.md)

The input is the one-based starting position N. The output consists of
12 digits directly after shifting π by n = N − 1 decimal places. The
algorithm starts with no saved digits, residues, powers or prime tables.
It computes two high-precision factors, then evaluates only the diagonals
needed for the decimal window. It never constructs the preceding decimal
digits. The internal operands still grow with N.

## What changes in the split

The [series](../decimal_cpu_split.hpp) uses the same two halves, rounding
and tail bound as the [original extraction](halves_derivation_2026-12-14.md).
A parallel segmented sieve builds the odd primes through six times the
term count. After the scale powers are available, workers can make the
left multipliers before merging the numerators. The
[local split](../decimal_tile_fast.hpp) uses prime-power valuations
inside small groups. For each prime power q at most 32, a 64-term
group contains at least floor(64/q) complete denominator hits. All
but the first of these full periods can be taken out as a common
cancellation factor independent of the starting index. The residual
valuation is evaluated at the actual index. Above the local cutoff,
prime intervals give both multipliers directly. Where three nested
intervals contribute an identical set of primes, compute that product
once and cube it. The changes preserve the original rational sum.

## Recovering signed errors from cyclic products

The expensive step in several Newton updates is forming a large product
to recover a much smaller difference. If |E| < 2^(B−2) and E = A − xy,
a residue of E modulo M = 2^B − 1 determines E uniquely by centering.
Write x and y in base 2^w, where B = w L and L is a power of two.
Since (2^w)^L = 1 modulo M, the high coefficients wrap back to the
beginning. An L-point number-theoretic transform therefore suffices
even when the ordinary product has nearly 2L coefficients.

The [C adapter](../decimal_cpu_cycle.c) uses FLINT's prime transforms
and Chinese remainder reconstruction. Each cyclic coefficient has at
most as many summands as the shorter operand has base-2^w digits. The
code checks FLINT's bound on that length for each candidate profile.
After reconstruction, a carry beyond B bits is added at the low end.
If no useful length passes the checks, the ordinary product is used.

The [factor routines](../decimal_cpu_cycle.hpp) recover the exact
signed errors used by the original iterations.

* For the inverse square root, E = 2^(2m) − 10005 r². The bound
  |E| < 2^(m+8) allows B ≥ m+11.
* During the reciprocal iteration E = 2^(L+m) − r t₀, where L now
  denotes the retained precision of the denominator. The error of
  r is at most one unit and the denominator truncation costs less
  than 2^(m+1) in the product. Thus |E| < 2^(L+2) and B ≥ L+4 suffices.
* For the final quotient, b is the bit length of the left numerator T,
  q the left denominator, C = 426880 and m the half precision. Write
  Cq = a·2^s with a odd. Under the checked conditions s ≥ b−m+2 and
  s < b, removing those zeros gives the same provisional quotient
  x = floor(ar / 2^(b−s)). The error E = 2^(m+s)a − xT has
  |E| < 2^(b+1). A cyclic product with B ≥ b+4 determines it exactly.

For the last case a shorter transform can also work. Choose B slightly
below b and let h = b+4−B. The code checks h ≤ B/12, h ≤ m+s, and that
a and x fit in B bits. Fold T modulo M, rotate a by m+s bits modulo M,
and subtract the cyclic product to get v ≡ E (mod M) with |v| ≤ M.
For j = (E−v)/M we have

    j ≡ v + xT (mod 2^h),    |j| < 2^(h−1).

This follows from M ≡ −1 modulo 2^h, the trailing zeros in the first
term of E and the bound on |E|. Multiplying just the low h bits of
x and T and centering gives j. Restore E = v + jM. This avoids the
next larger transform without a probabilistic carry assumption.

After recovering each error, the same shifts and rounding apply as in
the baseline proof. The [final band](band_derivation_2026-12-14.md)
uses the same four-unit allowance and retries a cell near a boundary.
The series and shifted radical overlap in time. Their timers cannot
be added to get total computation time.

## Scaling

With fixed parallelism and one logarithmic-guard pass, the conservative
bit-work estimate is O(M(N log N) log N), where M(b) denotes b-bit
multiplication. This gives O(N log³ N) for M(b) = O(b log b).
The live operands use O(N log N) bits plus arithmetic workspace.
The reciprocal and radical use O(M(N)) work under the usual regularity
assumptions. In the indexed model the final projection alone takes
O(N log N) work. The term count remains Θ(N).

As with the baseline this is a growing-index model. The executable
uses fixed machine words and caps N at 500 million. For the bound,
keep 128 top tiles and a bounded number of interval-product levels
inside each tile, then use ordinary cancellation below. A local cutoff
of max(8192, ceil(tile_width/64)) is identical to 8192 throughout the
supported range. Extrapolating a fixed cutoff to unbounded inputs
would introduce additional prime scans and product trees. The same
conventional O(N log³ N) estimate applies to Chudnovsky binary
splitting in general. The comparison establishes no smaller exponent
and gives no independent proof of y-cruncher's internal complexity.

