# Weighted reconstruction

[All algorithms](../) · [Paper 1](../../papers/01-weighted-reconstruction/) · [Lean statements](../../formalization/BBP/Main.lean)

Multiplying the BBP series by $10^{N-1}$ introduces a factor of $5^{N-1}$.
A term that looks negligible before that multiplication can still change
the requested digits. The algorithm groups the terms and reconstructs
the needed residues of entire blocks.

## Try a window

The [optimized C++ program](../../decimal_extract_weighted_optimized.cpp)
requires a C++17 compiler with unsigned 128-bit integers, GMP and its C++
bindings. From the repository root in PowerShell with GCC on the path, run

~~~powershell
g++ -O3 -std=c++17 decimal_extract_weighted_optimized.cpp -lgmpxx -lgmp -o extract_weighted_optimized.exe
./extract_weighted_optimized.exe 32 --timing
~~~

The expected output is `028841971693`. This program uses a fixed guard of
192 bits by default. If the interval touches a decimal boundary it reports
an error and prints no digits. A larger guard, for example `--guard=384`,
requests a fresh calculation. The [recorded checks](../../validation/weighted_optimized_checks_2026-10-24.json)
include a deliberately insufficient guard, recovery with a larger guard,
and digit comparisons against directed MPFR rounding.

## Why the method works

Prime-power partial fractions determine a rational block modulo the
integers. That information alone can be ambiguous after a binary division.
For example, $1/3$ and $4/3$ agree modulo one, but their halves differ
by $1/2$. A short real expansion determines the missing integer exactly.
The algorithm then combines the shifted blocks and bounds the remaining
rounding and tail errors.

For fixed output width, the [paper](../../papers/01-weighted-reconstruction/)
balances these costs with blocks of length about
$N/2^{\sqrt{\log_2 N}}$. It gives $O(N\log^{5/2}N)$ bit work including
retries and $O(N)$ stored arithmetic bits plus workspace. The native
program uses [bounded-word accumulation](../../decimal_extract_weighted_words.hpp)
and the fixed guard above.

The [Lean development](../../formalization/README.md) proves correctness
for a variant using exact rational assembly. Its cost theorem assumes
the stated bit charges and a bound on rational approximations to π.
The formal proof covers that variant. The C++ implementation and the
paper's storage bound require separate arguments.
