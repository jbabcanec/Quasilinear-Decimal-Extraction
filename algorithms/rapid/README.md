# Rapid

[All algorithms](../) · [Paper 2](../../papers/02-sometimes-extraction-is-faster/) · [Experiments](../../experiments/)

How much of a multiplication is needed to decide twelve digits? Rapid
constructs two large integers, then examines only the diagonals of their
product that can affect the answer or its error bound.

## Follow one request

Let $S$ be the Chudnovsky sum normalized so that
$\pi=426880\sqrt{10005}/S$. For $n=N-1$, binary precision $P$ and guard
length $G$, the [extractor](../../decimal_extract_rapid.cpp) targets

$$
x\approx 2^P\frac{426880}{S},\qquad
y\approx 2^G 10^n\sqrt{10005}.
$$

1. The [series tree](../../decimal_rapid_split.hpp) cancels common factors.
   For large requests a [reciprocal correction](../../decimal_next_quotient.hpp)
   combines two halves without the last full merge.
2. The [product band](../../decimal_window_band.hpp) approximates
   $\lfloor xy/2^P\rfloor\bmod 2^G$. Upper diagonals vanish modulo
   $2^G$. Omitted low diagonals can cause a carry of at most one unit.
3. The native program allows four units of total error in the projected
   residue. It doubles the guard on ambiguity and reports failure if no
   permitted guard suffices.

Both factors have precision proportional to $N$. The program skips the
decimal prefix, yet its series factor still approximates a known multiple
of π to high precision.

## Build the original native engine

Use PowerShell 7.3 or later on Windows x64 with MSYS2 UCRT64 GCC,
AVX2/FMA, GMP, FLINT 3.6.0 and OpenBLAS. Run from the repository root.
The [build script](../../build_rapid.ps1) calls the
[Compact builder](../../build_compact.ps1) if adapter files are missing.
That step fetches three hash-checked FLINT source files on a fresh checkout.

~~~powershell
./build_rapid.ps1
./extract_rapid.exe 1000000 --threads=4 --timing
~~~

Expect `130927562832`. The JSON on standard error reports elapsed time in
seconds. Root work can overlap the series tree, so use `total` for elapsed
time. The executable accepts positions through 500 million.

## What the comparison establishes

Rapid was faster in twelve paired queries at 100 million and used more
peak RAM in each. At 100,000 and 316,228 the tested y-cruncher worker
was faster. The [measurement notes](../../validation/rapid_criteria_2026-12-15.md)
describe the controls.

The paper's adjacent-position saving compares two ways to decide a
residue **after constructing the same factors**. It assumes a cost for the
direct routine. The separate [tree analysis](../../validation/reduced_tree_bound.md)
counts cumulative bit lengths of reduced fractions. Neither result ranks
the end-to-end running times of Rapid and y-cruncher.
