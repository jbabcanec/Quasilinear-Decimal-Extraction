# Delta and the cost of twelve decimal digits of π

16 December 2026

[Window extractor](../decimal_extract_delta.cpp) · [Build](../build_grid.ps1) · [Benchmark record](delta_grid_2026-12-16.json) · [Raw outputs](delta_grid_2026-12-16_raw) · [Verifier](verify_delta.py)

The input is a one-based position \(N\) after the decimal point. The requested result has twelve digits, including any leading zeros. Both programs start from the position alone. Delta forms a narrow part of a product of two high-precision factors. Kagari computes a prefix through position \(N+11\) and the comparison reads its final twelve digits.

## The measured comparison

**Delta took less computation time and used less peak resident RAM in all 24 comparisons.** Each of the 12 Delta requests has two comparators, the standard and reduced-memory Chudnovsky runs from the same round. All 36 processes returned matching twelve-digit windows. These measurements cover three positions on one CPU.

At 100 million even Delta's slowest run (3.252354 s) beat the fastest y-cruncher run (3.687 s) by 11.8% of the latter's time. Delta's highest peak (453.34 MiB) was 8.5% below the smallest y-cruncher peak (495.54 MiB). These two extrema for y-cruncher came from different modes. At 31,622,777 the narrowest time margin was just 12.59 ms. The comparison does not predict the ordering at every size.

| Position | Round | Delta ms / MiB | Kagari standard ms / MiB | Kagari reduced ms / MiB | Window |
|---:|---:|---:|---:|---:|:--|
| 10,000,000 | 1 | 221.75 / 81.84 | 294.00 / 136.40 | 254.00 / 137.91 | `725915133612` |
| 10,000,000 | 2 | 220.05 / 80.22 | 261.00 / 136.35 | 248.00 / 137.89 | `725915133612` |
| 10,000,000 | 3 | 214.23 / 80.94 | 258.00 / 136.39 | 243.00 / 137.92 | `725915133612` |
| 10,000,000 | 4 | 211.53 / 81.45 | 268.00 / 136.35 | 241.00 / 137.83 | `725915133612` |
| 31,622,777 | 1 | 858.17 / 188.32 | 1000.00 / 201.30 | 1020.00 / 201.23 | `944657636130` |
| 31,622,777 | 2 | 835.89 / 186.85 | 973.00 / 201.23 | 963.00 / 201.20 | `944657636130` |
| 31,622,777 | 3 | 847.59 / 185.91 | 1004.00 / 201.28 | 988.00 / 201.26 | `944657636130` |
| 31,622,777 | 4 | 923.41 / 187.34 | 936.00 / 201.18 | 1062.00 / 201.29 | `944657636130` |
| 100,000,000 | 1 | 3144.30 / 450.44 | 3837.00 / 513.02 | 3750.00 / 495.54 | `221505880957` |
| 100,000,000 | 2 | 3252.35 / 451.46 | 3687.00 / 513.04 | 3858.00 / 495.68 | `221505880957` |
| 100,000,000 | 3 | 3036.40 / 451.93 | 3740.00 / 512.99 | 3794.00 / 495.61 | `221505880957` |
| 100,000,000 | 4 | 3047.08 / 453.34 | 3816.00 / 512.97 | 4059.00 / 495.55 | `221505880957` |

Each cell contains one process's computation time in milliseconds and peak working set in MiB. The test used Windows x64 on an AMD Ryzen 7 5700 with eight physical cores and sixteen logical processors. Each process ran alone at normal priority with access to all sixteen processors, mask 0xFFFF, and sixteen requested workers. The comparison used one frozen Delta binary throughout. The same y-cruncher v0.8.7 build 9547 Kagari worker ran each of its two Chudnovsky modes. Both y-cruncher modes used RAM, decimal conversion, no hex conversion, no digit file and no optional output verification.

Each request ran as a fresh process in a new empty directory, with two seconds of rest before launch. System file caches remained intact. No GPU, saved digits, stored numerical transforms or previous residues entered the computation. The launch order reverses within pairs of rounds. The [driver](compare_delta.ps1) captured Windows peak working set and peak private commit through retained process handles. It also recorded process wall time and aggregate CPU time. Working set is resident memory. Private commit measures a different resource and includes DLL initialization before the internal timer starts.

Delta's timer starts before the arithmetic initialization and ends on certification. The y-cruncher measurement uses Total Computation Time. Launch costs and digit-file writes are excluded. Comparing these times answers how long each method took to supply the requested window. The programs do different amounts of work. Delta cannot supply y-cruncher's full prefix from its output.

At 100 million Delta also used 31.72–32.16 aggregate CPU-seconds, compared with 49.28–52.86 for standard and 49.38–51.31 for reduced-memory Kagari. The fastest recorded y-cruncher π stage alone was 3.418 s, before the base conversion. Delta's entire computation was faster at that position. Private commit was 462.12–465.13 MiB for Delta and at least 486.18 MiB for either y-cruncher mode.

At 10 million Delta had **higher peak private commit**, 130.45 MiB against 126.13–127.93 MiB, despite lower working set. A diagnostic build recorded a 130 MiB commit peak already at initialization. Peak private commit favored Delta in the remaining 16 comparisons.

## How the extractor works

Write \(n=N-1\), \(S\) for the Chudnovsky series in the normalization of [the derivation](delta_landen.md), and \(G\) for the guard. At every depth,

\[
 x\simeq 2^P\,426880/S,\qquad
 y\simeq 2^G\,10^n\sqrt{10005},\qquad
 xy/2^P\simeq 2^G\,10^n\pi.
\]

The program computes both factors at precision linear in \(N\). It never asks a π library for the prefix. The [diagonal projection](../decimal_window_band.hpp) visits only the limb pairs that can affect the window and its carry allowance. High diagonals are multiples of the modulus. The omitted low diagonals contribute less than one projected unit. The final check encloses the fractional part on the circle and accepts only a unique decimal cell. A boundary hit increases the guard and recomputes the request. The executable supports positions through 500 million and guards through 4096 bits. It fails explicitly on an unresolved cell.

At 100 million the input to the projection used \(P=332{,}193{,}056\), \(G=96\) and 7,052,289 terms including the constant. The y-cruncher log reports 7,051,380 CommonP2B3 terms. The speed difference cannot be explained by fewer series terms. Several changes affect the work and the peak together.

* The [tree](../decimal_delta_tree.hpp) constructs the lower prime factors when their parent needs them. The upper tree shares one power of 10005 at each level. A worker releases each child's storage as it consumes it. The final quotient retains the [bounded suffix shortening](stride.md#error-bound-for-shortening-the-final-branch).
* The [shifted root](../decimal_delta_finish.hpp) can run alongside the tree. A [descending block multiplication](../decimal_delta_chain.c) caches the transform of the multiplier and uses its old limb storage to protect the overlap. If the next block starts at limb \(i\) and has length \(a\), its product with a \(b\)-limb multiplier overwrites only the bottom \(b\) limbs of the completed part beginning at \(i+a\). Restoring those limbs by addition, with carry into the completed part, preserves the exact product by induction. The signed root error is transformed once for two corrections.
* The [FFT adapter](check_delta_fft.md) constructs each pair of reflected rows from a small table. The [spectrum planner](../decimal_grid_build.py) minimizes stored transform slots across the permitted prime counts and radices. For a grid of \(d\) points per prime and \(p\) primes, the array stores \(pd\) doubles. The planner retains the original coefficient bounds. Scratch storage is shared through a locked allocation list.

## What the complexity result covers

The [variable-argument analysis](delta_landen.md) transports both Chudnovsky weights through a finite number of Landen steps. After \(j\) steps the new argument has magnitude less than \(2^{11-57\cdot2^j}\). The C++ code implements the transformed series, a tail enclosure, the original split at depth zero and the integer selection rule. Both routes end in the same extraction step.

With \(M(b)=O(b\log b)\) bit multiplication and division and square root in \(O(M(b))\), the **scalable automatic algorithm** has \(O(N\log^2 N)\) bit cost including retries and \(O(N)\) live arithmetic bits plus workspace. The proof uses growing indices and a wide-guard fallback. Its order matches classical AGM methods. The upper bound comes from the argument transformation. The final projection alone does not remove a logarithm from the series computation.

**Every timed request used depth zero.** The corresponding dense algorithm has the conservative \(O(N\log^3 N)\) bound used for [Stride](stride.md). The selector first prefers a positive depth at \(2^{496}\) bits on the tested grid of powers of two. This is a prediction of the work proxy far outside the executable range. No timing here tests that transition. A forced positive depth can be much slower at practical sizes.

Yee [lists](https://www.numberworld.org/y-cruncher/internals/formulas.html) \(O(N\log^3 N)\) for Chudnovsky under the same multiplication convention. His [binary splitting description](https://www.numberworld.org/y-cruncher/internals/binary-splitting.html) identifies CommonP2B3. The [denominator theorem](delta_denominators.md) proves strict asymptotic separation for a specified class of dense versions of that recurrence, allowing approximate weighted sums and even omitting the top of the tree. It relies on explicit product costs. Neither the timings nor the published upper bound imply a lower bound for the private executable.

A separate [direct finite-sum construction](delta_poles.md) recovers exact Chudnovsky blocks using shared prime-power residues and shorter Euler rows. Six direct and twelve Euler reconstructions passed exact checks. The proposed \(O(N\log^2 N\log\log N)\) cost requires batching the residue queries. This experiment contributed no speed or memory saving to the timed executable.

## Checks and reproduction

On the final build, 198 window cases passed, including 95 paired evaluations, 49 retries and 50 forced positive depths. Twelve invalid requests were rejected. The arithmetic checks included 201 comparisons with directed MPFR enclosures for the transported factor, 72 radicals, 162 reciprocals, 360 fixed blocks, 1,776 prime intervals and 24 complete rational comparisons. The transform checks compared 32,501,888 roots and 32 transforms against FLINT. The overlap checker passed 84 cases. Independent π values are used in these tests only.

Use PowerShell 7.3 or newer with MSYS2 UCRT64, FLINT 3.6.0, GMP, MPFR, OpenBLAS and Python. The Python tests use the existing independent BBP executable. Check the local recorded hashes before rebuilding. Recompiling can change executable hashes. The script assumes the existing y-cruncher installation. Choose an unused name for any repeated benchmark.

~~~powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
python -B validation/verify_delta.py validation/delta_grid_2026-12-16.json
./build_grid.ps1 -Tests
./extract_delta_grid.exe 100000000 --threads=16 --timing
./validation/compare_delta.ps1 -DeltaBinary ./extract_delta_grid.exe `
    -ExtraSources 'decimal_grid_build.py','build_grid.ps1','tmp/grid_chain.c','tmp/grid_quotient.c' `
    -Positions 10000000,31622777,100000000 -Rounds 4 -RestSeconds 2 `
    -OutputPath validation/delta_grid_repeat.json
python -B validation/verify_delta.py validation/delta_grid_repeat.json
g++ -std=c++17 -O3 validation/check_delta_poles.cpp -o tmp/check_delta_poles.exe
./tmp/check_delta_poles.exe
g++ -std=c++17 -O3 validation/check_delta_recovery.cpp -lgmpxx -lgmp -o tmp/check_delta_recovery.exe
./tmp/check_delta_recovery.exe
~~~

### Earlier measurements

The sizes were known during tuning. The earlier executable, built with [build_delta.ps1](../build_delta.ps1), used a different transform planner. The [two-engine pilot](delta_2026-12-16.json) retained its original driver and verifier in its raw directory. Its first verifier expected three engines. The current verifier checks the actual two-engine schedule and the archived hashes. The [three-engine comparison](delta_full_2026-12-16.json) passed all four 100-million rounds. In the [smaller-size checks](delta_sizes_2026-12-16.json) the first build lost one 10-million timing to reduced-memory Kagari and used about 9 MiB more RAM than either mode at 31,622,777. That prompted the revised planner. The main table includes only the fresh comparison of the revised binary.
