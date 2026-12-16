# Reproduction guide

Run commands from the project root. Source names are retained so recorded
hashes and historical measurements remain traceable. Algorithm names in
the paper do not depend on those filenames.

For the [paper collection](../papers/) and comparisons that require no
new computation, start with the [offline archive guide](../benchmarks/).
The original local drivers below can require executables, generated
sources and DLLs that are deliberately absent from the public release.

## Delta

The [comparison and reproduction guide](delta.md) covers the paired-row
C++ build, a fixed-width projection, the [Landen transform](delta_landen.md)
and the [product-cost comparison](delta_denominators.md). The separate
[pole experiment](delta_poles.md) includes exact C++ checks for finite
Chudnovsky intervals.

## Wave filters

[Benchmarks](orbit_2026-12-14.md) · [Fixed filter](orbit.md) ·
[Growing filter](orbit_packets.md) · [Cauchy lattice](cauchy_lattice.md)
· [Signed rotation](wild_dynamics.md)

Use PowerShell 7.3+ with the MSYS2 UCRT64 GCC toolchain, GMP, FLINT
3.6.0 and Python. The exact C++ checks are self-contained. The
Python window checks also need extract_bbp_fused_flint.exe. Verify
recorded local hashes before rebuilding executables, since build
timestamps can change hashes. Omit --hashes for a portable check.

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
$env:OMP_NUM_THREADS = "1"
python -B validation/verify_orbit.py --hashes
python -B validation/verify_orbit.py validation/packets_2026-12-14.json --hashes
./build_orbit.ps1 -Tests
./extract_orbit.exe 1000000 --threads=16 --timing
./extract_packets.exe 1000000 --threads=16 --timing
```

For new batches supply the existing Rapid and licensed Kagari binaries
on the same 16-logical-processor machine. The harness accepts extra
manifest files through -ExtraSources. The archive includes the C++
sources, the prior Rapid report and the arithmetic DLLs.

```powershell
$sources = @('decimal_extract_orbit.cpp','decimal_extract_rapid.cpp','validation/rapid_2026-12-14.json',
             'C:/msys64/ucrt64/bin/libgmp-10.dll','C:/msys64/ucrt64/bin/libgmpxx-4.dll','C:/msys64/ucrt64/bin/libflint-24.dll')
./validation/compare_orbit.ps1 -Offsets 100000,1000000 -ExtraSources $sources -OutputPath validation/orbit_local.json
./validation/compare_orbit.ps1 -OrbitBinary ./extract_packets.exe -Offsets 100000,1000000 -ExtraSources ($sources+'decimal_extract_packets.cpp') -OutputPath validation/packets_local.json
python -B validation/verify_orbit.py validation/orbit_local.json --hashes
python -B validation/verify_orbit.py validation/packets_local.json --hashes
```

## Rapid and Modular extraction

See the [trial report](rapid_2026-12-14.md), [raw data](rapid_2026-12-14.json),
[modular derivation](chud_agm.md), [reduced-tree bound](reduced_tree_bound.md)
and [decimal formula investigation](decimal_rows.md).

Use the Windows x64 UCRT64 toolchain described below. The build uses
the Compact adapter sources and reassembles them into separate objects.
If the generated sources are missing it calls the Compact build, which
also builds that executable. Run the hash check on the original
benchmark machine **before** rebuilding any recorded binary. Local
rebuilds can change executable hashes even with unchanged sources.

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
$env:OMP_NUM_THREADS = "1"
python -B validation/verify_rapid.py
# On the original machine, optionally add --hashes to verify all local files.
./build_rapid.ps1 -Tests
python -B validation/check_rapid.py
python -B validation/check_modular_identity.py
./extract_rapid.exe 100000000 --threads=16 --timing
./extract_modular.exe 1000000 --threads=16 --timing
```

The window checks need the independent extract_bbp_fused_flint.exe.
The identity check uses Python with mpmath. The proof checks below
are independent of the benchmark and require no reference digits.

```powershell
g++ -std=c++17 -O2 validation/check_decimal_rows.cpp -lgmpxx -lgmp -o tmp/check_decimal_rows.exe
./tmp/check_decimal_rows.exe
g++ -std=c++17 -O3 validation/check_decimal_powers.cpp -lflint -lgmpxx -lgmp -o tmp/check_decimal_powers.exe
./tmp/check_decimal_powers.exe
```

To rerun the timing protocol with matching archived controls and the
licensed Kagari worker, use a fresh PowerShell 7.3+ process and a
different output path. The harness verifies the original Next manifest
before benchmarking and checks every digit window. It selects Modular
at 1M and Rapid at the other requested positions.

```powershell
./validation/compare_rapid.ps1 -OutputPath validation/rapid_local.json
python -B validation/verify_rapid.py validation/rapid_local.json --hashes
```

## Compact CPU extraction

The [comparison](compact_2026-12-14.md) covers the two modes of
[extract_compact](../decimal_extract_compact.cpp). Both use the same
Windows x64 CPU build with MSYS2 UCRT64, GCC, AVX2/FMA, FLINT 3.6.0,
GMP and OpenBLAS. The [build](../build_compact.ps1) checks the same
three FLINT source hashes as the previous build and fetches missing
files from upstream. Generated files are separate from the preceding
build. FLINT portions are distributed under LGPL version 3 or later.

Run these commands in a fresh PowerShell 7.3+ session. The OpenMP
setting limits DLL startup memory for this shell. The C++ code uses
its own worker pool and explicit FLINT thread counts. The standalone
program retires the unused OpenBLAS pool with the installed DLL's
`gotoblas_quit` entry point. That call is specific to this build and
is unsuitable for embedding in an application that also uses BLAS.

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
$env:OMP_NUM_THREADS = "1"
./build_compact.ps1 -Tests
./extract_compact.exe 100000000 --threads=16 --timing
./extract_compact.exe 100000000 --threads=16 --tight --timing
python -B validation/check_compact.py
python -B validation/verify_compact.py
```

The Python window checks additionally need the previous independent
BBP executable. The [archived batch](compact_2026-12-14.json) can be
checked from its counters alone. Use `--hashes` on the original machine
with the original binaries. A rebuild can have a different hash.
Reproducing the batch requires the archived control inputs and licensed
Kagari binary. Write the local measurements to a separate report.

```powershell
$extra = @('tmp/cm_fft.c', 'C:/msys64/ucrt64/bin/libopenblas.dll', 'C:/msys64/ucrt64/bin/libgmpxx-4.dll')
./validation/compare_compact.ps1 -Offsets 100000000 -Tasks 16 -ExtraSources $extra -OutputPath validation/compact_local.json
python -B validation/verify_compact.py validation/compact_local.json --hashes
```

## Bounded prime batches

The [experimental method](compact_research.md) computes a complete
12-digit window with one worker. It takes a position and an optional
prime-product budget in bits. This controls one product, not total RAM.
The build requires GCC with unsigned 128-bit integer support and GMP.
The BBP executable is needed only by the independent Python checks.
The reported timings extend through one million. Much larger inputs
can require enormous amounts of time.

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
./build_batch.ps1 -Tests
./extract_batch.exe 100000 --batch-bits=32768 --timing
python -B validation/check_batch.py
python -B validation/verify_batch.py
./validation/compare_batch.ps1 -OutputPath validation/batch_local.json
python -B validation/verify_batch.py validation/batch_local.json --hashes
```

## CPU extractor with shared transforms

See the [timings](next_2026-12-14.md), [algorithm](next_derivation_2026-12-14.md)
and [archived measurements](next_2026-12-14.json). Use the Windows
x64, AVX2/FMA and MSYS2 UCRT64 environment in the next section. The
[new build script](../build_next.ps1) verifies three FLINT 3.6.0 files
from the upstream project, downloading any missing sources. It generates
separate files in `tmp` for the adapted arithmetic. FLINT code is licensed
under LGPL 3 or later. Compiled native binaries are CPU-specific.

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
./build_next.ps1 -Tests
./extract_next.exe 100000000 --threads=16 --timing
python -B validation/check_next.py
python -B validation/verify_next.py
```

The C/C++ tests run without reference digits. The Python window checks
use the independent weighted BBP reference built under Equal halves.
The last command verifies the recorded summaries, launch balance and
digit agreement. Add `--hashes` on the original machine to also verify
the exact binaries, libraries and source files. A rebuild can change
a binary hash.

The [comparison](compare_next.ps1) runs the new executable, the previous
CPU executable and a licensed Kagari worker once in each of six possible
orders. The order of the six rounds is randomized. With the exact
archived executables and their dependencies in place, run

```powershell
./validation/compare_next.ps1 -Offsets 100000000,10000000 -Tasks 16 -RestSeconds 5
python -B validation/verify_next.py validation/next_local.json --hashes
```

On a new machine first build the older CPU program and generate a local
baseline with `compare_cpu.ps1` as described below. Pass its JSON file
to `compare_next.ps1` using `-BaselineReport validation/cpu_local.json`.
That report identifies the earlier binary and source files. Every timing
and digit comparison uses freshly launched programs. Both harnesses
accept `-YBinary` for an existing licensed Kagari binary.
The verifier checks the recorded Ryzen configuration of 16 logical
processors with the default Push Pool.

## CPU-only comparison

Use Windows x64, PowerShell 7.3 or later, MSYS2 UCRT64 GCC, GMP and
FLINT 3.6.0 with FFT_SMALL on an AVX2/FMA CPU. The
[build script](../build_cpu.ps1) fetches three specific
[FLINT source files](https://github.com/flintlib/flint/tree/v3.6.0/src/fft_small)
into `tmp` if missing and checks their SHA-256 hashes. They implement
arithmetic and contain no π data. FLINT is licensed under LGPL 3 or later.
The script adapts its multiplication kernel for shared transform tables
and a pool of per-operation buffers. The C++ code uses the resulting
C objects and the system FLINT and GMP libraries.

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
./build_cpu.ps1 -Tests
./extract_cpu.exe 100000000 --threads=16 --timing
python -B validation/check_cpu.py
./validation/compare_cpu.ps1 -Offsets 100000000,10000000 -Pairs 6 -Tasks 16 -RestSeconds 5
```

The Python test uses the independent weighted BBP reference built below.
Only the comparison requires a local licensed y-cruncher Kagari worker.
The harness accepts its path with `-YBinary` and defaults to a new report
in `validation/cpu_local.json`. It launches each process in a separate
empty directory and times it through exit. It checks both priorities,
CPU affinity, selected algorithms, settings and the full 12-digit window.
Every process builds its working data during the timed computation.
The OS file cache is left alone.

## Equal halves

[CPU measurements](halves_2026-12-14.md) · [Derivation](halves_derivation_2026-12-14.md)

Use 64-bit PowerShell 7, MSYS2 UCRT64 with GMP and FLINT including
Arb, and Python 3. The two extractors accept one-based positions from
1 through 500 million subject to available memory. Both emit 12
decimal digits to stdout and optional JSON timing to stderr. Build the
independent weighted BBP reference for the Python checks.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
New-Item -ItemType Directory -Force -Path tmp | Out-Null
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT -I. decimal_extract_halves.cpp -o extract_halves.exe -lflint -lgmpxx -lgmp
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT -I. validation/check_halves.cpp -o tmp/check_halves.exe -lflint -lgmpxx -lgmp
g++ -std=c++17 -O3 -march=native -pthread -DUSE_FLINT decimal_extract_weighted_bbp_direct.cpp -o extract_bbp_fused_flint.exe -lflint -lgmpxx -lgmp
./tmp/check_halves.exe
python -B validation/check_halves.py
./extract_halves.exe 1000000 --threads=16 --timing
```

## GPU extraction

[Measurements and arithmetic](gpu_2026-12-14.md) · [Raw measurements](gpu_2026-12-14.json)

The GPU build also needs the x64 Windows OpenCL loader and a GPU
driver supporting OpenCL C 1.2, 256-thread groups and 64-bit integers.
It selects the first OpenCL GPU. The two kernel sources are compiled
into the executable as strings. No separate SDK or kernel file is
needed at runtime. The reference checks use the build above.

```powershell
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT -I. decimal_extract_gpu.cpp C:/Windows/System32/OpenCL.dll -o extract_gpu.exe -lflint -lgmpxx -lgmp
g++ -std=c++17 -march=native -O3 -Wall -Wextra validation/check_gpu.cpp C:/Windows/System32/OpenCL.dll -o tmp/check_gpu.exe -lgmpxx -lgmp
./tmp/check_gpu.exe 24
python -B validation/check_gpu.py
./extract_gpu.exe 100000000 --threads=16 --timing
```

The comparison scripts use a locally licensed y-cruncher Kagari
worker. Supply its path with `-YBinary` if needed. The GPU comparison
needs both equal-halves executables. The CPU comparison also needs
`extract_window.exe` from the next section. Each script writes a
separate local JSON report. Use `-Offsets @(100000000)` to run only
the primary position.

```powershell
./validation/compare_gpu.ps1 -Repeats 6
python -B validation/summarize_gpu.py validation/gpu_local.json --verify-files
./validation/compare_halves.ps1 -Repeats 3
```

## Jacobi theta root

[Derivation, integer reduction and comparisons](theta_root_2026-12-14.md)
· [Lower tree size](tree_volume_2026-12-14.md)

Use the x64 environment, independent weighted BBP executable and
temporary directory from [Equal halves](#equal-halves). The theta
program uses FLINT with Arb. The separate integer-sum version needs
only GMP and GMPXX. Neither requires OpenCL. The explicit sum modes
are slow, so the examples use small positions.

```powershell
g++ -std=c++17 -O3 -march=native -Wall -Wextra -I. decimal_extract_theta.cpp -o extract_theta.exe -lflint -lgmpxx -lgmp
g++ -std=c++17 -O3 -march=native -Wall -Wextra -I. validation/check_theta.cpp -o tmp/check_theta.exe -lflint -lgmpxx -lgmp
g++ -std=c++17 -O3 -march=native -Wall -Wextra -I. decimal_extract_squares.cpp -o extract_squares.exe -lgmpxx -lgmp
g++ -std=c++17 -O3 -march=native -Wall -Wextra validation/check_square_sum.cpp -o tmp/check_square_sum.exe -lgmpxx -lgmp
./tmp/check_theta.exe
./tmp/check_square_sum.exe
python -B validation/check_theta.py
python -B validation/check_squares.py
./extract_theta.exe 100000 --timing
./extract_theta.exe 10000 --sparse --timing
./extract_squares.exe 10000 --timing
```

The comparisons require a locally licensed y-cruncher worker
(configurable via `-YBinary`). The theta comparison also uses
`extract_halves.exe` above and `extract_means.exe` below.

```powershell
./validation/compare_theta.ps1
./validation/compare_squares.ps1
```

## Product band and series-free experiments

[Measurements](band_2026-12-14.md) · [Derivations](band_derivation_2026-12-14.md)
· [Angle cost study](angle_cost_research_2026-12-14.md)

From the project root in 64-bit PowerShell 7 with MSYS2 UCRT64,
64-bit GMP, FLINT including Arb, and Python 3, build the two
extractors and run a small example.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT -I. decimal_extract_window.cpp -o extract_window.exe -lflint -lgmpxx -lgmp
g++ -std=c++17 -O3 -march=native -Wall -Wextra -pthread decimal_extract_means.cpp -lflint -lgmp -o extract_means.exe
./extract_window.exe 10000000 --threads=16 --edges --band --timing
./extract_means.exe 1000000 --threads=16 --timing
```

The fastest tested combination in this earlier comparison uses `--edges` to change the upper
Chudnovsky tree and `--band` to use a diagonal projection and
shorter starting approximations for the two factors. The old
three-product projection is still available by omitting `--band`.
With `--agm`, the band changes only the final projection. The
standalone squared-means program uses no series. Positions are
one-based and the CLI range is 1 through 500 million, subject to RAM.

Build the reference binary and run the checks in the next section
as well as the band-specific checks below. The guard script needs
the independent weighted BBP executable.

```powershell
New-Item -ItemType Directory -Force -Path tmp | Out-Null
g++ -std=c++17 -march=native -O3 -Wall -Wextra validation/check_window_band.cpp -o tmp/check_window_band.exe -lgmpxx -lgmp
./tmp/check_window_band.exe
python -B validation/check_band_guards.py
```

The [cyclotomic split build](cyclotomic_split_2026-12-14.md#reproduction)
is also needed for the series-free comparison. Both benchmark scripts
use a local licensed y-cruncher worker configurable with `-YBinary`.
The default band script runs two samples per program at 100M. Use
`-Offsets @(1000000,10000000)` to omit that position.

```powershell
./validation/compare_band.ps1
./validation/compare_series_free.ps1 -IncludeLargeOriginal
```

The second comparison predates the band change. It uses the same
arithmetic with the current default flags. To recover its exact
recorded source in a separate directory, use the [pre-band patch](baselines/pre_band.patch).
For the still earlier two window comparisons use the [pre-edges patch](baselines/pre_edges.patch).
Apply either patch directly to a copy of the current source. Both
reconstructions were checked against their reported hashes.

```powershell
foreach($version in 'band','edges') {
    $dir="tmp/reproduce_before_$version"
    New-Item -ItemType Directory -Path $dir -ErrorAction Stop
    Copy-Item -LiteralPath decimal_extract_window.cpp -Destination $dir
    & 'C:/Program Files/Git/usr/bin/patch.exe' --binary -p1 -d $dir -i "../../validation/baselines/pre_$version.patch"
    Get-FileHash -LiteralPath "$dir/decimal_extract_window.cpp"
}
```

## Low-product extraction

See [timings, RAM and comparisons](windows_native_2026-12-14.md) and
the [two-factor projection and error bounds](low_product_derivation_2026-12-14.md).
Run from the project root with 64-bit PowerShell 7, MSYS2 UCRT64
GCC, FLINT with Arb support, GMP and Python 3.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT -I. decimal_extract_window.cpp -o extract_window.exe -lflint -lgmpxx -lgmp
./extract_window.exe 10000000 --threads=16 --timing
./extract_window.exe 1000000 --agm --threads=16 --timing
g++ -std=c++17 -O3 -march=native -Wall -Wextra decimal_extract_cyclotomic.cpp -lgmpxx -lgmp -o extract_cyclotomic.exe
./extract_cyclotomic.exe 4096 --timing
```

The position is one-based and stdout contains just the 12 digits.
Timing and guard diagnostics go to stderr. Each request starts from
the position alone. The default window path overlaps the tree and
root. Its component times overlap. In AGM mode the tree timer includes
both factors. The cyclotomic prototype accepts positions up to 100,000.

### Correctness checks

```powershell
New-Item -ItemType Directory -Force -Path tmp | Out-Null
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT -I. validation/check_window_split.cpp -o tmp/check_window_split.exe -lflint -lgmpxx -lgmp
./tmp/check_window_split.exe
g++ -std=c++17 -O3 -march=native -pthread -DUSE_FLINT decimal_extract_weighted_bbp_direct.cpp -o extract_bbp_fused_flint.exe -lflint -lgmpxx -lgmp
python -B validation/check_windows.py
python -B validation/check_cyclotomic.py
```

The exact split test now checks 942 numerator and denominator pairs.
The Python tests use archived and freshly calculated windows only
as external checks. Build the squared-means program above before
running the window checker. Six configurations passed 33 positions
each, including 9 independent weighted BBP references, 30 forced
guard retries across the modes and 6 retries near a real decimal
boundary at position 32. The cyclotomic method passed 22 archived
windows. No reference data is passed to the extractors.

### Local comparisons

The scripts use an existing licensed y-cruncher copy. Supply its
worker via `-YBinary` if needed. The three-way test also needs
`extract_speed.exe` from the next section. The scripts below write
new local JSON reports and leave the published data untouched.

```powershell
./validation/compare_windows.ps1
./validation/compare_window_race.ps1
./validation/compare_cyclotomic.ps1
```

The first script tests AGM up to 10M by default. The second rotates
three methods at 10M and takes one sample each at 100M. The last
script checks only the small cyclotomic prototype against y-cruncher.

## Speed comparison

Rank internal compute time first. The [speed results](speed_extraction_2026-12-14.md)
also report launch through exit, peak working set, peak private commit
and complexity. Build with MSYS2 UCRT64 GCC, FLINT and GMP. Run in
64-bit PowerShell 7 from this directory's parent.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT decimal_extract_three_term.cpp -lflint -lgmpxx -lgmp -o extract_speed.exe
./extract_speed.exe --selftest
./extract_speed.exe 10000000 --speed --threads=16 --timing
./validation/compare_speed.ps1
```

The harness uses a local licensed y-cruncher worker, configurable
with `-YBinary`. The extractor itself accepts arbitrary one-based
positions through 500 million. For parsing the y-cruncher console
output, choose `-Offsets` divisible by 50, at least 1000. The default
output is `validation/speed_local.json`. The two direct modes run from
the same build. All scratch space belongs to the current process.

To recover the earlier source hashes from the speed batch, copy the
two changed files into a fresh folder and apply the
[reverse patch](baselines/pre_speed.patch) there. These commands use
GNU patch from Git for Windows in binary mode to preserve the original
line endings. The other four headers in the speed manifest are unchanged.

```powershell
New-Item -ItemType Directory -Path tmp/reproduce_stream -ErrorAction Stop
Copy-Item decimal_extract_three_term.cpp,decimal_extract_fused_core.hpp tmp/reproduce_stream/
& 'C:/Program Files/Git/usr/bin/patch.exe' --binary -p1 -d tmp/reproduce_stream -i ../../validation/baselines/pre_speed.patch
Get-FileHash tmp/reproduce_stream/*
```

## From-scratch C++ extraction and y-cruncher

Use PowerShell 7 x64 and the MSYS2 UCRT64 versions of GCC, GMP and
FLINT. The streamed and radix paths start with the requested position
alone. The optional second streamed command runs the three series in
sequence to reduce peak memory. Each series still uses up to 16 threads.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT decimal_extract_three_term.cpp -lflint -lgmpxx -lgmp -o extract_cold.exe
./extract_cold.exe --selftest
./extract_cold.exe 10000000 --stream --threads=16 --timing
./extract_cold.exe 10000000 --stream --threads=16 --series-in-turn --timing
./extract_cold.exe 1000000 --radix --threads=16 --timing
python -B validation/radix_lift.py --check 1000
```

The comparison uses the archived fused control and an existing licensed
y-cruncher worker. Build the control below or use the matching executable
from the earlier fused comparison. The archived sources use two unchanged
headers from the project root. Choose a different output name for the
control if needed and pass it to the harness with `-Control`.

```powershell
g++ -O3 -march=native -std=c++17 -pthread -DUSE_FLINT -I. validation/baselines/fused_before_stream/decimal_extract_three_term.cpp -lflint -lgmpxx -lgmp -o extract_fused_flint.exe
./validation/compare_cold.ps1 -Candidate ./extract_cold.exe -IncludeRadix -Trials 5
./validation/compare_cold.ps1 -Candidate ./extract_cold.exe -Positions 100000000 -Trials 3 -Report validation/cold_scale_local.json
```

The worker defaults to the installed Kagari binary. Use `-Worker` for
another location. The harness creates an empty temporary directory for
each process and aborts on a mismatched decimal window. It never
downloads software. See the [method and results](cold_extraction_2026-12-14.md)
for memory counters, guard assumptions and costs.

## Power-sum experiment

The [results](trace_extraction_2026-12-14.md) rank computation time
first. The experimental trace method uses an independent identity.
The lean binary is the same streamed algorithm built with GMP alone.
Use the streamed binary from the previous section and the weighted
BBP control from the fused comparison below.

```powershell
g++ -std=c++17 -Wall -Wextra -O3 -march=native -pthread decimal_extract_trace.cpp -lflint -lgmpxx -lgmp -o extract_trace.exe
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread decimal_extract_three_term.cpp -lgmpxx -lgmp -o extract_lean.exe
./extract_trace.exe --selftest
./extract_lean.exe --selftest
python -B validation/formula_ladder.py
python -B validation/check_trace.py
./validation/compare_trace.ps1
```

Use `-YBinary` to change the existing worker location, `-Offsets` to
select positions divisible by 50, and `-OutputPath` to choose a file.
The default output is `validation/trace_local.json`. The fixed 128-bit
trace experiment exits with an error if the interval is ambiguous.

## Low-memory reader, tile builder and independent blocks

These static builds use the MSYS2 UCRT64 toolchain in PowerShell 7.
Only the builder and the independent-block program need GMP at build
time. All three run without an MSYS2 runtime path on this machine.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
g++ -std=c++17 -O3 -march=native -pthread -Wall -Wextra -static decimal_extract_hot.cpp -o extract_hot.exe
g++ -std=c++17 -O3 -march=native -pthread -Wall -Wextra -static decimal_extract_hot_build.cpp -lgmpxx -lgmp -o extract_hot_build.exe
g++ -std=c++17 -O3 -march=native -Wall -Wextra -static decimal_extract_beta_blocks.cpp -lgmpxx -lgmp -o extract_beta_blocks.exe
```

Build each file once. The builder refuses to overwrite an existing file.
The reader accepts one or more positions, or `--serve` for stdin.
Use `q` to leave the interactive reader.

```powershell
New-Item -ItemType Directory -Force tmp\hot | Out-Null
if (!(Test-Path tmp\hot\pi-1m.pir)) { .\extract_hot_build.exe 1000000 tmp\hot\pi-1m.pir }
if (!(Test-Path tmp\hot\pi-10m.pir)) { .\extract_hot_build.exe 10000000 tmp\hot\pi-10m.pir }
.\extract_hot.exe tmp\hot\pi-1m.pir 1000000 --timing
.\extract_hot.exe tmp\hot\pi-10m.pir 10000000 9000000 7000000 --timing
.\extract_hot.exe tmp\hot\pi-10m.pir --serve
```

The first file covers 664,409 through 1,000,004. The second covers
6,643,881 through 10,000,001. The default builder uses two workers
and 32,768 steps per tile. Use `--tile` with a power of two between
128 and 1,048,576 to trade memory for build time. The reader accepts
`--threads=N` and `--scalar`. An alternative direct calculation
with no saved file is `.\extract_beta_blocks.exe 1000000 --timing`.

After building the existing fused reference executable below, run
`.\validation\compare_hot.ps1` to repeat the [checks](hot_2026-12-14.json).
The script writes new files to `tmp/hot-local`. Supply a fresh
`-Directory` on each repeat. The reference executable requires its
FLINT runtime on PATH. See [method and results](hot_2026-12-14.md).

## Native beta extraction, 14 December 2026

Use PowerShell 7 with the UCRT64 compiler, GMP, GMPXX and FLINT.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT decimal_extract_beta.cpp -lflint -lgmpxx -lgmp -o extract_beta.exe
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT decimal_extract_beta_live.cpp -lflint -lgmpxx -lgmp -o extract_beta_live.exe
g++ -std=c++17 -march=native -O3 -Wall -Wextra -pthread -DUSE_FLINT validation/check_beta_native.cpp -lflint -lgmpxx -lgmp -o check_beta_native.exe
.\check_beta_native.exe
.\extract_beta.exe 1000 800 --check --timing
.\extract_beta.exe 1000 --dual --check --timing
.\extract_beta.exe 10000000 9000000 7000000 --threads=16 --timing
```

The large requests return `725915133612`, `920589605508` and
`906394310460`. Each position starts one 12-digit window. The default
uses the single Gaussian series. Use `--dual` to exercise the original
two-family decomposition or `--scalar` to bypass the vector shifts.
Reserve `--check` for small inputs. It independently expands the exact
finite triangle. A build without FLINT omits both `-DUSE_FLINT` and
`-lflint`.

To choose windows after setup, run `.\extract_beta_live.exe 10000000 16`.
Enter positions separated by whitespace and finish with `q`. The
batch program rebuilds for a new range as needed. The live program
rejects positions outside its prepared range.

After building the existing fused three-term program as described below,
reproduce the [native report](beta_native_2026-12-14.json) with
`.\validation\compare_beta_native.ps1`. Its default output is
`validation/beta_native_local.json`. The
[measurement note](beta_native_2026-12-14.md) gives the protocol,
mathematics and limitations.

## Native prime groups

The [C++ prime-group extractor](../decimal_extract_atoms.cpp) runs the
three-term version of the [log-squared proposal](log_squared_extraction_2026-12-14.md).
It requires the same GCC, GMP and FLINT installation as the speed build.
The optional checker uses the stored reference *tests* and the independent
weighted BBP binary. Neither is an input to extraction. The comparison
uses the installed y-cruncher worker and each invocation starts afresh.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
g++ -std=c++17 -O3 -march=native -Wall -Wextra -pthread -DUSE_FLINT decimal_extract_atoms.cpp -o extract_atoms.exe -lflint -lgmpxx -lgmp
./extract_atoms.exe 100000 --threads=16 --timing
python -B validation/check_atoms.py
./validation/compare_atoms.ps1 -Offsets 100000000 -OutputPath validation/atoms_local.json
```

The last command runs a lengthy 100M benchmark. For a quick comparison
use `-Offsets 100000`. The standalone extractor accepts arbitrary positive
positions through 500 million, subject to RAM and arithmetic limits.
The y-cruncher console parser needs positions divisible by 50.
The default `--row-limit=0` uses the recursive schedule of the Python
reference. Raising the limit starts exact binary splitting sooner.
The JSON records actual recursion counts. See the
[native run](atoms_native_2026-12-14.md) for timings and scope.

## Prime-group prototype, 14 December 2026

The [candidate log-squared algorithm](log_squared_extraction_2026-12-14.md)
has a Python 3.11 arithmetic prototype. It uses the standard library and
the adjacent `euler_rows.py` file. Use either formula directly.

```powershell
python -B validation/atom_extract.py 100000 --formula bbp
python -B validation/atom_extract.py 100000 --formula three
python -B validation/check_prime_atoms.py
python -B validation/euler_rows.py
```

The two extractions print `641260024379` and emit work counters on stderr.
The BBP case uses the signed parameter D=−16 and a positive geometric
series. The three-term case also exercises backwards coefficient recovery
at 5. The independent prime checks include a counterexample to dropping
the global integer before dividing by an outside power.

After building the two FLINT programs below, reproduce the
[four-way checks](atom_extract_2026-12-14.json) with

```powershell
python -B validation/validate_atom_extract.py --out validation/atom_local.json
```

The report compares 24 positions, including five forced low-guard starts.
The prototype uses explicit prime groups and exact rational arithmetic.
Its timing measures a Python experiment. The complexity derivation
specifies its own sequential storage and tree schedules.

## Direct extraction, 14 December 2026

Both programs return a certified 12-digit decimal window at a one-based
position. The BBP build uses the paper's formula and weighted reconstruction.
The three-term build uses the 5, 41 and 99 identity. Each program can run
its preceding method with `--classic`. The older sections below describe
historical versions. The current sources share `decimal_extract_workers.hpp`
and `decimal_extract_direct_words.hpp`, and the three-term source also needs
`decimal_extract_fused_core.hpp`.

Build from the repository root with GCC, GMP and FLINT 3.

```powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
g++ -O3 -march=native -std=c++17 -pthread -DUSE_FLINT decimal_extract_weighted_bbp_direct.cpp -lflint -lgmpxx -lgmp -o extract_bbp_fused_flint.exe
g++ -O3 -march=native -std=c++17 -pthread -DUSE_FLINT decimal_extract_three_term.cpp -lflint -lgmpxx -lgmp -o extract_fused_flint.exe
./extract_bbp_fused_flint.exe 10000000 --threads=16 --finish-nodes=8 --timing
./extract_fused_flint.exe 10000000 --threads=16 --finish-nodes=8 --timing
```

Both commands print `725915133612` on stdout. Timings and certificate
metadata go to stderr. The new default starts at 96 guard bits, the
classic path at 192. Both double the working precision on an inconclusive
interval. Use `--guard=96` on both to match the comparison.

The following commands build the GMP controls and reproduce the
[extraction-only comparison](fused_extraction_2026-12-14.json).

```powershell
g++ -O3 -march=native -std=c++17 -pthread decimal_extract_weighted_bbp_direct.cpp -lgmpxx -lgmp -o extract_bbp_fused.exe
g++ -O3 -march=native -std=c++17 -pthread decimal_extract_three_term.cpp -lgmpxx -lgmp -o extract_fused.exe
python -B validation/compare_fused_extraction.py --out validation/fused_local.json
```

The harness runs `--selftest` on all four builds, checks the two formulas
against each other at 40 positions, then times the FLINT builds. The
timed pairs use the same executable, starting guard, requested thread
count and maximum finished pieces. Block schedules differ by method.
Each extraction starts a fresh process. The timer covers the certified
calculation, excluding process launch and shutdown. Internally reported
core times can overlap. The programs use neither a stored digit prefix
nor an external reference calculator. The harness checks saved windows
after each run. Pass `--large-repeats 0` to skip the 100-million case on
a machine with limited memory.

## Earlier certified Machin and Euler comparison

Requirements: C++17, GMP, MPFR for the independent verifier, and PowerShell 7
for the benchmark harness. The extractor itself uses GMP only. The recorded
Windows build used GCC 16.1.0, GMP 6.3.0, and MPFR 4.2.2.

```powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
g++ -O3 -march=native -std=c++17 decimal_extract_machin.cpp -lgmpxx -lgmp -o extract_machin.exe
g++ -O3 -march=native -std=c++17 decimal_extract_shared_residues.cpp -lgmpxx -lgmp -o extract_shared_residues.exe
g++ -O3 -march=native -std=c++17 validation/mpfr_window_interval.cpp -lmpfr -lgmpxx -lgmp -o validation/mpfr_window_interval.exe
./extract_machin.exe --selftest
./extract_machin.exe 1000000 --timing
./extract_machin.exe 1000000 --euler --timing
pwsh -File validation/benchmark_machin.ps1 -OutputPath validation/machin_benchmark_local.json
```

Use a new report filename when rerunning. The default report path in the
historical harness names the original dataset, so the explicit `-OutputPath`
above prevents replacing it. The default benchmark covers positions
100,000, 1,000,000, and 10,000,000, with three fresh processes per method
and position, rotating order, and no discarded samples. Memory is peak
working set sampled every 25 ms; short processes may be under-sampled.
All returned outputs are checked by directed MPFR intervals outside timers.
The reference program computes a prefix and is used only for verification.

[machin_benchmark_2026-09-07.json](machin_benchmark_2026-09-07.json) contains
27 timed runs, 224 smoke comparisons, 10 forced guard retries, 2,445 residue
checks, and 108 exact prime-power core checks. It hashes the extractor,
its shared source dependency, the verifier, and the harness. The certified
modes start at 128 guard bits; the archived Euler control uses a fixed 192.

## Source mapping

- `decimal_extract_weighted.cpp`: weighted reconstruction, exact core and
  fixed-guard decimal output; the main manuscript's prototype.
- `decimal_extract_v3.cpp`: direct binary splitting in the earlier tables.
- `decimal_extract_v5.cpp`: earlier 2-adic Euler summation in those tables.
- `decimal_extract_shared_residues.cpp`: shared-residue Euler optimization;
  the archived fixed-guard control in the latest comparison.
- `decimal_extract_machin.cpp`: certified Machin prime-power cores and the
  matched certified Euler mode; includes the shared-residue source.
- `decimal_extract_lucas.cpp`: current Lucas experiment; includes the
  weighted source. This experiment is outside the submitted manuscript.
- `decimal_extract_lucas_measured_2026-09-07.cpp`: preserved source of the
  original Lucas measurements, before the leaf-operation repair.
- `baselines/gourdon_window.cpp`: documented Gourdon low-memory
  reimplementation; `baselines/README.md` records its limitations.
- `baselines/mpfr_prefix.cpp` and `mpfr_window_interval.cpp`: independent
  prefix controls, excluded from no-prefix performance rankings.

## Earlier measurements and validation

The paper labels earlier benchmark batches separately from the latest
certified comparison. Do not combine their times into a matched speed ratio.

- [external_comparison_2026-09-07.json](external_comparison_2026-09-07.json):
  historical Bellard, Gourdon, Euler, and MPFR batch; baseline provenance
  is in [baselines/provenance.json](baselines/provenance.json).
- [weighted_cpp_performance_2026-09-07.json](weighted_cpp_performance_2026-09-07.json):
  nine weighted timings, measured in a later batch on the same workstation.
- [cpp_euler_final_benchmark_2026-09-06.json](cpp_euler_final_benchmark_2026-09-06.json):
  earlier direct-splitting and Euler samples, including the larger positions.
- [weighted_cpp_checks_2026-09-07.json](weighted_cpp_checks_2026-09-07.json):
  large-core and decimal validation for the weighted implementation.
- [shared_residue_benchmark_2026-09-07.json](shared_residue_benchmark_2026-09-07.json):
  exploratory shared-residue batch; its larger trials encountered concurrent
  CPU work and are not the latest matched comparison.
- [lucas_benchmark_raw_2026-09-07.json](lucas_benchmark_raw_2026-09-07.json):
  original Lucas samples; [normalized report](lucas_benchmark_2026-09-07.json)
  retains the same measurements. Its original source hash refers to the
  preserved measured snapshot, not the repaired current source.
- [lucas_leaf_audit_2026-09-07.json](lucas_leaf_audit_2026-09-07.json):
  checks and single-run comparisons after repairing leaf operations.

The weighted native self-test can be reproduced with:

```powershell
g++ -O3 -march=native -std=c++17 decimal_extract_weighted.cpp -lgmpxx -lgmp -o extract_weighted.exe
./extract_weighted.exe --selftest
./extract_weighted.exe 1000000 --timing
```

Earlier mathematical reference programs and benchmark drivers are retained
for provenance and independent checks. They use `gmpy2==2.3.1` and
`psutil==5.9.6`; they are optional for native extraction. Their commands and
the earlier experimental narrative are preserved in the local README backup
under `notes/manuscript_backups/before_consolidation_2026-09-07/`.

## Weighted optimization, 24 October 2026

`decimal_extract_weighted_optimized.cpp` preserves the weighted-block
construction and adds shared BBP word residues, contiguous prime incidence
groups, batch inversion, reciprocal word reduction, packed small leaves,
a tighter certified real-series cutoff, and one final modular inverse.
It includes `decimal_extract_weighted_words.hpp`. The earlier weighted
source remains unchanged; the benchmark also preserves its exact snapshot
as `validation/decimal_extract_weighted_baseline_2026-10-24.cpp`.

The optimized program prints a window only after an integer interval
certificate passes. The default guard is 192 bits. `--guard=N` changes it;
an insufficient guard produces an error. This is a bounded fixed-guard
implementation, not the manuscript's complete adaptive exact-word
procedure. `--block=N` is an explicit experimental partition override;
the default retains the manuscript's `ceil(sqrt(log2 N))` schedule.

Build and run a fresh matched comparison without overwriting reports:

```powershell
pwsh -File validation/run_weighted_optimization.ps1 -OutputPath validation/weighted_optimization_local.json
```

The wrapper builds the preserved weighted source, the optimized source,
and certified Euler and Machin controls. The control copies under
`validation/weighted_controls_common/` receive the same applicable word
arithmetic, accumulation, and Newton-inversion improvements. All three
certified methods start with 192 guard bits. The controls retain their
existing retry behavior; guard and pass counts are recorded. Runs use
sequential fresh processes, rotating order, three repetitions, source and
executable hashes, and independent MPFR interval checks outside the timers.
No simultaneous performance work should run during this comparison.

Independent arithmetic checks, including exact GMP rational oracles,
32-bit boundary cases, negative odd denominators, and varied block sizes:

```powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
g++ -O3 -std=c++17 validation/weighted_optimized_arithmetic_checks.cpp -lgmpxx -lgmp -o tmp/weighted_optimized_arithmetic_checks.exe
./tmp/weighted_optimized_arithmetic_checks.exe
```

These tests and timings do not prove an asymptotic exponent. The optimized
program's complete adaptive bit-complexity theorem remains outside their
scope.

## Weighted Machin, 24 October 2026

`decimal_extract_weighted_machin.cpp` transfers weighted CRT reconstruction
to Machin's prime-power cores. The signed base is -p^2; a local p-power
clears nonunit denominators, and a certified positive Euler series recovers
the missing signed integer. The [block derivation](weighted_machin_derivation_2026-10-24.md)
includes blocks starting at denominator one.

The current [LCM assembly and inverse derivation](weighted_machin_lcm_derivation_2026-10-24.md)
replaces repeated denominator factors with metadata-based LCM merges and a
balanced streaming stack. Nested Newton lifting reuses moduli and operand
residues. The same inversion and binary scaling optimizations are applied
to the improved log-cubed control.

The default schedule supports a one-pass O(N log^(5/2) N) bound for
G=O(log N), with O(N) stored data plus arithmetic workspace. It does not
establish log^2 or the complete adaptive worst-case bound. Experimental
`--block=N` overrides are outside the default-schedule cost claim.

Reproduce the current comparison with a fresh report path:

```powershell
pwsh -File validation/run_weighted_machin_lcm.ps1 -OutputPath validation/weighted_machin_lcm_local.json
```

The wrapper builds four engines with identical flags and initial guard 192:
the original log-cubed control, its improved arithmetic variant, the previous
weighted source snapshot, and current weighted LCM. It checks their native
selftests, both weighted cores, and independent arithmetic before timing.
Three repetitions at 100,000, one million, and ten million use sequential
fresh processes and rotating order. Independent directed MPFR verification
runs outside timers; source and executable hashes are checked before/after.

The [final report](weighted_machin_lcm_final_2026-10-24.json) contains 36
verified outputs:

| Position | Original log-cubed | Improved log-cubed | Previous weighted | LCM weighted |
| ---: | ---: | ---: | ---: | ---: |
| 100,000 | 0.115628 s | 0.101732 s | 0.092878 s | 0.079033 s |
| 1,000,000 | 2.408116 s | 2.307414 s | 2.238210 s | 1.867780 s |
| 10,000,000 | 29.792373 s | 24.749944 s | 23.018332 s | 17.983396 s |

At ten million the new version uses
21.9% less time than the previous weighted source and
27.3% less than the faster log-cubed control. Compare times within
this batch: absolute host runtime varied across the day's experiments.

Reproduce the [additional checks](weighted_machin_lcm_checks_2026-10-24.json):

```powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
g++ -O3 -march=native -std=c++17 decimal_extract_weighted_machin.cpp -lgmpxx -lgmp -o extract_weighted_machin.exe
g++ -O3 -march=native -std=c++17 validation/weighted_machin_arithmetic_checks.cpp -lgmpxx -lgmp -o tmp/weighted_machin_arithmetic_checks_final.exe
g++ -O3 -march=native -std=c++17 validation/weighted_machin_position_core_checks.cpp -lgmpxx -lgmp -o tmp/weighted_machin_position_core_checks.exe
python validation/validate_weighted_machin.py --mpfr tmp/weighted_machin_lcm_final/mpfr_window_interval.exe --output validation/weighted_machin_lcm_checks_local.json
```

Checks cover 612 inverses against GMP, 72 exact signed blocks including
denominators near UINT32_MAX, 540 exact signed scaling cases, 14 complete
prime-power cores through one million, 43 decimal windows, three forced
guard retries, partition overrides, and rejected CLI inputs. Native tests
add 2,445 word residues, 108 direct cores, 180 exact blocks, 216 geometric
core comparisons, 5,489 denominator invariants, and 2,489 exact LCM merges.

The [pre-change profile](weighted_machin_assembly_profile_2026-10-24.json)
and `decimal_extract_weighted_machin_profile_2026-10-24.cpp` preserve
the assembly investigation. Build that source with the same flags and GMP
libraries, then run `10000000 --timing` to reproduce the instrumentation.
Its sample is separate from the final matched timing batch.

Earlier [45-run results](weighted_machin_final_2026-10-24.json) and
[checks](weighted_machin_checks_2026-10-24.json) remain unchanged.
Their weighted source is preserved byte-for-byte in
`decimal_extract_weighted_machin_pre_lcm_2026-10-24.cpp`.
The still-earlier four-engine exploration and half-width Newton source
remain in `weighted_machin_2026-10-24.json` and
`decimal_extract_weighted_machin_half_newton_2026-10-24.cpp`.
Older wrappers remain historical comparison tools; the LCM wrapper above
is the current reproduction entry point.

The exact-word fallback remains prospective, with separate Python checks:
130 fraction identities, 520 projections through 4096 guard bits, and 24
deep prime-cancellation cases. It and its guard schedule are not integrated.

## Parallel weighted Machin and direct reconstruction, 24 October 2026

`decimal_extract_weighted_machin_parallel.cpp` preserves the selected serial
weighted arithmetic and certificate. A bounded worker group runs the two
prime cores and disjoint word ranges concurrently. Each job owns its GMP
integers and counters; exact signed term floors are combined after joining.
Invariant diagnostics use the serial path. The serial production source
and earlier benchmark records remain unchanged.

The [matched report](weighted_machin_parallel_reconstruction_2026-10-24.json)
contains three fresh-process repetitions per engine and position, rotating
engine order, guard 192, and independent directed-rounding MPFR verification
outside the timers. All 24 outputs passed, with unchanged tracked sources
and executables. Medians of the extractor's elapsed `total` time were:

| Position | Improved log-cubed, serial | Weighted, serial | Weighted, 8 threads | Direct-H Lucas, serial |
| ---: | ---: | ---: | ---: | ---: |
| 1,000,000 | 1.858599 s | 1.532399 s | 0.654414 s | 2.109336 s |
| 10,000,000 | 23.895055 s | 16.614774 s | 10.114286 s | 24.840227 s |

At ten million the parallel version is 1.643 times as fast as weighted
serial and 2.363 times as fast as the improved log-cubed control. This
machine reports 16 logical processors; the timed parallel version used
eight. These gains use additional processors. Fixed-thread total work
retains the existing one-pass O(N log^(5/2) N) scope and O(N) stored data;
neither a log^2 bound nor an adaptive worst-case theorem follows. Host
runtime varied: weighted serial at one million ranged from 1.107 to
1.641 seconds in this batch. Compare within the stored batch, not with
earlier absolute times. Parallel phase fields sum overlapping worker
elapsed times; use `total` or process wall time for comparisons.

The [additional interval checks](weighted_machin_parallel_checks_2026-10-24.json)
passed 43 decimal windows, three forced guard retries, four block overrides,
and rejected CLI inputs. The [native exact-check record](weighted_machin_parallel_native_checks_2026-10-24.json)
separately records 147 serial/parallel accumulator comparisons across guards
1 through 257 and thread counts 2, 3, and 8; four matching adaptive
certificates; and the serial fallback for invariant diagnostics.

Reproduce with a fresh report path:

```powershell
pwsh -File validation/run_weighted_machin_parallel.ps1 -OutputPath validation/weighted_machin_parallel_local.json
```

The runner builds all controls and checkers with the same optimization and
thread-link flags, validates before timing, and saves a build manifest with
compiler/runtime information, commands, hashes, and exact-check records.
It uses the byte-preserved pre-reconstruction weighted baseline. The
recorded experiment above used the same optimization flags; `-pthread`
was additionally used to link the new parallel executable.
The runner itself passed an end-to-end smoke run at position 1,000;
its [build and exact-check manifest](weighted_machin_parallel_build_checks_2026-10-24.json)
records all eight builds and the full native checks, including the final
13-adic native batching and Newton inversion.

The experimental `decimal_extract_weighted_machin_lucas.cpp` makes a
different mathematical change. It reconstructs H directly, using
1 <= H < C/(C-1) and the exceptional 13-primary fraction, so the integer
correction needs no child reconstruction. The first recursive prototype
had 17 recursive invocations at one million; the direct variant needs
only the two initial solves. Independent tests passed 594 fixed-prime
projections and 378 complete H comparisons. Its global-precision 13-adic
kernel remains costly, and the matched table shows that it loses to the
selected serial engine. A fixed cutoff retains the recursive backend
outside the finite direct-H regime. The
[derivation and remaining cost barrier](machin_lucas_recursive_design_2026-10-24.md)
make no claim of a new global exponent. This prototype is not selected
for the fast build.

## Current serial weighted engine versus external controls, 25 October 2026

The [fresh comparison](weighted_external_2026-10-25.json) builds the selected
serial `decimal_extract_weighted_machin.cpp`, Bellard's original February
1997 `pi1.c`, and our documented Gourdon reimplementation using GCC/G++
with `-O3 -march=native`. The Gourdon entry is not the original `pidec`.
All runs use one thread, fresh processes and rotating engine order; times
include process startup and output. Medians of three repetitions are:

| Decimal position | Current weighted | Bellard original | Gourdon reimplementation | Speedup over Bellard | Speedup over Gourdon |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 10,000 | 0.030982 s | 1.023951 s | 0.316275 s | 33.05x | 10.21x |
| 100,000 | 0.076972 s | 96.014835 s | 16.831750 s | 1247.40x | 218.67x |

All 18 outputs passed independent directed-rounding MPFR checks outside
the timed samples. Weighted returned 12 certified decimal digits per run;
the external controls returned nine. Every returned digit was checked.
Tracked source and executable hashes were unchanged. These ratios compare
only this batch; they do not combine new weighted timings with old control
timings. The report retains individual samples, ranges, build commands,
provenance and verification outputs.

Reproduce with a new report path:

```powershell
python -B validation/compare_weighted_external.py --output validation/weighted_external_local.json
```

## Original Gourdon pidec comparison, 25 October 2026

For this comparison, fetch and verify the exact sources with
`python -B validation/baselines/prepare_external.py --gourdon`.
The [manifest](baselines/gourdon_pidec_original.provenance.json) pins the
bytes of both the downloaded source and the locally prepared port.

The remaining original-author comparison now uses Gourdon's actual
[`pidec.cpp`](http://numbers.computation.free.fr/Constants/Algorithms/pidec.cpp),
retrieved directly from the author's site. The preserved original has SHA-256
`d689bcd24d433afb268b58e91743017b606912223d0862d5a4fe7c26eabbdeb6`.
The [provenance record](baselines/gourdon_pidec_original.provenance.json)
documents two portability edits (standard signed 64-bit type and loop scope)
and a diagnostic reporting the existing output scale. No numerical operations,
parameters, or adaptive digit-width choices were changed. The harness checks
that these three exact replacements reproduce the compiled source byte for
byte. This is distinct from the earlier Gourdon reimplementation.

The [10k/100k report](weighted_pidec_original_2026-10-25.json) and the
[million-position report](weighted_pidec_original_million_2026-10-25.json)
use three repetitions, fresh processes, alternating engine order, and one
thread per extractor. Medians include startup, input and output:

| Decimal position | Current weighted | Original Gourdon pidec | Weighted speedup |
| ---: | ---: | ---: | ---: |
| 10,000 | 0.025801 s | 0.059265 s | 2.30x |
| 100,000 | 0.076155 s | 2.476942 s | 32.52x |
| 1,000,000 | 0.812256 s | 160.096918 s | 197.10x |

Both engines were built with GNU C++17 and `-O3 -march=native -fwrapv
-ffp-contract=off`. The latter flags preserve the original program's wrapping
integer products and floating-point expression evaluation. Correctness checks
preceded timing and served as warm-up workloads. The two reports are separate
batches; each speedup compares engines within the same batch. Absolute times
must not be mixed with older measurements to infer a new optimization.

Across both batches, all 24 correctness-check outputs and 18 timed outputs
matched independent directed-rounding MPFR references, computed outside the
timed extractions. All tracked source/executable hashes remained unchanged.
Weighted returned 12 certified digits; pidec returned nine at each timed
position. Checks also exercised leading zeroes and pidec's adaptive reduction
to eight digits. The harness supplies `N-1` to pidec's stdin because it returns
digits after its input position, whereas our CLI uses a one-based first digit.

Reproduce using new report paths:

```powershell
python -B validation/compare_weighted_pidec.py --output validation/weighted_pidec_local.json
python -B validation/compare_weighted_pidec.py --positions 1000000 --check-positions 54 1003 1001 9999 --output validation/weighted_pidec_million_local.json
```

The supported claim is a measured win over the named original-author
implementations at the tested positions on this machine. It is not an
established world record. Pidec was faster in several small-position
correctness runs, and these results do not establish a win at every position,
under equal memory limits, or against every implementation. The
[competitor survey](direct_decimal_competitor_survey_2026-10-25.json) records
the additional tested ports, unavailable candidates, excluded full-prefix and binary-output programs,
and the separate unresolved comparison with Gourdon's higher-memory
theoretical regime. No first-ever asymptotic or priority claim follows from
these timings.

## Remaining public extractors on one CPU, 25 October 2026

The [main comparison](remaining_extractors_2026-10-25.json) tests five more
public implementations against the unchanged selected weighted engine:
`memes/pi` (Go), `feltocraig/BBP-Bellard` (Java), `logc/pidec` (Racket),
Montecri's Arduino Gourdon arithmetic adapted for desktop execution, and
the DIY MIDI sequencer's one-digit Bellard arithmetic adapted for desktop.
Each baseline folder preserves pinned upstream sources, documented adapters,
and provenance. No extractor receives prior digits, a digit cache, or an
N-digit approximation to pi. References run separately and are not inputs
to extraction.

All child processes inherit affinity mask 4, restricting execution to logical
processor 2 on the [AMD Ryzen 7 5700 host](remaining_extractors_machine_2026-10-25.json).
Extraction arithmetic is serial. Go also uses `GOMAXPROCS=1`; Java uses one
active processor, serial GC, and synchronous JIT compilation. Builds and
reference calculations occur outside extraction timers. Engine order rotates;
each completed timing cell below is the median of three fresh processes,
including runtime startup, input and output.

| Extractor | Position 10,000 | Position 100,000 | Position 1,000,000 |
| --- | ---: | ---: | ---: |
| Current weighted | 0.021563 s | 0.069683 s | 0.785072 s |
| Arduino Gourdon desktop adapter | 0.058146 s | 2.392898 s | timeout at 10 s |
| Java Bellard | 3.543883 s | timeout at 180 s | timeout at 10 s |
| Go Bellard | 7.280195 s | timeout at 180 s | timeout at 10 s |
| DIY Bellard desktop adapter | 7.102648 s | timeout at 180 s | timeout at 10 s |
| Racket pidec | timeout at 180 s | timeout at 180 s | timeout at 10 s |

The [million-position deadline experiment](remaining_extractors_million_2026-10-25.json)
is a separate matched batch with a ten-second cap. A timeout means no result
arrived before termination; it is not a completed runtime, a median, or a
correctness result for that position. Subsequent repetitions of a timed-out
engine/input are skipped. The completed subsecond weighted runs demonstrate
that none of those timed-out attempts won this deadline comparison. No exact
speedup is assigned to a timed-out program.

Weighted returns 12 certified digits. Go, Java and Racket return nine;
Arduino Gourdon preserves its adaptive one-to-nine-digit guard and returned
nine at the timed completed positions; DIY Bellard returns its original single
digit. Thus these are explicitly labeled implementation comparisons with
different output widths and no equal-memory restriction.

Two additional checks resolve possible alternative explanations:

- [Java after warmup](remaining_extractors_java_warm_2026-10-25.json): each
  fresh JVM first recalculates the same requested window once, discards its
  digits, then measures a second independent calculation. At 10,000 the final
  kernel median is 3.403448 s versus weighted's 0.003824 s. Java's full process
  time includes both calculations and is not used as its warmed kernel time.
  No earlier decimal position is computed for this warmup.
- [21-repeat small-position comparison](remaining_extractors_small_2026-10-25.json):
  at position 51, Arduino Gourdon's process median is 0.016204 s versus
  weighted's 0.016722 s; its arithmetic median is 0.0000175 s versus
  0.0001751 s. It wins this small case. At 1,000 their process medians are
  close (0.016948 s versus 0.017046 s) with overlapping ranges, while weighted's
  arithmetic is faster (0.0004860 s versus 0.0008781 s). These results do not
  support a universal win at every position or output width.

Across all four new reports, all 155 completed outputs match directed-rounding
MPFR references. Eleven attempts timed out; none returned an incorrect output
or an execution error. Source/runtime/artifact hashes were unchanged. The
[independent report audit](remaining_extractors_audit_2026-10-25.json) checks
these records separately.

Obtain the pinned Java inputs with
`python -B validation/baselines/prepare_external.py --java`.
Reproduction uses [the main manifest](remaining_extractors_manifest_2026-10-25.json)
and [the warmup manifest](remaining_extractors_java_warm_manifest_2026-10-25.json).
The manifest records exact tool paths, build arguments, sources and runtime
settings; baseline provenance records the portable Go/Racket downloads and
checksums. Prepare these toolchains first, then use new output filenames:

```powershell
python -B validation/compare_remaining_extractors.py --manifest validation/remaining_extractors_manifest_2026-10-25.json --output validation/remaining_local.json --timeout 180
python -B validation/compare_remaining_extractors.py --manifest validation/remaining_extractors_manifest_2026-10-25.json --output validation/remaining_million_local.json --positions 1000000 --check-positions --timeout 10
python -B validation/compare_remaining_extractors.py --manifest validation/remaining_extractors_java_warm_manifest_2026-10-25.json --output validation/remaining_java_warm_local.json --positions 10000 --check-positions --timeout 60
python -B validation/compare_remaining_extractors.py --manifest validation/remaining_extractors_manifest_2026-10-25.json --output validation/remaining_small_local.json --engines weighted arduino_gourdon --positions 51 1000 --check-positions --repeats 21 --timeout 30
```

The official portable Racket runtime required execution outside the restricted
Windows tool sandbox because that sandbox caused a DLL relocation failure;
all four batches used the same execution environment. Machine-local Racket
compiled files and downloaded toolchains are not included in version control.

No additional runnable optimized direct-decimal implementation was found in
the expanded search. Real Pi Benchmark remains Android-only with no official
desktop build or source located; it has not been beaten in this experiment.
Likewise, no separate implementation of Gourdon's higher-memory regime was
located. The [updated competitor survey](direct_decimal_competitor_survey_2026-10-25.json)
records these limits. The measured conclusion is that none of the five added
implementations beat weighted at the three tested distant positions. It is
not a proof of an exhaustive world record.

## Direct finish versus Chudnovsky on GMP, 1 December 2026

`decimal_extract_weighted_machin_direct.cpp` is generated from the serial
weighted Machin engine and adds the direct finish, the cheaper word
residues, the certified cutoff, subtree finishes and worker threads. Its
`--legacy` flag runs the original p-adic finish in the same binary.
[`baselines/chudnovsky_gmp_reference.cpp`](baselines/chudnovsky_gmp_reference.cpp)
computes all digits by a plain Chudnovsky binary splitting on the same GMP
and prints the same twelve-digit window. It is a reference written for this
comparison. It is not y-cruncher and it does not share prime factors
between `P`, `Q` and `T`.

The same extractor source builds against FLINT 3 with `-DUSE_FLINT`; its
large products and divisions then use FLINT.
[`baselines/pi_flint_reference.cpp`](baselines/pi_flint_reference.cpp) calls
FLINT's own `arb_const_pi` and reports the time of that call alone, without
the cost of cutting the window out of the binary value.

```powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
g++ -O3 -march=native -std=c++17 -pthread decimal_extract_weighted_machin_direct.cpp -lgmpxx -lgmp -o extract_weighted_machin_direct.exe
g++ -O3 -march=native -std=c++17 -pthread validation/baselines/chudnovsky_gmp_reference.cpp -lgmpxx -lgmp -o chudnovsky_gmp_reference.exe
g++ -O3 -march=native -std=c++17 -pthread -DUSE_FLINT decimal_extract_weighted_machin_direct.cpp -lflint -lgmpxx -lgmp -o extract_weighted_machin_direct_flint.exe
g++ -O3 -march=native -std=c++17 -pthread validation/baselines/pi_flint_reference.cpp -lflint -lgmp -o pi_flint_reference.exe
./extract_weighted_machin_direct.exe --selftest
python -B validation/compare_direct_finish.py --direct ./extract_weighted_machin_direct.exe --chudnovsky ./chudnovsky_gmp_reference.exe --direct-flint ./extract_weighted_machin_direct_flint.exe --pi-flint ./pi_flint_reference.exe --out validation/direct_finish_local.json --threads 16 --positions 1000000,10000000 --large 100000000 --repeats 5
```

FLINT here is the MSYS2 package `mingw-w64-ucrt-x86_64-flint` 3.6.0-3. The
two FLINT arguments are optional; without them the script runs the GMP
comparison only.

For each extractor binary the script first checks 500 positions below
30,000 against digits computed in Python from Machin's formula, cycling
through the serial path, four subtree finishes, and eight threads with
eight finishes. It then times the configurations in interleaved order and
requires every run at a position to print the same window. The stored
report is [direct_finish_2026-12-01.json](direct_finish_2026-12-01.json).

In the GMP runs threads act at the task level and multiplications stay
single-threaded in both programs. In the FLINT runs the library also
threads inside large products. Phase times in the extractor's `--timing`
record sum worker elapsed times when threads are used; `total`, `merges`
and `finish` are wall times of their phases.

### Later run of the same day

The extractor source then gained an AVX2 kernel for the word residues of
the 5 series, per-thread free lists for small GMP allocations, and, with
FLINT and several threads, overlapped scheduling of the two series. None of
them changes a computed value. `--scalar-words` and `--series-in-turn`
select the earlier behaviour, and `-DNO_LIMB_POOL` builds without the
allocator. The self-test compares the vector kernel with the scalar one on
51,200 random terms. The GMP reference uses the same allocator. The command
above produced
[direct_finish_vector_2026-12-01.json](direct_finish_vector_2026-12-01.json),
which also holds a per-phase profile and the timings of the next program.

[`baselines/arctan_flint_reference.cpp`](baselines/arctan_flint_reference.cpp)
times FLINT's own splitting for arctan(1/239) at 3.32 N bits and arctan(1/5)
at N bits next to `arb_const_pi`:

```powershell
g++ -O3 -march=native -std=c++17 validation/baselines/arctan_flint_reference.cpp -lflint -lgmp -o arctan_flint_reference.exe
./arctan_flint_reference.exe 10000000 1
```

Two Python scripts cover the three-term identity described in
[RESEARCH_STATUS.md](../RESEARCH_STATUS.md). They need `sympy` and `mpmath`
and no compiled program.

```powershell
python -B validation/three_term_identity_check.py
python -B validation/gaussian_expansion_search.py 9 1.6 6 3.4
```

The first evaluates pi = 16 arctan(1/5) - 4 arctan(1/41) + 8 arctan(1/99)
with exact rationals at positions 400, 1500 and 4000, compares the windows
with digits from Machin's formula, and prints the size of each exact core
([output](three_term_identity_check_2026-12-01.txt)). The second searches
the Gaussian integers X + i and X +/- 1 + i with X = 2^a 5^b up to 10^9 for
cheaper identities ([output](gaussian_expansion_search_2026-12-01.txt));
its arguments are the exponent of the limit, the cost budget per argument,
the largest number of arguments and the cap on the modelled total. Its
seconds come from a fitted model and are not measurements of a program.

## Three-term engine, 1 December 2026

`decimal_extract_three_term.cpp` evaluates
pi = 16 arctan(1/5) - 4 arctan(1/41) + 8 arctan(1/99) with arctan(1/41)
expanded at 40 and arctan(1/99) at 100. Each expansion splits into three
real series by the residue of m modulo 4, and all seven series go through
the weighted blocks, LCM merges and direct finish of the Machin engine. It
builds with GMP or with FLINT 3 in the same way:

```powershell
g++ -O3 -march=native -std=c++17 -pthread decimal_extract_three_term.cpp -lgmpxx -lgmp -o extract_three_term.exe
g++ -O3 -march=native -std=c++17 -pthread -DUSE_FLINT decimal_extract_three_term.cpp -lflint -lgmpxx -lgmp -o extract_three_term_flint.exe
./extract_three_term.exe --selftest
./extract_three_term_flint.exe 10000000 --threads=16 --finish-nodes=8 --timing
python -B validation/compare_three_term.py --out validation/three_term_local.json
```

The script expects the two three-term binaries, the two Machin direct
binaries, `chudnovsky_gmp_reference.exe` and `pi_flint_reference.exe` in the
repository root, built as in the previous section. It checks each
three-term build at 500 positions below 30,000 against digits computed in
Python from Machin's formula and runs its self-test. It then times twelve
configurations in interleaved order (two libraries, one and sixteen
threads, three programs), five runs each at one and ten million and one run
at one hundred million, and saves the report after each position. A run
that fails, for example when memory runs out, is recorded with its message.
The stored report is [three_term_2026-12-01.json](three_term_2026-12-01.json).

The self-test compares exact blocks and complete cores with rational
arithmetic, the vector word kernel with the scalar one, and 450 windows with
digits from Machin's formula, using threads, separate pieces, random block
lengths and forced guard retries. Options: `--block5`, `--block41` and
`--block99` set block lengths in steps of t; `--finish5`, `--finish41` and
`--finish99` set the number of finished pieces per argument (default
`--finish-nodes`); `--scalar-words` selects the scalar word code;
`--series-in-turn` runs the three cores strictly one after another when
threads are used.

## The paper's BBP engine against Chudnovsky, 2 December 2026

The races above use Machin-type arctangent formulas. These runs time the
paper's own algorithm, weighted blocks on the BBP formula, against the same
references. `decimal_extract_weighted_optimized.cpp` is the October prototype,
unchanged and rebuilt with today's compiler. `decimal_extract_weighted_bbp_direct.cpp`
runs the same formula and blocks with exact LCM merges, the direct finish,
threads, the vector word kernel and a FLINT build:

```powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
g++ -O3 -march=native -std=c++17 decimal_extract_weighted_optimized.cpp -lgmpxx -lgmp -o extract_weighted_optimized_20261202.exe
g++ -O3 -march=native -std=c++17 -pthread '-Wa,-muse-unaligned-vector-move' decimal_extract_weighted_bbp_direct.cpp -lgmpxx -lgmp -o extract_weighted_bbp_direct.exe
g++ -O3 -march=native -std=c++17 -pthread '-Wa,-muse-unaligned-vector-move' -DUSE_FLINT decimal_extract_weighted_bbp_direct.cpp -lflint -lgmpxx -lgmp -o extract_weighted_bbp_direct_flint.exe
./extract_weighted_bbp_direct.exe --selftest
python -B validation/compare_bbp_engine.py --out validation/bbp_engine_race_local.json
python -B validation/compare_bbp_direct.py --out validation/bbp_direct_local.json
```

MinGW GCC does not align the Windows stack to 32 bytes for AVX2 values, so
a `-march=native` build of the vector word kernel can crash depending on
stack layout; the assembler option `-muse-unaligned-vector-move` avoids it.
The three-term and Machin direct builds above contain the same kernel and
need the same option to be safe, although their measured binaries ran
without it. Run the programs with the MSYS2 `ucrt64/bin` directory first on
`PATH`: Git Bash puts its own `libgmp-10.dll` first.

`compare_bbp_engine.py` times the prototype on one thread against GMP
Chudnovsky and FLINT's pi, five interleaved runs at one and ten million and
one at one hundred million; every program must print the same window. The
stored report is [bbp_engine_race_2026-12-02.json](bbp_engine_race_2026-12-02.json).
`compare_bbp_direct.py` first checks both direct builds at 500 positions
below 30,000 against digits computed in Python and runs their self-tests,
then times nine configurations, three interleaved runs each at one and ten
million. The stored report is [bbp_direct_2026-12-02.json](bbp_direct_2026-12-02.json).
Options of the direct engine: `--block=N` sets the block length in steps of
t, `--block-cap=N` caps the default schedule, `--finish-nodes=K` finishes K
pieces separately, `--threads=T`, `--scalar-words`.

## Manuscript build

```powershell
pwsh -File validation/package_manuscript.ps1
```

This creates a source-only archive with an inline bibliography, compiles
that archive in a fresh directory with shell escape disabled, checks source
hashes and the new timing table against the stored report, and writes the
current PDF and verification report. It uses PDFLaTeX, pdfinfo, pdftotext,
and pdffonts. Tool paths can be passed as script parameters. It does not
rerun benchmarks, infer a complexity exponent from timings, submit to arXiv,
or certify the mathematics. Rendered-page inspection is a separate check.
