# Development history

These notes preserve the order in which the experiments were reported through
16 December 2026. Terms such as "current" and "latest" refer to the dated
section. The [collection](README.md) and [benchmark index](benchmarks/)
give the current comparisons, including the later billion-position results.
See [the four manuscripts](papers/) for the scope of each proof.

For detailed notes on implementation and proofs, see the [dated research log](RESEARCH_STATUS.md).

## Delta, 16 December 2026

The [C++ extractor](decimal_extract_delta.cpp) with the
[minimum-storage planner](build_grid.ps1) returned the same twelve digits
as both y-cruncher Chudnovsky modes across four rounds each at 10 million,
31,622,777 and 100 million. It used less time and peak resident RAM in
all 24 [comparisons](validation/delta.md). At 100 million it took
3.036–3.252 seconds and peaked at 450.4–453.3 MiB.

The [adaptive algorithm](validation/delta_landen.md) has a scalable
O(N log² N) bit-work analysis. The branch used in the measurements
retains an O(N log³ N) estimate. The [strict comparison](validation/delta_denominators.md)
specifies the denominator operations and product charges it covers.

## Gaussian windows, 16 December 2026

The [research note and reproduction guide](papers/03-gaussian-windows/README.md)
describe two C++ extractors using Gaussian logarithms. The shared version
has a sublinear-space analysis including boundary retries. In the
one-million-position trials both used less peak RAM than the single-thread
y-cruncher worker and took substantially longer. The [paper](papers/03-gaussian-windows/gaussian_windows.pdf)
proves a separate asymptotic result for explicitly priced binary trees.

## Experimental wave filters

The [Fourier experiments](validation/orbit_2026-12-14.md) use the
normalization of a periodic wave to extract the decimal window.
At position one million the [growing filter](validation/orbit_packets.md)
needed 812 positive samples, down from 218,556, but still multiplied
over 1.3 million factors per side. Both prototypes were slower than
Rapid and y-cruncher. [Build and tests](validation/README.md#wave-filters)

## Decimal formula research and the 100M speed comparison

At position **100,000,000**, the [new C++ extractor](decimal_extract_rapid.cpp)
returned **221505880957**. In [six balanced rounds](validation/rapid_2026-12-14.md)
it took 3.375 s on median, the previous extractor took 3.381 s, and
y-cruncher including decimal conversion took 4.069 s. The two
extractors are effectively tied. These are times to a 12-digit window.

The [real AGM variant](validation/chud_agm.md) removes the coefficient
tree and has an O(N log² N) model, but was much slower in the 1M test.
The [tree bound](validation/reduced_tree_bound.md) explains why full
gcd cancellation alone cannot get the current split to O(N log N).
A [proof draft](validation/decimal_rows.md) excludes fixed weight-one
decimal BBP formulas for π. A separate [exact search](validation/check_decimal_powers.cpp)
rules out bounded integer relations in 144 families using denominator
powers one through four. The target remains open.

[Build, test and reproduce](validation/README.md#rapid-and-modular-extraction)

## Lower peak RAM for direct extraction

The [compact C++ build](validation/compact_2026-12-14.md) returned
**221505880957** at position 100,000,000. All six paired trials
favored its default mode on both compute time and peak working set.
Medians on a Ryzen 7 5700 with 16 requested workers follow.

| Program | Compute s | Process s | Peak RAM MiB | Private commit MiB |
| --- | ---: | ---: | ---: | ---: |
| Compact | 3.616 | 3.671 | 497.6 | 505.1 |
| Compact with `--tight` | 4.206 | 4.258 | 362.7 | 360.3 |
| y-cruncher Kagari | 4.039 | 4.913 | 513.0 | 503.7 |

The C++ programs produce just the requested window from scratch.
Kagari computes through its last decimal place. The compact build
retains the conservative O(N log³ N) bit-work estimate per pass.
See the [build and verification steps](validation/README.md#compact-cpu-extraction).

The [bounded-batch experiment](validation/compact_research.md)
removes the two full-precision factors. Its one-worker median at
one million was 13.50 MiB and 6.867 s, compared with 36.87 MiB
and 0.075 s for one-worker Kagari. Recomputing long transfers
remains a barrier to a practical trillionth-position query.

## Speed-focused C++ extraction from a fresh start

The [new CPU-only extractor](validation/next_2026-12-14.md) returned
**221505880957** at decimal position 100,000,000 in a median
**3.410 s**. In the same six rounds the previous CPU program took
4.093 s and y-cruncher took 4.152 s through decimal conversion.
The slowest new run beat the fastest y-cruncher computation by
450 ms. It also finished 151 ms ahead of the fastest π phase
before conversion. Median peak RAM was 1,464.5 MiB for extraction,
1,635.1 MiB for the previous program and 513.0 MiB for y-cruncher.

All programs used the same Ryzen 7 5700 without GPU acceleration.
The extractor returns a 12-digit window. y-cruncher computes through
the end of that window. This comparison measures time to get those
digits on this machine. The conservative estimate is still O(N log³ N)
bit work per pass.

[Reproduction](validation/README.md#cpu-extractor-with-shared-transforms) ·
[Every measured run](validation/next_2026-12-14.json) ·
[Arithmetic and bounds](validation/next_derivation_2026-12-14.md)

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
./build_next.ps1 -Tests
./extract_next.exe 100000000 --threads=16 --timing
```

### Previous CPU-only comparison

The [CPU-only extractor](validation/cpu_2026-12-14.md) returned
**221505880957** at position 100 million. With both programs on the
same Ryzen 7 5700, it won **6 of 6** paired computation timings.
The median was **4.101 s versus 4.169 s** for y-cruncher including
decimal conversion. The lead was 1.62% and the ranges overlap.
Median peak RAM was 1,635 MiB versus 513 MiB. At 10 million the
extractor won 5 of 6 pairs in 261.2 ms versus 282.5 ms on median.

[Reproduction commands](validation/README.md#cpu-only-comparison) ·
[Raw measurements](validation/cpu_2026-12-14.json) ·
[How cyclic products recover the needed bits](validation/cpu_derivation_2026-12-14.md)

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
./build_cpu.ps1 -Tests
./extract_cpu.exe 100000000 --threads=16 --timing
```

### Earlier GPU-assisted experiment

The [GPU-assisted C++ extractor](validation/gpu_2026-12-14.md)
returned **221505880957** at position 100 million in a median
**2.576 s**, using **676 MiB** of host RAM and **448 MiB** of
explicit GPU buffers. On the same Ryzen 7 5700, y-cruncher took
3.707 s and 513 MiB to compute through the requested window.
All six GPU extractions finished faster than the fastest y-cruncher
computation. Only the extractor used the RTX 3060. The
[CPU-only version](validation/halves_2026-12-14.md) took 4.374 s
in the six-round comparison. The advantage depends on position.
At 1M, GPU setup dominates and y-cruncher wins on computation time.

Build the [two versions](validation/README.md#equal-halves) and run
one from 64-bit PowerShell with the UCRT64 DLLs on PATH.

```powershell
$env:OMP_NUM_THREADS = '1'
./extract_gpu.exe 100000000 --threads=16 --timing
./extract_halves.exe 100000000 --threads=16 --timing
```

Each query starts without saved digits or precomputed input tables.
The [equal-halves method](validation/halves_derivation_2026-12-14.md)
avoids the last series merge. It still constructs a Chudnovsky sum
and two auxiliary factors at the scale of N. Only a short
[diagonal band](validation/band_derivation_2026-12-14.md) of their
product is needed. The conservative one-pass estimate is O(N log³ N).
The separate series-free squared-means program has an O(N log² N)
estimate and has been slower in testing.

The [Jacobi theta experiment](validation/theta_root_2026-12-14.md)
also avoids the series tree. It gives a second O(N log² N) method
and isolates a sufficient integer operation for the O(N log N)
target. The fast implementation of that operation is still open.

### Earlier comparisons

The [earlier edge and band configuration](validation/band_2026-12-14.md)
averaged 4.944 s and 2,093 MiB over two processes at 100M against
4.462 s and 513 MiB for y-cruncher.

Each request computes 12 decimal digits with no saved digits or residues.
The [speed comparison](validation/speed_extraction_2026-12-14.md)
ranks internal computation time first. At position 100 million the
median fell from 7.45 s to 6.75 s at a peak of 1,734 MiB. y-cruncher
computed through N+11 decimal places in 3.63 s using 513 MiB.
The [memory comparison](validation/cold_extraction_2026-12-14.md)
covers the lower-memory options.

The [C++ run of the log-squared candidate](validation/atoms_native_2026-12-14.md)
matched the 100-million window but took 279.71 s and 2,417 MiB.
Recursive Euler recovery dominated that implementation.

The [low-product experiments](validation/windows_native_2026-12-14.md)
compute two auxiliary factors and omit the high part of their product.
In one matched 100M run the new Chudnovsky extractor took 6.86 s and
2,692 MiB, the earlier speed mode 7.99 s and 1,601 MiB, and y-cruncher
4.08 s and 513 MiB. Neither extractor has a consistent lead over the
other across batches. A second implementation uses the arithmetic–
geometric mean for [O(N log² N) work per pass](validation/low_product_derivation_2026-12-14.md).
It took 3.25 s at 10M. Both use full-precision auxiliary numbers.
See the [build and checks](validation/README.md#low-product-extraction).

After the [build steps](validation/README.md#speed-comparison), run
the faster mode or the memory-oriented stream from PowerShell.

```powershell
$env:OMP_NUM_THREADS = '1'
./extract_speed.exe 10000000 --speed --threads=16 --timing
./extract_speed.exe 10000000 --stream --threads=16 --timing
```

The three-term speed and stream modes use an estimated O(N log³ N)
bit work per pass and O(N)
live data bits plus arithmetic workspace for fixed parallelism
and logarithmic guard precision. The [radix experiment](validation/radix_lift_2026-12-14.md)
also starts from scratch. Its separate prime-batching proposal is
still theoretical.

Two unmeasured ideas are a [shared denominator for the 41
series](validation/joint_pade_2026-12-14.md) and a [jump to late
coefficients](validation/packed_ladder_2026-12-14.md) in the
[decimal logarithm family](validation/decimal_ladder_2026-12-14.md).
The [fixed-degree C++ version](validation/trace_extraction_2026-12-14.md)
was substantially slower than the three-term extractor.

## Earlier comparison with y-cruncher

The [matched local comparison](validation/y_decimal_2026-12-14.md)
separates fresh decimal runs, queries on prepared files and y-cruncher's
hexadecimal BBP mode. At position 10,000,000, y-cruncher computed the
decimal prefix in a median 334 ms and our fused direct extractor took
604 ms internally. Including startup and exit the respective medians
were 1,065 ms and 657 ms. For prepared queries, a C++ seek in the
saved decimal text took 0.336 ms versus 3.570 ms for the arithmetic
residue query. The tiled builder used less peak RAM during preparation.

## Historical experiment with saved residues

The [reader](decimal_extract_hot.cpp) accepts a saved prime-residue
file and a position, or `--serve` for interactive requests. The
files and executables are local build products. See the
[build guide](validation/README.md) for a fresh checkout.

```powershell
.\extract_hot.exe tmp\hot\pi-10m.pir 10000000
.\extract_hot.exe tmp\hot\pi-10m.pir --serve
```

The ten-million file covers positions 6,643,881 through 10,000,001.
Enter positions individually and use `q` to quit. The file stores
12.69 MiB of arithmetic residues. Its one-time build peaked at
28.14 MiB and took 45.46 seconds. Across 32 new processes, the reader
peaked at 6.82 MiB and took a median 3.98 ms for reading and computation,
or 36.40 ms with process launch and exit. The OS file cache was left
intact. See the [measurements and limitations](validation/hot_2026-12-14.md).

For direct extraction with no saved state, use
`.\extract_beta_blocks.exe 10000000`. This route took 13.00 seconds
and peaked at 56.55 MiB. The older fused program remains faster for
an isolated request with no preparation.

## Reusable C++ extraction, 14 December 2026

The [beta extractor](decimal_extract_beta.cpp) prepares prime residues
once for a range of positions. The [live version](decimal_extract_beta_live.cpp)
accepts requests after preparation. For a table targeting 10,000,000,
enter any position from 6,643,881 through 10,000,001 and press Enter.
Use `q` to quit.

```powershell
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
.\extract_beta_live.exe 10000000 16
```

For a list known in advance, use the batch program.

```powershell
.\extract_beta.exe 10000000 9000000 7000000 --threads=16 --timing
```

Setup took 6.31–7.48 s on the Ryzen 7 5700. The median subsequent
12-digit query took 2.90–3.00 ms. Including setup, 32 dispersed
windows took 6.41–7.57 s versus 13.78–14.17 s for the existing fused
three-term engine. **Use the fused engine for a single cold window.**
See the [build commands](validation/README.md) and
[method, measurements and limits](validation/beta_native_2026-12-14.md).

## Research draft, 14 December 2026

The [new derivation](validation/log_squared_extraction_2026-12-14.md)
proposes **O(N log² N)** bit work and **O(N)** stored data plus arithmetic
workspace for direct decimal extraction. Large primes that visit the same
blocks share a rational tree. A modular update advances the whole group,
and the extractor recovers the integer carry separately in each block.
This targets the extra log log N factor in the earlier Lucas draft.

The [experimental implementation](validation/atom_extract.py) returned
the same certified digits as both native extractors at all 24 tested
positions through 100,000. The bound concerns the specified algorithm
and bit model. It remains open to review. The Python prototype tests
the arithmetic and is slower than the native programs. The manuscript
and Lean theorem still have their previous scope.

## Direct extraction, 14 December 2026

Both current engines return **12 certified digits**. On the Ryzen 7 5700
with 16 threads, the three-term extractor took a median **0.642 s** at
position 10 million and **9.251 s** at 100 million. The weighted BBP
extractor using the manuscript's formula took **2.274 s** at 10 million.
In the same batch the two earlier methods took 0.836 s and 2.974 s,
respectively, at 10 million. All 58 timed windows passed the integer
certificate and matched the saved digits.

```powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
./extract_fused_flint.exe 10000000 --threads=16 --finish-nodes=8 --timing
./extract_bbp_fused_flint.exe 10000000 --threads=16 --finish-nodes=8 --timing
```

Both return `725915133612`. Append `--classic` for the earlier method.
See the [build and test commands](validation/README.md#direct-extraction-14-december-2026)
and [timings and algorithm changes](RESEARCH_STATUS.md#direct-extraction-14-december-2026).
The timings establish a local runtime improvement for the native engines.

## Background

The manuscript, **Weighted block reconstruction for certified decimal
extraction of pi**, presents an O(N log^(5/2) N) bit-complexity construction.
The new weighted Machin implementation combines that reconstruction idea
with Machin's smaller prime-power cores and an integer output certificate.
Its core has a separate O(N log^(5/2) N) derivation, and it now beats the
earlier log-cubed Machin implementation in matched local tests. The bound
applies to a pass with G = O(log N); a complete worst-case bound for the
native adaptive guard retries is still outstanding. No external speed
record is established.

The 24 October optimized weighted prototype is about three times faster
than the original. In matched local tests it beats the optimized certified
Euler control by about 8% at one million and 11% at ten million. Machin
remains faster than that BBP-based version. That program certifies successful fixed-guard outputs;
it is not the complete adaptive implementation of the theorem. See the
[new benchmark and build instructions](validation/README.md#weighted-optimization-24-october-2026).

The latest [weighted Machin comparison](validation/README.md#weighted-machin-24-october-2026)
uses exact LCM assembly and nested Newton inversion. Matched three-run
medians at ten million were 23.018 s for the previous weighted
program, 17.983 s for the new version, and 24.750 s for the
faster of the original and improved log-cubed controls. The new version
takes 21.9% less time than the previous weighted program and
27.3% less than the faster log-cubed control in this batch. All 36
timed outputs passed independent directed-rounding MPFR checks.
The [LCM derivation](validation/weighted_machin_lcm_derivation_2026-10-24.md)
preserves the one-pass log^(5/2) bound and linear stored data; it does not
establish log^2. Earlier source snapshots and benchmark reports are preserved.

The [parallel weighted build](validation/README.md#parallel-weighted-machin-and-direct-reconstruction-24-october-2026)
now runs the two independent prime cores and word ranges concurrently. In
the latest matched three-run batch, eight threads took 10.114 s at ten
million, compared with 16.615 s for weighted serial and 23.895 s for the
improved log-cubed control. All 24 timed windows passed MPFR verification.
This is a wall-time improvement with the existing log^(5/2) work bound.
The new exact direct-H reconstruction removes recursive corrections but
was slower (24.840 s); it remains experimental and establishes no log^2 bound.

See [RESEARCH_STATUS.md](RESEARCH_STATUS.md) for the current claims,
limitations, and the practical success criterion recorded on 7 September 2026.

The [Lean formalization](formalization/README.md), completed on 1 December
2026, defines a program for the certified decimal window and proves that it
returns the right digits at every position. It also proves the
O(N log^(5/2) N) bound for that program in a bit-cost model with stated
charges, assuming the published irrationality measure of pi. The verified
program is a variant of the manuscript's algorithm. Its space use, the
no-prefix property, and the native C++ programs are not covered.

## Paper

- [Manuscript PDF](decimal_extraction_paper.pdf) and [LaTeX source](decimal_extraction_paper.tex)
- [Source package](output/arxiv/decimal_extraction_source.zip)
- [Submission notes](output/arxiv/SUBMISSION.md) and [metadata](output/arxiv/metadata.txt)
- [Build verification](output/arxiv/verification.json)

The paper contains mathematical definitions, proofs, complexity comparisons,
and measured performance. File mappings and commands belong in the
[reproduction guide](validation/README.md). Nothing has been submitted to arXiv.

## Native extraction

Build with a C++17 compiler and GMP. Python and MPFR are not needed by this
extractor. On the Windows workstation used for the measurements:

```powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
g++ -O3 -march=native -std=c++17 decimal_extract_weighted_machin.cpp -lgmpxx -lgmp -o extract_weighted_machin.exe
./extract_weighted_machin.exe --selftest
./extract_weighted_machin.exe 1000000 --timing
```

For the faster multicore build on this workstation:

```powershell
g++ -O3 -march=native -std=c++17 -pthread decimal_extract_weighted_machin_parallel.cpp -lgmpxx -lgmp -o extract_weighted_machin_parallel.exe
./extract_weighted_machin_parallel.exe 1000000 --threads=8 --timing
```

The parallel program defaults to at most eight logical threads;
`--threads=1` uses its original serial path. Its `total` timing is elapsed
wall time. Per-phase times sum overlapping workers and should not be added
to estimate elapsed time.

The direct-finish Machin variant of 1 December 2026 builds as follows.

```powershell
g++ -O3 -march=native -std=c++17 -pthread decimal_extract_weighted_machin_direct.cpp -lgmpxx -lgmp -o extract_weighted_machin_direct.exe
./extract_weighted_machin_direct.exe 1000000 --threads=16 --finish-nodes=8 --timing
```

It reduces the assembled exact rational once instead of inverting its
denominator p-adically, and it can finish subtrees separately on worker
threads. Adding `-DUSE_FLINT` and `-lflint` builds it on FLINT 3, which is
faster again. [RESEARCH_STATUS.md](RESEARCH_STATUS.md) has the measurements
against full Chudnovsky computations on the same libraries. After the
changes of the same day (vectorized word residues, a per-thread allocator
for small numbers, overlapped scheduling of the two series) the extractor
is ahead only on GMP with sixteen threads, and FLINT's own pi routine is
1.2 to 1.8 times faster than the extractor on FLINT. No cost bound has been
derived for this variant. The same file records why the 239 series sets
that gap.

The 1 December version of `decimal_extract_three_term.cpp` replaced Machin's formula
by pi = 16 arctan(1/5) - 4 arctan(1/41) + 8 arctan(1/99), with the last two
arctangents expanded at 40 and 100. With sixteen
threads it was the fastest program in that GMP batch (the GMP Chudnovsky
reference takes 1.7 to 2.2 times as long) and on FLINT it is level with
FLINT's own pi at one and ten million and 10 percent behind at one hundred
million. On one thread it is not faster than the Machin engine on FLINT.
[RESEARCH_STATUS.md](RESEARCH_STATUS.md) has the measurements and the
reason.

The last command returns `130927562832`. The executable returns twelve
digits only after its integer interval test passes. The new source is
self-contained. It defaults to 192 guard bits and retries an insufficient
guard; `--guard=N` changes the starting precision. `--block=N` is an
experimental partition override, outside the default-schedule cost claim.
The program enforces input and precision limits and reports an error if
it cannot certify a result. The previous `decimal_extract_machin.cpp`
remains available, including its `--euler` comparison mode.

## Measurements

The 7 September Machin batch used sequential fresh processes, rotating method order,
three runs per method and position, and independent MPFR interval checks
outside the timers. Median wall times for Machin and certified Euler were:

- Position 100,000: 0.108 and 0.231 seconds.
- Position 1,000,000: 1.256 and 2.756 seconds.
- Position 10,000,000: 19.086 and 38.195 seconds.

At ten million, peak working sets were 138.1 MiB and 75.1 MiB respectively.
All 27 timed outputs, including the archived fixed-guard Euler control,
passed the independent checks. The [raw report](validation/machin_benchmark_2026-09-07.json)
records individual samples, guards, source hashes, and validation results.
These measurements establish a local implementation comparison through
ten million. They do not establish a crossover for weighted blocks or Lucas,
an extrapolation to larger positions, or a world record.

## Research and reproduction

- [Current research status](RESEARCH_STATUS.md): proof, program, and performance claims.
- [Reproduction guide](validation/README.md): source mappings, builds, datasets, and controls.
- [Chronological research log](OPEN_PROBLEM_E_ATTACK_LOG.md): retained experiments and corrections.
- `notes/`: local proof drafts, audits, and manuscript backups; excluded from the source package.
- `legacy/`: earlier implementations retained for reference.
- `tmp/`: disposable build and rendering output; excluded from version control.
- `output/pdf/` and `output/arxiv/`: current deliverables.

Rebuild the manuscript and source package with:

```powershell
pwsh -File validation/package_manuscript.ps1
```

This command compiles an isolated copy of the submission sources and checks
the package. PDF visual inspection is recorded separately after rendering.
The previous manuscript, README, package, and audit are preserved locally in
`notes/manuscript_backups/before_consolidation_2026-09-07/`.
