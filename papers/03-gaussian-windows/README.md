# III. Decimal windows of π in sublinear space

Joseph Babčanec · Research draft · 16 December 2026

[Paper](gaussian_windows.pdf) · [LaTeX](gaussian_windows.tex) · [C++ entry point](../../decimal_extract_band.cpp) · [Run records](../../validation/gaussian_final_2026-12-16.json)

The program accepts a one-based decimal position, an optional width (default 12) and an optional initial guard precision (default 96 bits). It prints the digits on standard output and the computation time and audit counts on standard error. No data files enter a request.

## How extraction works

The Gaussian logarithm gives a single series of rational blocks. The early blocks lose their integer parts before summation. A late block still has to be divided by a power of two, so its integer part matters. The shared build sends large-prime fractions straight to the requested position. It retains a short estimate per block to choose the missing integer using a much shorter auxiliary integral. This allows the algorithm to release the exact large-prime fractions.

A second step multiplies the block contributions by the decimal scale, one binary range at a time. If the interval around the result touches a decimal boundary, the program magnifies the signed distance from that same boundary. This distinguishes a run of nines from a run of zeros without storing an arbitrarily wide guard.

Theorem 1 of the draft gives the time and space tradeoff. For multiplication and division charged at order m log m with linear scratch space, the shared algorithm uses O(N log² N) work per pass and O(N / log log N) bits with the default asymptotic parameter. All passes together cost O(N log² N log log N). The paper also accounts for an additional log log factor in the arithmetic. The time bounds concern the growing-word algorithm. C++ uses GMP and finite indices. Corollary 3 gives a wider parameter range for a signed representation.

Theorem 4 proves a separation from a class of dense Chudnovsky trees under explicit product charges. The [tree analysis](../../validation/band_tree.md) gives a stronger cumulative length estimate and identifies which cancellations keep the operand bound. This is a model-specific result. The project has no lower bound for y-cruncher, no proof of O(N log N) extraction, and no claim of historical priority.

## Reproduction

Run in the repository root with PowerShell 7.3 or later and MSYS2 UCRT64 installed in C:\msys64. Building needs g++ and GMP. The tests also need MPFR.

~~~powershell
./build_gaussian_bands.ps1 -Tests
$env:PATH = 'C:\msys64\ucrt64\bin;' + $env:PATH
./extract_gaussian_bands.exe 1000000
./extract_gaussian_shared.exe 1000000
~~~

The shared build enables GAUSSIAN_SHARED. The independent build uses a separate prime tree for every block and is simpler at the tested sizes. The two share the same Euler recovery, projection and output certificate. They accept positions up to 100 million and widths up to 1,000. The [finite guard analysis](../../validation/gaussian_limits.md) uses one archived remote digit solely to bound the implementation limits. The mathematical proof uses a published irrationality bound. The programs use neither that digit nor any saved π digits.

The [test report](../../validation/gaussian_test_results.txt) includes exact fraction, coefficient, schedule and projection checks. Each build passed 693 window checks against directed MPFR rounding. The [integration test](../../validation/check_gaussian_bands.cpp) also forces eight windows per build through the general power interpolation code. Only the test oracle computes a reference prefix. The [grouping analysis](../../validation/gaussian_groups.md) details the two class updates and the live memory accounting.

## At the millionth decimal place

Both programs and y-cruncher returned **130927562832**. The two orders were reversed on a Ryzen 7 5700 with one computation thread per program. Each process started in an empty folder with no saved data. The worker was the local 0.8.7 build 9547 Kagari binary in RAM mode with its parallel framework disabled. It computed all 1,000,011 decimal places. The comparison includes decimal conversion and the extractors' certification, excluding process launch. Peak RAM is the Windows process working set. The programs solve different amounts of work to provide the same twelve requested digits.

| Method | Trial 1 seconds | Trial 1 MiB | Trial 2 seconds | Trial 2 MiB |
|---|---:|---:|---:|---:|
| Independent blocks | 4.677 | 11.88 | 5.141 | 12.00 |
| Shared classes | 7.115 | 17.33 | 7.099 | 17.32 |
| y-cruncher | 0.109 | 36.86 | 0.109 | 36.52 |

Both extraction builds used less memory and more time. The shared schedule made 137 packet projections against 45 for independent blocks. It reduced the largest packet denominator from 1,282,333 to 737,846 bits. These denominators measure only one component of the live working set. The 100-million-position Stride timing in the project belongs to a different algorithm.

Verify the archived source and log hashes offline using Python 3.10 or later. Add --binaries only with the original three executables present. Recompilation can change executable hashes.

~~~powershell
python -B validation/verify_gaussian_bands.py
~~~

A fresh timing run requires a separately installed copy of the matching worker. The comparison script records the exact command lines, hashes, program output, timer readings, CPU use and memory counters. The executable and its license remain with the vendor.

~~~powershell
./validation/compare_gaussian_bands.ps1 -Positions 1000000 -Rounds 2 -RestSeconds 0.75 -OutputPath validation/gaussian_recheck.json
~~~

The paper compiles with two runs of pdfLaTeX on gaussian_windows.tex. See the [algorithm guide](../../algorithms/gaussian/) and [comparison records](../../benchmarks/) for further details.
