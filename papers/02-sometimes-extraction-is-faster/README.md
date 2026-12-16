# Sometimes Extraction Is Faster

**Joseph Babčanec** · 16 December 2026

* [Article](sometimes_extraction.pdf) · [LaTeX](sometimes_extraction.tex)
* [Arithmetic in Rapid and Delta](implementation.pdf) · [LaTeX](implementation.tex)

Theorem 4.3 gives the leading bit volume of reduced Chudnovsky fractions on regular levels. Section 5 compares two tests of the same product after constructing its factors. The time saving there depends on a stated cost for direct evaluation. It gives no asymptotic ordering against a specific executable.

Section 6 reports the time and peak working set for a twelve-digit decimal query. Position 1 is the first digit after the point. The extractor returns just the window. The y-cruncher control computes through its last place in decimal. The comparison uses each program’s computation timer and includes decimal conversion on the prefix side. Every timed extraction passed with 96 guard bits. All Delta measurements used depth zero, with the scalable dense-tree estimate of O(N log³ N) bit operations. The [variable-depth analysis](../../validation/delta_landen.md) concerns a separate asymptotic regime.

## Check the table offline

From the repository root, run the [table checker](check_table.py) with Python 3. It reads the five archived records, checks the returned windows, trial counts, guards and configurations, and compares each numerical row to the article. It uses only the standard library and runs no digit computation. The check concerns the contents of the records. It cannot establish the provenance of missing binary files.

```sh
python -B papers/02-sometimes-extraction-is-faster/check_table.py
python -B papers/02-sometimes-extraction-is-faster/check_table.py --print-rows
```

* Rapid A and B come from the [original record](../../benchmarks/rapid/original.json) and [replication](../../benchmarks/rapid/replication.json). The [CSV](../../benchmarks/rapid/observations.csv) includes the smaller positions. Table 1 includes all twelve Rapid pairs at 100 million.
* [Grid](../../validation/delta_grid_2026-12-16.json) covers four rounds at each of three positions. Table 1 gives the four at 100 million. The [protocol](../../validation/delta.md) distinguishes peak working set from private commit.
* [Wide](../../validation/billion_2026-12-16.json) and [Fold](../../validation/billion_fold_2026-12-16.json) are separate experiments at one billion. Fold’s second round stopped during the standard control, before extraction. The file retains a running marker and lacks its closing integrity check. Table 1 includes only complete rounds. The [billion-position report](../../validation/billion.md) describes the interruption and system memory pressure.

## Rebuild the PDFs

In this directory, run pdfLaTeX three times per file to resolve references. Each source includes its bibliography and needs no generated inputs. A current TeX Live or MiKTeX installation with Latin Modern and the listed packages suffices.

```powershell
foreach ($file in 'sometimes_extraction.tex', 'implementation.tex') {
    foreach ($pass in 1..3) {
        pdflatex -interaction=nonstopmode -halt-on-error $file
        if ($LASTEXITCODE) { throw "LaTeX failed on $file" }
    }
}
```

## Reproduce the arithmetic

The sources are [Rapid](../../decimal_extract_rapid.cpp), [Delta](../../decimal_extract_delta.cpp), the common [projection](../../decimal_window_band.hpp) and [Fold reciprocal recovery](../../decimal_fold_spectrum.hpp). The native checks cover the [reduced tree](../../validation/check_reduced_tree.cpp), [Rapid](../../validation/check_rapid.cpp), [Delta](../../validation/check_delta.cpp), [wide indices](../../validation/check_billion.cpp) and [Fold](../../validation/check_fold.cpp).

The measured builds used Windows x64, PowerShell 7.3 or later, MSYS2 UCRT64, GCC with C++17 support, AVX2/FMA, FLINT 3.6.0, GMP, MPFR, OpenBLAS and Python 3. From the repository root, the following commands build the four variants. On first use the [adapter build](../../build_compact.ps1) fetches and checks three pinned FLINT source files. A rebuild can have different executable hashes.

```powershell
$env:PATH = "C:/msys64/ucrt64/bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
./build_rapid.ps1
./build_grid.ps1
./build_billion.ps1
./build_fold.ps1
```

Each executable accepts a one-based position followed by `--threads=16 --timing`. With default guards, `extract_rapid.exe` and `extract_delta_grid.exe` at 100000000 should return `221505880957`. The two wider builds, `extract_billion.exe` and `extract_fold.exe`, at 1000000000 should return `964388311964`.

## Repeat the timing protocol

The [Rapid B driver](../../benchmarks/rapid/replicate.ps1), [Grid driver](../../validation/compare_delta.ps1) and [billion-position driver](../../validation/compare_billion.ps1) require a separately installed, licensed y-cruncher v0.8.7 build 9547 Kagari worker. The archived logs record the commands and binary hashes. The Rapid B driver also requires both executable hashes to match its archived reference. A rebuild may fail that check even when the source is identical. Use the offline table checker to inspect the existing measurements. A fresh run needs a new output path. The following examples use PowerShell from the repository root, with `$worker` set to the worker executable. These are substantial computations, especially the billion-position comparisons.

```powershell
./benchmarks/rapid/replicate.ps1 -YBinary $worker -OutputPath tmp/rapid_repeat.json
./validation/compare_delta.ps1 -YBinary $worker -DeltaBinary ./extract_delta_grid.exe `
    -ExtraSources 'decimal_grid_build.py','build_grid.ps1','tmp/grid_chain.c','tmp/grid_quotient.c' `
    -Positions 10000000,31622777,100000000 -Rounds 4 -OutputPath tmp/grid_repeat.json
./validation/compare_billion.ps1 -YBinary $worker -BillionBinary ./extract_billion.exe `
    -OutputPath tmp/wide_repeat.json
./validation/compare_billion.ps1 -YBinary $worker -BillionBinary ./extract_fold.exe `
    -ExtraSources 'build_fold.ps1','decimal_fold_build.py','decimal_fold_spectrum.hpp',`
        'tmp/fold_main.cpp','tmp/fold_finish.hpp','tmp/fold_factors.hpp' `
    -OutputPath tmp/fold_repeat.json
```

The last command schedules a full two-round repeat. Only the first round completed in the original Fold experiment.
