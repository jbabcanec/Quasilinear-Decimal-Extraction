# Delta

[All algorithms](../) · [Paper 4](../../papers/04-chudnovsky-arithmetic/) · [Experiment guide](../../experiments/)

Delta uses [Rapid's shifted factors](../rapid/) and the same twelve-digit
test. Most of the time goes into forming the factors. Delta changes when
the series tree builds its multipliers, how soon it can release each
operand and which transforms it keeps for another product.

## Start with Grid

The [Grid build](../../build_grid.ps1) produced the results at 10 million,
31,622,777 and 100 million. Use Windows x64, PowerShell 7.3 or later,
MSYS2 UCRT64 GCC, AVX2/FMA, Python 3, GMP, FLINT 3.6.0, MPFR and OpenBLAS.
The [adapter build](../../build_compact.ps1) downloads three hash-checked
FLINT inputs when absent. Run from the repository root.

~~~powershell
$env:PATH = 'C:/msys64/ucrt64/bin;' + $env:PATH
$env:OMP_NUM_THREADS = '1'
./build_grid.ps1
./extract_delta_grid.exe 1000000 --threads=4 --timing
~~~

Expect `130927562832`. The [entry point](../../decimal_extract_delta.cpp)
writes digits to standard output and timing JSON to standard error.
`passes` counts certification attempts. `depth` counts Landen steps.
`K` includes the constant term. The optional build flag `-Tests` also
requires the independent BBP reference executable described in the
[reproduction guide](../../validation/README.md#direct-extraction-14-december-2026).

## Which version produced a result?

* **Grid**, capped at 500 million, shares a scale across each
  [tree level](../../decimal_delta_tree.hpp). The
  [planner](../../decimal_grid_build.py) chooses the smallest permitted
  transform footprint for a reusable spectrum. See the
  [three-position comparison](../../validation/delta.md).
* **Wide** uses [build_billion.ps1](../../build_billion.ps1) to produce
  `extract_billion.exe`. Wider intermediate products keep the fast
  two-term calculation available through position one billion.
* **Fold** uses [build_fold.ps1](../../build_fold.ps1) to produce
  `extract_fold.exe`. It can release the integer behind a cached transform
  and reconstruct it on demand. It also offers a shorter cyclic product
  for the quotient error. The [billion-position report](../../validation/billion.md)
  keeps the two builds separate. Fold completed only one full round.

## Two cost bounds

Every timed request in these reports selected **depth zero**. The dense
split has a conservative $O(N\log^3 N)$ bit-work bound under quasi-linear
multiplication. Its measured advantage at 100 million came on this path.

At positive depth a [Landen transformation](../../validation/delta_landen.md)
changes the series argument and both weights, reducing the number of
terms. The scalable selector, with growing indices, a wide-guard fallback
and the stated arithmetic costs, gives $O(N\log^2 N)$ bit work including
retries and $O(N)$ live data bits plus workspace. The
[denominator comparison](../../validation/delta_denominators.md) covers
trees with specified dense products and cost charges. It supplies no
lower bound for a particular executable.
