# Third-party software and sources

## FLINT 3.6.0

Copyright (C) 2022 Daniel Schultz

Copyright (C) 2024 Fredrik Johansson

FLINT and the FLINT portions of the FFT adapters are distributed under the GNU Lesser General Public License, version 3 or, at your option, any later version. See [COPYING.LESSER](licenses/flint/COPYING.LESSER) and [COPYING](licenses/flint/COPYING). FLINT is supplied without warranty, including any implied warranty of merchantability or fitness for a particular purpose.

The [upstream FLINT 3.6.0 FFT sources](https://github.com/flintlib/flint/tree/v3.6.0/src/fft_small) are obtained separately at build time. The [Compact build](build_compact.ps1) verifies the source hashes, preserves notices and applies the local modifications. Daniel Schultz is credited in `sd_fft.c` and `sd_ifft.c`. Daniel Schultz and Fredrik Johansson are credited in `mpn_mul.c`.

The December 2026 adapters change radix conversion, CRT reduction, scratch allocation, the inverse FFT dispatch pointer, row transforms and quotient refinement. [Delta](decimal_delta_fft.c) adds row-local root calculations. The [generator](decimal_delta_build.py) and [spectrum planner](decimal_grid_build.py) apply additional changes to intermediate C sources. The license terms above apply to the FLINT material and covered modifications.

## Comparators and libraries

GMP, MPFR, OpenBLAS and y-cruncher are separately obtained dependencies. This repository distributes no y-cruncher binary. See [y-cruncher's own terms](https://www.numberworld.org/y-cruncher/license.html).

The [baseline catalogue](validation/baselines/) and individual provenance files identify external comparison programs. The Arduino, DIY, Go and Racket adapters retain their respective upstream licenses. The Java Bellard and original Gourdon comparison sources must be obtained separately using the [published hashes](validation/baselines/prepare_external.py). The original papers and software remain the work of their respective authors.

These notices grant no additional license over other material in the repository.
