# Gaussian windows

[All algorithms](../) · [Paper 3](../../papers/03-gaussian-windows/) · [Grouping analysis](../../validation/gaussian_groups.md)

How can an extractor settle a carry after it has thrown away most of
the exact fractions? This method keeps a short estimate of each late
block. A second expression for the same block recovers the missing
integer by rounding.

## Try both schedules

The two builds share [one C++ entry point](../../decimal_extract_band.cpp).
Use PowerShell 7.3 or later with MSYS2 UCRT64 GCC and GMP. The
[build script](../../build_gaussian_bands.ps1) also accepts `-Tests`
with MPFR installed. Run from the repository root.

~~~powershell
./build_gaussian_bands.ps1
./extract_gaussian_bands.exe 32 12 96
./extract_gaussian_shared.exe 32 12 96
~~~

Both should print `028841971693`. The arguments are one-based position,
width and initial guard in bits. Width and guard default to 12 and 96.
The program allows widths through 1,000 and positions through 100 million.
Small requests can use the independent routine in both builds. For a
larger request, inspect `shared_bands` on standard error to see whether
the grouped path ran.

## What gets discarded?

Start with $B=1+i$ and

$$
\pi=-4\,\operatorname{Im}\int_0^1\frac{dx}{B-x}.
$$

Geometric division groups the series into rational blocks. In early
blocks the weight is a multiple of the output modulus, so whole parts
vanish. In later blocks division by a power of two can make those
integers matter.

* **Independent blocks** build [prime-power fractions](../../decimal_band_fraction.hpp)
  separately for each block.
* **Shared classes** group primes that visit the same sequence of blocks.
  Each class has just two possible gaps between visits, so
  [two precomputed multipliers per class](../../decimal_gaussian_class.hpp)
  suffice within a request. The [packet routine](../../decimal_gaussian_packets.hpp)
  projects the large-prime contributions and releases them. Short
  [Euler rows](../../decimal_band_euler.hpp) help recover each late integer.

If the final interval straddles a boundary, the program magnifies the
signed distance from that boundary. Its sign distinguishes a run of nines
from a run of zeros.

## Space and time

With fixed width, $O(m\log m)$ multiplication and division, and linear
arithmetic scratch space, the shared algorithm's default asymptotic
schedule uses $O(N/\log\log N)$ live bits. One pass costs
$O(N\log^2 N)$ bit work. Including boundary decisions gives
$O(N\log^2 N\log\log N)$. These are growing-word bounds.

In the [single-thread experiment](../../validation/gaussian_final_2026-12-16.json)
at one million, the shared schedule reduced the largest packet
denominator from 1,282,333 to 737,846 bits. It also made 137 projections
instead of 45. The independent build was faster and used less resident
RAM. Both used less RAM and took longer than the prefix calculation.
