# Two ways to extract a decimal window from a low product

14 December 2026 · Ryzen 7 5700 · Windows x64 · 16 logical processors

The faster of the two direct extractors in the three-way 100M test
took **6.857 s at 2,692 MiB**. y-cruncher took 4.082 s and 513 MiB.
All three returned **221505880957**. This was one trial at that position.
The six-second goal remains open.

The new [C++ program](../decimal_extract_window.cpp) rounds two auxiliary
numbers independently and keeps the low part of their product. It leaves
out the entire high-by-high multiplication. It never constructs the
preceding π digits. It still computes two auxiliary numbers to roughly
332 million bits at 100M. Anyone requiring arithmetic smaller than the
position should distinguish this approach from a sublinear extractor.
The [derivation and certification](low_product_derivation_2026-12-14.md)
cover both ways to produce the two factors.

## Three-way comparison

[Raw measurements, order, commands and hashes](window_race_2026-12-14.json)
· [Harness](compare_window_race.ps1) · [Build and checks](README.md#low-product-extraction)

Median of three rotating trials per method at 10M, one per method at 100M.
Compute time is the primary comparison. Peak RAM is the Windows process
peak working set. Commit is peak private commit. At 10M every program
returned 725915133612.

| Position | Method | Compute ms | Launch to exit ms | Peak RAM MiB | Commit MiB |
|---:|:---|---:|---:|---:|---:|
| 10M | Low product, Chudnovsky | 459.9 | 506.4 | 303.2 | 441.1 |
| 10M | Earlier three-term speed mode | 456.2 | 503.8 | 209.9 | 346.7 |
| 10M | y-cruncher decimal | 262.0 | 958.8 | 136.4 | 126.4 |
| 100M | Low product, Chudnovsky | 6857.1 | 6991.0 | 2691.6 | 2832.6 |
| 100M | Earlier three-term speed mode | 7993.8 | 8092.8 | 1601.4 | 1745.6 |
| 100M | y-cruncher decimal | 4082.0 | 5013.1 | 512.9 | 503.7 |

The new method used 14.2% less compute time than the earlier extractor
at 100M in this run. The [earlier speed batch](speed_extraction_2026-12-14.md)
had a 6.749 s median for that same older executable. A repeatable win
over it remains unestablished. Both direct methods beat y-cruncher
on launch-to-exit time at 10M. Startup accounts for that difference.
y-cruncher won on compute time everywhere in these tests.

### What would it take to win?

At 100M the default low-product run needed 7,067,939 terms, a
408,988,300-bit exact denominator and one 96-bit guard pass. The
[series tree](../decimal_window_split.hpp) took 5.327 s. Concurrent
work on the shifted square root took 3.972 s and finished before
the tree. The subsequent division took 0.975 s, followed by 0.552 s
for the low product. The root and tree times overlap.

* Removing even the entire final product would leave about 6.31 s.
* Keeping the measured division, product and overhead, reaching 6 s
  requires the slower concurrent task to finish in about 4.47 s.
* Matching 4.082 s with those later stages unchanged requires **both**
  tasks to finish in about 2.55 s. The series needs roughly 2.09× and
  the root roughly 1.56× at the measured level of contention. These
  targets assume the measured overlap and can change with contention.

## AGM experiment and second measurement of the default method

[Raw measurements and hashes](windows_native_2026-12-14.json)
· [Harness](compare_windows.ps1)

One trial each, collected before the three-way comparison. At 1M all
methods returned 130927562832. The 10M and 100M windows agree across
both batches. The AGM path stopped at 10M to limit sustained CPU load.
There is no 100M AGM measurement or extrapolated time in this table.

| Position | Method | Compute ms | Launch to exit ms | Peak RAM MiB | Commit MiB |
|---:|:---|---:|---:|---:|---:|
| 1M | Low product, Chudnovsky | 68.2 | 139.6 | 42.1 | 184.0 |
| 1M | Low product, AGM | 314.4 | 366.1 | 34.3 | 158.7 |
| 1M | y-cruncher decimal | 30.0 | 927.8 | 67.7 | 57.9 |
| 10M | Low product, Chudnovsky | 582.8 | 646.9 | 305.3 | 442.3 |
| 10M | Low product, AGM | 3251.1 | 3303.1 | 209.7 | 334.7 |
| 10M | y-cruncher decimal | 376.0 | 1141.0 | 136.5 | 127.0 |
| 100M | Low product, Chudnovsky | 7155.3 | 7306.1 | 2621.0 | 2764.8 |
| 100M | y-cruncher decimal | 4699.0 | 5573.8 | 513.1 | 503.7 |

The AGM path used 24 full-precision iterations at 10M. Preparing the
factors took 3.196 s of its 3.251 s. The two variants use the same
window calculation, yet the lower asymptotic estimate was 5.58× slower
in this sample. Here the repeated large square roots outweigh any
saving from the smaller exponent.

Each executable starts in its own empty directory with no prepared
digits, residues or prime tables. The operating system file cache is
unchanged. Each requests 16 threads. The C++ implementation overlaps
tasks and uses a worker pool and FLINT, so this is a request rather
than a cap on OS threads. The y-cruncher v0.8.7 build 9547 Kagari
worker computes π by Chudnovsky through N+11 decimals in RAM. Its
time includes decimal conversion. Hex output, the digit file and
optional verification are disabled. This compares time to obtain
the same decimal window using two different kinds of computation.

## Complexity and the earlier prime-group result

For fixed workers, a fixed output length and logarithmic guard in
one pass, the following estimates count bit work and live operands.
Additional arithmetic workspace and retries can raise actual costs.
M(b) denotes b-bit multiplication. The log powers assume M(b) = O(b log b)
and fast division and square root.

| Method | Work per pass | Live data plus arithmetic workspace |
|:---|:---|:---|
| Low product, Chudnovsky | O(M(N log N) log N), hence O(N log³ N) | O(N log N) bits, conservative |
| Low product, AGM | O(M(N) log N), hence O(N log² N) | O(N) bits |
| Earlier three-term speed mode | O(N log³ N) estimate | O(N) bits |
| y-cruncher decimal | Chudnovsky plus conversion. Conventional binary splitting has an O(N log³ N) estimate | Measured above. Internal implementation bound unverified |

The [prime-group prototype](atoms_native_2026-12-14.md) took 279.713 s
in another batch, of which the slowest Euler recovery took 273.140 s.
The two low-product measurements are roughly 39–41 times faster in
absolute terms across batches. That comparison changes the algorithm
and uses different trials. It does not demonstrate a new exponent.

In [the native prime-group code](../decimal_extract_atoms.cpp), the
scheduling parameter J = max(64, ceil(L/H)), where L = bits(N+1)
and H = bits(L+1), is 64 across the entire CLI range. Its first
increase is at N = 2^640 − 1. Actual numbers of blocks do vary by
family. The implementation also retains a vector of block fractions
before assembly. The [draft](log_squared_extraction_2026-12-14.md)
uses a different storage schedule. This is a reason to separate the
draft estimates from measurements of that executable. The AGM
construction has an independent O(N log² N) argument.

## A third experiment with a shared denominator

The [cyclotomic C++ prototype](../decimal_extract_cyclotomic.cpp) uses

    π/4 = 2 atan(1/5) + atan(1/11) + atan(30/97).

The Gaussian product (5+i)²(11+i)(97+30i) = 20618(1+i) fixes the
angle, with all three contributions positive and the sum below one
radian. Expanding the logs of 10+2i, 11+i and the polynomial
X²+3iX−3 at X=10 gives one common denominator m·10^m. The roots
of the polynomial have magnitude √3. Their negative imaginary power
sum is zero at even m, and equals χ₋₃(m)·3^((m+1)/2) at odd m.
Here χ₋₃ takes values 0, 1, −1 at residues 0, 1, 2 modulo 3.
The other two weights come from powers of 2i and −1−i. All vanish
when 4 divides m. The code bounds each omitted tail separately and
certifies the final cell after summing the rounded contributions.

At 50,000 this left 13,011 residual denominators, about 0.260N.
The prototype still divides large integers once per residual index.
This costs O(N D(N)) bit operations for those divisions at logarithmic
guard, where D(N) is the cost of division on O(N)-bit operands.
With fast division that gives O(N² log N) work and O(N) live bits
plus workspace. The initial modular loop uses O(N log N) word
operations. The program is limited to N ≤ 100,000.

[One fresh trial per program](cyclotomic_2026-12-14.json)
· [Harness](compare_cyclotomic.ps1).
The prototype is single-threaded. The same y-cruncher worker requests
16 threads. Its internal timer reports millisecond resolution here.

| N | Method | Compute ms | Launch to exit ms | Peak RAM MiB | Commit MiB |
|---:|:---|---:|---:|---:|---:|
| 10,000 | Cyclotomic | 14.44 | 65.2 | 6.49 | 1.19 |
| 10,000 | y-cruncher | 1 | 718.1 | 36.70 | 28.61 |
| 50,000 | Cyclotomic | 626.33 | 661.8 | 6.73 | 1.30 |
| 50,000 | y-cruncher | 2 | 601.8 | 37.52 | 29.29 |

Sharing denominators alone was insufficient. A faster implementation
would need a way to process many residual indices in one operation.
No claim of priority for any of the formulas is intended.

