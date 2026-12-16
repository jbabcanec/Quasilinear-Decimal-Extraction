# Running the log-squared candidate in C++

14 December 2026 · AMD Ryzen 7 5700 · Windows x64

At decimal position 100,000,000 the native prime-group extractor
returned **221505880957** in **279.713 seconds**. y-cruncher returned
the same 12 digits in **3.645 seconds**. The six-second target was
missed by a factor of 46.6. This implementation took 76.7 times
the computation time of the local y-cruncher worker.

## Measured results

One matched run each at 100M, with fresh processes and no saved data.
The [raw report](atoms_native_100m_2026-12-14.json) records hashes,
arguments, error guard, row counts, times and Windows memory counters.

| Method | Internal seconds | Launch to exit seconds | Peak RAM MiB | Peak private commit MiB |
|:---|---:|---:|---:|---:|
| Direct C++ prime groups | 279.713 | 279.806 | 2416.7 | 3007.3 |
| y-cruncher decimal prefix | 3.645 | 4.524 | 513.1 | 503.7 |

For context, the [earlier C++ speed run](speed_extraction_2026-12-14.md)
had a 6.749 s median and 1,734 MiB peak at 100M. That was a different
batch of three samples. The new code took about 41.4 times as long.
Two preliminary single runs of the new binary took 1.265 s at 1M
(42.3 MiB) and 20.094 s at 10M (277.1 MiB). Both windows matched
the earlier verified digits.

## Where the time went at 100M

There was one successful pass at guard 96 with block length 1,562,500.
Sieving took 0.801 s, the early prime fractions took 0.447 s and
the concurrent core took 278.462 s. Group durations overlap.

| Series | Start | Stride | Blocks | Recursive levels | Euler seconds | Prime-group seconds | Finish seconds |
|:---|---:|---:|---:|---:|---:|---:|---:|
| 5 | 1 | 2 | 14 | 5 | 84.540 | 17.523 | 0.933 |
| 41 | 1 | 4 | 5 | 27 | 273.140 | 4.517 | 0.790 |
| 41 | 1 | 2 | 5 | 27 | 252.748 | 5.211 | 0.999 |
| 41 | 3 | 4 | 5 | 27 | 260.031 | 6.036 | 1.055 |
| 99 | 1 | 4 | 1 | 28 | 113.809 | 0.958 | 0.213 |
| 99 | 1 | 2 | 1 | 28 | 107.343 | 1.070 | 0.236 |
| 99 | 3 | 4 | 1 | 28 | 113.134 | 0.906 | 0.202 |

The 41 rows start at 1,488,096 terms, first shrink by about 9% and
reach 10,862 terms after 27 levels. Each reduction requires new
coefficient requests and exact arithmetic. The slowest Euler task
alone occupied 97.6% of the measured elapsed computation. Even the
5-series group spent 17.5 seconds on block grouping and assembly
outside Euler recovery under the observed contention. Simply
optimizing the initial word arithmetic cannot meet the target.

The [regression checker](check_atoms.py) passed 24 previously checked
windows, including 5 guard retries, and 4 additional non-round offsets
against the separate weighted BBP extractor at three row cutoffs.

## What ran

This is a native port of the [three-term prime-group reference](atom_extract.py).
The source reuses the arithmetic primitives, seven series, workers and
final floor operation in the existing C++ engine. It has a separate
entry point and its own core. The measured extraction starts from N
alone. It never calls the older streamed or classic core. All sieving,
coefficient calculations and large-integer work are in the timer.

* The early terms are grouped by prime power. Each primary fraction
  is floored separately at the guard precision. Their number bounds
  the accumulated error. Only the fractional part of this prefix is
  needed, so there is no later division to invalidate the floors.
* Large primes in the core are [grouped by their visits](../decimal_atom_groups.hpp)
  to successive blocks. State advances by one common multiplier
  per visit. Small primes keep their shared full denominator.
* The [Euler rows](../decimal_atom_corrections.hpp) recover the
  missing block integer before the outside decimal shift is applied.
  Small primes use polynomial evaluations and the backwards 5 row.
  Large primes use [segmented factorial remainder trees](../decimal_atom_factorial.hpp)
  with extra precision where a factorial loses prime factors.
* To recover a rational S from T congruent to S modulo one and
  |Z−S|<1/8, the code uses the nearest integer to
  (floor(16Z)−floor(16T))/16. This changes the difference by less
  than 1/16. Since 1/8+1/16<1/2 the recovered integer is S−T,
  including for negative values. It leaves the common denominator
  unchanged for the final merge of disjoint prime supports.
* At the last index of each padded core, retain one fixed-point
  floor of the shifted rational. Each of the seven omitted alternating
  tails is below 2^(−G−4). The final margin includes a guard unit
  for all tails together, every primary floor, the prefix rescaling
  and seven core floors. An ambiguous result retries with increased
  precision. The native implementation returns an error if more than
  1024 guard bits would be needed.

## Interpretation of the complexity estimate

The [draft](log_squared_extraction_2026-12-14.md) proposes
O(N log² N) bit work and O(N) stored data bits plus arithmetic
workspace for a particular schedule. It pays for sorting, prime
support, compressed prime fractions and the accumulating trees.
A smaller exponent alone gives no six-second prediction.

This C++ experiment implements the grouped-prime and recursive Euler
arithmetic with the default reference row cutoffs. The native sieve,
random-access containers, in-memory vectors of requests and retained
rows differ from the sequential schedules in that analysis. The code
uses fixed-width modular arithmetic, GMP and FLINT. A run establishes
the finite cost of this implementation. It cannot establish the
proposed bit bound or its crossover. The [packed angle approach](packed_ladder_2026-12-14.md)
is a separate proposal and was not run.

## Reproduction

See the [build and test commands](README.md#native-prime-groups)
and the [comparison harness](compare_atoms.ps1). The measured comparison
uses a separate fresh process and empty working directory per program.
The y-cruncher 0.8.7 build 9547 Kagari worker computes π by Chudnovsky
through N+11 places with conversion included, RAM mode, optional
verification off, and hex and digit files off. Each program requests
16 threads. The seven direct families run as separate tasks with
additional parallelism inside eligible FLINT operations. This does
not keep all 16 logical processors active throughout the run.
OMP_NUM_THREADS=1 limits the linked OpenBLAS runtime. The operating
system file cache was left alone.

