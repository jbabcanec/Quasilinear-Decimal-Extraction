# What the measurements show

Each comparison asks for twelve decimal digits of π starting at one-based
position $N$. The extractors return that window. The y-cruncher worker
calculates and converts the prefix through $N+11$ in RAM. The harness
reads its last twelve digits. The same answer is required in both cases,
but only one method produces the preceding digits.

## Three results worth separating

**At 100 million, Grid won on both computation time and peak working set.**
The [Grid report](../validation/delta.md) has four rounds at each of three
positions. At 100 million every program returned `221505880957`.
The following ranges show the smallest and largest recorded values in
those four rounds. An endpoint in one column need not come from the same
process as an endpoint in the other.

| Program | Computation time (s) | Peak resident RAM (MiB) |
| --- | ---: | ---: |
| [Delta Grid](../algorithms/delta/) | 3.036–3.252 | 450.44–453.34 |
| y-cruncher standard | 3.687–3.837 | 512.97–513.04 |
| y-cruncher reduced memory | 3.750–4.059 | 495.54–495.68 |

The same ordering held in the paired observations at 10 million and
31,622,777. The positions were known during tuning. The earlier
[Rapid comparison](../validation/rapid_criteria_2026-12-15.md) also
favored extraction on time at 100 million, with higher peak RAM.

**At one billion, the time comparison was mixed.** All ten completed
processes returned `964388311964`. Wide won three of four matched timing
comparisons and used more RAM in all four. In Fold's one complete round,
its 55.874 s fell between standard Kagari's 55.667 s and reduced-memory
Kagari's 57.602 s. Fold used 4,232.4 MiB against about 4,688 MiB for
either mode. Available physical memory fell below 1 GiB during several
runs. The [billion-position record](../validation/billion.md) identifies
the unfinished reverse round and the memory readings.

**At one million, the Gaussian methods exchanged time for memory.**
The [one-thread runs](../validation/gaussian_final_2026-12-16.json)
used about 12 MiB for independent blocks, 17 MiB for shared classes and
37 MiB for Kagari. Both extractors took several seconds against 0.109 s
for Kagari. These runs have a different worker budget from Grid and Fold.

## How to read a record

* **Computation time** includes the extractor's arithmetic initialization
  and certification, or y-cruncher's Total Computation Time including
  decimal conversion. **Process time** also includes launch and exit.
  CPU time adds user and kernel time across the workers.
* **Peak working set** measures resident pages. **Peak private commit**
  can include paged-out memory. At 10 million Grid had lower working set
  and higher private commit than either y-cruncher mode.
* **Agreement** checks the requested window. Delta, Rapid and Kagari
  all use Chudnovsky. The [weighted BBP checks](../validation/weighted_optimized_checks_2026-10-24.json)
  and [Gaussian tests](../validation/check_gaussian_bands.cpp) illustrate
  checks using different mathematics.

The comparisons above used fresh processes, intact system file caches
and the same Ryzen 7 5700. Grid, Wide and Fold requested 16 workers.
No digit file was written. The [reproduction guide](../validation/README.md)
lists the builds and prerequisites. Reruns need a separately licensed
y-cruncher worker and a fresh output path. A new build can have a
different hash.

## Why fewer terms can take longer

In a [Landen experiment](../validation/delta_landen.md) at one million,
forcing twelve transformations cut the series from 70,529 terms to 15.
The same executable took 0.281 s with the shorter series and 0.027 s
with the original one. The transformed calculation needed precision
proportional to the position even for those few terms. All of Grid's
timed comparisons used the original argument.

In the [Fourier filter experiment](../validation/orbit_2026-12-14.md),
the number of positive sample centers fell from 218,556 to 812. Both
schedules still traversed over 1.3 million linear factors per side.
Constructing and evaluating the larger filter increased elapsed time.
This is why the [open problems](../open-problems/) ask about the cost
of a complete query, including the work between samples.
