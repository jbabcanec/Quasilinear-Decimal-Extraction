# Speed-first direct decimal extraction

14 December 2026 · Ryzen 7 5700 · Windows x64 · 16 logical processors

At position 100 million, the new C++ mode reduced median internal
time by 9.4% against the existing stream in the same build. Matching
y-cruncher requires another **1.86× speedup** at this position.
The gain at 10 million was too small to distinguish from run variation.

## Matched measurements

These are medians of five trials at 1M and 10M, three trials at 100M.
The [raw data](speed_extraction_2026-12-14.json) contain every sample,
order, command flags and hashes. The interrupted follow-up batch is
excluded. Every completed comparison in the recorded batch returned
the same 12 digits in all three modes.

| Position | Method | Compute ms | Launch to exit ms | Peak RAM MiB | Peak private commit MiB |
|---:|:---|---:|---:|---:|---:|
| 1M | Speed | 43.6 | 79.1 | 36.4 | 178.0 |
| 1M | Stream | 49.6 | 85.9 | 36.0 | 177.8 |
| 1M | y-cruncher | 27.0 | 700.3 | 67.7 | 58.0 |
| 10M | Speed | 600.5 | 664.3 | 204.5 | 340.5 |
| 10M | Stream | 601.6 | 652.7 | 110.2 | 256.4 |
| 10M | y-cruncher | 394.0 | 1169.5 | 136.4 | 126.4 |
| 100M | Speed | 6748.7 | 6861.8 | 1733.8 | 1880.3 |
| 100M | Stream | 7448.1 | 7509.8 | 724.5 | 897.9 |
| 100M | y-cruncher | 3633.0 | 4441.7 | 513.0 | 503.7 |

Peak RAM is the median of process peak Windows working sets. The
maximum speed-mode working set at 100M was 1750.1 MiB. The 10M
speed samples ranged from 504 to 660 ms. The fresh-process advantage
at smaller positions comes from launch and teardown overhead.
y-cruncher won on internal time at every measured position.

Each sample starts in an empty working directory. The extractor gets
only the one-based position and flags. It constructs all coefficients,
primes and scratch in this invocation. The CPU-selected y-cruncher
0.8.7 build 9547 Kagari worker computes π by Chudnovsky through N+11
decimal places in RAM, with hex output, digit files and optional
verification disabled. Its BBP mode provides hexadecimal extraction.
The decimal comparison includes its conversion time. All three
program invocations request 16 threads with OMP_NUM_THREADS=1 for
the linked OpenBLAS runtime. The OS file cache is left alone.

## What changed

The speed flag uses the same shifted Euler treatment of 5 and
fused LCM trees for 41 and 99 as the stream. On 64-bit GMP it
combines neighboring fractions in four limbs and writes 128-bit
values directly into GMP limbs. For consecutive unsigned magnitudes
a/b and c/d with common sign s, the combined numerator is
s(c b − B a d) over b d. The two products and the signed difference
fit within 256 bits by the 32-bit progression bounds. Workers also
keep FLINT transform scratch between jobs within the process.
The timings measure both changes together. Their separate gains
have not been established.

The self-test passed 168 exact fused block checks, 240 stream
checks covering the two policies, 450 reference windows and the
other existing checks. The 100M reference window was 221505880957.
The [build guide](README.md#speed-comparison) includes the commands
and a source patch for reconstructing the earlier comparison.

One pass still has an estimated **O(N log³ N)** bit cost and O(N)
live data bits plus arithmetic workspace under the [stream
assumptions](cold_extraction_2026-12-14.md#complexity-and-limits).
Keeping transform scratch greatly increases the observed constant.
These estimates use a fixed worker count and logarithmic guard.
A decimal-cell boundary can force another attempt.

## Research direction

In the median speed sample at 100M, the word calculations took
0.315 s and the overlapping large-integer calculations took 6.429 s.
The 41 series used 1.983 s in blocks, 3.868 s in merges and 0.568 s
in final projection. The 5 series used 4.446 s concurrently with
part of that computation. Adding the group times would double-count
the overlap. Changing the series will also change worker contention.

The [joint rational approximation](joint_pade_2026-12-14.md) targets
both slow groups. The [packed logarithm proposal](packed_ladder_2026-12-14.md)
instead changes the coefficient calculation for the
[power-sum experiment](trace_extraction_2026-12-14.md). Both are
theory only. Neither is included in these measurements.
