# Direct extraction with no prepared data

14 December 2026 · AMD Ryzen 7 5700, Windows x64, 16 logical threads

**The memory win is specific to peak resident RAM.** At position
100 million, running the series in turn used 470.6 MiB versus
513.0 MiB for y-cruncher. The fastest streamed mode took 7.29 s
versus 3.84 s for y-cruncher. No prepared data was used.

## Benchmark protocol

Each request starts a fresh process in a new empty working directory.
The direct programs take a one-based position N, calculate a certified
12-digit decimal window and have no input digits, saved residues,
prior process or preprocessing step. All arithmetic constants and
prime lists are generated within the timed run. The operating system
file cache was left alone.

The installed y-cruncher v0.8.7 build 9547 Kagari worker uses
Chudnovsky with 16 tasks, in RAM, through N+11 decimal places.
The harness disables hex, digit-file output and optional verification.
It checks the final 12 printed decimal digits against every direct
result. This version's BBP option exposes hexadecimal positions.
The decimal comparison therefore measures two ways of obtaining
the same window, with different amounts of output internally.

Internal compute time includes y-cruncher's decimal conversion.
Process time includes launch and exit. The different rankings at
small positions come from initialization overhead. RAM is the
Windows peak working set in MiB. Peak private commit is reported
separately because committed address space can exceed resident RAM.
OMP_NUM_THREADS=1 is set before launch for every process to constrain
the OpenBLAS runtime pulled in by FLINT. Explicit extraction workers
and the y-cruncher job each request 16 threads. The streamed
series-in-turn mode processes one series at a time with parallelism
inside each series.

Use the [build guide](README.md#from-scratch-c-extraction-and-y-cruncher)
and the [PowerShell harness](compare_cold.ps1). The raw reports
contain per-trial data, commands and SHA-256 hashes. The
[archived fused sources](baselines/fused_before_stream/) retain
the earlier extractor's source hashes.

## Measurements

Medians of five runs each at 1M and 10M, three runs each at 100M.
The separate radix diagnostic ran once at each of 1M and 10M.
Peak columns show medians of per-process peaks. The highest observed
working set is listed separately.

| Position | Method | Compute ms | Process ms | Peak MiB | Max MiB | Commit MiB |
|---:|:---|---:|---:|---:|---:|---:|
| 1M | Streamed | 49.1 | 87.8 | 35.2 | 35.8 | 177.0 |
| 1M | Series in turn | 70.4 | 106.5 | 30.7 | 31.4 | 170.1 |
| 1M | Earlier fused | 47.2 | 85.0 | 53.8 | 55.9 | 194.1 |
| 1M | y-cruncher | 28.0 | 693.5 | 67.8 | 67.8 | 58.0 |
| 1M | Radix, one run | 379.9 | 424.3 | 98.2 | 98.2 | 233.4 |
| 10M | Streamed | 522.9 | 569.5 | 120.2 | 121.7 | 258.8 |
| 10M | Series in turn | 651.7 | 689.9 | 84.5 | 85.4 | 222.1 |
| 10M | Earlier fused | 565.1 | 616.2 | 276.3 | 294.4 | 413.8 |
| 10M | y-cruncher | 257.0 | 945.5 | 136.3 | 136.4 | 126.4 |
| 10M | Radix, one run | 5567.6 | 5627.5 | 738.6 | 738.6 | 898.1 |
| 100M | Streamed | 7291.9 | 7340.6 | 718.5 | 728.9 | 929.5 |
| 100M | Series in turn | 8480.4 | 8524.9 | 470.6 | 471.7 | 638.5 |
| 100M | Earlier fused | 8998.8 | 9093.5 | 2279.6 | 2439.3 | 2449.7 |
| 100M | y-cruncher | 3836.0 | 4620.3 | 513.0 | 513.0 | 503.6 |

[Raw 1M and 10M data](cold_extraction_2026-12-14.json) ·
[Raw 100M data](cold_scale_2026-12-14.json)

All 12 digits matched in every paired run. The common results in
position order were `130927562832`, `725915133612` and `221505880957`.
At 10M the measured computation ranges were 493–547 ms for the
streamed candidate and 254–285 ms for y-cruncher. At 100M those
ranges were 7.25–7.40 s and 3.79–3.87 s. These are local runs.
Timing varies across sessions, so the older timings on this machine
remain separate.

The series-in-turn mode used less resident RAM than y-cruncher at
each position. Its largest measured peak at 100M was 471.7 MiB
versus y-cruncher's 513.0 MiB. y-cruncher used less private commit
and finished the arithmetic faster at every position. At 100M
the default streamed path took 19% less compute time and used
68% less resident memory than the previous fused implementation.
To beat the y-cruncher median at that position we still need to
cut streamed computation time by more than 47%, or by more than
54% in series-in-turn mode.

The 41 series alone took 4.88 s in the first 100M series-in-turn
run. Of that time, building the subtrees took 2.16 s, merging
took 2.19 s and finishing took 0.53 s. The first two phases
already exceed the entire y-cruncher median. This makes reducing
the cost of the 41 series the main remaining target.

## Checks

Both the GCC 16.1 FLINT build and a GMP-only build passed
`--selftest`. The tests cover 450 original window checks, 120
streamed cases with guard retries and ragged blocks, 15 radix
cases, exact LCM checks and signed high products. A separate
comparison with the weighted BBP executable checked eight additional
positions from 3,601 through 2,549,863, including `--edges` with
an eight-bit initial guard and the independent `--radix` mode.
The Python check passed 55,440 quotient coefficient comparisons,
four tail checks, 23 archived windows and one forced rejection.

## What changed in the C++ extractor

With n = N−1 the requested window comes from the fractional part of
10^n π. We keep the existing identity

    π = 16 atan(1/5) − 4 atan(1/41) + 8 atan(1/99).

Use the [three-term engine](../decimal_extract_three_term.cpp) for the
machine-word residues and the final interval test. For the remaining
part of the 5 series let l be its first index and A = 2l+1. After
factoring out (−1)^l 2^(n+4) 5^(n−A), the sum is

    ∫₀¹ 25 x^(A−1) / (25+x²) dx.

Expanding the denominator in powers of (1−x²)/26 and integrating
gives the entire scaled tail

    (−1)^l 2^(n+3) 5^(n−A+2) / (13 A) · Σ t_j,
    t_0 = 1,   t_j/t_(j−1) = j / (13(A+2j)).

The [Euler implementation](../decimal_extract_euler5.hpp) predicts a
cutoff h using log gamma. Only the exact rational test on t_h is trusted.
After t_h the remaining sum is below t_h/25. The outside factor and
a three-bit safety margin are included in the test, with a geometric
fallback if the estimate missed. At 10 million the term count for this
part fell from 2,153,435 to 1,195,029. This removes the old per-block
prime scans over the entire square-root range.

For a run of w ratios, P/Q is the product and T/Q is the sum of
partial products. Each summand in T uses a prefix of consecutive
integers and a suffix of the progression 13(A+2j). An odd prime power
q divides at least floor(w/q)−1 factors across these runs. This is
also true for P and Q. Remove this common content at selected tree
levels, accounting for the removals below. The exact rational stays
unchanged. Processing a short subtree to completion before starting
another avoids storing all leaves at once.

The [other two series](../decimal_extract_fused_core.hpp) keep their
fused odd-denominator LCMs. Replace each 2t+1 by 4t+2 for counting odd
prime-power hits. Among integers through 4k this leaves all multiples
of q except every fourth one. One division m=floor(4k/q) gives
m−floor(m/4) hits. The finish folds the guard into the binary shift.
For a positive divisor d, floor(x/(2^s d)) equals
floor(floor(x/2^s)/d), including when x is negative.

With `--series-in-turn` the largest product before the right shift
also uses three pieces. Write x = a 2^(2s) + b 2^s + c where only
a may be negative and b,c lie in [0,2^s). For p=5^e compute

    floor(x p / 2^s) = (a p) 2^s + b p + floor(c p / 2^s).

This limits the size of the simultaneous transforms. FLINT uses
read-only views of the GMP inputs. The prime and power lists are
released before finishing, and large per-thread transform buffers
are released between stages.

The optional `--edges` experiment stores each denominator after
dividing out the GCD with its next sibling. At a merge, the two
stored denominators are already the numerator multipliers. Multiply
them and adjust by g/g′, where g is the GCD within this pair and g′
is the GCD of the merged LCM with its future sibling. For each prime
power use the difference of the two shared-hit indicators. This
replaces two exact divisions with at most one and an extra product.
It did not show a reliable timing gain in tuning and is off in the
reported runs.

The independent [radix construction](radix_lift_2026-12-14.md) uses
a Gaussian logarithm. The C++ version combines adjacent intervals
by an affine recurrence. It evaluates the explicit short row and
reads the multiplier from the requested position alone. The Python
checker verifies the projection with exact synthetic division.
The C++ and Python implementations use different chunk schedules.

## Complexity and limits

These are **one-pass bit estimates** for fixed output width, guard
G=O(log N), a fixed number of workers and final pieces, and growing
machine words. Assume O(b log b) multiplication and division on b bits.
They describe algorithmic work and live data, independently of FFT
scratch, allocator retention, DLLs and thread stacks.

* For the streamed extractor, O(N) word terms each use O(log N)
  modular word products. Even O(log² N) bit work per product fits
  O(N log³ N) overall.
* A fused interval of w indices has denominator dividing the LCM of
  4w consecutive integers of size O(N). This LCM divides the product
  of lcm(1,…,4w) and a binomial coefficient with lower argument 4w.
  The divisibility follows by counting hits for each prime power in
  the interval and in (4w)!. Its bit length is O(w(1+log(N/w)))
  with constants adjusted for the interval endpoints. The geometric
  numerator adds O(w+log N) bits. Common factors for a merge come
  from prime powers up to O(w). Charging O(log² N) per hit test
  and balanced product trees for the O(w) factor bits fits
  O(N log² N) per level. The optional edge variant can charge a
  ragged sibling scan to the level where the pair meets.
* In the Euler tree, the removable odd product for complete width w
  equals the odd part of w! divided by the odd LCM up to w.
  Its bit length is w log₂ w − O(w). The widths of normalized
  P,Q,T therefore obey the same interval bound. The fixed number
  of skipped levels and the binary decomposition of a ragged end
  preserve it. The first leaf size is bounded. Subsequent incremental
  normalization factors have O(w) bits.
* Sum over O(log N) levels for **O(N log³ N)** bit work per pass.
  In each depth-first task the retained widths decrease geometrically,
  so summing w(1+log(N/w)) gives **O(N) live bits** across a fixed
  number of tasks. The prime sieve, shared powers and normalizers
  also fit. The radix code's separate estimate is given in Section 6
  of its note. The [O(N log² N) draft](log_squared_extraction_2026-12-14.md)
  describes different batching and remains unverified.

The interval test includes term rounding, every finished node and
the omitted tails. It doubles G and retries if the interval reaches
a decimal boundary. The estimates above do not bound arbitrary retries.
The native three-term CLI accepts positions through 500 million, subject
to available memory and integer limits. The radix experiment limits
the padded exponent to 100 million and the row spacing to 32,768.
The reference checks are regression tests, independent of these estimates.
