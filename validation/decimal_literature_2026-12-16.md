# Can decimal extraction beat a full computation of π?

Literature and benchmark review, 16 December 2026

**Yes, for a single request at some measured positions.** At the 100-millionth decimal place, Delta returned twelve certified digits from scratch in less time and with less peak resident memory than either tested y-cruncher mode. The same result held at 10,000,000 and 31,622,777. At one billion the revised build used less RAM and took 0.207 seconds longer than standard y-cruncher in its one complete comparison.

I found no independent published timing for a comparable direct decimal π window at 100 million or one billion. There is no measured margin over the fastest other extractor at either position. The strongest evidence for a large margin over historical extractors comes from separate tests of an earlier algorithm.

## The historical expectation

[Xavier Gourdon (2003), §4, p. 7](https://plouffe.fr/simon/articles/nthdecimaldigit.pdf#page=7) explicitly considered extracting the fractional part of $10^n\pi$ with memory proportional to $n$. He expected the same order of work as binary splitting for a prefix, with a substantial practical penalty. His estimate was **"a factor 10 is probably a first rough estimate of the lack of efficiency"**. That was a forecast for his proposed method. He deferred its implementation details. The measurements in §5 concern his low-memory Algorithm 1. Delta therefore contradicts a broad expectation that extraction must be slower, while leaving the performance of Gourdon's proposed high-memory variant an open comparison.

[Mark Kim (2026), p. 8](https://hexagonmath.org/pdf/2612.00527v1#page=8) writes **"For the time alone full computation is faster."** He compares the Plouffe–Bellard family with Chudnovsky. The [y-cruncher FAQ](https://www.numberworld.org/y-cruncher/faq.html) also describes the speed disadvantage of nonbinary extraction. Its quadratic-cost argument concerns generating *all* the digits by repeated extraction. Neither argument rules out a faster algorithm for one decimal window.

## What was actually timed

Here $N$ counts from 1 after the decimal point. For each matched group below, the comparison takes the slowest observed time for the project code and the fastest observed time for the other code. Every observation in that group thus satisfies the stated margin. The one-billion row uses the single complete Fold round. All figures come from archived measurements.

| First place | Project implementation | Comparator | Time comparison | Peak resident MiB, project / comparator |
|---:|:---|:---|:---|:---|
| 100,000 | [Weighted Machin](weighted_external_2026-10-25.json) | [Bellard pi1.c](https://bellard.org/pi/pi1.c) | 0.08306 vs 95.893 s, over 1,150× | Unmeasured |
| 1,000,000 | [Weighted Machin](weighted_pidec_original_million_2026-10-25.json) | [Gourdon pidec](http://numbers.computation.free.fr/Constants/Algorithms/pidec.cpp) | 0.82386 vs 156.848 s, over 190× | Unmeasured |
| 100,000,000 | [Delta](delta.md) | y-cruncher, both modes | 3.2524 vs 3.687 s, 11.8% less time | 453.34 / 495.54 |
| 1,000,000,000 | [Delta Fold](billion.md) | y-cruncher, standard | 55.874 vs 55.667 s, 0.37% more time | 4,232.4 / 4,687.7 |

**Direct comparisons.** The October tests used serial arithmetic in fresh processes on the same host. Times include startup and output. Weighted returned 12 digits and each comparator returned nine. Directed-rounding MPFR checks ran separately. Bellard's source was built with its long-long option. Gourdon's port retained the original arithmetic with two portability edits and a width diagnostic. The tests imposed no common memory budget. [Five further ports](remaining_extractors_million_2026-10-25.json) each hit the ten-second deadline at one million. A deadline supplies no completed time. None of these results measures Delta against another extractor.

**Prefix comparisons.** The [December tests](delta_grid_2026-12-16.json) used an AMD Ryzen 7 5700, 16 requested workers and fresh processes with no prepared digits or transforms. Delta computed positions $N$ through $N+11$. y-cruncher v0.8.7 build 9547 Kagari computed the prefix through $N+11$ in RAM with decimal conversion and no digit file. The timers cover arithmetic through certification for Delta and Total Computation Time for y-cruncher. Memory is Windows peak working set. The 100-million row takes each resource's extrema separately across four rounds and both modes. The smallest y-cruncher time came from standard mode and the smallest peak from reduced-memory mode.

At 100 million, even [the shortest reported π stage](delta_grid_2026-12-16_raw/n100000000-r2-decimal/stdout.txt) took **3.418 s before decimal conversion**. Delta's entire request for **221505880957** took 3.036–3.252 s. This rules out decimal conversion as the sole source of the observed advantage. It does not isolate the effect of the projection from differences in the two arithmetic implementations.

At one billion, **964388311964** matched throughout. Fold beat reduced-memory mode (57.602 s, 4,687.5 MiB). An earlier Wide build reached 52.978 s using 4,914.4 MiB, with higher peak RAM than y-cruncher in all four comparisons. Mixing Wide's best time with Fold's RAM would give a result no process achieved. Available system memory fell below 1 GiB during several runs. The [complete and partial rounds](billion.md) do not resolve a repeatable sub-percent time difference.

## Why a window can be competitive

Delta puts the decimal shift into one factor of the Chudnovsky expression. It builds approximations to $426880/S$ and $10^{N-1}\sqrt{10005}$, where $S$ is the [normalized series](delta_landen.md). The [final multiplication](../decimal_window_band.hpp) keeps only the part that determines the fractional window, bounds the carry from omitted terms and checks whether the error interval fixes the answer. The preceding digits of π are never assembled. At 100 million the selected product took 2.58–2.98 **milliseconds** of the total. Building the two factors still dominates.

This is selective decimal extraction with linear-size operands. The [original BBP paper](https://www.davidhbailey.com/dhbpapers/digits.pdf) also asks for polylogarithmic space in its SC* problem. Delta uses much more. The measured depth-zero path and [Yee's published Chudnovsky analysis](https://www.numberworld.org/y-cruncher/internals/formulas.html) share the conservative $O(N\log^3 N)$ bit-time bound under $O(N\log N)$ multiplication. The [separate transformed algorithm](delta_landen.md) did not supply these timings. Equal upper bounds imply no eventual ordering.

There is prior art for individual ingredients. [Xue's GMP code](https://gmplib.org/download/misc/gmp-chudnovsky.c) forms an equivalent factor pair up to powers of two. [Craig-Wood's code](https://www.craig-wood.com/nick/articles/pi-chudnovsky/pi_chudnovsky_bs_gmpy.py) uses a decimal-scaled square root. Both compute a full result. The relevant distinction here is how Delta combines the shifted factors with a certified partial product.

## Independent results and search limits

- [Bellard (1997)](https://bellard.org/pi/pi_n2/pi_n2.html) gives an any-base low-memory method with a quadratic word-operation count. [Gourdon (2003), Theorem 1 and Fig. 1](https://plouffe.fr/simon/articles/nthdecimaldigit.pdf#page=4) gives $O(n^2\log\log n/\log^2 n)$ modular operations on $O(\log n)$-bit integers. His reported four-million-place calculation took 168,191 s on a 900 MHz Pentium III. A speed ratio against modern hardware would be misleading.
- [Plouffe (2022), p. 2](https://arxiv.org/pdf/2201.12601#page=2) discusses reaching 100 million using Bernoulli numbers. The paper gives no comparable full timing including the large Bernoulli input and root evaluation.
- [Kim's preprint, Theorem 4 and Tables 1–3](https://hexagonmath.org/pdf/2612.00527v1#page=7) reports 201.8 s for ten digits starting at **256,001** on one Xeon core in Python/NumPy. That is Algorithm B with direct tails. The 0.071 s result at 40.96 million terms measures one tail sum. Algorithm C's stated $O(n^{3/2})$ word-operation bound assumes $O(d\log d)$ polynomial multiplication and uses $O(\sqrt n)$ words. Word counts cannot be compared directly with bit counts.
- [RealPi](https://play.google.com/store/apps/details?id=com.georgie.pi) offers a Gourdon-based Android mode. Its prefix timings cover a different task. [WERR-Pi](https://github.com/Lexovian/werrpi) and BBP verification records concern binary or hexadecimal positions. A fixed hexadecimal window does not determine the decimal window at the corresponding magnitude.

The search covered arXiv, Hexagon, Zenodo, scholarly indexes, author sites, GitHub, y-cruncher documentation and the [previous implementation survey](direct_decimal_competitor_survey_2026-10-25.json). It targeted nth decimal digits of π, Plouffe–Bellard and Gourdon variants, base-ten BBP, Chudnovsky and binary-splitting window methods, and last-digit verification. Prior project releases were excluded as independent evidence. Lookup services, prepared π data, timings for part of a calculation and programs that compute a prefix before slicing it cannot establish a direct extraction record.
