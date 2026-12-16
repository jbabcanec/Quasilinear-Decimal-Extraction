# A twelve-digit window at one billion

16 December 2026

The window starts at the **one-billionth decimal place** of π. The correct result in all 10 completed processes was **964388311964**. The digit at position 1,000,000,000 is **9**. Each Delta process worked from the position and mathematical constants. No file containing digits, precomputed prime products or transforms was used.

## Timed runs

In the **one completed round of the revised build** (Fold), Delta used 4,232.4 MiB versus 4,687.7 MiB for standard y-cruncher and 4,687.5 MiB for reduced-memory mode. It took 55.874 s, 0.207 s longer than standard and 1.728 s less than reduced-memory mode. The first build (Wide) won three of four computation-time comparisons and used more peak RAM in all four.

The second experiment was stopped during the second standard Kagari computation. The final Delta launch was cancelled. The raw progress file still has a running marker at that point. Only completed processes appear below. The second experiment has no completed reverse-order comparison.

| Build | Round | Program | Compute s | Process s | CPU s | Peak MiB | Private MiB | Available MiB | Minimum MiB |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|
| Wide | 1 | Delta | 61.423 | 61.757 | 511.53 | 4905.4 | 5090.2 | 2175.7 | 0.6 |
| Wide | 1 | Kagari | 62.726 | 65.207 | 709.91 | 4688.3 | 4687.2 | 6851.6 | 475.5 |
| Wide | 1 | Kagari reduced | 55.303 | 57.988 | 684.80 | 4688.3 | 4687.1 | 5833.5 | 691.0 |
| Wide | 2 | Kagari reduced | 57.541 | 60.787 | 682.86 | 4679.3 | 4687.1 | 4715.6 | 9.7 |
| Wide | 2 | Kagari | 57.064 | 59.439 | 678.97 | 4687.8 | 4687.7 | 6337.4 | 1337.5 |
| Wide | 2 | Delta | 52.978 | 53.502 | 512.27 | 4914.4 | 5117.9 | 6200.9 | 1657.5 |
| Fold | 1 | Delta | 55.874 | 56.137 | 505.02 | 4232.4 | 4444.9 | 4653.2 | 654.0 |
| Fold | 1 | Kagari | 55.667 | 58.358 | 685.91 | 4687.7 | 4687.1 | 5055.9 | 381.6 |
| Fold | 1 | Kagari reduced | 57.602 | 59.889 | 683.22 | 4687.5 | 4687.2 | 5270.3 | 596.2 |
| Fold | 2 | Kagari reduced | 57.616 | 60.232 | 693.23 | 4688.1 | 4687.8 | 5327.6 | 443.7 |

Each timing is a single observation. In each experiment round 1 ran Delta, standard Kagari and reduced-memory Kagari, in that order. Round 2 reversed the order. Each program started in a fresh empty directory after two seconds of rest, with normal priority, access to all sixteen logical CPUs of the Ryzen 7 5700 and sixteen requested workers. Windows file caches were left intact. Neither program used a GPU. The machine has 32 GiB installed.

The comparison asks for the same twelve digits. It charges each program for the computation it performs to answer that request. Delta computes a window. y-cruncher v0.8.7 build 9547, 19-ZN2 Kagari, computes the prefix through 1,000,000,011 places and converts it to decimal in RAM. The driver reads the final twelve digits across the labelled row break. Digit-file writes, hexadecimal conversion and optional output verification were disabled. Both modes used the same worker binary. The built-in spot check covered the first billion digits. Agreement between outputs checks the remaining eleven digits. Both engines use the Chudnovsky identity.

Computation seconds use Delta's initialization-through-certification timer and y-cruncher's Total Computation Time. The process timer includes launch and exit. CPU seconds sum Windows user and kernel time across all threads. Peak working set measures resident RAM. Peak private commit includes private memory that may be paged out. The last two columns show available physical memory for the **whole machine** before launch and its sampled minimum, in MiB.

Available physical memory fell below 1 GiB during several runs, including a minimum of 0.6 MiB during the first Wide run. Process working sets and elapsed times can be affected by that pressure. These samples cannot resolve a small speed margin with confidence.

## What changed for this size

The older [Delta comparison](delta.md) used an executable capped at 500 million. The [billion-position generator](../decimal_billion_build.py) leaves that executable and its sources intact. It raises the cap to one billion and implements a wider version of the same leaf contraction. Most of the 70,514,688 nonconstant terms here lie above the previous fast path's index limit of \(2^{23}\).

Let \(p_i=(6i-5)(2i-1)(6i-1)\), \(C=640320^3/24\), \(L_i=13591409+545140134\,i\). For \(j=k+1\) the unscaled magnitude for a two-term pair is

\[
    p_k\big(j^3(C L_k)-p_j L_j\big).
\]

Below \(2^{27}\), \(p_i<2^{88}\), \(C i^3<2^{135}\) and \(L_i<2^{57}\). Multiplying \(C L_k\) first avoids storing \(Cj^3\) in 128 bits. The difference is positive and fits three 64-bit limbs, and its product with \(p_k\) fits five. The wider buffers allow for growth and intermediate carries at every merge up to 64 terms. The reciprocal key used by the cancellation code remains valid since the error in the wrapped product is below \(2^{27}+1\), much smaller than \(2^{64}/3072\).

The [wide-leaf tests](check_billion.cpp) passed 8,418 normalized intervals and 338 raw groups. The longest raw numerator tested used 8,603 bits, exceeding the old 8,576-bit buffer. The old implementation avoided such inputs by using its generic fallback. Both builds passed [198 window checks](check_billion.py), including guard retries and forced positive depths. The baseline was also checked against the previous 100-million result.

### Second experiment

The first two rounds showed a resident memory deficit. The second build changes storage and arithmetic scheduling while preserving the same sum and digit test.

* The [reciprocal wrapper](../decimal_fold_spectrum.hpp) retains the transform and releases the original integer. If a truncated product cannot certify its last retained limb, the code reconstructs the multiplier exactly by multiplying the stored spectrum by a padded one. It can then use a complete integer product.
* The [second generator](../decimal_fold_build.py) considers a second cyclic modulus for the quotient residual. At this position its exponent is \(B=112\cdot2^{24}=1{,}879{,}048{,}192\). Let \(E=\mathrm{odd}\cdot 2^s-xt\) and \(v\) be its representative modulo \(2^B-1\) obtained after folding \(t\). Then \(E=v+j(2^B-1)\). For \(h=b+4-B\), with \(b\) the denominator bit length, \(h\le B\) and \(h\le s\), reduction modulo \(2^h\) gives \(j\equiv v+xt\pmod{2^h}\). The existing residual bound \(|E|<2^{b+1}\) and \(|v|\le2^B-1\) put \(j\) strictly inside the signed \(h\)-bit range. A short low product recovers it. The cost cutoff \(h\le B/8\) only controls when to use this calculation.
* The scratch allocator uses a smaller initial root reservation when a pair of balanced blocks fits the six-prime transform. It releases excess committed storage between the series and quotient stages.

The [arithmetic checker](check_fold.cpp) passed 16 reciprocal recovery and fallback cases and 60 comparisons of signed residuals against direct GMP arithmetic. The second experiment followed the first, so system conditions and implementation both changed. Compare each build with its own contemporary controls.

## Complexity and scope

All Delta requests used depth zero, a paired split, 3,321,929,120 bits of factor precision, 96 guard bits and a single successful certification pass. The program forms two factors of linear precision and [projects their product](../decimal_window_band.hpp) onto the target diagonals. It never constructs the decimal prefix. Increasing the internal integer widths and changing scratch storage preserve the **\(O(N\log^3 N)\)** scalable bit-work estimate for the direct path under quasi-linear multiplication. This is also [Yee's published order](https://www.numberworld.org/y-cruncher/internals/formulas.html) for Chudnovsky. These runs measure finite costs for a window and provide no test of a lower asymptotic exponent.

## Verification

The [driver](compare_billion.ps1) recorded commands, binary and source hashes, process metrics, launch order and raw outputs. The [replay checker](verify_billion.py) checks the captured outputs, y-cruncher options, timers, order, pressure flags and hashes. The first record passed verification of 71 input hashes and both rounds. The partial second record lacks a final integrity check.

* [Original run](billion_2026-12-16.json) and [raw logs](billion_2026-12-16_raw)
* [Second run](billion_fold_2026-12-16.json) and [raw logs](billion_fold_2026-12-16_raw)
