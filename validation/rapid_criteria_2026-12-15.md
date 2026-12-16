# How Rapid measures up to y-cruncher’s published guidance

15 December 2026 · Review of the existing data and public documentation. No new timing runs.

**The defensible claim** is that Rapid answered a particular decimal query faster on the tested system. The [FAQ on new algorithms](https://www.numberworld.org/y-cruncher/faq.html#new_algorithm) gives useful tests for proposed improvements. It does not certify competing programs or prescribe a single pass mark for research papers.

## Evidence for the speed claim

On one Ryzen 7 5700, Rapid returned the decimal digits at positions 100,000,000 through 100,000,011 of π, `221505880957`, in less computation time in **all twelve rounds**. The y-cruncher worker computed the prefix through the same last place. Rapid's longest computation was 3.578 s. The shortest y-cruncher computation was 3.899 s. Peak working sets were 878–990 MiB for Rapid and approximately 513 MiB for y-cruncher. All comparisons here use unrounded records.

- **Timing.** The [FAQ](https://www.numberworld.org/y-cruncher/faq.html#times) recommends Total Computation Time for benchmarks. That is the field used. Disk output and optional output verification were disabled. Rapid includes arithmetic initialization, sieving, both factors, retries, projection and the decimal cell test. The independent launch-to-exit comparison has the same winner in all twelve rounds.
- **Conversion.** Even against the worker's reported π stage alone, Rapid's complete computation was quicker in all twelve matched pairs by at least 152 ms. That stage alone cannot answer the decimal query. This check rules out conversion time as the sole source of the lead. It cannot identify which other difference caused it.
- **Workload and scale.** Same requested answer, different amount of output computed. The comparison used Windows x64, 16 logical processors, normal priority, Rapid's 16-thread setting and y-cruncher v0.8.7 Build 9547-icx, 19-ZN2 Kagari, 16 tasks, RAM mode. Each process started in an empty directory. Equal processor access does not ensure identical active thread counts or optimal tuning. In series B, Rapid won every pair at the three largest positions and lost every pair at the two smallest. The largest timed position was 100 million. The current executable accepts up to 500 million subject to resources.
- **Correctness.** The harness compared all twelve digits, including the eleven after the worker's spot-check endpoint at 100 million. The certificate concerns numerical error assuming correct arithmetic. Both implementations use Chudnovsky, so agreement is weaker evidence than verification by an unrelated identity. The earlier BBP checks in the test suite are separate from the 100 million comparison.

## Mathematical scope

The [FAQ on series versus AGM](https://www.numberworld.org/y-cruncher/faq.html#series_vs_agm) and [binary splitting notes](https://www.numberworld.org/y-cruncher/internals/binary-splitting.html) explain why per-term convergence alone is insufficient. Rapid implements a working binary split, avoids circular trigonometric calls, and uses no stored π data. Its contribution concerns the evaluation and certified projection of an existing series. The same Chudnovsky series by itself supplies no advantage in the degree and convergence model.

Theoretical Rapid has a conservative quasi-linear work bound of O(N log³ N). The [custom formula guide](https://www.numberworld.org/y-cruncher/guides/custom_formulas.html) also expects linear or better memory. The paper proves O(N log N) live operand bits plus arithmetic workspace. This leaves linear memory unproved. The cumulative size bound for local numerators is a separate result and cannot settle peak space. The custom formula interface has no selective precision control or general loops, so a native implementation would need more than a formula file.

The initial 14 December working paper, Sections 9–10, gave an argument for an eventual strict advantage for a pair of algorithms with identical factor costs, identical retry decisions and a specified balanced prefix conversion. Under its extra cost assumptions the fraction saved tends to zero. A difference in series costs can reverse the ordering. No such bound on the difference is established for y-cruncher. The [collection edition](../papers/02-sometimes-extraction-is-faster/) instead compares two ways of deciding the same product residue. See the [later Delta measurements](delta.md) and [one-billion results](billion.md) for the updated time and memory comparison.

The [distributed computing FAQ](https://www.numberworld.org/y-cruncher/faq.html#distributed) discusses extracting many disjoint pieces to assemble an entire prefix. One fast decimal window does not solve that problem. Rapid uses position-sized factors, so it also differs from the low-memory binary BBP approach.

## What would make the comparison stronger

1. **Isolate the source of the speedup.** Compare Rapid with a full-prefix build sharing its sieving, tree, cancellation, library, precision and worker schedule. Implement a competitive [scaled remainder tree](https://www.numberworld.org/y-cruncher/internals/radix-conversion.html) for conversion. Separately vary cancellation while holding the output method fixed. Yee's [development notes](https://www.numberworld.org/y-cruncher/developments.html#factorization) report earlier Chudnovsky speedups from factor removal and practical memory obstacles. Those historical reports cannot attribute a percentage of Rapid's lead.
2. **Count expensive operations.** In the developer's [forum reply on FFT reuse](https://www.mersenneforum.org/node/1056609?p=1092587#post1092587) and [follow-up on fused division](https://www.mersenneforum.org/node/1056609?p=1092598#post1092598), a raw multiplication count misses reuse. Report transform lengths and counts, reused transforms, and the sizes of operations avoided. Compare the resulting costs for the whole query.
3. **Test the limits of the claim.** Use a second machine and larger offsets, retain unedited worker validation files, and check the target decimal window with an unrelated formula. These would strengthen the empirical claim. They would not prove an asymptotic inequality against another implementation.

## Verification and record status

The [forum proposal for end-digit checks](https://www.mersenneforum.org/node/1133670) describes a supplementary hexadecimal spot check for other constants. A decimal π check could catch a local conversion error, but twelve matching digits do not verify a prefix. The [π record discussion](https://www.mersenneforum.org/node/19269?p=765769#post765769) makes this distinction explicit.

The [official record rules](https://www.numberworld.org/y-cruncher/records.html) require saved digits, output verification and original validation files. The special π procedure also requires an eligible built-in computation in swap mode, hexadecimal output and a matching BBP check. Our RAM-only measurements were designed for timing and do not qualify. The [100-million-digit ranking](https://www.numberworld.org/y-cruncher/benchmarks/charts/100m.html) concerns full-prefix computation at a different endpoint.

## Local audit trail

[Series A](../benchmarks/rapid/original.json) · [Series B](../benchmarks/rapid/replication.json) · [48 matched records](../benchmarks/rapid/observations.csv) · [Measurement harness](../benchmarks/rapid/replicate.ps1) · [Audit](../papers/02-sometimes-extraction-is-faster/check_table.py) · [Rapid source](../decimal_extract_rapid.cpp)

The audit rechecked both manifests and all twelve table rows. For the additional conversion diagnostic, filter the CSV to N = 100000000 in both series. Subtract `rapid_compute_ms` from `y_pi_ms` within each row. The smallest difference is 152.1764 ms in A2. The two extremes across different rounds give a smaller separation of 17.1764 ms. Neither comparison replaces the primary total computation timer.
