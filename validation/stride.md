# Stride, a pipelined decimal window extractor

15 December 2026

[Extractor](../decimal_extract_stride.cpp) · [Series and quotient](../decimal_stride_split.hpp) · [Build](../build_stride.ps1) · [Paired records](stride_2026-12-15.json) · [Raw console logs](stride_2026-12-15_raw)

Stride is a separate C++17 candidate. The Rapid, Sprint and manuscript files remain unchanged. The requested output is twelve digits starting at the one-based position N. No precomputed π digits or external numerical tables enter a request.

## Timing the locked build

Each entry below gives computation time in milliseconds and peak process working set in MiB. All trials from the locked two-round experiment appear in this table.

| Position | Round | Stride ms / MiB | Rapid ms / MiB | y-cruncher ms / MiB | Digits |
|---:|---:|---:|---:|---:|:---|
| 31,622,777 | 1 | 848.26 / 389.9 | 894.10 / 383.3 | 1140.00 / 201.3 | 944657636130 |
| 31,622,777 | 2 | 795.73 / 389.8 | 838.89 / 368.7 | 1028.00 / 201.2 | 944657636130 |
| 100,000,000 | 1 | 3112.81 / 917.3 | 3370.95 / 952.4 | 3766.00 / 512.9 | 221505880957 |
| 100,000,000 | 2 | 3003.44 / 886.6 | 3073.72 / 1018.6 | 4097.00 / 513.0 | 221505880957 |

At 100 million, Stride saved 258.14 ms and 70.28 ms over Rapid, or 7.66% and 2.29%. It saved 17.34% and 26.69% relative to y-cruncher. The peak working set was smaller than Rapid's at 100 million and larger at 31,622,777. The y-cruncher process used less memory throughout. The 100-million trials used 34.00 and 34.08 CPU-seconds for Stride, compared with 33.30 and 33.94 for Rapid. The elapsed-time win can coexist with slightly higher aggregate CPU work.

The [harness](compare_stride.ps1) used Windows x64 on an AMD Ryzen 7 5700, 8 cores and 16 logical processors. All three processes had normal priority, mask 0xFFFF and 16 requested tasks or threads. Each started separately in a fresh empty folder. The order at each position was reversed in the second trial. No GPU was used. There was a two-second pause before each process. File caches were left intact.

Rapid and Stride both compute a certified decimal window. The y-cruncher v0.8.7 build 9547, 19-ZN2 Kagari worker computed the Chudnovsky prefix through N + 11 with decimal conversion. The harness took its last twelve digits. The comparison uses the worker's Total Computation Time and the extractors' initialization-through-certification timers. File output and program launch are excluded. Process wall times, CPU usage, exact commands, executable hashes and peak private commit are in the JSON record. Both extractors passed at G = 96 on all four requests.

The schedule was selected after exploratory runs, including a 100-million check. Some early attempts lost to Rapid. For example, with an earlier helper implementation at 50 million, the pipelined variant took 1.436 s against 1.421 s for Rapid and 1.409 s for Sprint. The final table is a fresh comparison at known sizes. Two trials at each position establish the observed ordering only. The benchmark cannot isolate the gain from any single optimization.

## Implementation

Stride uses the earlier Sprint normalization and FFT code. If T(l,h) is Rapid's partially reduced numerator, the normalized value is H(h) T(l,h), with H(h) = 2^(3 s₂(h)) 3^s₃(h). Here s is the digit sum in the indicated base. At the halfway index L the normalized prefix denominator is Q = 640320^(3L). The full denominator equals Q². Consequently the root correction needs no final adjustment by a power of three. The implementation adds the constant term in the first tile.

The final four pieces are stored in descending order of index. Stride merges the two low-index pieces first. The reciprocal calculation can now start. A second task merges the last two pieces and forms the correction. It only needs the reciprocal when it starts multiplying by that reciprocal. The stage called `ratio` therefore includes work formerly charged to `tree`. Compare totals across programs. The shifted root runs concurrently and its timer overlaps those stages.

The implementation borrows workers from one FLINT pool. On this installation a fresh C++ thread starts with zero additional FLINT workers. Calling `flint_set_num_workers(7)` there left it at one total thread. Stride assigns a nested worker allowance when dispatching through the pool. When no handle is available the caller does the work inline. With eight pieces remaining, two callers each handle four products.

## Error bound for shortening the final branch

Use the notation of [the reference manuscript](../papers/02-sometimes-extraction-is-faster/sometimes_extraction.tex), with K = 2L nonconstant terms and a normalized denominator. Write D(t) = S_K − S_(K−t), and r = 47.11. Only a right child ending at K is shortened. Every affected width t satisfies t ≤ K/4. In that range the linear weight at index K−t+1 is at most twice the one at K−2t+1. The unweighted factorial ratios decrease by a factor below 2^(−r) per step. The alternating first-term estimate then gives

    |D(t) / D(2t)| ≤ 2 · 2^(−rt) / (1 − 2 · 2^(−r)) < 3 · 2^(−rt).

This ratio is exactly the weight of the right child relative to its parent, since the multipliers convert both sums to a common denominator. The left child is exact. Let e(t) be the relative error entering the merge, before shortening the right child. Retaining ceil(rt) + 32 leading bits by a signed floor changes its approximate value by at most 2^(−rt−31) in relative magnitude. The shift is restored on the product. Hence

    e(2t) ≤ 3 · 2^(−rt) [ e(t) + (1 + e(t)) · 2^(−rt−31) ].

Starting with exact tiles, e(t) ≤ c_j 2^(−rt) after j merges, with c₀ = 0 and c_(j+1) = 3c_j + 3 · 2^−30 as long as c_j ≤ 1. Even at seven merges c_j < 1. Thus e(L) < 2^(−rL). With m = ceil(P/2) + 24 and rK ≥ P + 256, m ≤ rL − 103. The exact unrounded correction v* has magnitude below 2^m by the reciprocal lemma. The normalization scales its numerator and denominator together and the proof still uses Q < T/10⁷. The new error is therefore below 2^−103 in v*. The existing retention of m + 24 leading bits costs less than 2^−22 more, and the final floor contributes less than one. The error stays below the two units allowed by the reciprocal lemma. The original four-unit decimal guard is unchanged.

The [C++ checks](check_stride.cpp) compare the exact and shortened paths against an independent complete rational sum. They also test 70 roots, 162 reciprocals, 360 blocks, 1,776 edge intervals, 24 split cases and a boundary retry. The [window checks](check_stride.py) passed 135 cases, including 94 paired evaluations and 24 precision retries. Eight additional invalid requests were rejected. The checks support the numerical proof. Formal verification of the machine code remains outside their scope.

Neither the new schedule nor the shortening of a single path changes the reference algorithm's O(N log³ N) bit-operation bound under the same scalable tree assumptions. Peak live arithmetic data there are O(N) bits plus workspace. The C++ program accepts positions through 500 million and has a guard limit. Its peak process memory includes workers, allocator space and FFT storage. No billion-digit run was attempted.

## Reproduction in this workspace

Use PowerShell 7.3 or later with MSYS2 UCRT64, FLINT 3.6.0, GMP, OpenBLAS and Python. The build reuses the local compact adapter or invokes its build script if missing. The window tests also use the separate BBP reference executable. Check the archived hashes before recompiling, since a new executable may have a different hash.

```powershell
python -B validation/verify_stride.py
./build_stride.ps1 -Tests
$env:PATH = "C:\msys64\ucrt64\bin;" + $env:PATH
$env:OMP_NUM_THREADS = '1'
./extract_stride.exe 100000000 --threads=16 --timing
```

To repeat the timing experiment with the installed Kagari binary, choose a new output name.

```powershell
./validation/compare_stride.ps1 -Positions 31622777,100000000 -Rounds 2 -RestSeconds 2 -OutputPath validation/stride_repeat.json
python -B validation/verify_stride.py validation/stride_repeat.json
```
