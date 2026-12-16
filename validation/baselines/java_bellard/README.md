# feltocraig Java decimal extractor

`Bpp.java` is the unchanged original source from
[feltocraig/BBP-Bellard](https://github.com/feltocraig/BBP-Bellard), commit
`d0ca5cb4322d62a359633bf5eb86a0c94dbabfc5`. The original source and README can be retrieved unchanged from the repository root using `python -B validation/baselines/prepare_external.py --java`. The pinned repository contains these two files and no
explicit license file. The source retains its original author credit.

Despite the repository name, inspection identifies the older prime-by-prime
Bellard **decimal** recurrence, not a hexadecimal BBP window. The method
`getDecimal(n)` starts at fractional decimal position 1 and returns nine
digits as an integer. The CLI adapter restores leading zeroes when printing.
No prior digits, pi tables, full pi prefix, network access, files, or additional
threads are used by this arithmetic kernel.

## Adapter and build

`BppCli.java` only supplies an input position, zero-padded output, optional
discarded warmup calls, and a monotonic kernel timer. No upstream arithmetic
is changed. Its stdout is one nine-digit line. Its stderr is one JSON object
containing `kernel_seconds`, position, width, and warmup metadata.

An existing Microsoft OpenJDK 11.0.16.1 installation was used; no toolchain was
downloaded or installed. Example PowerShell commands from the repository root:

```powershell
$jdk = 'C:/Program Files/Microsoft/jdk-11.0.16.101-hotspot/bin'
& "$jdk/javac.exe" -encoding UTF-8 -d tmp/remaining_extractors/java/classes validation/baselines/java_bellard/Bpp.java validation/baselines/java_bellard/BppCli.java
& "$jdk/java.exe" -XX:ActiveProcessorCount=1 -XX:+UseSerialGC -Xbatch -cp tmp/remaining_extractors/java/classes BppCli 10000
& "$jdk/java.exe" -XX:ActiveProcessorCount=1 -XX:+UseSerialGC -Xbatch -cp tmp/remaining_extractors/java/classes BppCli 10000 --warmup=20 --warmup-position=1000
```

`-Xbatch` disables concurrent background compilation, and `UseSerialGC` selects
serial collection. The benchmark harness additionally pins its process tree to
one logical processor. JVM bookkeeping threads may exist, but cannot execute
on multiple processors under that affinity restriction. A fresh-process wall
time includes JVM startup, compilation, and all requested warmup calls. A
warmed kernel timing excludes the explicitly reported warmup and cannot be
substituted silently for full-process time.

## Limits and validation

The adapter admits positions 1 through 1,000,000. This is a conservative scope
for this benchmark, not a claimed maximal domain of the original program.
Within it, the recurrence length is at most 3,321,994 and its prime-power moduli
are bounded by twice that length (less than 6.645 million). Modular products
are consequently below 4.42e13, well inside signed 64-bit range; the small
base-10 exponentiation products and extended Euclidean intermediates also fit.
The loop indexes, prime testing, and integer digit conversion fit their Java
types in this range.

The original uses floating-point logarithms and a double fractional sum and
has no error enclosure. The adapter adds no numerical certification. Every
reported timed output must therefore pass the harness's independent reference
check; the arithmetic-range analysis is not a proof of nine-digit accuracy.

Preparation smoke checks reproduced the upstream examples exactly:
position 1 gives `141592653`, and position 990 gives `921642019`. The second
check also exercised two discarded warmup calls at position 1000. These are
setup checks, not the benchmark results. See the separate matched benchmark
report for measured positions and independent correctness checks.
