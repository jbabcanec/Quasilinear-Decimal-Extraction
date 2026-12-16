# Checking the Delta FFT adapter

16 December 2026

[Adapter](../decimal_delta_fft.c) · [Independent comparison](check_delta_fft.c)

The adapter includes the [Sprint routines](../decimal_sprint_fft.c)
under separate names. It accepts the same convolution and cached
spectrum calls. For the default dimensions it delegates depths at most
16 or above 26, unsupported primes and transforms with fewer than 8192
output points to the original implementation. The change concerns the
storage of roots of unity within each request.

## Why local roots suffice

A full FLINT context at depth D stores \(2^{D-1}\) double-precision
entries per prime. At depth 21, eight such tables occupy 64 MiB.
Capping those same eight tables at depth 16 uses 2 MiB. For each
active large transform the adapter uses another 128 KiB of temporary
row tables. This storage calculation does not predict peak process
memory, which also includes the FFT operands and arithmetic workspace.

Write \(W(j)\) for the entry called `sd_fft_ctx_w2` in FLINT.
For j positive with h bits, let R be the h-bit reversal of j.
In a prime with primitive root \(\omega\) of order \(2^v\),

\[
 W(j)=\omega^{R\,2^{v-h-1}}.
\]

After the column transform, every lookup below a given nonzero row j
has index \(2^d j+k\) for \(0\le k<2^d\), or its inverse-table
reflection. Binary reversal gives

\[
 W(2^d j+k)=W(2^d j)W(k).
\]

The reflected row \(j'=3\cdot2^{h-1}-1-j\) has reversed bits
\(2^h-R\). Consequently at level d we need only two ranges of
\(2^d\) values. Generate their leading factors at d=12 by modular
powering, then square to step down through d. Multiply each factor
by the low table \(W(k)\), centering exactly as FLINT does. Where
the shared context already contains the requested range, copy it.
The low context includes the special entries at zero and one.

The local row uses index 2 in place of j. Its forward range within
table d+2 starts at zero and its reflected range at \(2^d\).
Every recursive child appends index bits and therefore accesses
the corresponding range. The optional `DELTA_PAIR_ROWS` mode uses
index 3 to process the reflected full row with the same two ranges
exchanged. Full rows are independent after the columns. Any partial
last row stays last, preserving the local context until the right-hand
inverse columns have supplied its remaining inputs. The local context
never enlarges its tables and uses no shared mutable row buffer.

## Reproduction

Use PowerShell 7 with the MSYS2 UCRT64 toolchain and FLINT 3.6.0.
The repository's normal Stride build supplies the generated FLINT
sources under `tmp`. If these are absent, run `./build_stride.ps1`
first. To rebuild the comparison and the two alternative link objects,
run the following commands from the project root.

~~~powershell
$env:Path = "C:/msys64/ucrt64/bin;" + $env:Path
$env:OPENBLAS_NUM_THREADS = "1"
$opts = @('-march=native','-O3','-fno-math-errno','-ffp-contract=off',
          '-I.','-IC:/msys64/ucrt64/include/flint')
gcc @opts validation/check_delta_fft.c -lflint -lgmp -o tmp/check_delta_fft.exe
if ($LASTEXITCODE) { throw 'Could not compile the row comparison' }
./tmp/check_delta_fft.exe
if ($LASTEXITCODE) { throw 'Row comparison failed' }
gcc @opts -DDELTA_PAIR_ROWS validation/check_delta_fft.c -lflint -lgmp -o tmp/check_delta_pair_fft.exe
if ($LASTEXITCODE) { throw 'Could not compile the paired comparison' }
./tmp/check_delta_pair_fft.exe
if ($LASTEXITCODE) { throw 'Paired comparison failed' }
gcc @opts -c decimal_delta_fft.c -o tmp/delta_fft.o
if ($LASTEXITCODE) { throw 'Could not compile the row adapter' }
gcc @opts -DDELTA_PAIR_ROWS -c decimal_delta_fft.c -o tmp/delta_pair_fft.o
if ($LASTEXITCODE) { throw 'Could not compile the paired adapter' }
~~~

Link exactly one of `tmp/delta_fft.o` and `tmp/delta_pair_fft.o`
in place of `tmp/stride_fft.o`. The existing `tmp/stride_quotient.o`
is compatible with both.

Both builds passed bitwise comparisons of 32,501,888 local entries
against the original FLINT tables through depth 21 across eight
primes. They also passed 32 transform comparisons at depths 17 and 18
covering squaring, ordinary and pre-scaled products, and cached
forward and inverse transforms with partially filled rows. The
tests use separate reference and capped contexts and check the cap
after each prime. They compare integer-valued outputs modulo the
corresponding prime. These are arithmetic checks, without a timing
or memory benchmark.
