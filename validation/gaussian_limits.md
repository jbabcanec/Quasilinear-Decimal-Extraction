# Finite guard limits for the Gaussian extractor

The [C++ extractor](../decimal_extract_band.cpp) accepts a one-based decimal
position \(1\le N\le 100\,000\,000\), a width \(1\le w\le 1000\) and an
initial precision from 4 through 65,536 bits. Its two safety checks bound
the binary offset \(g\) by 900,000,000 and the final summation index \(K\)
by 2,000,000,000. The following argument discharges both checks throughout
this input range, conditional on one recorded digit of \(\pi\) and correct
integer arithmetic. It makes no assertion about available physical memory
or running time.

## A bound for all earlier positions

The [archived trial](gpu_holdout_2026-12-14.json#L201-L299) at position
111,111,100 reports the window **501478938647** from the CPU and GPU
halves programs and from y-cruncher. Both halves programs reported
successful certification at 96 guard bits. The [comparison](compare_gpu.ps1)
checked the windows for agreement. The [parser](compare_cold.ps1#L93-L135)
used the last digit on the line ending at position \(N\) and the next
eleven digits from the run through \(N+11\). The archived y-cruncher
spot check itself extended only to 100,000,000.

The SHA-256 digest of the trial file at the time of this audit was

    970FBE95E13C89E459F598334FDA475C143D5F027B9DF9F009E3F44819929CF5

The local binaries, source files and harnesses matched the hashes stored
in that file. These are checks of provenance. The mathematical premise
below is simply that decimal digit 111,111,100 equals 5. The extractor
neither reads the archive nor uses this digit to produce an answer.

Write \(\|x\|\) for the distance to the nearest integer. With
\(m=111\,111\,099\), the digit gives \(\|10^m\pi\|\ge 2/5\). Every
allowed exponent \(n=N-1+w\) satisfies \(1\le n\le100\,000\,999<m\).
Since \(\|a x\|\le a\|x\|\) for every positive integer \(a\),

\[
  \|10^n\pi\|\ \ge\ (2/5)10^{n-m}\ >\ 2^{-370\,000\,000}.
\]

For an integer check of the last inequality, use \(10^{31}<2^{103}\),
\(2/5>2^{-2}\) and \(103m+62<31\cdot370\,000\,000\).

## Error budget for one pass

Put \(C=2^G\) for the current precision \(G\). The program takes

\[
  K=s\left\lceil\frac{7n+2(g+G+4)}s\right\rceil .
\]

With \(B=1+i\), the omitted integral has absolute value at most
\(\int_0^1 x^K/|B-x|\,dx\le 1/(K+1)\). After scaling, its contribution
is bounded by

\[
  4\cdot10^n 2^{g+G-K/2}/(K+1)<1.
\]

Each projected packet incurs at most one unit per negatively shifted
coefficient and one unit for its final division. This remains true with
overlapping radix coefficients. A signed floor changes the input by less
than one unit, and the final denominator is a positive integer. Let \(E\)
be one plus the number of charged floors. Reduction modulo \(C\) therefore
gives a residue \(r\) within circular distance \(E\) of
\(C\,2^g 10^n\pi\).

For the ungrouped extractor, \(H=\operatorname{bitlength}
(\operatorname{bitlength}(n+1))\le5\) and the radix width
\(b=\max(128,\lceil4n/H\rceil)\) satisfies \(5^n<2^{3b}\), since
\(5^5<2^{12}\). There are at most three radix coefficients, also when
squaring the two pieces of the half power. There is at most one packet
per block. On any pass with \(K\le2\,000\,000\,000\) and \(s\ge8\),

\[
 E\le 1+4 K/s\le1\,000\,000\,001<2^{30}.
\]

The [grouped schedule](../decimal_gaussian_packets.hpp) falls back to the
preceding case unless \(s>\lfloor\sqrt K\rfloor\) and the early part
contains at least two blocks. Every global projection includes at least
one hit of a prime \(p>s\) at a denominator \(d\le K\). Each such prime
belongs to just one band, and a denominator cannot have two such prime
factors. Hence there are at most \(K\) global projections. The local pass
uses at most \(K/s\) more. It follows that

\[
 E\le1+4(K+K/s)\le9\,000\,000\,001<2^{34}.
\]

The auxiliary floors that select the missing integer in a late block
introduce no projection error. There are at most \(s\) nonzero global
contributions to its estimate, by the same hit count. With precision
\(\operatorname{bitlength}(K)+4\), their combined rounding error is
less than \(1/16\). For a block starting at \(A\ge2s\), the scaled Euler
estimate differs from its exact value by at most
\(1/A+1/(A+s+1)<1/8\). Indeed its chosen length \(r_0\) satisfies
\(r_0\lfloor\log_2(A/s)\rfloor\ge s/2\) and \(r_0\le s\).
The two errors together are less than \(1/2\), so nearest-integer
recovery is exact.

The rest of the argument allows **up to \(2^{45}\) charged floors per
pass**. Thus \(E\le2^{45}+1\) and \(2E<2^{47}\). Both fit in an unsigned
64-bit word.

## Why a failed test bounds the next offset

Let \(h=\operatorname{bitlength}(E)+3\le49\). If \(G\le h\), the program
keeps \(g\) and increases \(G\) to at least 128. Otherwise \(E/C<1/8\).
On the first pass with an ambiguous boundary, the computed residue is
within \(E\) of a multiple of \(C\). The true value is therefore within
\(2E\) of that same multiple. Write \(\delta=10^n\pi-a\) for the signed
distance from the resulting nearest integer \(a\).

At every ambiguity the invariant is

\[
  2^{g+G}|\delta|\le2E.
\]

Indeed \(g=0\) gives the initial case. Replacing \(g\) by
\(g'=g+G-h\) gives \(2^{g'}|\delta|\le 2E/2^h<1/4\). Thus any later
ambiguity must involve the same boundary, because the scaled displacement
is within a quarter of zero and the error radius is less than an eighth.
When the interval clears zero, its half of the circle determines the
sign of \(\delta\).

Combining the invariant with the recorded-digit bound yields

\[
  g+G<370\,000\,047 .
\]

Consequently the next offset is below 370,000,047. The replacement
precision is at most 100,001,000, since \(b\le\max(128,n)\) for \(H\ge4\)
and \(n\le126\) otherwise. Also \(s=8\lceil n/(8J)\rceil\) with
\(J\ge16\), so \(s\le6\,250\,100\). At the next pass,

\[
  K\le 7(100\,001\,000)+2(370\,000\,047+100\,001\,000+4)
      +6\,250\,100
   =1\,646\,259\,202<2\,000\,000\,000.
\]

The same estimate covers the first pass and a retry that changes only
the initial precision. This proves the bounds by induction, including
the endpoint assumption used to count floors. Each subsequent ambiguity
strictly raises \(g\), so the guard loop must terminate. The argument
concerns this finite input range alone. An asymptotic analysis requires
a separate bound as \(N\) tends to infinity.
