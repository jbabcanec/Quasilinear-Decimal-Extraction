# Can a decimal window be extracted from a dense sequence of angles?

15 December 2026 · Theory and [small exact checks](check_dense_angles.cpp)

The [earlier projection](nlogn_reduction_2026-12-14.md) allowed about √n
coefficients and left a separate angle correction. This draft extends the
projection to **every index through n plus a logarithmic guard**, for any
bounded signed coefficients. A recursive rule chooses them from scratch.
Its fast implementation remains open. There is no speed claim.

## What the timing target requires

In the [twelve archived 100M runs](../benchmarks/rapid/observations.csv), Rapid
took 3.0995–3.5779 s of compute and 878–990 MiB of peak working set.
y-cruncher took 3.899–4.626 s including conversion and about 513 MiB.
The task is the 12-place answer starting at 100,000,000. The y-cruncher
worker computes the whole prefix through 100,000,011.

Twice as fast as the quickest observed worker means below 1.9495 s.
Ten times as fast means below 0.3899 s. The tree took 80.7–82.0% of
Rapid's time. The last projection took just 2.59–3.60 ms. In round i,
let a be total time, t tree time, r root time and q quotient time.
In all twelve runs t+q exceeded r. The root ran concurrently.
With a free tree, an immediate quotient start and fixed durations,
the estimate a−t−q+max(q,r) gives 1.605–1.954 s across those runs.
The old root by itself took 1.599–1.947 s and the quotient
0.584–0.678 s. Both exceed the 10×
budget. Durations can change when contention changes. These are
engineering targets, with no lower bound on another algorithm implied.

## Conditional result

Let n=N−1, L=ceil(log₂(n+2)), h=n+g and g=O(L). Use the [indexed word model](nlogn_reduction_2026-12-14.md#2-exact-target-and-model)
from the previous note. In particular, a word has Θ(L) bits and costs
O(L) bit work for a read, write, shift, addition, Boolean operation or
comparison. A constant number of words suffices for any polynomial in n
of fixed degree. The earlier chunk argument applies to multiplication
and Boolean operations. Prime sieving and all scratch construction count.

Given |c_k|≤8 for 1≤k≤h, one can project

    4 · 10^n Σ c_k atan(10^(−k))   modulo 1

to a certified circular interval of radius at most 2^(−G), G=O(L),
in O(nL) work and O(n) data bits plus arithmetic workspace. Input may
be streamed into packed planes once. No precomputed numerical data are
needed. This bound covers the projection given the choices. To obtain
the same one-pass result for π we still need a selector within budget.
The final cell test may require more precision. The result does not
give a bound for arbitrary retries or for a sequential tape model.

### Proof for the terms at or before n

Write χ(t)=0 on even integers and (−1)^((t−1)/2) on odd integers.
Expand atan in powers. The early part is the rational

    A = 4 Σ_{kt≤n} c_k χ(t) 10^(n−kt)/t.

Decompose modulo one into its prime components. For t=p^e j with
p∤j and e>0, the p component of a/t has numerator a/j modulo p^e,
over p^e. This follows by clearing the denominator and using CRT.
Accumulate at each prime over p^floor(log_p n). Skip 2. Put D=⌊n^0.1⌋,
handling bounded n separately.

**Large primes p>D.** Put t=pj and s=kj. As in the earlier proof,
the entire p component equals the p component of

    (4χ(p)/p) Σ_{s≤n/p} C_s 10^(n−ps)/s,
    C_s = Σ_{k|s} k c_k χ(s/k).

All coefficients needed have k≤s≤n/D. Computing them on multiples
takes O((n/D) log n) word operations. Removing p powers from s,
accumulating unit fractions with one final inverse per prime and
walking powers downwards costs O(1) word operations per s plus O(L)
setup operations per prime, since the exponent of p is bounded.
The reciprocal prime sum above D through n is bounded. This takes
O(n) word operations in total.

**Small primes p≤D with d=p^e>D.** Visit each k≤n/d and j≤n/(kd)
with p∤j directly. The sum of 1/d here is O(1/√D). For p≤√D use
2/D per prime. For larger p use 2/p². Thus even a polynomial in L
per pair costs o(n) word operations, including all nonempty loop starts.

**Small powers d=p^e≤D.** At p=5 only exponents r=n−kdj with
0≤r<e can survive. When d divides n−r enumerate the divisors of
(n−r)/d and skip 5|j. This takes O(√n poly(L)) word operations.

For the other odd primes set t₀=⌊n/d⌋. Group k=1,...,t₀ by

    J=⌊t₀/k⌋,   [l,h₀] = [⌊t₀/(J+1)⌋+1, ⌊t₀/J⌋].

There are O(√t₀) nonempty intervals, by splitting k at √t₀.
In each interval use the sums of c_k in residue classes modulo p−1.
Indeed for p∤j, the weight at 1≤j≤J is

    4χ(d)χ(j) 10^(n−kdj) j^(−1)   modulo d.

Euler's theorem gives 10^(d(p−1))=1 modulo d. Thus the weight is
unchanged within a k class, and repeats every R=4d(p−1) values of j,
with zeros when p|j. Choose an actual k in the interval per class.
Enumerate 1≤j≤min(J,R), giving each term 1+⌊(J−j)/R⌋ copies.
This uses only nonnegative exponents. Apart from obtaining the class
sums, the cost over all intervals and d is bounded by

    O(√n Σ_{d≤D} d^(5/2) poly(L)) = O(n^0.85 poly(L)) = o(n)

word operations.

**The key cost is obtaining all class sums.** Reading each c_k
as a word on every pass would lose the target. Encode c_k+8 as five
parallel bit planes. In an interval of length m, take rows of width

    W=(p−1) ceil(L/(p−1)).

Pad the last row with zero encoded values. Column indices coincide
modulo p−1 across the rows. A word of any plane can be fetched with
at most two unaligned source words, shifts and masks. Pad the number
of rows to a power of two. Add pairs of rows down a balanced tree.
A Boolean full adder handles a word's worth of independent columns at
once. At level j each sum needs at most 5+j planes. Since the series
Σ (5+j)/2^j converges, reading, padding and adding cost

    O((1+m/W) ceil(W/L)) = O(m/L+ceil(W/L))

word operations. Unpack the final W columns, subtract 8 times each
column's actual entry count and combine by class, allowing for l.
This extra O(W poly(L)) per interval fits the preceding bound.
The total scanned m is at most n Σ_{d≤D} 1/d=O(nL).
Release each previous level. The rows occupy O(m+W) bits at a time.
This establishes the bound for the early sum.

**Tail and guards.** Keep kt through n+O(G+L). For each additional
exponent enumerate its divisors in O(√n) trial divisions and retain
only k≤h. The omitted absolute shifted tail after n+b is bounded by
32h·10^(−b−1)/(1−1/10). Choose b for the requested accuracy.
Round each final prime fraction and each retained late term at
G+O(L) bits to cover their accumulated error. Include the angle
selection error as well when testing the π window. Accept only when
the resulting circular interval is entirely inside one decimal cell.


## Choosing the coefficients without π as input

The following recursion avoids exact nearest-angle decisions. Its
remaining cost is concentrated in one operation at each scale.

Write α_k=atan(10^(−k)). Target

    |θ_h| = |π/4 − Σ_{k≤h} c_k α_k| ≤ 0.55 · 10^(−h).

For h≤3 take the corresponding prefix of 8,−1,−2. For example
(1+i)(10−i)^8 = 147153121−1758719i. Multiplying next by 100+i
and then by (1000+i)^2 verifies the three bounds using |atan x|≤|x|.
The partial angles lie in (−π/2,π/2) by the elementary bound α_k≤10^(−k).

For h≥4 set m=ceil(h/3)+1<h. Choose the first m coefficients
recursively. The Gaussian product

    Z=(1+i) ∏_{k≤m} (1−i sign(c_k)10^(−k))^|c_k|

has argument θ_m. Put t=Im(Z)/Re(Z)=tan θ_m, so |t|≤0.551·10^(−m).
Obtain an integer v in decimal with

    |v − 10^h t| ≤ 0.51.                                         (*)

An approximation with error 0.01 followed by nearest rounding works.
Read v as signed decimal digits at the remaining h−m places, choosing
digits in [−4,5] from the low end and absorbing the final carry into
the leading digit. The latter has magnitude at most 8, since

    |v| ≤ 0.551·10^(h−m)+0.51

and the lower places contribute at most 5/9 of a leading unit.
Then Σ_{m<k≤h} c_k 10^(−k)=v·10^(−h). Using the cubic remainder
for atan gives

    |θ_h| ≤ 0.51·10^(−h) + |t|³/3
            + (8/3)·10^(−3m−3)/(1−10^(−3))
          < 0.55·10^(−h).

This follows from 3m≥h+3. The last roughly two thirds of the choices
therefore come from one scaled tangent, without separate angle updates.
For a shifted π window the angular error is ≤2.2·10^(−g).

**Open operation.** Given these m small coefficients, produce (*) from
scratch, including decimal conversion, in O(h log h) bit work. No
exponential, logarithm, stored π or free high-precision trigonometric
oracle is assumed. The desired costs would sum geometrically over the
recursion. The straightforward exact integer product has quadratic
worst-case input width when the powers of ten are written densely.
The small check uses this expensive route. The proof above does not
supply a fast implementation of (*). It is also possible to seek a
different way to generate bounded coefficients entirely.

## Checks

From the workspace root with MSYS2 UCRT64 on PATH, run

    g++ -std=c++17 -O2 -Wall -Wextra validation/check_dense_angles.cpp -o tmp/check_dense_angles.exe -lmpfr -lgmpxx -lgmp
    ./tmp/check_dense_angles.exe

The C++ test compared 1,084 grouped prime-power sums with direct
enumeration, including 208 powers of five. It then generated its own
coefficients and matched 136 twelve-digit windows with directed MPFR
bounds. The largest starting position was 1,001. The test deliberately
uses the small-prime identity for all primes and sums the resulting
fractions exactly. It checks the identity and the recursion, without
implementing the asymptotically fast combination of paths.
For h=n+24 the test drops kt>h. With n≤1000 the omitted shifted
sum is at most 32·Σ_{r≥25}(1+log(n+r))10^(−r), by bounding the
sum of reciprocal divisors at s=n+r by the harmonic sum. Together
with selection error this is below 4·10^(−23). The test checks that
the distance to a cell boundary exceeds this total.
