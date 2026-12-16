# Four ways to find a decimal window of π

Position 32 is a useful first example. The twelve digits there are **`028841971693`**.
The leading zero matters. With the first digit after the decimal point numbered
one, every program here aims to return

$$
W(N,w)=\lfloor 10^{N-1+w}\pi\rfloor\bmod 10^w
$$

as a string of length $w$. All four start from the position and mathematical
constants. None needs a stored expansion of π.

## Choose a starting point

* [Weighted reconstruction](weighted/) asks what happens to the binary BBP
  formula when the requested base is ten. Start here for the
  [first paper](../papers/01-weighted-reconstruction/) and the
  [Lean formalization](../formalization/README.md).
* [Rapid](rapid/) moves the decimal shift inside a Chudnovsky factorization.
  The [second paper](../papers/02-sometimes-extraction-is-faster/) studies
  which parts of the final multiplication can be skipped and how much
  arithmetic survives fraction reduction.
* [Gaussian windows](gaussian/) gives a way to discard most of the working
  data before the last digit is certain. The [third paper](../papers/03-gaussian-windows/)
  quantifies the time and space tradeoff.
* [Delta](delta/) is the place to start for a fast native twelve-digit query.
  Its measured implementation reuses Rapid's projection. The
  [fourth paper](../papers/04-chudnovsky-arithmetic/) develops the
  Chudnovsky arithmetic behind this line of work.

## Reading the results

The same short answer can require very different amounts of storage. Rapid
and Delta hold two integers whose bit lengths grow linearly with $N$.
Gaussian windows offers a sublinear-space algorithm for fixed $w$. A
successful certificate means the error interval fits inside one output
cell, assuming the underlying arithmetic is correct.

The guides use commands from the repository root. The C++ sources and
build scripts live there so the archived measurements can still identify
their inputs. For results across implementations, see the
[experiment guide](../experiments/). For limits on what has been proved,
see the [open problems](../open-problems/).
