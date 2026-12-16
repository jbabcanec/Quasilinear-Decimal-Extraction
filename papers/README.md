# Four approaches to a decimal window

All four manuscripts ask for the same output. The arithmetic used to get there determines what can be proved and what should be measured.

**For the experiments, start with [II. Sometimes Extraction Is Faster](02-sometimes-extraction-is-faster/).** Read the product argument before the timings. Knowing which digits of the product are relevant is easy. Bounding a carry from the part that was discarded is the step that makes the result certifiable. Rapid and Delta both use this idea. The [archived measurements](../benchmarks/) show how the balance between working memory and speed changes with the implementation.

**For correctness, start with [I. Weighted block reconstruction](01-weighted-reconstruction/).** An exponentially weighted sum of reciprocals arises when a BBP series is shifted by a power of ten. The block construction separates the modular information from the integer correction. This is the family covered by the [Lean development](../formalization/).

**For memory, read [III. Decimal windows of π in sublinear space](03-gaussian-windows/).** Gaussian logarithms allow the algorithm to release rational data before recovering the missing integers. Read the storage argument together with the treatment of decimal boundaries. The experimental cost of using less space is substantial.

**For asymptotics, read [IV. Denominator products and finite Landen transformations](04-chudnovsky-arithmetic/).** This working draft separates a cost model for denominator products from a construction that changes the series computation. Its lower bounds apply under the stated charges. They do not imply a lower bound on y-cruncher.

## Citing and rebuilding

Cite the title and date printed on the manuscript, the section or theorem used, and the [collection version](../CITATION.cff). When reporting a time, cite the named build and the exact JSON record as well. The manuscripts are author drafts distributed here. The version identifies the collection and does not indicate journal publication.

The TeX files are standalone. For each paper run pdfLaTeX at least twice from its own directory, repeating if the cross-reference log requests another pass. Paper II has an additional implementation supplement. Building the manuscripts does not require any π computation.

The [SHA-256 list](SHA256SUMS) covers all five PDFs and their sources. From this directory, verify them with `sha256sum -c SHA256SUMS`.
