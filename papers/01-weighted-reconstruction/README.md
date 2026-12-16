# I. Weighted block reconstruction for certified decimal extraction of π

Joseph Babčanec · September 2026

[Paper](decimal_extraction_paper.pdf) · [LaTeX source](decimal_extraction_paper.tex) · [Lean theorems](../../formalization/BBP/Main.lean) · [Implementations](../../algorithms/weighted/)

Multiplying the BBP series by a large power of ten leaves a sum of exponentially weighted inverses. A short common denominator makes it possible to reconstruct a block modulo the integers. A separate real series identifies the integer correction. The final decision uses integer inequalities so that a window close to a decimal boundary can be certified.

For fixed output width, the manuscript gives $O(N\log^{5/2}N)$ bit operations with linear stored data plus arithmetic workspace. The [formalization](../../formalization/) proves the value returned by `certifiedExtract` for all inputs. Its cost theorem uses the specified cost model and an irrationality-measure hypothesis. The [proof audit](../../formalization/PROOF_AUDIT.md) describes its scope.

## Code and evidence

- [Weighted BBP prototype](../../decimal_extract_weighted.cpp) and [arithmetic checks](../../validation/). The fixed-guard prototype implements the numerical core.
- [Weighted Machin implementation](../../decimal_extract_weighted_machin.cpp) and [comparison with Gourdon](../../validation/weighted_pidec_original_million_2026-10-25.json). This later implementation applies the reconstruction idea to a different identity.
- [Original source manifest](../../output/arxiv/source_manifest.json) and [revision history](../../output/arxiv/revision_notes.md). The PDF and TeX here preserve the September manuscript.

Neither the Lean result nor the weighted timing comparisons cover the Chudnovsky programs in [Paper II](../02-sometimes-extraction-is-faster/).

## Build this paper

~~~sh
pdflatex -interaction=nonstopmode -halt-on-error decimal_extraction_paper.tex
pdflatex -interaction=nonstopmode -halt-on-error decimal_extraction_paper.tex
~~~
