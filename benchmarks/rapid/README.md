# Rapid measurement series

[Paper II](../../papers/02-sometimes-extraction-is-faster/) · [C++ implementation](../../decimal_extract_rapid.cpp) · [Build](../../build_rapid.ps1)

[Series A](original.json) includes the first six 100-million pairs alongside the earlier candidates. [Series B](replication.json) adds six Rapid pairs at each of seven positions. [The CSV](observations.csv) contains the 48 Rapid comparisons. Use the [table checker](../../papers/02-sometimes-extraction-is-faster/check_table.py) to select the observations in the paper.

The arithmetic checks are separate from the recorded timings. `check_split.py` uses [the supplied cases](cases.json). The other `check_*.py` files exercise the projection, fraction and comparison arguments. [The native boundary example](native_result.txt) was recorded with [this C++ check](check_optimized_root.cpp). It illustrates a one-unit root difference near a rounding boundary.

The historical [replication driver](replicate.ps1) checks exact executable hashes before starting. It is specific to the original environment. The [main guide](../../validation/README.md#rapid-and-modular-extraction) describes builds and settings for new experiments.
