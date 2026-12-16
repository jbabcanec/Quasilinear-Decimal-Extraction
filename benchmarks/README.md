# Benchmark evidence

**One request means twelve decimal places beginning at a one-based position.** For the Chudnovsky comparisons, y-cruncher computed the decimal prefix through the last requested place. The comparison includes base conversion but excludes digit-file output. The extractor timer includes initialization through certification. Each process started fresh without prepared π data. Windows file caches remained intact.

## Read the records without computing π

From the repository root, Python 3.10 or newer is sufficient. These commands read saved files only.

~~~sh
python -B benchmarks/check_archive.py
python -B papers/02-sometimes-extraction-is-faster/check_table.py
python -B validation/verify_gaussian_bands.py
~~~

The [archive checker](check_archive.py) checks the hashes of distributed source inputs and 137 log files for 52 completed processes. It reads the reported digits and arithmetic times back from the output and checks the 24 comparisons at the three smaller Delta positions. The [table checker](../papers/02-sometimes-extraction-is-faster/check_table.py) reconstructs the numerical rows of Paper II. The Gaussian audit independently checks both single-thread orders.

These checks establish consistency with the archive. They cannot reconstruct a missing process, authenticate independent hardware measurements or verify an unavailable executable. The original drivers also recorded executable, DLL and generated-source hashes so a reader with the identical build can use the stricter local checks.

## Which comparison to use

| Question | Evidence | Interpretation |
|:---|:---|:---|
| Does a narrow product already help in Rapid? | [48 paired observations](rapid/observations.csv) · [first series](rapid/original.json) · [replication](rapid/replication.json) | Rapid was faster than the tested prefix program in each 100-million pair and used more RAM. |
| Can we win on time and RAM together? | [Delta Grid](../validation/delta.md) · [JSON](../validation/delta_grid_2026-12-16.json) · [logs](../validation/delta_grid_2026-12-16_raw/) | Yes, at 10,000,000, 31,622,777 and 100,000,000, four rounds each and two controls per round. |
| What happened at one billion? | [Analysis](../validation/billion.md) · [Wide](../validation/billion_2026-12-16.json) · [Fold](../validation/billion_fold_2026-12-16.json) | Wide won three of four time comparisons and used more RAM. Fold used less RAM and finished between the two controls in its one complete round. |
| How expensive is sublinear space? | [Gaussian windows](../papers/03-gaussian-windows/) · [JSON](../validation/gaussian_final_2026-12-16.json) | Both variants saved resident memory and took substantially longer at one million. |
| How do classical decimal extractors compare? | [Bellard](../validation/weighted_external_2026-10-25.json) · [Gourdon](../validation/weighted_pidec_original_million_2026-10-25.json) | These are single-threaded Weighted Machin tests, with startup included and different output widths. |

**Memory** means peak process working set in MiB. Private commit and free system memory are recorded separately. The Fold file preserves the interruption marker in its second round. Only the reduced-memory control completed in that round. No paired comparison uses it.

**Versioning.** Each run belongs to its recorded executable. Source filenames and driver paths are preserved for historical verification. In [20 earlier JSON reports](path-normalization.json), the original absolute project path was replaced by `.` to keep personal directories out of the release. The two SHA-256 values identify the original and portable reports. The numerical fields did not change.

The [reproduction guide](../validation/) includes the computational workloads. The [literature review](../literature/) explains why binary-position records, precomputed data and timings for individual terms do not resolve this particular question.
