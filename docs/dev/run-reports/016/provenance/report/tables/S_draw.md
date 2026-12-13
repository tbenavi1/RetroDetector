**The four lines of `introns_of_part_s.tsv`:** 1 of the 4 is called under `gapless_1` and has a line from it, and not under the nominated condition, and 3 have no line under either rule, since neither calls them. An intron without a line is given as "no line", and not as a zero: **[ran]**

| Line of the draw | Selection | Stratum | Gene | Contig | Intron start | Intron end | Line under `gapless_1` | Line under `aligned_5_and_boundary_aligned` |
|---|---|---|---|---|---:|---:|---|---|
| 842 | `draw` | `boundary` | `CG40196` | `NT_033778.4` | 1,516,662 | 1,521,331 | no line | no line |
| 669 | `singleton` | `joint` | `CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | yes | no line |
| 480 | `targeted` | `boundary` | `CG2033` | `NC_004354.4` | 13,337,540 | 13,337,602 | no line | no line |
| 533 | `targeted` | `boundary` | `CG3019` | `NC_004354.4` | 1,033,408 | 1,040,986 | no line | no line |

The lines that there are, each pair of rules apart (`short/aligned.run013.lost.tsv`): **[ran]**

| Line of the draw | Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 669 | `gapless_1` to `gapless_3` | 161 | 160 | 1 | yes | 1 | `left` | `D` | 9 | 2 | 1 | 1 | 0 | 0 | 1 of 1 | 1.0000 | `90_or_more` |
| 669 | `gapless_1` to `gapless_5` | 161 | 0 | 161 | no | 3 | `left` | `D` | 21 | 3 | 1 | 160 | 0 | 1 | 160 of 161 | 0.9938 | `90_or_more` |

**The sites of run report 014** (`docs/dev/run-reports/014/short/inspect.sites.tsv`), as run 014 named them `drawn`, `candidate`, and `context`: the lines that there are, each pair of rules apart. **No form is named as the copied one,** and a break names no boundary. The table: **[ran]**

| Line of the draw | Gene | Relation in run 014 | Site start | Site end | Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `gapless_1` to `gapless_3` | 56 | 56 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `gapless_1` to `gapless_5` | 56 | 56 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `aligned_5_and_boundary_aligned` to `gapless_5` | 56 | 56 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `gapless_1` to `gapless_3` | 59 | 59 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `gapless_1` to `gapless_5` | 59 | 59 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `aligned_5_and_boundary_aligned` to `gapless_5` | 59 | 59 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,610 | `aligned_5_and_boundary_aligned` to `gapless_5` | 38 | 0 | 38 | no | 2 | `junction` | `I` | 4 | 0 | 1 | 37 | 0 | 1 | 37 of 38 | 0.9737 | `90_or_more` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `gapless_1` to `gapless_3` | 46 | 46 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `gapless_1` to `gapless_5` | 46 | 46 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `aligned_5_and_boundary_aligned` to `gapless_5` | 46 | 46 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |

**No line:** the `drawn` site of `CG40196` from 1,516,662 to 1,521,331 under `gapless_1`; the `drawn` site of `CG40196` from 1,516,662 to 1,521,331 under `aligned_5_and_boundary_aligned`; the `drawn` site of `CG2033` from 13,337,540 to 13,337,602 under `gapless_1`; the `drawn` site of `CG2033` from 13,337,540 to 13,337,602 under `aligned_5_and_boundary_aligned`; the `candidate` site of `CG2033` from 13,337,540 to 13,337,610 under `gapless_1`; the `drawn` site of `CG3019` from 1,033,408 to 1,040,986 under `gapless_1`; the `drawn` site of `CG3019` from 1,033,408 to 1,040,986 under `aligned_5_and_boundary_aligned`. The rule to start from does not call that site, so it has no line, and no zero is written for it. **[ran]**
