**The fifteen introns of the draw:** 7 of the 15 are called under `gapless_1` and have a line from it, 3 of those also under the nominated condition, and 8 have no line under either rule, since neither calls them. An intron without a line is given as "no line", and not as a zero: **[ran]**

| Line of the draw | Selection | Stratum | Gene | Contig | Intron start | Intron end | Line under `gapless_1` | Line under `aligned_5_and_boundary_aligned` |
|---|---|---|---|---|---:|---:|---|---|
| 732 | `draw` | `cross` | `CG33236` | `NC_004354.4` | 14,061,328 | 14,061,384 | no line | no line |
| 184 | `draw` | `cross` | `CG12819` | `NT_033777.3` | 10,337,160 | 10,337,221 | no line | no line |
| 1345 | `draw` | `cross` | `CG8799` | `NT_033778.4` | 9,391,421 | 9,391,476 | no line | no line |
| 842 | `draw` | `boundary` | `CG40196` | `NT_033778.4` | 1,516,662 | 1,521,331 | no line | no line |
| 848 | `draw` | `boundary` | `CG4021` | `NT_033778.4` | 21,774,519 | 21,774,589 | no line | no line |
| 603 | `draw` | `boundary` | `CG31668` | `NT_033779.5` | 2,205,868 | 2,205,933 | no line | no line |
| 648 | `draw` | `flank` | `CG32506` | `NC_004354.4` | 20,461,597 | 20,461,650 | yes | no line |
| 693 | `draw` | `flank` | `CG32744` | `NC_004354.4` | 6,278,754 | 6,279,135 | yes | no line |
| 159 | `draw` | `flank` | `CG12359` | `NC_004354.4` | 19,203,992 | 19,204,063 | yes | no line |
| 661 | `draw` | `underhalf` | `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | yes | yes |
| 335 | `draw` | `underhalf` | `CG1651` | `NC_004353.4` | 115,203 | 115,257 | yes | yes |
| 148 | `draw` | `underhalf` | `CG12101` | `NC_004354.4` | 11,111,412 | 11,111,474 | yes | yes |
| 669 | `singleton` | `joint` | `CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | yes | no line |
| 480 | `targeted` | `boundary` | `CG2033` | `NC_004354.4` | 13,337,540 | 13,337,602 | no line | no line |
| 533 | `targeted` | `boundary` | `CG3019` | `NC_004354.4` | 1,033,408 | 1,040,986 | no line | no line |

The lines that there are, each pair of rules apart (`long/aligned.lost.tsv`): **[ran]**

| Line of the draw | Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 648 | `gapless_1` to `gapless_3` | 189 | 0 | 189 | no | 2 | `left` | `D` | 3 | 2 | 1 | 188 | 0 | 1 | 188 of 189 | 0.9947 | `90_or_more` |
| 648 | `gapless_1` to `gapless_5` | 189 | 0 | 189 | no | 2 | `left` | `D` | 3 | 2 | 1 | 188 | 0 | 1 | 188 of 189 | 0.9947 | `90_or_more` |
| 693 | `gapless_1` to `gapless_3` | 168 | 0 | 168 | no | 1 | `right` | `D` | 5 | 1 | 1 | 168 | 0 | 0 | 168 of 168 | 1.0000 | `90_or_more` |
| 693 | `gapless_1` to `gapless_5` | 168 | 0 | 168 | no | 2 | `right` | `D` | 5 | 1 | 1 | 158 | 10 | 0 | 168 of 168 | 1.0000 | `90_or_more` |
| 159 | `gapless_1` to `gapless_3` | 12 | 0 | 12 | no | 2 | `left` | `D` | 199 | 1 | 1 | 9 | 0 | 3 | 9 of 12 | 0.7500 | `50_to_90` |
| 159 | `gapless_1` to `gapless_5` | 12 | 0 | 12 | no | 3 | `left` | `D` | 199 | 1 | 2 | 0 | 9 | 3 | 9 of 12 | 0.7500 | `50_to_90` |
| 661 | `gapless_1` to `gapless_3` | 351 | 194 | 157 | yes | 9 | `left` | `D` | 132 | 1 | 1 | 95 | 28 | 34 | 123 of 157 | 0.7834 | `50_to_90` |
| 661 | `gapless_1` to `gapless_5` | 351 | 18 | 333 | yes | 22 | `left` | `D` | 132 | 1 | 1 | 95 | 70 | 168 | 165 of 333 | 0.4955 | `under_50` |
| 661 | `aligned_5_and_boundary_aligned` to `gapless_5` | 265 | 18 | 247 | yes | 22 | `left` | `D` | 1 | 1 | 1 | 17 | 83 | 147 | 100 of 247 | 0.4049 | `under_50` |
| 335 | `gapless_1` to `gapless_3` | 337 | 0 | 337 | no | 6 | `left` | `I` | 4 | 1 | 1 | 181 | 27 | 129 | 208 of 337 | 0.6172 | `50_to_90` |
| 335 | `gapless_1` to `gapless_5` | 337 | 0 | 337 | no | 11 | `right` | `I` | 5 | 3 | 1 | 0 | 215 | 122 | 215 of 337 | 0.6380 | `50_to_90` |
| 335 | `aligned_5_and_boundary_aligned` to `gapless_5` | 224 | 0 | 224 | no | 10 | `right` | `I` | 5 | 3 | 1 | 0 | 215 | 9 | 215 of 224 | 0.9598 | `90_or_more` |
| 148 | `gapless_1` to `gapless_3` | 139 | 0 | 139 | no | 2 | `right` | `D` | 3 | 2 | 1 | 138 | 0 | 1 | 138 of 139 | 0.9928 | `90_or_more` |
| 148 | `gapless_1` to `gapless_5` | 139 | 0 | 139 | no | 3 | `left` | `I` | 3 | 3 | 1 | 0 | 139 | 0 | 139 of 139 | 1.0000 | `90_or_more` |
| 148 | `aligned_5_and_boundary_aligned` to `gapless_5` | 139 | 0 | 139 | no | 3 | `left` | `I` | 3 | 3 | 1 | 0 | 139 | 0 | 139 of 139 | 1.0000 | `90_or_more` |
| 669 | `gapless_1` to `gapless_3` | 157 | 157 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 669 | `gapless_1` to `gapless_5` | 157 | 0 | 157 | no | 13 | `left` | `D` | 21 | 3 | 1 | 30 | 126 | 1 | 156 of 157 | 0.9936 | `90_or_more` |

**The sites of run report 014** (`docs/dev/run-reports/014/long/inspect.sites.tsv`), as run 014 named them `drawn`, `candidate`, and `context`: the lines that there are, each pair of rules apart. **No form is named as the copied one,** and a break names no boundary. The table: **[ran]**

| Line of the draw | Gene | Relation in run 014 | Site start | Site end | Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `gapless_1` to `gapless_3` | 166 | 163 | 3 | yes | 3 | `right` | `D` | 1 | 2 | 3 | 1 | 0 | 2 | 1 of 3 | 0.3333 | `under_50` |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `gapless_1` to `gapless_5` | 166 | 159 | 7 | yes | 4 | `left` | `D` | 1 | 3 | 1 | 4 | 0 | 3 | 4 of 7 | 0.5714 | `50_to_90` |
| 480 | `CG2033` | `context` | 13,336,380 | 13,337,504 | `aligned_5_and_boundary_aligned` to `gapless_5` | 166 | 159 | 7 | yes | 4 | `left` | `D` | 1 | 3 | 1 | 4 | 0 | 3 | 4 of 7 | 0.5714 | `50_to_90` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `gapless_1` to `gapless_3` | 166 | 165 | 1 | yes | 1 | `right` | `I` | 1 | 1 | 1 | 1 | 0 | 0 | 1 of 1 | 1.0000 | `90_or_more` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `gapless_1` to `gapless_5` | 166 | 163 | 3 | yes | 3 | `right` | `I` | 1 | 1 | 3 | 1 | 0 | 2 | 1 of 3 | 0.3333 | `under_50` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,606 | `aligned_5_and_boundary_aligned` to `gapless_5` | 166 | 163 | 3 | yes | 3 | `right` | `I` | 1 | 1 | 3 | 1 | 0 | 2 | 1 of 3 | 0.3333 | `under_50` |
| 480 | `CG2033` | `candidate` | 13,337,540 | 13,337,610 | `aligned_5_and_boundary_aligned` to `gapless_5` | 166 | 0 | 166 | no | 5 | `junction` | `I` | 4 | 0 | 1 | 162 | 3 | 1 | 165 of 166 | 0.9940 | `90_or_more` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `gapless_1` to `gapless_3` | 77 | 77 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `gapless_1` to `gapless_5` | 77 | 77 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |
| 533 | `CG3019` | `candidate` | 1,033,402 | 1,040,981 | `aligned_5_and_boundary_aligned` to `gapless_5` | 77 | 77 | 0 | yes | 0 | `.` | `.` | . | . | 0 | 0 | 0 | 0 | 0 of 0 | . | `no_loss` |

**No line:** the `drawn` site of `CG2033` from 13,337,540 to 13,337,602 under `gapless_1`; the `drawn` site of `CG2033` from 13,337,540 to 13,337,602 under `aligned_5_and_boundary_aligned`; the `candidate` site of `CG2033` from 13,337,540 to 13,337,610 under `gapless_1`; the `drawn` site of `CG3019` from 1,033,408 to 1,040,986 under `gapless_1`; the `drawn` site of `CG3019` from 1,033,408 to 1,040,986 under `aligned_5_and_boundary_aligned`. The rule to start from does not call that site, so it has no line, and no zero is written for it. **[ran]**
