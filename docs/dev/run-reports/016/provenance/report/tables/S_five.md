#### From `junction_held`: `gapless_1` to `gapless_5`

**11 introns of the 173 that `gapless_1` calls lose the call under `gapless_5`,** with 9,225 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 8 with the top break on 90% or more of the lost molecules; 2 with the top break on 50% to under 90% of the lost molecules; 1 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 8 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `left` | 7 | `I` | 4 | 1 | 2 | 1 | 4 |
| `right` | 1 | `D` | 4 | 3 | 2 | 2 | 2 |
|  |  |  |  | 7 | 1 | 3 | 1 |
|  |  |  |  | 9 | 1 | 4 | 1 |
|  |  |  |  | 18 | 1 |  |  |
|  |  |  |  | 21 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 3 on the left, after a run of 1, at 2 introns; a deletion of 1 on the left, after a run of 2, at 1 intron; a deletion of 18 on the left, after a run of 4, at 1 intron; a deletion of 21 on the left, after a run of 3, at 1 intron; an insertion of 1 on the left, after a run of 2, at 1 intron. **[ran]**

No intron of these has a tie. **[ran]**

**10 examples, as the check prints them** on its lines that begin with `example: gapless_1:gapless_5`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `short/aligned.run013.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,340 | 0 | 7,340 | no | 6 | `left` | `I` | 3 | 1 | 1 | 7,189 | 78 | 73 | 7,267 of 7,340 | 0.9901 | `90_or_more` |
| most molecules lost | `Dmel_CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | 559 | 6 | 553 | no | 4 | `left` | `D` | 18 | 4 | 1 | 549 | 1 | 3 | 550 of 553 | 0.9946 | `90_or_more` |
| most molecules lost | `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 472 | 6 | 466 | no | 8 | `left` | `I` | 1 | 2 | 1 | 419 | 5 | 42 | 424 of 466 | 0.9099 | `90_or_more` |
| most molecules lost | `Dmel_CG44666` | `NT_033778.4` | 20,780,707 | 20,780,808 | 314 | 0 | 314 | no | 2 | `left` | `D` | 9 | 1 | 1 | 270 | 5 | 39 | 275 of 314 | 0.8758 | `50_to_90` |
| most molecules lost | `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 215 | 9 | 206 | no | 5 | `left` | `D` | 4 | 1 | 1 | 159 | 1 | 46 | 160 of 206 | 0.7767 | `50_to_90` |
| lowest share | `Dmel_CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 34 | 5 | 29 | no | 5 | `left` | `D` | 6 | 4 | 1 | 14 | 0 | 15 | 14 of 29 | 0.4828 | `under_50` |
| lowest share | `Dmel_CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 27 | 0 | 27 | no | 2 | `left` | `I` | 3 | 1 | 1 | 26 | 0 | 1 | 26 of 27 | 0.9630 | `90_or_more` |
| lowest share | `Dmel_CR33940` | `NT_037436.4` | 19,487,250 | 19,487,674 | 34 | 0 | 34 | no | 2 | `right` | `D` | 7 | 1 | 1 | 33 | 0 | 1 | 33 of 34 | 0.9706 | `90_or_more` |
| lowest share | `Dmel_CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | 161 | 0 | 161 | no | 3 | `left` | `D` | 21 | 3 | 1 | 160 | 0 | 1 | 160 of 161 | 0.9938 | `90_or_more` |
| lowest share | `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 75 | 0 | 75 | no | 1 | `left` | `I` | 9 | 1 | 1 | 75 | 0 | 0 | 75 of 75 | 1.0000 | `90_or_more` |

**As context, the 162 introns that keep the call:** 155 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 7, which lose 252 molecules together: 5 with the top break on 90% or more of the lost molecules; 1 with the top break on 50% to under 90% of the lost molecules; 1 with the top break on under 50% of the lost molecules. **[ran]**

No intron loses half of its molecules or more and stays called. **[ran]**

#### From the nominated condition: `aligned_5_and_boundary_aligned` to `gapless_5`

**11 introns of the 173 that `aligned_5_and_boundary_aligned` calls lose the call under `gapless_5`,** with 8,983 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 9 with the top break on 90% or more of the lost molecules; 2 with the top break on 50% to under 90% of the lost molecules; 0 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 9 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `junction` | 5 | `I` | 8 | 1 | 4 | 0 | 5 |
| `left` | 4 | `D` | 1 | 3 | 3 | 1 | 3 |
|  |  |  |  | 4 | 1 | 2 | 1 |
|  |  |  |  | 9 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 1 between the two bases at the junction, at 3 introns; an insertion of 3 on the left, after a run of 1, at 2 introns; an insertion of 3 between the two bases at the junction, at 1 intron; an insertion of 4 between the two bases at the junction, at 1 intron; a deletion of 1 on the left, after a run of 2, at 1 intron. **[ran]**

No intron of these has a tie. **[ran]**

**10 examples, as the check prints them** on its lines that begin with `example: aligned_5_and_boundary_aligned:gapless_5`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `short/aligned.run013.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,348 | 0 | 7,348 | no | 7 | `left` | `I` | 3 | 1 | 1 | 7,178 | 89 | 81 | 7,267 of 7,348 | 0.9890 | `90_or_more` |
| most molecules lost | `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 883 | 6 | 877 | no | 8 | `junction` | `I` | 1 | 0 | 1 | 413 | 140 | 324 | 553 of 877 | 0.6306 | `50_to_90` |
| most molecules lost | `Dmel_CR46483` | `NT_037436.4` | 24,965,097 | 24,972,537 | 249 | 0 | 249 | no | 1 | `junction` | `I` | 1 | 0 | 1 | 249 | 0 | 0 | 249 of 249 | 1.0000 | `90_or_more` |
| most molecules lost | `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 215 | 9 | 206 | no | 5 | `left` | `D` | 4 | 1 | 1 | 159 | 1 | 46 | 160 of 206 | 0.7767 | `50_to_90` |
| most molecules lost | `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 75 | 0 | 75 | no | 1 | `left` | `I` | 9 | 1 | 1 | 75 | 0 | 0 | 75 of 75 | 1.0000 | `90_or_more` |
| lowest share | `Dmel_CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 27 | 0 | 27 | no | 2 | `left` | `I` | 3 | 1 | 1 | 26 | 0 | 1 | 26 of 27 | 0.9630 | `90_or_more` |
| lowest share | `Dmel_CG2033` | `NC_004354.4` | 13,337,540 | 13,337,610 | 38 | 0 | 38 | no | 2 | `junction` | `I` | 4 | 0 | 1 | 37 | 0 | 1 | 37 of 38 | 0.9737 | `90_or_more` |
| lowest share | `Dmel_CG3265` | `NT_033778.4` | 6,754,439 | 6,754,704 | 44 | 0 | 44 | no | 2 | `junction` | `I` | 3 | 0 | 1 | 43 | 0 | 1 | 43 of 44 | 0.9773 | `90_or_more` |
| lowest share | `Dmel_CG33170` | `NT_037436.4` | 22,866,035 | 22,867,115 | 54 | 0 | 54 | no | 2 | `junction` | `I` | 1 | 0 | 1 | 52 | 1 | 1 | 53 of 54 | 0.9815 | `90_or_more` |
| lowest share | `Dmel_CG31072` | `NT_033777.3` | 26,843,917 | 26,846,941 | 20 | 0 | 20 | no | 1 | `left` | `D` | 1 | 2 | 1 | 20 | 0 | 0 | 20 of 20 | 1.0000 | `90_or_more` |

**As context, the 162 introns that keep the call:** 154 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 8, which lose 225 molecules together: 6 with the top break on 90% or more of the lost molecules; 2 with the top break on 50% to under 90% of the lost molecules; 0 with the top break on under 50% of the lost molecules. **[ran]**

No intron loses half of its molecules or more and stays called. **[ran]**
