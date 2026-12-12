#### From `junction_held`: `gapless_1` to `gapless_5`

**100 introns of the 307 that `gapless_1` calls lose the call under `gapless_5`,** with 11,162 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 84 with the top break on 90% or more of the lost molecules; 11 with the top break on 50% to under 90% of the lost molecules (1 of them tied); 5 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 84 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `left` | 56 | `I` | 54 | 1 | 30 | 1 | 25 |
| `right` | 28 | `D` | 30 | 2 | 9 | 2 | 37 |
|  |  |  |  | 3 | 34 | 3 | 17 |
|  |  |  |  | 4 | 2 | 4 | 5 |
|  |  |  |  | 5 | 4 |  |  |
|  |  |  |  | 6 | 1 |  |  |
|  |  |  |  | 8 | 1 |  |  |
|  |  |  |  | 21 | 1 |  |  |
|  |  |  |  | 42 | 1 |  |  |
|  |  |  |  | 172 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 3 on the left, after a run of 2, at 21 introns; an insertion of 1 on the right, after a run of 2, at 5 introns; a deletion of 1 on the left, after a run of 1, at 4 introns; a deletion of 1 on the left, after a run of 2, at 4 introns; an insertion of 1 on the left, after a run of 1, at 4 introns. **[ran]**

**Introns with one and the same line, `gapless_1` to `gapless_5`.** 21 introns that lose the call have a line that is the same as that of another in every column but the gene and the position, in 3 groups. An intron is counted once in every tally of this report. The tables have no name of a molecule, so they do not say whether the introns of a group have the same molecules: **[ran]**

| Introns with one and the same line | Genes | Contig | First intron start | Last intron end | Molecules under the first rule | Lost | Top break | With it | Class |
|---:|---:|---|---:|---:|---:|---:|---|---:|---|
| 14 | 14 | `NC_004354.4` | 22,143,418 | 22,252,014 | 61 | 61 | an insertion of 3 on the left, after a run of 2 | 61 | `90_or_more` |
| 5 | 5 | `NC_004354.4` | 20,182,692 | 20,229,139 | 32 | 31 | an insertion of 2 on the left, after a run of 2 | 14 | `under_50` |
| 2 | 2 | `NT_033777.3` | 8,246,401 | 8,246,454 | 57 | 56 | an insertion of 1 on the left, after a run of 3 | 56 | `90_or_more` |

The top break of the most introns, an insertion of 3 on the left, after a run of 2, is the top break of 21 of the 84 introns with 90% or more and no tie. They are introns of 21 genes: 21 on `NC_004354.4`, between 22,143,418 and 22,252,014. **[ran]**

**The 1 tied intron, apart,** with every break that ties (`long/aligned.lost_breaks.tsv`). The share of such an intron is that of each of these breaks, and the line names only the first of them. A molecule with two breaks is on two lines, so the lines of an intron are not added: **[ran]**

| Gene | Contig | Intron start | Intron end | Lost | Class | Tied | Side | Ends with | Length | Run | Lost molecules with it | With it and no other |
|---|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|
| `CG12359` | `NC_004354.4` | 19,203,992 | 19,204,063 | 12 | `50_to_90` | 2 | `left` | `D` | 199 | 1 | 9 | 0 |
| `CG12359` | `NC_004354.4` | 19,203,992 | 19,204,063 | 12 | `50_to_90` | 2 | `right` | `D` | 1 | 4 | 9 | 0 |

**10 examples, as the check prints them** on its lines that begin with `example: gapless_1:gapless_5`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `long/aligned.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `CG32708` | `NC_004354.4` | 9,086,319 | 9,086,396 | 824 | 1 | 823 | no | 17 | `left` | `I` | 4 | 3 | 1 | 551 | 110 | 162 | 661 of 823 | 0.8032 | `50_to_90` |
| most molecules lost | `CG4118` | `NT_037436.4` | 16,577,313 | 16,577,382 | 458 | 7 | 451 | no | 4 | `right` | `I` | 1 | 1 | 1 | 430 | 19 | 2 | 449 of 451 | 0.9956 | `90_or_more` |
| most molecules lost | `CG1651` | `NC_004353.4` | 115,203 | 115,257 | 337 | 0 | 337 | no | 11 | `right` | `I` | 5 | 3 | 1 | 0 | 215 | 122 | 215 of 337 | 0.6380 | `50_to_90` |
| most molecules lost | `CG1455` | `NT_033777.3` | 31,043,471 | 31,043,717 | 235 | 2 | 233 | no | 6 | `right` | `D` | 4 | 3 | 1 | 0 | 232 | 1 | 232 of 233 | 0.9957 | `90_or_more` |
| most molecules lost | `CG2999` | `NC_004353.4` | 906,998 | 907,073 | 222 | 1 | 221 | no | 4 | `right` | `I` | 8 | 4 | 1 | 114 | 0 | 107 | 114 of 221 | 0.5158 | `50_to_90` |
| lowest share | `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG46275` | `NC_004354.4` | 20,198,132 | 20,198,198 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG46276` | `NC_004354.4` | 20,205,856 | 20,205,922 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |

**As context, the 207 introns that keep the call:** 49 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 158, which lose 3,533 molecules together: 68 with the top break on 90% or more of the lost molecules (1 of them tied); 68 with the top break on 50% to under 90% of the lost molecules (19 of them tied); 22 with the top break on under 50% of the lost molecules (11 of them tied). **[ran]**

The breaks of the 31 tied introns among them are in `long/aligned.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. **[ran]**

**7 introns lose half of their molecules or more and stay called** (`lost` is half of the support under `gapless_1` or more), a line for each: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32580` | `NC_004354.4` | 16,030,134 | 16,030,304 | 619 | 93 | 526 | yes | 43 | `left` | `D` | 120 | 3 | 1 | 100 | 411 | 15 | 511 of 526 | 0.9715 | `90_or_more` |
| `CG32580` | `NC_004354.4` | 16,053,435 | 16,053,607 | 586 | 105 | 481 | yes | 34 | `left` | `D` | 112 | 2 | 1 | 0 | 240 | 241 | 240 of 481 | 0.4990 | `under_50` |
| `CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | 518 | 66 | 452 | yes | 26 | `left` | `D` | 12 | 4 | 1 | 131 | 315 | 6 | 446 of 452 | 0.9867 | `90_or_more` |
| `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | 351 | 18 | 333 | yes | 22 | `left` | `D` | 132 | 1 | 1 | 95 | 70 | 168 | 165 of 333 | 0.4955 | `under_50` |
| `CG32580` | `NC_004354.4` | 16,031,425 | 16,031,489 | 288 | 20 | 268 | yes | 27 | `left` | `D` | 1 | 1 | 1 | 1 | 96 | 171 | 97 of 268 | 0.3619 | `under_50` |
| `CG11958` | `NT_033777.3` | 29,316,170 | 29,316,236 | 279 | 120 | 159 | yes | 4 | `left` | `D` | 1 | 2 | 1 | 2 | 156 | 1 | 158 of 159 | 0.9937 | `90_or_more` |
| `CG1403` | `NC_004354.4` | 21,359,705 | 21,359,770 | 164 | 11 | 153 | yes | 2 | `left` | `I` | 3 | 2 | 2 | 1 | 151 | 1 | 152 of 153 | 0.9935 | `90_or_more` |

#### From the nominated condition: `aligned_5_and_boundary_aligned` to `gapless_5`

**101 introns of the 308 that `aligned_5_and_boundary_aligned` calls lose the call under `gapless_5`,** with 11,281 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 86 with the top break on 90% or more of the lost molecules (1 of them tied); 8 with the top break on 50% to under 90% of the lost molecules (1 of them tied); 7 with the top break on under 50% of the lost molecules (2 of them tied). **[ran]**

**The top breaks of those 85 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `junction` | 7 | `I` | 61 | 1 | 33 | 0 | 7 |
| `left` | 53 | `D` | 24 | 2 | 10 | 1 | 23 |
| `right` | 25 |  |  | 3 | 34 | 2 | 36 |
|  |  |  |  | 4 | 2 | 3 | 14 |
|  |  |  |  | 5 | 4 | 4 | 5 |
|  |  |  |  | 6 | 1 |  |  |
|  |  |  |  | 8 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 3 on the left, after a run of 2, at 21 introns; an insertion of 1 on the right, after a run of 2, at 5 introns; a deletion of 1 on the left, after a run of 1, at 4 introns; a deletion of 1 on the left, after a run of 2, at 4 introns; an insertion of 1 between the two bases at the junction, at 3 introns. **[ran]**

**Introns with one and the same line, `aligned_5_and_boundary_aligned` to `gapless_5`.** 21 introns that lose the call have a line that is the same as that of another in every column but the gene and the position, in 3 groups. An intron is counted once in every tally of this report. The tables have no name of a molecule, so they do not say whether the introns of a group have the same molecules: **[ran]**

| Introns with one and the same line | Genes | Contig | First intron start | Last intron end | Molecules under the first rule | Lost | Top break | With it | Class |
|---:|---:|---|---:|---:|---:|---:|---|---:|---|
| 14 | 14 | `NC_004354.4` | 22,143,418 | 22,252,014 | 61 | 61 | an insertion of 3 on the left, after a run of 2 | 61 | `90_or_more` |
| 5 | 5 | `NC_004354.4` | 20,182,692 | 20,229,139 | 32 | 31 | an insertion of 2 on the left, after a run of 2 | 14 | `under_50` |
| 2 | 2 | `NT_033777.3` | 8,246,401 | 8,246,454 | 57 | 56 | an insertion of 1 on the left, after a run of 3 | 56 | `90_or_more` |

The top break of the most introns, an insertion of 3 on the left, after a run of 2, is the top break of 21 of the 85 introns with 90% or more and no tie. They are introns of 21 genes: 21 on `NC_004354.4`, between 22,143,418 and 22,252,014. **[ran]**

**The 4 tied introns, apart,** with every break that ties (`long/aligned.lost_breaks.tsv`). The share of such an intron is that of each of these breaks, and the line names only the first of them. A molecule with two breaks is on two lines, so the lines of an intron are not added: **[ran]**

| Gene | Contig | Intron start | Intron end | Lost | Class | Tied | Side | Ends with | Length | Run | Lost molecules with it | With it and no other |
|---|---|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|
| `CG14213` | `NC_004354.4` | 19,639,394 | 19,639,454 | 199 | `90_or_more` | 2 | `left` | `I` | 1 | 1 | 197 | 0 |
| `CG14213` | `NC_004354.4` | 19,639,394 | 19,639,454 | 199 | `90_or_more` | 2 | `right` | `I` | 8 | 2 | 197 | 0 |
| `CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 10 | `under_50` | 2 | `left` | `D` | 3 | 4 | 4 | 3 |
| `CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 10 | `under_50` | 2 | `left` | `D` | 5 | 4 | 4 | 4 |
| `CG6372` | `NT_037436.4` | 8,618,499 | 8,618,555 | 10 | `50_to_90` | 2 | `junction` | `I` | 2 | 0 | 7 | 0 |
| `CG6372` | `NT_037436.4` | 8,618,499 | 8,618,555 | 10 | `50_to_90` | 2 | `left` | `I` | 2 | 1 | 7 | 0 |
| `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 10 | `under_50` | 3 | `left` | `D` | 2 | 2 | 4 | 0 |
| `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 10 | `under_50` | 3 | `left` | `D` | 2 | 3 | 4 | 4 |
| `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 10 | `under_50` | 3 | `right` | `I` | 5 | 4 | 4 | 0 |

**10 examples, as the check prints them** on its lines that begin with `example: aligned_5_and_boundary_aligned:gapless_5`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `long/aligned.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `CG32708` | `NC_004354.4` | 9,086,319 | 9,086,396 | 824 | 1 | 823 | no | 18 | `left` | `I` | 4 | 3 | 1 | 550 | 111 | 162 | 661 of 823 | 0.8032 | `50_to_90` |
| most molecules lost | `CG4118` | `NT_037436.4` | 16,577,313 | 16,577,382 | 458 | 7 | 451 | no | 4 | `right` | `I` | 1 | 1 | 1 | 430 | 19 | 2 | 449 of 451 | 0.9956 | `90_or_more` |
| most molecules lost | `CG1651` | `NC_004353.4` | 115,203 | 115,257 | 224 | 0 | 224 | no | 10 | `right` | `I` | 5 | 3 | 1 | 0 | 215 | 9 | 215 of 224 | 0.9598 | `90_or_more` |
| most molecules lost | `CG8331` | `NT_033778.4` | 14,170,723 | 14,172,289 | 230 | 8 | 222 | no | 3 | `right` | `I` | 1 | 2 | 1 | 221 | 0 | 1 | 221 of 222 | 0.9955 | `90_or_more` |
| most molecules lost | `CG2999` | `NC_004353.4` | 906,998 | 907,073 | 222 | 1 | 221 | no | 4 | `right` | `I` | 8 | 4 | 1 | 114 | 0 | 107 | 114 of 221 | 0.5158 | `50_to_90` |
| lowest share | `CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 10 | 0 | 10 | no | 4 | `left` | `D` | 3 | 4 | 2 | 3 | 1 | 6 | 4 of 10 | 0.4000 | `under_50` |
| lowest share | `CG9463` | `NT_033779.5` | 8,766,597 | 8,766,659 | 10 | 0 | 10 | no | 5 | `left` | `D` | 2 | 2 | 3 | 0 | 4 | 6 | 4 of 10 | 0.4000 | `under_50` |
| lowest share | `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |
| lowest share | `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 32 | 1 | 31 | no | 4 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 17 | 14 of 31 | 0.4516 | `under_50` |

**As context, the 207 introns that keep the call:** 45 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 162, which lose 2,747 molecules together: 64 with the top break on 90% or more of the lost molecules (2 of them tied); 73 with the top break on 50% to under 90% of the lost molecules (21 of them tied); 25 with the top break on under 50% of the lost molecules (10 of them tied). **[ran]**

The breaks of the 33 tied introns among them are in `long/aligned.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. **[ran]**

**6 introns lose half of their molecules or more and stay called** (`lost` is half of the support under `aligned_5_and_boundary_aligned` or more), a line for each: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG32580` | `NC_004354.4` | 16,030,134 | 16,030,304 | 460 | 93 | 367 | yes | 22 | `left` | `D` | 1 | 3 | 1 | 229 | 22 | 116 | 251 of 367 | 0.6839 | `50_to_90` |
| `CG32580` | `NC_004354.4` | 16,048,677 | 16,049,412 | 265 | 18 | 247 | yes | 22 | `left` | `D` | 1 | 1 | 1 | 17 | 83 | 147 | 100 of 247 | 0.4049 | `under_50` |
| `CG32580` | `NC_004354.4` | 16,031,425 | 16,031,489 | 249 | 20 | 229 | yes | 23 | `left` | `D` | 1 | 1 | 1 | 1 | 96 | 132 | 97 of 229 | 0.4236 | `under_50` |
| `CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | 253 | 66 | 187 | yes | 9 | `right` | `I` | 1 | 1 | 1 | 22 | 58 | 107 | 80 of 187 | 0.4278 | `under_50` |
| `CG11958` | `NT_033777.3` | 29,316,170 | 29,316,236 | 278 | 120 | 158 | yes | 3 | `left` | `D` | 1 | 2 | 1 | 2 | 156 | 0 | 158 of 158 | 1.0000 | `90_or_more` |
| `CG1403` | `NC_004354.4` | 21,359,705 | 21,359,770 | 164 | 11 | 153 | yes | 2 | `left` | `I` | 3 | 2 | 2 | 1 | 151 | 1 | 152 of 153 | 0.9935 | `90_or_more` |
