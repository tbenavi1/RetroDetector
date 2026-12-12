#### A flank of three: `gapless_1` to `gapless_3`

**5 introns of the 173 that `gapless_1` calls lose the call under `gapless_3`,** with 469 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 4 with the top break on 90% or more of the lost molecules; 1 with the top break on 50% to under 90% of the lost molecules; 0 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 4 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `left` | 3 | `I` | 2 | 1 | 1 | 1 | 3 |
| `right` | 1 | `D` | 2 | 3 | 1 | 2 | 1 |
|  |  |  |  | 7 | 1 |  |  |
|  |  |  |  | 9 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: a deletion of 1 on the left, after a run of 2, at 1 intron; an insertion of 3 on the left, after a run of 1, at 1 intron; an insertion of 9 on the left, after a run of 1, at 1 intron; a deletion of 7 on the right, after a run of 1, at 1 intron. **[ran]**

No intron of these has a tie. **[ran]**

**5 examples, as the check prints them** on its lines that begin with `example: gapless_1:gapless_3`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `short/aligned.run013.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `Dmel_CG44666` | `NT_033778.4` | 20,780,707 | 20,780,808 | 314 | 0 | 314 | no | 2 | `left` | `D` | 9 | 1 | 1 | 270 | 5 | 39 | 275 of 314 | 0.8758 | `50_to_90` |
| most molecules lost | `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 75 | 0 | 75 | no | 1 | `left` | `I` | 9 | 1 | 1 | 75 | 0 | 0 | 75 of 75 | 1.0000 | `90_or_more` |
| most molecules lost | `Dmel_CR33940` | `NT_037436.4` | 19,487,250 | 19,487,674 | 34 | 0 | 34 | no | 2 | `right` | `D` | 7 | 1 | 1 | 33 | 0 | 1 | 33 of 34 | 0.9706 | `90_or_more` |
| most molecules lost | `Dmel_CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 27 | 1 | 26 | no | 1 | `left` | `I` | 3 | 1 | 1 | 26 | 0 | 0 | 26 of 26 | 1.0000 | `90_or_more` |
| most molecules lost | `Dmel_CG31072` | `NT_033777.3` | 26,843,917 | 26,846,941 | 20 | 0 | 20 | no | 1 | `left` | `D` | 1 | 2 | 1 | 20 | 0 | 0 | 20 of 20 | 1.0000 | `90_or_more` |

**As context, the 168 introns that keep the call:** 158 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 10, which lose 8,147 molecules together: 5 with the top break on 90% or more of the lost molecules; 3 with the top break on 50% to under 90% of the lost molecules (1 of them tied); 2 with the top break on under 50% of the lost molecules. **[ran]**

The breaks of the 1 tied intron among them are in `short/aligned.run013.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. **[ran]**

**3 introns lose half of their molecules or more and stay called** (`lost` is half of the support under `gapless_1` or more), a line for each: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,340 | 110 | 7,230 | yes | 3 | `left` | `I` | 3 | 1 | 1 | 7,189 | 26 | 15 | 7,215 of 7,230 | 0.9979 | `90_or_more` |
| `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 472 | 23 | 449 | yes | 5 | `left` | `I` | 1 | 2 | 1 | 419 | 3 | 27 | 422 of 449 | 0.9399 | `90_or_more` |
| `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 215 | 10 | 205 | yes | 3 | `left` | `D` | 4 | 1 | 1 | 159 | 1 | 45 | 160 of 205 | 0.7805 | `50_to_90` |
