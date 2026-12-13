#### A flank of three: `gapless_1` to `gapless_3`

**78 introns of the 307 that `gapless_1` calls lose the call under `gapless_3`,** with 8,002 molecules lost at them. By the share of the lost molecules that have the top break (`with_top` over `lost`), an intron once: 65 with the top break on 90% or more of the lost molecules; 8 with the top break on 50% to under 90% of the lost molecules; 5 with the top break on under 50% of the lost molecules. **[ran]**

**The top breaks of those 65 introns** (that lose the call, with the top break on 90% or more of the lost molecules, and no tie), an intron once. `left` and `right` are on the transcript, and `junction` is read bases inserted between the two bases that meet at the junction. A length is in reference bases for a deletion or a skip and in read bases for an insertion, and a run is the aligned transcript bases between the junction and the break: **[ran]**

| Side | Introns | Ends with | Introns | Length | Introns | Run | Introns |
|---|---:|---|---:|---:|---:|---:|---:|
| `left` | 47 | `I` | 42 | 1 | 23 | 1 | 26 |
| `right` | 18 | `D` | 23 | 2 | 7 | 2 | 39 |
|  |  |  |  | 3 | 30 |  |  |
|  |  |  |  | 4 | 1 |  |  |
|  |  |  |  | 5 | 3 |  |  |
|  |  |  |  | 6 | 1 |  |  |

The four columns are four tallies of the same introns, and a line of the table is no break. The breaks that are the top break of the most introns: an insertion of 3 on the left, after a run of 2, at 22 introns; an insertion of 1 on the right, after a run of 2, at 5 introns; a deletion of 1 on the left, after a run of 1, at 4 introns; a deletion of 1 on the left, after a run of 2, at 4 introns; an insertion of 1 on the left, after a run of 1, at 4 introns. **[ran]**

**Introns with one and the same line, `gapless_1` to `gapless_3`.** 19 introns that lose the call have a line that is the same as that of another in every column but the gene and the position, in 2 groups. An intron is counted once in every tally of this report. The tables have no name of a molecule, so they do not say whether the introns of a group have the same molecules: **[ran]**

| Introns with one and the same line | Genes | Contig | First intron start | Last intron end | Molecules under the first rule | Lost | Top break | With it | Class |
|---:|---:|---|---:|---:|---:|---:|---|---:|---|
| 14 | 14 | `NC_004354.4` | 22,143,418 | 22,252,014 | 61 | 61 | an insertion of 3 on the left, after a run of 2 | 61 | `90_or_more` |
| 5 | 5 | `NC_004354.4` | 20,182,692 | 20,229,139 | 32 | 30 | an insertion of 2 on the left, after a run of 2 | 14 | `under_50` |

The top break of the most introns, an insertion of 3 on the left, after a run of 2, is the top break of 22 of the 65 introns with 90% or more and no tie. They are introns of 22 genes: 21 on `NC_004354.4`, between 22,143,418 and 22,252,014; 1 on `NT_033779.5`, between 5,635,785 and 5,636,733. **[ran]**

No intron of these has a tie. **[ran]**

**10 examples, as the check prints them** on its lines that begin with `example: gapless_1:gapless_3`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Their lines of `long/aligned.lost.tsv`: **[ran]**

| Chosen as | Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| most molecules lost | `CG4118` | `NT_037436.4` | 16,577,313 | 16,577,382 | 458 | 8 | 450 | no | 2 | `right` | `I` | 1 | 1 | 1 | 448 | 1 | 1 | 449 of 450 | 0.9978 | `90_or_more` |
| most molecules lost | `CG1651` | `NC_004353.4` | 115,203 | 115,257 | 337 | 0 | 337 | no | 6 | `left` | `I` | 4 | 1 | 1 | 181 | 27 | 129 | 208 of 337 | 0.6172 | `50_to_90` |
| most molecules lost | `CG1455` | `NT_033777.3` | 31,043,471 | 31,043,717 | 235 | 2 | 233 | no | 4 | `left` | `D` | 3 | 1 | 1 | 229 | 2 | 2 | 231 of 233 | 0.9914 | `90_or_more` |
| most molecules lost | `CG8331` | `NT_033778.4` | 14,170,723 | 14,172,289 | 229 | 8 | 221 | no | 1 | `right` | `I` | 1 | 2 | 1 | 221 | 0 | 0 | 221 of 221 | 1.0000 | `90_or_more` |
| most molecules lost | `CG13325` | `NT_033778.4` | 13,124,929 | 13,124,986 | 224 | 4 | 220 | no | 2 | `right` | `D` | 1 | 2 | 1 | 217 | 0 | 3 | 217 of 220 | 0.9864 | `90_or_more` |
| lowest share | `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |
| lowest share | `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |
| lowest share | `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |
| lowest share | `CG46275` | `NC_004354.4` | 20,198,132 | 20,198,198 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |
| lowest share | `CG46276` | `NC_004354.4` | 20,205,856 | 20,205,922 | 32 | 2 | 30 | no | 3 | `left` | `I` | 2 | 2 | 1 | 14 | 0 | 16 | 14 of 30 | 0.4667 | `under_50` |

**As context, the 229 introns that keep the call:** 103 lose no molecule and have no share (`no_loss`), and are in no class. Of the other 126, which lose 1,299 molecules together: 68 with the top break on 90% or more of the lost molecules (1 of them tied); 52 with the top break on 50% to under 90% of the lost molecules (15 of them tied); 6 with the top break on under 50% of the lost molecules (5 of them tied). **[ran]**

The breaks of the 21 tied introns among them are in `long/aligned.lost_breaks.tsv`. No top break is tallied by kind for the introns that keep the call, so they are not listed here. **[ran]**

**2 introns lose half of their molecules or more and stay called** (`lost` is half of the support under `gapless_1` or more), a line for each: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `CG11958` | `NT_033777.3` | 29,316,170 | 29,316,236 | 279 | 120 | 159 | yes | 2 | `left` | `D` | 1 | 2 | 1 | 158 | 0 | 1 | 158 of 159 | 0.9937 | `90_or_more` |
| `CG1403` | `NC_004354.4` | 21,359,705 | 21,359,770 | 164 | 12 | 152 | yes | 1 | `left` | `I` | 3 | 2 | 1 | 152 | 0 | 0 | 152 of 152 | 1.0000 | `90_or_more` |
