**Known beforehand, step D.** The numbers that the specification gives, set beside the tables: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| The breakdown has all 100,269 rows | 100,269 rows in `short/aligned.breakdown.tsv`, and 100,269 in the table of conditions | holds |
| `as_now` leaves 184 introns of 134 genes, and 54,425 of 54,425 molecules at an intron | 184 introns of 134 genes, and 54,425 of 54,425 | holds |
| `aligned_5_and_boundary_aligned` leaves 173 introns of 131 genes, and 49,856 of 54,425 molecules at an intron | 173 introns of 131 genes, and 49,856 of 54,425 | holds |
| `aligned_5_and_junction_held` leaves 168 introns of 128 genes, and 49,001 of 54,425 molecules at an intron | 168 introns of 128 genes, and 49,001 of 54,425 | holds |
| `gapless_1` leaves 173 introns of 130 genes, and 50,127 of 54,425 molecules at an intron | 173 introns of 130 genes, and 50,127 of 54,425 | holds |
| The line of `gapless_1` is that of `junction_held` | the same in every column | holds |
| The breakdown by intron has the 4 listed introns and no other, each with the nine classes once, on 36 lines, and the table of gaps by intron has the same introns | 4 introns on 36 lines, and 4 introns in the table of gaps by intron | holds |
