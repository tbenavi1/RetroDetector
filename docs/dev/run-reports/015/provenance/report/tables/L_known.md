**Known beforehand, part L.** The script of the specification checks these and more, and its lines are above. The numbers that the specification gives, set beside the tables: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| The breakdown has all 673,272 rows | 673,272 rows in `long/aligned.breakdown.tsv`, and 673,272 in the table of conditions | holds |
| `as_now` leaves 351 introns of 219 genes, and 62,217 of 62,217 molecules at an intron | 351 introns of 219 genes, and 62,217 of 62,217 | holds |
| `aligned_5_and_boundary_aligned` leaves 308 introns of 200 genes, and 52,144 of 62,217 molecules at an intron | 308 introns of 200 genes, and 52,144 of 62,217 | holds |
| `aligned_5_and_junction_held` leaves 299 introns of 194 genes, and 50,633 of 62,217 molecules at an intron | 299 introns of 194 genes, and 50,633 of 62,217 | holds |
| `gapless_1` leaves 307 introns of 200 genes, and 52,783 of 62,217 molecules at an intron | 307 introns of 200 genes, and 52,783 of 62,217 | holds |
| The line of `gapless_1` is that of `junction_held` | the same in every column | holds |
| The breakdown by intron has the 15 listed introns and no other, each with the nine classes once, on 135 lines, and the table of gaps by intron has the same introns | 15 introns on 135 lines, and 15 introns in the table of gaps by intron | holds |
