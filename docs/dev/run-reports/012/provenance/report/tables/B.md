The step printed (`provenance/run-logs/B.compare.txt`): **[ran]**

```
as_now: 0 of 673272 rows rejected, 0 of 62217 molecules at an intron lost, 351 of 351 introns still called
aligned_1: 235448 of 673272 rows rejected, 3594 of 62217 molecules at an intron lost, 330 of 351 introns still called
aligned_5: 387306 of 673272 rows rejected, 6972 of 62217 molecules at an intron lost, 317 of 351 introns still called
aligned_10: 496404 of 673272 rows rejected, 20578 of 62217 molecules at an intron lost, 253 of 351 introns still called
not_crossed: 265371 of 673272 rows rejected, 4404 of 62217 molecules at an intron lost, 329 of 351 introns still called
boundary_aligned: 298074 of 673272 rows rejected, 7885 of 62217 molecules at an intron lost, 317 of 351 introns still called
junction_held: 320600 of 673272 rows rejected, 9434 of 62217 molecules at an intron lost, 307 of 351 introns still called
aligned_1_and_not_crossed: 276268 of 673272 rows rejected, 5102 of 62217 molecules at an intron lost, 326 of 351 introns still called
aligned_5_and_not_crossed: 417516 of 673272 rows rejected, 7666 of 62217 molecules at an intron lost, 316 of 351 introns still called
aligned_5_and_boundary_aligned: 430070 of 673272 rows rejected, 10073 of 62217 molecules at an intron lost, 308 of 351 introns still called
aligned_5_and_junction_held: 452490 of 673272 rows rejected, 11584 of 62217 molecules at an intron lost, 299 of 351 introns still called
```

**As it is now** (`as_now`): 673,272 rows, 586,679 of them of a category that counts, 62,217 pairs of a molecule and an intron that count, 351 introns called, of 219 genes. The window is 10 bases and the minimum is 10 molecules. **[ran]**

**Each condition** (`long/aligned.conditions.tsv`). A share of rows is of the 673,272 rows, and of rows that count of the 586,679. A molecule is lost at an intron when it loses its last row that qualifies there: **[ran]**

| Condition | Rows rejected | Share | Of them, rows whose category counts | Share | Molecules lost at an intron (`molecule_introns_lost`) | Share | Introns with such a molecule | Introns that keep their call | Genes that keep their call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 0 | 0.0% | 0 | 0.0% | 0 | 0.0% | 0 | 351 of 351 | 219 of 219 |
| `aligned_1` | 235,448 | 35.0% | 231,873 | 39.5% | 3,594 | 5.8% | 66 | 330 of 351 | 209 of 219 |
| `aligned_5` | 387,306 | 57.5% | 379,426 | 64.7% | 6,972 | 11.2% | 90 | 317 of 351 | 202 of 219 |
| `aligned_10` | 496,404 | 73.7% | 448,347 | 76.4% | 20,578 | 33.1% | 494 | 253 of 351 | 167 of 219 |
| `not_crossed` | 265,371 | 39.4% | 261,240 | 44.5% | 4,404 | 7.1% | 78 | 329 of 351 | 210 of 219 |
| `boundary_aligned` | 298,074 | 44.3% | 287,814 | 49.1% | 7,885 | 12.7% | 190 | 317 of 351 | 206 of 219 |
| `junction_held` | 320,600 | 47.6% | 304,379 | 51.9% | 9,434 | 15.2% | 244 | 307 of 351 | 200 of 219 |
| `aligned_1_and_not_crossed` | 276,268 | 41.0% | 271,897 | 46.3% | 5,102 | 8.2% | 84 | 326 of 351 | 208 of 219 |
| `aligned_5_and_not_crossed` | 417,516 | 62.0% | 409,262 | 69.8% | 7,666 | 12.3% | 96 | 316 of 351 | 202 of 219 |
| `aligned_5_and_boundary_aligned` | 430,070 | 63.9% | 416,413 | 71.0% | 10,073 | 16.2% | 197 | 308 of 351 | 200 of 219 |
| `aligned_5_and_junction_held` | 452,490 | 67.2% | 432,872 | 73.8% | 11,584 | 18.6% | 251 | 299 of 351 | 194 of 219 |

**The junctions that keep their call, for each pair of `majority_in_run_003` and `still_called`** (`long/aligned.by_class.tsv`, column `called`). The first line gives the junctions of each pair, and the others the junctions that are called under each condition: **[ran]**

|  | `conflicting`, `yes` | `intron_deleted`, `yes` | `intron_present`, `no` | `intron_present`, `yes` | `mapped_elsewhere`, `yes` | `none`, `yes` | `not_in_the_table` | `unclear`, `yes` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| junctions | 10 | 45 | 734 | 133 | 574 | 4 | 1,695 | 1 |
| junctions with rows | 10 | 45 | 734 | 133 | 574 | 4 | 1,695 | 1 |
| `as_now` | 10 | 45 | 0 | 133 | 574 | 4 | 0 | 1 |
| `aligned_1` | 10 | 30 | 0 | 107 | 549 | 4 | 0 | 1 |
| `aligned_5` | 10 | 29 | 0 | 93 | 533 | 4 | 0 | 0 |
| `aligned_10` | 10 | 19 | 0 | 55 | 449 | 3 | 0 | 0 |
| `not_crossed` | 10 | 31 | 0 | 107 | 547 | 4 | 0 | 1 |
| `boundary_aligned` | 10 | 22 | 0 | 105 | 534 | 4 | 0 | 1 |
| `junction_held` | 10 | 19 | 0 | 103 | 529 | 4 | 0 | 0 |
| `aligned_1_and_not_crossed` | 10 | 30 | 0 | 107 | 541 | 4 | 0 | 1 |
| `aligned_5_and_not_crossed` | 10 | 29 | 0 | 92 | 533 | 4 | 0 | 0 |
| `aligned_5_and_boundary_aligned` | 10 | 21 | 0 | 90 | 528 | 4 | 0 | 0 |
| `aligned_5_and_junction_held` | 10 | 18 | 0 | 88 | 523 | 4 | 0 | 0 |

The molecules that count at the junctions of each pair, under each condition (column `molecules`): **[ran]**

|  | `conflicting`, `yes` | `intron_deleted`, `yes` | `intron_present`, `no` | `intron_present`, `yes` | `mapped_elsewhere`, `yes` | `none`, `yes` | `not_in_the_table` | `unclear`, `yes` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 457 | 5,505 | 206 | 13,480 | 106,562 | 612 | 883 | 79 |
| `aligned_1` | 450 | 3,717 | 206 | 11,132 | 101,549 | 610 | 803 | 76 |
| `aligned_5` | 450 | 3,642 | 204 | 9,651 | 97,839 | 609 | 792 | 1 |
| `aligned_10` | 437 | 1,457 | 96 | 5,822 | 76,531 | 434 | 362 | 0 |
| `not_crossed` | 450 | 3,785 | 206 | 11,136 | 100,044 | 593 | 813 | 79 |
| `boundary_aligned` | 442 | 1,765 | 188 | 10,640 | 95,814 | 471 | 688 | 76 |
| `junction_held` | 442 | 1,382 | 179 | 10,177 | 94,874 | 470 | 635 | 5 |
| `aligned_1_and_not_crossed` | 450 | 3,709 | 206 | 11,121 | 99,042 | 593 | 799 | 76 |
| `aligned_5_and_not_crossed` | 450 | 3,634 | 204 | 9,626 | 96,699 | 496 | 790 | 1 |
| `aligned_5_and_boundary_aligned` | 442 | 1,690 | 188 | 9,269 | 93,818 | 452 | 683 | 1 |
| `aligned_5_and_junction_held` | 442 | 1,307 | 179 | 8,806 | 92,845 | 452 | 630 | 1 |

**The rows by where run 011 found their two read bases (`pattern`) and by category** (`long/aligned.by_row_class.tsv`), with the rows that `aligned_1`, `boundary_aligned`, and `aligned_5_and_boundary_aligned` leave. This is a table of rows, and rows are not molecules: **[ran]**

| Pattern of run 011 | Category | Rows | Left by `aligned_1` | Share | Left by `boundary_aligned` | Share | Left by `aligned_5_and_boundary_aligned` | Share |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `between_genes+between_genes` | `elsewhere` | 1,298 | 1,156 | 89.1% | 1,105 | 85.1% | 1,105 | 85.1% |
| `no_place` | `not_aligned` | 26,589 | 17,373 | 65.3% | 13,316 | 50.1% | 6,027 | 22.7% |
| `other_contig` | `elsewhere` | 84,433 | 81,111 | 96.1% | 77,324 | 91.6% | 76,561 | 90.7% |
| `other_contig` | `unclear` | 154 | 147 | 95.5% | 137 | 89.0% | 137 | 89.0% |
| `other_exon+other_exon` | `elsewhere` | 20,268 | 19,066 | 94.1% | 18,346 | 90.5% | 17,966 | 88.6% |
| `other_exon+other_exon` | `unclear` | 360 | 360 | 100.0% | 360 | 100.0% | 360 | 100.0% |
| `other_exon+other_nonexon` | `elsewhere` | 11,693 | 11,649 | 99.6% | 10,001 | 85.5% | 9,637 | 82.4% |
| `other_exon+parent_nonexon` | `parent_with_intron` | 2 | 2 | 100.0% | 2 | 100.0% | 2 | 100.0% |
| `other_nonexon+other_nonexon` | `elsewhere` | 991 | 86 | 8.7% | 84 | 8.5% | 84 | 8.5% |
| `parent_exon+between_genes` | `unclear` | 2 | 2 | 100.0% | 1 | 50.0% | 1 | 50.0% |
| `parent_exon+other_exon` | `parent_with_intron` | 1,245 | 1,245 | 100.0% | 1,088 | 87.4% | 1,088 | 87.4% |
| `parent_exon+other_nonexon` | `unclear` | 1 | 1 | 100.0% | 1 | 100.0% | 1 | 100.0% |
| `parent_exon+parent_exon` | `elsewhere` | 374,566 | 177,897 | 47.5% | 143,655 | 38.4% | 33,930 | 9.1% |
| `parent_exon+parent_exon` | `parent_with_intron` | 6,043 | 6,040 | 100.0% | 6,011 | 99.5% | 6,008 | 99.4% |
| `parent_exon+parent_exon` | `parent_without_intron` | 4,137 | 4,137 | 100.0% | 1,415 | 34.2% | 1,415 | 34.2% |
| `parent_exon+parent_exon` | `unclear` | 37,149 | 27,000 | 72.7% | 21,553 | 58.0% | 18,051 | 48.6% |
| `parent_exon+parent_nonexon` | `elsewhere` | 9,449 | 5,460 | 57.8% | 3,346 | 35.4% | 911 | 9.6% |
| `parent_exon+parent_nonexon` | `parent_with_intron` | 77,895 | 75,453 | 96.9% | 68,968 | 88.5% | 65,601 | 84.2% |
| `parent_exon+parent_nonexon` | `parent_without_intron` | 198 | 198 | 100.0% | 194 | 98.0% | 194 | 98.0% |
| `parent_exon+parent_nonexon` | `unclear` | 3,800 | 2,471 | 65.0% | 2,247 | 59.1% | 1,791 | 47.1% |
| `parent_nonexon+between_genes` | `parent_with_intron` | 1 | 1 | 100.0% | 1 | 100.0% | 1 | 100.0% |
| `parent_nonexon+other_nonexon` | `parent_with_intron` | 159 | 159 | 100.0% | 159 | 100.0% | 159 | 100.0% |
| `parent_nonexon+parent_nonexon` | `elsewhere` | 9,091 | 4,807 | 52.9% | 3,909 | 43.0% | 411 | 4.5% |
| `parent_nonexon+parent_nonexon` | `parent_with_intron` | 1,248 | 118 | 9.5% | 104 | 8.3% | 77 | 6.2% |
| `parent_nonexon+parent_nonexon` | `unclear` | 2,500 | 1,885 | 75.4% | 1,871 | 74.8% | 1,684 | 67.4% |

**What the records do at the junction** (`long/aligned.summary.json` and `long/aligned.kinds.tsv`). `boundary` says whether a read base is aligned to both, one, or neither of the two bases that meet at the junction, and `crossed_by` whether one deletion (`D`) or skip (`N`) covers both: **[ran]**

| Rows | Count | Share of 673,272 |
|---|---:|---:|
| `boundary` `both` | 375,198 | 55.7% |
| `boundary` `one` | 32,703 | 4.9% |
| `boundary` `neither` | 265,371 | 39.4% |
| `crossed_by` `D` | 265,371 | 39.4% |
| `crossed_by` `N` | 0 | 0.0% |
| `crossed_by` empty (not crossed) | 407,901 | 60.6% |
| read bases inserted at the junction | 22,526 | 3.3% |
| no aligned base on a side (`smaller_flank` 0) | 235,448 | 35.0% |

The rows by `boundary` and `crossed_by` together (summed from `aligned.kinds.tsv`): **[ran]**

| `boundary` | `crossed_by` | Rows | Share |
|---|---|---:|---:|
| `both` | not crossed | 375,198 | 55.7% |
| `neither` | `D` | 265,371 | 39.4% |
| `one` | not crossed | 32,703 | 4.9% |

The ten kinds with the most rows, of 196 kinds. `smaller_flank` is the smaller of the aligned bases on the two sides, and `inserted_at_junction` the read bases inserted between the two bases: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | Rows | Share |
|---:|---|---|---:|---|---:|---:|
| 0 | `neither` | `D` | 0 | `elsewhere` | 201,410 | 29.9% |
| 10 | `both` | . | 0 | `elsewhere` | 101,655 | 15.1% |
| 4 | `both` | . | 0 | `elsewhere` | 63,823 | 9.5% |
| 3 | `both` | . | 0 | `elsewhere` | 50,086 | 7.4% |
| 10 | `both` | . | 0 | `parent_with_intron` | 33,441 | 5.0% |
| 5 | `neither` | `D` | 0 | `elsewhere` | 23,374 | 3.5% |
| 9 | `both` | . | 0 | `parent_with_intron` | 16,977 | 2.5% |
| 10 | `both` | . | 0 | `unclear` | 16,239 | 2.4% |
| 9 | `both` | . | 0 | `elsewhere` | 12,669 | 1.9% |
| 0 | `neither` | `D` | 0 | `unclear` | 11,144 | 1.7% |
