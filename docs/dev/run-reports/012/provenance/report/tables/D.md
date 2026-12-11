The step printed (`provenance/run-logs/D.compare.txt`): **[ran]**

```
as_now: 0 of 100269 rows rejected, 0 of 54425 molecules at an intron lost, 184 of 184 introns still called
aligned_1: 2072 of 100269 rows rejected, 1495 of 54425 molecules at an intron lost, 183 of 184 introns still called
aligned_5: 4225 of 100269 rows rejected, 3061 of 54425 molecules at an intron lost, 177 of 184 introns still called
aligned_10: 11448 of 100269 rows rejected, 7143 of 54425 molecules at an intron lost, 168 of 184 introns still called
not_crossed: 3705 of 100269 rows rejected, 2502 of 54425 molecules at an intron lost, 182 of 184 introns still called
boundary_aligned: 5674 of 100269 rows rejected, 3443 of 54425 molecules at an intron lost, 178 of 184 introns still called
junction_held: 7276 of 100269 rows rejected, 4298 of 54425 molecules at an intron lost, 173 of 184 introns still called
aligned_1_and_not_crossed: 3987 of 100269 rows rejected, 2674 of 54425 molecules at an intron lost, 182 of 184 introns still called
aligned_5_and_not_crossed: 6060 of 100269 rows rejected, 4305 of 54425 molecules at an intron lost, 176 of 184 introns still called
aligned_5_and_boundary_aligned: 7020 of 100269 rows rejected, 4569 of 54425 molecules at an intron lost, 173 of 184 introns still called
aligned_5_and_junction_held: 8622 of 100269 rows rejected, 5424 of 54425 molecules at an intron lost, 168 of 184 introns still called
```

**As it is now** (`as_now`): 100,269 rows, 90,582 of them of a category that counts, 54,425 pairs of a molecule and an intron that count, 184 introns called, of 134 genes. The window is 10 bases and the minimum is 10 molecules. **[ran]**

**Each condition** (`short/aligned.conditions.tsv`). A share of rows is of the 100,269 rows, and of rows that count of the 90,582. A molecule is lost at an intron when it loses its last row that qualifies there: **[ran]**

| Condition | Rows rejected | Share | Of them, rows whose category counts | Share | Molecules lost at an intron (`molecule_introns_lost`) | Share | Introns with such a molecule | Introns that keep their call | Genes that keep their call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 0 | 0.0% | 0 | 0.0% | 0 | 0.0% | 0 | 184 of 184 | 134 of 134 |
| `aligned_1` | 2,072 | 2.1% | 1,972 | 2.2% | 1,495 | 2.7% | 12 | 183 of 184 | 134 of 134 |
| `aligned_5` | 4,225 | 4.2% | 4,060 | 4.5% | 3,061 | 5.6% | 20 | 177 of 184 | 132 of 134 |
| `aligned_10` | 11,448 | 11.4% | 10,405 | 11.5% | 7,143 | 13.1% | 140 | 168 of 184 | 129 of 134 |
| `not_crossed` | 3,705 | 3.7% | 3,637 | 4.0% | 2,502 | 4.6% | 14 | 182 of 184 | 134 of 134 |
| `boundary_aligned` | 5,674 | 5.7% | 5,486 | 6.1% | 3,443 | 6.3% | 46 | 178 of 184 | 133 of 134 |
| `junction_held` | 7,276 | 7.3% | 6,784 | 7.5% | 4,298 | 7.9% | 59 | 173 of 184 | 130 of 134 |
| `aligned_1_and_not_crossed` | 3,987 | 4.0% | 3,855 | 4.3% | 2,674 | 4.9% | 14 | 182 of 184 | 134 of 134 |
| `aligned_5_and_not_crossed` | 6,060 | 6.0% | 5,863 | 6.5% | 4,305 | 7.9% | 22 | 176 of 184 | 132 of 134 |
| `aligned_5_and_boundary_aligned` | 7,020 | 7.0% | 6,818 | 7.5% | 4,569 | 8.4% | 50 | 173 of 184 | 131 of 134 |
| `aligned_5_and_junction_held` | 8,622 | 8.6% | 8,116 | 9.0% | 5,424 | 10.0% | 63 | 168 of 184 | 128 of 134 |

**What the records do at the junction** (`short/aligned.summary.json` and `short/aligned.kinds.tsv`). `boundary` says whether a read base is aligned to both, one, or neither of the two bases that meet at the junction, and `crossed_by` whether one deletion (`D`) or skip (`N`) covers both: **[ran]**

| Rows | Count | Share of 100,269 |
|---|---:|---:|
| `boundary` `both` | 94,595 | 94.3% |
| `boundary` `one` | 1,969 | 2.0% |
| `boundary` `neither` | 3,705 | 3.7% |
| `crossed_by` `D` | 3,705 | 3.7% |
| `crossed_by` `N` | 0 | 0.0% |
| `crossed_by` empty (not crossed) | 96,564 | 96.3% |
| read bases inserted at the junction | 1,602 | 1.6% |
| no aligned base on a side (`smaller_flank` 0) | 2,072 | 2.1% |

The rows by `boundary` and `crossed_by` together (summed from `aligned.kinds.tsv`): **[ran]**

| `boundary` | `crossed_by` | Rows | Share |
|---|---|---:|---:|
| `both` | not crossed | 94,595 | 94.3% |
| `neither` | `D` | 3,705 | 3.7% |
| `one` | not crossed | 1,969 | 2.0% |

The ten kinds with the most rows, of 89 kinds. `smaller_flank` is the smaller of the aligned bases on the two sides, and `inserted_at_junction` the read bases inserted between the two bases: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | Rows | Share |
|---:|---|---|---:|---|---:|---:|
| 10 | `both` | . | 0 | `elsewhere` | 75,557 | 75.4% |
| 10 | `both` | . | 0 | `parent_with_intron` | 8,340 | 8.3% |
| 10 | `both` | . | 0 | `not_aligned` | 2,730 | 2.7% |
| 9 | `both` | . | 0 | `elsewhere` | 2,169 | 2.2% |
| 0 | `neither` | `D` | 0 | `elsewhere` | 1,676 | 1.7% |
| 5 | `neither` | `D` | 0 | `elsewhere` | 1,461 | 1.5% |
| 10 | `both` | . | 1 | `elsewhere` | 993 | 1.0% |
| 8 | `both` | . | 0 | `elsewhere` | 735 | 0.7% |
| 4 | `both` | . | 0 | `elsewhere` | 617 | 0.6% |
| 4 | `one` | . | 0 | `elsewhere` | 592 | 0.6% |
