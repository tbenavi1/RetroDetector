**The breakdown, for a K of 5** (`long/aligned.breakdown.tsv`). A row has one class. A molecule at an intron is `gapless` when one of its rows that count is, `mixed` when its rows that count are of more than one failing class, and `left_out` when none of its rows counts: **[ran]**

| Class | Rows | Rows whose category counts | Pairs of a molecule and an intron |
|---|---:|---:|---:|
| `gapless` | 132,784 | 107,089 | 37,792 |
| `crossed` | 265,371 | 261,240 | 4,404 |
| `one_boundary_base` | 32,703 | 26,574 | 2,956 |
| `no_boundary_base` | 0 | 0 | 0 |
| `inserted_at_boundary` | 22,526 | 16,565 | 1,476 |
| `inadequate_flank` | 131,890 | 128,493 | 811 |
| `gap_beside` | 87,998 | 46,718 | 11,172 |
| `mixed` | 0 | 0 | 3,606 |
| `left_out` | 0 | 0 | 36,367 |
| all | 673,272 | 586,679 | 98,584 |

**Apart: 36,367 pairs of a molecule and an intron are `left_out`.** Such a molecule did not lose support under a rule: it has none now. They are in no count of a rule. **[ran]**

Of the 62,217 pairs that count now, 37,792 are `gapless` (60.7%) and 24,425 are not. Of those 24,425, **the class `gap_beside` holds the most: 11,172 (45.7%)**, which is not more than half of them. The others: `crossed` 4,404 (18.0%), `mixed` 3,606 (14.8%), `one_boundary_base` 2,956 (12.1%), `inserted_at_boundary` 1,476 (6.0%), `inadequate_flank` 811 (3.3%). **[ran]**
