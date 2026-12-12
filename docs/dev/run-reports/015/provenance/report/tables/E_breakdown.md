**The breakdown, for a K of 5** (`short/aligned.run013.breakdown.tsv`). A row has one class. A molecule at an intron is `gapless` when one of its rows that count is, `mixed` when its rows that count are of more than one failing class, and `left_out` when none of its rows counts: **[ran]**

| Class | Rows | Rows whose category counts | Pairs of a molecule and an intron |
|---|---:|---:|---:|
| `gapless` | 79,375 | 70,666 | 40,557 |
| `crossed` | 3,705 | 3,673 | 2,523 |
| `one_boundary_base` | 1,969 | 1,850 | 808 |
| `no_boundary_base` | 0 | 0 | 0 |
| `inserted_at_boundary` | 1,602 | 1,298 | 842 |
| `inadequate_flank` | 1,346 | 1,332 | 1,065 |
| `gap_beside` | 12,272 | 11,800 | 8,273 |
| `mixed` | 0 | 0 | 379 |
| `left_out` | 0 | 0 | 3,847 |
| all | 100,269 | 90,619 | 58,294 |

**Apart: 3,847 pairs of a molecule and an intron are `left_out`.** Such a molecule did not lose support under a rule: it has none now. They are in no count of a rule. **[ran]**

Of the 54,447 pairs that count now, 40,557 are `gapless` (74.5%) and 13,890 are not. Of those 13,890, **the class `gap_beside` holds the most: 8,273 (59.6%)**, which is more than half of them. The others: `crossed` 2,523 (18.2%), `inadequate_flank` 1,065 (7.7%), `inserted_at_boundary` 842 (6.1%), `one_boundary_base` 808 (5.8%), `mixed` 379 (2.7%). **[ran]**
