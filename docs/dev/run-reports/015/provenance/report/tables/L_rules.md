**The ten rules** (`long/aligned.conditions.tsv`, and for the last column `long/aligned.genes.tsv`). The table has 673,272 rows, 586,679 of them with a category that counts, 62,217 pairs of a molecule and an intron that count now, and 351 introns of 219 genes that are called now. "Left" is a count that the rule leaves, and "lost" is the difference from `as_now` of this same step. A gene loses its last call when it has a called intron now and none under the rule: **[ran]**

| Rule | Rows left | Of them, rows whose category counts | Pairs of a molecule and an intron left | Lost | Introns called | Lost | Genes called | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 673,272 | 586,679 | 62,217 | 0 | 351 | 0 | 219 | 0 |
| `aligned_5_and_boundary_aligned` | 243,202 | 170,266 | 52,144 | 10,073 | 308 | 43 | 200 | 19 |
| `aligned_5_and_junction_held` | 220,782 | 153,807 | 50,633 | 11,584 | 299 | 52 | 194 | 25 |
| `gapless_1` | 352,672 | 282,300 | 52,783 | 9,434 | 307 | 44 | 200 | 19 |
| `gapless_3` | 276,722 | 240,564 | 43,279 | 18,938 | 229 | 122 | 138 | 81 |
| `gapless_4` | 205,214 | 175,737 | 39,855 | 22,362 | 214 | 137 | 129 | 90 |
| `gapless_5` | 132,784 | 107,089 | 37,792 | 24,425 | 207 | 144 | 125 | 94 |
| `gapless_6` | 123,401 | 103,610 | 36,603 | 25,614 | 200 | 151 | 124 | 95 |
| `gapless_8` | 99,493 | 81,520 | 34,476 | 27,741 | 185 | 166 | 116 | 103 |
| `gapless_10` | 94,171 | 77,547 | 32,811 | 29,406 | 177 | 174 | 112 | 107 |
