**The ten rules** (`short/aligned.run013.conditions.tsv`, and for the last column `short/aligned.run013.genes.tsv`). The table has 100,269 rows, 90,619 of them with a category that counts, 54,447 pairs of a molecule and an intron that count now, and 184 introns of 134 genes that are called now. "Left" is a count that the rule leaves, and "lost" is the difference from `as_now` of this same step. A gene loses its last call when it has a called intron now and none under the rule: **[ran]**

| Rule | Rows left | Of them, rows whose category counts | Pairs of a molecule and an intron left | Lost | Introns called | Lost | Genes called | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 100,269 | 90,619 | 54,447 | 0 | 184 | 0 | 134 | 0 |
| `aligned_5_and_boundary_aligned` | 93,249 | 83,764 | 49,856 | 4,591 | 173 | 11 | 131 | 3 |
| `aligned_5_and_junction_held` | 91,647 | 82,466 | 49,001 | 5,446 | 168 | 16 | 128 | 6 |
| `gapless_1` | 92,993 | 83,798 | 50,127 | 4,320 | 173 | 11 | 130 | 4 |
| `gapless_3` | 80,505 | 71,685 | 41,449 | 12,998 | 168 | 16 | 127 | 7 |
| `gapless_4` | 80,088 | 71,320 | 41,137 | 13,310 | 164 | 20 | 125 | 9 |
| `gapless_5` | 79,375 | 70,666 | 40,557 | 13,890 | 162 | 22 | 124 | 10 |
| `gapless_6` | 78,870 | 70,189 | 40,460 | 13,987 | 160 | 24 | 124 | 10 |
| `gapless_8` | 76,208 | 67,998 | 38,565 | 15,882 | 160 | 24 | 124 | 10 |
| `gapless_10` | 75,983 | 67,801 | 38,417 | 16,030 | 158 | 26 | 122 | 12 |
