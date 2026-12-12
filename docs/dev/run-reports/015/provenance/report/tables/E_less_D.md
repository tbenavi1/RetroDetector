**Step E less step D, for each of the ten rules.** The two steps have two baselines: `as_now` of step D is the rows of run 010, and `as_now` of step E is the rows of run 013. **"Left" is a count that the rule leaves, and it is set beside the same count of the other step. "Lost" is a loss from the `as_now` of the same step,** so a difference in what is lost can come from the baseline alone: **[ran]**

| Rule | Rows that count, left: D | E | E less D | Molecules at an intron, left: D | E | E less D | Molecules lost from `as_now` of the step: D | E | E less D | Introns called, left: D | E | E less D | Introns lost: D | E | E less D | Genes called, left: D | E | E less D |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 90,582 | 90,619 | +37 | 54,425 | 54,447 | +22 | 0 | 0 | +0 | 184 | 184 | +0 | 0 | 0 | +0 | 134 | 134 | +0 |
| `aligned_5_and_boundary_aligned` | 83,764 | 83,764 | +0 | 49,856 | 49,856 | +0 | 4,569 | 4,591 | +22 | 173 | 173 | +0 | 11 | 11 | +0 | 131 | 131 | +0 |
| `aligned_5_and_junction_held` | 82,466 | 82,466 | +0 | 49,001 | 49,001 | +0 | 5,424 | 5,446 | +22 | 168 | 168 | +0 | 16 | 16 | +0 | 128 | 128 | +0 |
| `gapless_1` | 83,798 | 83,798 | +0 | 50,127 | 50,127 | +0 | 4,298 | 4,320 | +22 | 173 | 173 | +0 | 11 | 11 | +0 | 130 | 130 | +0 |
| `gapless_3` | 71,685 | 71,685 | +0 | 41,449 | 41,449 | +0 | 12,976 | 12,998 | +22 | 168 | 168 | +0 | 16 | 16 | +0 | 127 | 127 | +0 |
| `gapless_4` | 71,320 | 71,320 | +0 | 41,137 | 41,137 | +0 | 13,288 | 13,310 | +22 | 164 | 164 | +0 | 20 | 20 | +0 | 125 | 125 | +0 |
| `gapless_5` | 70,666 | 70,666 | +0 | 40,557 | 40,557 | +0 | 13,868 | 13,890 | +22 | 162 | 162 | +0 | 22 | 22 | +0 | 124 | 124 | +0 |
| `gapless_6` | 70,189 | 70,189 | +0 | 40,460 | 40,460 | +0 | 13,965 | 13,987 | +22 | 160 | 160 | +0 | 24 | 24 | +0 | 124 | 124 | +0 |
| `gapless_8` | 67,998 | 67,998 | +0 | 38,565 | 38,565 | +0 | 15,860 | 15,882 | +22 | 160 | 160 | +0 | 24 | 24 | +0 | 124 | 124 | +0 |
| `gapless_10` | 67,801 | 67,801 | +0 | 38,417 | 38,417 | +0 | 16,008 | 16,030 | +22 | 158 | 158 | +0 | 26 | 26 | +0 | 122 | 122 | +0 |

In what is left, the two steps differ under `as_now`, and under no other of the ten. In molecules lost, step E less step D is +0 under `as_now`, +22 under `aligned_5_and_boundary_aligned`, +22 under `aligned_5_and_junction_held`, +22 under `gapless_1`, +22 under `gapless_3`, +22 under `gapless_4`, +22 under `gapless_5`, +22 under `gapless_6`, +22 under `gapless_8`, +22 under `gapless_10`. **[ran]**

The two tables of introns have the same 1,018 introns in the same order: yes. Every intron has the same call under each of the ten rules in both steps: yes. 2 introns have another count of molecules under one of the ten rules: **[ran]**

| Gene | Contig | Intron start | Intron end | Rule | Molecules left in step D | In step E |
|---|---|---:|---:|---|---:|---:|
| `Dmel_CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | `as_now` | 1,328 | 1,340 |
| `Dmel_CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | `as_now` | 585 | 595 |
