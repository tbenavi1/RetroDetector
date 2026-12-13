**`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482.** The specification says that it has 7,340 of the 9,477 molecules at an intron that are lost from `gapless_1` to `gapless_5`. The run found 7,340 of 9,477: holds. Its lines of `short/shared.run013.shared_introns.tsv` under the four pairs of rules: **[ran]**

| Pair of rules | Molecules under the first rule | Under the second | Lost | Called under the second | Lost here alone | Lost at another intron too | Of those, at an intron of another gene | Still count at another intron | Of those, at one of the gene | Introns that overlap it | Same set | Component |
|---|---:|---:|---:|---|---:|---:|---:|---:|---:|---:|---|---|
| `as_now` to `gapless_5` | 7,348 | 0 | 7,348 | no | 7,237 | 111 | 111 | 3,954 | 0 | 1 | . | 5 |
| `gapless_1` to `gapless_3` | 7,340 | 110 | 7,230 | yes | 7,174 | 56 | 56 | 3,894 | 0 | 1 | . | 2 |
| `gapless_1` to `gapless_5` | 7,340 | 0 | 7,340 | no | 7,284 | 56 | 56 | 3,950 | 0 | 1 | . | 3 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 7,348 | 0 | 7,348 | no | 7,293 | 55 | 55 | 3,954 | 0 | 1 | . | 2 |

**Every line of `short/shared.run013.shared_pairs.tsv` that it is on** (4 lines, of 17 in the table): **[ran]**

| Pair of rules | First intron | Second intron | Lost molecules of the first | Of the second | In both | In either | Same set | Same gene | Same interval | First called under the second rule | Second |
|---|---|---|---:|---:|---:|---:|---|---|---|---|---|
| `as_now` to `gapless_5` | `Dmel_CR40596` `NW_007931121.1` 19,586 to 22,815 | `Dmel_CR45851` `NW_007931121.1` 36,404 to 37,482 | 262 | 7,348 | 111 | 7,499 | no | no | no | yes | no |
| `gapless_1` to `gapless_3` | `Dmel_CR40596` `NW_007931121.1` 19,586 to 22,815 | `Dmel_CR45851` `NW_007931121.1` 36,404 to 37,482 | 141 | 7,230 | 56 | 7,315 | no | no | no | yes | yes |
| `gapless_1` to `gapless_5` | `Dmel_CR40596` `NW_007931121.1` 19,586 to 22,815 | `Dmel_CR45851` `NW_007931121.1` 36,404 to 37,482 | 145 | 7,340 | 56 | 7,429 | no | no | no | yes | no |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `Dmel_CR40596` `NW_007931121.1` 19,586 to 22,815 | `Dmel_CR45851` `NW_007931121.1` 36,404 to 37,482 | 117 | 7,348 | 55 | 7,410 | no | no | no | yes | no |
