**What `gapless_5` takes beyond `aligned_5_and_junction_held`** (`short/aligned.run013.introns.tsv` and `short/aligned.run013.genes.tsv`): 6 introns that the second keeps called and the first does not, and 4 genes that have a call under the second and none under the first. In pairs of a molecule and an intron, `aligned_5_and_junction_held` leaves 49,001 and `gapless_5` leaves 40,557, which is 8,444 fewer. In rows that count, 82,466 and 70,666. **[ran]**

Where those 8,444 fewer pairs are: 87 introns of the 1,018 of the table have fewer molecules under `gapless_5` than under `aligned_5_and_junction_held`. The five with the largest difference, called or not: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules that count now | Under `aligned_5_and_junction_held` | Under `gapless_5` | Fewer | Of the 8,444 | Called now | Called under `aligned_5_and_junction_held` | Called under `gapless_5` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,348 | 7,340 | 0 | 7,340 | 86.9% | yes | yes | no |
| `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 919 | 469 | 6 | 463 | 5.5% | yes | yes | no |
| `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 438 | 215 | 9 | 206 | 2.4% | yes | yes | no |
| `Dmel_CR40596` | `NW_007931121.1` | 19,586 | 22,815 | 12,131 | 11,986 | 11,869 | 117 | 1.4% | yes | yes | yes |
| `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 83 | 75 | 0 | 75 | 0.9% | yes | yes | no |

Each such intron, with its molecules under both. An intron is called with ten molecules or more: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules that count now | Under `aligned_5_and_junction_held` | Under `gapless_3` | Under `gapless_4` | Under `gapless_5` | The gene keeps another call under `gapless_5` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dmel_CG1651` | `NC_004353.4` | 115,203 | 115,257 | 83 | 75 | 0 | 0 | 0 | no |
| `Dmel_CG31072` | `NT_033777.3` | 26,843,917 | 26,846,941 | 20 | 20 | 0 | 0 | 0 | yes |
| `Dmel_CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 919 | 469 | 23 | 8 | 6 | no |
| `Dmel_CG32767` | `NC_004354.4` | 5,078,027 | 5,078,120 | 27 | 27 | 1 | 0 | 0 | yes |
| `Dmel_CR32865` | `NT_033777.3` | 12,475,690 | 12,477,264 | 438 | 215 | 10 | 9 | 9 | no |
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,348 | 7,340 | 110 | 1 | 0 | no |
