**`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482.** The specification says 7,340 molecules under `gapless_1`, 7,348 under the nominated condition, and none under `gapless_5`, so 7,340 lost from the first and 7,348 from the second. The run found 7,340, 7,348, 0, 7,340, and 7,348: holds. Its lines and all of its breaks: **[ran]**

- `gapless_1` to `gapless_3`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,340 | 110 | 7,230 | yes | 3 | `left` | `I` | 3 | 1 | 1 | 7,189 | 26 | 15 | 7,215 of 7,230 | 0.9979 | `90_or_more` |

Its 3 breaks (`short/aligned.run013.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `I` | 3 | 1 | 7,215 | 99.8% | 7,189 | 10,066 |
| `right` | `I` | 3 | 1 | 40 | 0.6% | 15 | 40 |
| `left` | `I` | 3 | 2 | 1 | 0.0% | 0 | 1 |

- `gapless_1` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,340 | 0 | 7,340 | no | 6 | `left` | `I` | 3 | 1 | 1 | 7,189 | 78 | 73 | 7,267 of 7,340 | 0.9901 | `90_or_more` |

Its 6 breaks (`short/aligned.run013.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `I` | 3 | 1 | 7,267 | 99.0% | 7,189 | 10,118 |
| `left` | `I` | 3 | 3 | 108 | 1.5% | 57 | 110 |
| `right` | `I` | 3 | 1 | 40 | 0.5% | 15 | 40 |
| `left` | `I` | 3 | 2 | 1 | 0.0% | 0 | 1 |
| `left` | `I` | 3 | 4 | 1 | 0.0% | 0 | 1 |
| `left` | `I` | 4 | 3 | 1 | 0.0% | 1 | 2 |

- `aligned_5_and_boundary_aligned` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR45851` | `NW_007931121.1` | 36,404 | 37,482 | 7,348 | 0 | 7,348 | no | 7 | `left` | `I` | 3 | 1 | 1 | 7,178 | 89 | 81 | 7,267 of 7,348 | 0.9890 | `90_or_more` |

Its 7 breaks (`short/aligned.run013.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `left` | `I` | 3 | 1 | 7,267 | 98.9% | 7,178 | 10,118 |
| `left` | `I` | 3 | 3 | 108 | 1.5% | 57 | 110 |
| `right` | `I` | 3 | 1 | 40 | 0.5% | 15 | 40 |
| `junction` | `I` | 3 | 0 | 19 | 0.3% | 8 | 19 |
| `left` | `I` | 3 | 2 | 1 | 0.0% | 0 | 1 |
| `left` | `I` | 3 | 4 | 1 | 0.0% | 0 | 1 |
| `left` | `I` | 4 | 3 | 1 | 0.0% | 1 | 2 |

**`Dmel_CR46483` on `NT_037436.4`, from 24,965,097 to 24,972,537.** The specification says 249 molecules under the nominated condition and none under `gapless_1` or `gapless_5`, so a line from the nominated condition and none from `gapless_1`. The run found 249 under the nominated condition, 0 under `gapless_5`, and no line from `gapless_1`: holds. Its lines and its breaks: **[ran]**

- `gapless_1` to `gapless_3`: **no line.** `gapless_1` does not call this intron. **[ran]**

- `gapless_1` to `gapless_5`: **no line.** `gapless_1` does not call this intron. **[ran]**

- `aligned_5_and_boundary_aligned` to `gapless_5`: **[ran]**

| Gene | Contig | Intron start | Intron end | Molecules under the first rule | Under the second | Lost | Called under the second | Breaks | Top break: side | Ends with | Length | Run | Tied | With the top break alone | With it and another | Without it | With it | Share | Class |
|---|---|---:|---:|---:|---:|---:|---|---:|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `Dmel_CR46483` | `NT_037436.4` | 24,965,097 | 24,972,537 | 249 | 0 | 249 | no | 1 | `junction` | `I` | 1 | 0 | 1 | 249 | 0 | 0 | 249 of 249 | 1.0000 | `90_or_more` |

Its 1 break (`short/aligned.run013.lost_breaks.tsv`). A molecule with two breaks is on two lines, and the lines are not added: **[ran]**

| Side | Ends with | Length | Run | Lost molecules with it | Of the lost | With it and no other | Rows with it |
|---|---|---:|---:|---:|---:|---:|---:|
| `junction` | `I` | 1 | 0 | 249 | 100.0% | 249 | 321 |
