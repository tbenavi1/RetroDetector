#### Rows per setting and assembly (`rows/SETTING.NAME.summary.json`)

| Setting | Assembly | Records | Alignments | Rows | `intron_like` | `no_intron` | `other_gap` | Junctions set aside | Set aside `unknown` | Rows set aside | Not set aside: `intron_like` | Not set aside: `no_intron` | Not set aside: `other_gap` | Junctions with a `no_intron` row | Of them not set aside | Records, alignments, rows, and rows by state as in run 004 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `k11_w3` | `ref` | 122,155 | 122,139 | 166,472 | 161,915 | 2,558 | 1,999 | 664 | 0 | 384 | 161,769 | 2,430 | 1,889 | 1,268 | 1,148 | yes |
| `k11_w3` | `iso1` | 161,276 | 161,259 | 177,167 | 169,538 | 4,294 | 3,335 | 664 | 0 | 383 | 169,391 | 4,167 | 3,226 | 1,285 | 1,165 | yes |
| `k11_w3` | `a4` | 160,612 | 160,598 | 182,649 | 172,609 | 4,388 | 5,652 | 664 | 0 | 392 | 172,464 | 4,257 | 5,536 | 1,351 | 1,226 | yes |
| `k11_w3` | `a4old` | 122,207 | 122,177 | 170,400 | 162,052 | 4,104 | 4,244 | 664 | 0 | 393 | 161,908 | 3,972 | 4,127 | 1,339 | 1,213 | yes |
| `k13_w5` | `ref` | 73,958 | 73,942 | 164,646 | 161,118 | 2,028 | 1,500 | 664 | 0 | 366 | 160,990 | 1,900 | 1,390 | 879 | 759 | yes |
| `k13_w5` | `iso1` | 105,847 | 105,830 | 171,042 | 164,786 | 3,807 | 2,449 | 664 | 0 | 364 | 164,658 | 3,680 | 2,340 | 907 | 787 | yes |
| `k13_w5` | `a4` | 109,000 | 108,986 | 169,625 | 161,679 | 3,939 | 4,007 | 664 | 0 | 376 | 161,552 | 3,807 | 3,890 | 987 | 861 | yes |
| `k13_w5` | `a4old` | 97,331 | 97,301 | 169,010 | 161,647 | 3,542 | 3,821 | 664 | 0 | 376 | 161,520 | 3,410 | 3,704 | 974 | 848 | yes |

#### Rows that are set aside, by state

| Setting | Assembly | Rows set aside | `intron_like` | `no_intron` | `other_gap` |
|---|---|---:|---:|---:|---:|
| `k11_w3` | `ref` | 384 | 146 | 128 | 110 |
| `k11_w3` | `iso1` | 383 | 147 | 127 | 109 |
| `k11_w3` | `a4` | 392 | 145 | 131 | 116 |
| `k11_w3` | `a4old` | 393 | 144 | 132 | 117 |
| `k13_w5` | `ref` | 366 | 128 | 128 | 110 |
| `k13_w5` | `iso1` | 364 | 128 | 127 | 109 |
| `k13_w5` | `a4` | 376 | 127 | 132 | 117 |
| `k13_w5` | `a4old` | 376 | 127 | 132 | 117 |

The last three columns are `rows_by_state` minus `rows_by_state_not_set_aside`. **[ran]**

#### The control at the annotated genes, Release 6 (`summary/SETTING.ref.summary.json`), every junction, set aside or not

| Outcome | `k11_w3`: junctions | `k11_w3`: distinct introns | `k13_w5`: junctions | `k13_w5`: distinct introns |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 59,840 | 154,020 | 59,848 |
| `exact_after_shift` | 95 | 47 | 66 | 40 |
| `intron_elsewhere_in_gene` | 32 | 21 | 32 | 21 |
| `uninformative` | 0 | 0 | 0 | 0 |
| `no_intron_at_gene` | 139 | 66 | 138 | 65 |
| `other_gap_at_gene` | 153 | 85 | 143 | 78 |
| `no_row_at_gene` | 327 | 178 | 344 | 185 |
| `also_without_intron_at_gene` | 13 |  | 6 |  |
| rows at the gene, `intron_like` | 154,469 |  | 154,414 |  |
| rows at the gene, `no_intron` | 213 |  | 216 |  |
| rows at the gene, `other_gap` | 246 |  | 218 |  |

- `k11_w3`: `control_at_annotated_genes` is the same as in the archived `summary/k11_w3.ref.summary.json` of run 004, and `summary/k11_w3.ref.control.tsv` is the same file as the archived one. **[ran]**
- `k13_w5`: `control_at_annotated_genes` is the same as in the archived `summary/k13_w5.ref.summary.json` of run 004, and `summary/k13_w5.ref.control.tsv` is the same file as the archived one. **[ran]**

#### Candidates (`summary/SETTING.NAME.summary.json`), counted with every row as in run 004

| Setting | Assembly | Candidate rows | Junctions | Transcripts | Genes | Stretches | `candidates` as in the archived summary of run 004 |
|---|---|---:|---:|---:|---:|---:|---|
| `k11_w3` | `ref` | 2,345 | 1,129 | 626 | 254 | 885 | yes |
| `k11_w3` | `iso1` | 4,294 | 1,285 | 792 | 329 | 1,693 | yes |
| `k11_w3` | `a4` | 4,388 | 1,351 | 851 | 360 | 1,680 | yes |
| `k11_w3` | `a4old` | 4,104 | 1,339 | 840 | 353 | 1,369 | yes |
| `k13_w5` | `ref` | 1,812 | 748 | 428 | 180 | 727 | yes |
| `k13_w5` | `iso1` | 3,807 | 907 | 584 | 250 | 1,573 | yes |
| `k13_w5` | `a4` | 3,939 | 987 | 649 | 288 | 1,571 | yes |
| `k13_w5` | `a4old` | 3,542 | 974 | 640 | 282 | 1,251 | yes |
