`provenance/run-logs/D.comparison.txt`, what the `cmp` of the window of 10 gave. `genome/cli.w10.differs.txt` does not exist: **[ran]**

```
genome/cli.w10/cli.w10.genome_support.tsv is /scratch/rranallo-benavidez/retrodetector-work/run009/RetroDetector/docs/dev/run-reports/006/genome/ont_run001.probe50.genome_support.tsv, byte for byte
```

From the seven summaries (`genome/NAME/NAME.genome_evidence.summary.json`). Every one has `probe` 50, `slack` 10, `min_support` 10, and `max_insertions` 10: that is so. **[ran]**

|  | `cli.w10` | `cli.w25` | `cli.w50` | `cli.w100` | `span_only.w25` | `span_only.w50` | `span_only.w100` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Rows of the evidence table | 673,272 | 569,358 | 547,337 | 521,123 | 592,301 | 581,098 | 565,216 |
| Molecules | 60,986 | 24,783 | 20,317 | 17,471 | 29,861 | 27,185 | 24,734 |
| Genome records used | 69,643 | 29,194 | 24,295 | 20,712 | 35,875 | 32,920 | 29,730 |
| Junctions that meet the minimum before the stage | 1,501 | 651 | 552 | 455 | 764 | 705 | 647 |
| **Junctions that meet the minimum after it** | 767 | 621 | 549 | 455 | 711 | 677 | 622 |
| Junctions that no longer meet it | 734 | 30 | 3 | 0 | 53 | 28 | 25 |
| Junctions that meet it on resolved molecules | 739 | 603 | 535 | 442 | 691 | 659 | 604 |
| Genes with such a junction before the stage | 462 | 165 | 134 | 114 | 227 | 207 | 190 |
| **Genes with such a junction after it** | 219 | 148 | 132 | 114 | 199 | 192 | 177 |
| Introns of genes with support before the stage | 1,413 | 384 | 296 | 240 | 581 | 527 | 490 |
| Introns of genes that meet the minimum before the stage | 627 | 276 | 230 | 188 | 347 | 318 | 291 |
| **Introns of genes that meet the minimum after it** | 351 | 258 | 227 | 188 | 317 | 301 | 277 |
| Introns that meet it on resolved molecules | 330 | 244 | 216 | 178 | 301 | 286 | 262 |
| Introns that meet it with no junction that does | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Introns that do not meet it with a junction that does | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| **Genes that meet the minimum by an intron** | 219 | 148 | 132 | 114 | 199 | 192 | 177 |

Where `max_insertions` came from (`max_insertions_from`): `cli.w10`: evidence summary; `cli.w25`: evidence summary; `cli.w50`: evidence summary; `cli.w100`: evidence summary; `span_only.w25`: given; `span_only.w50`: given; `span_only.w100`: given. **[ran]**

The pairs of a molecule and a junction by category (`molecule_junctions_by_category`). A pair of `parent_with_intron` does not count as support: **[ran]**

| Category | `cli.w10` | `cli.w25` | `cli.w50` | `cli.w100` | `span_only.w25` | `span_only.w50` | `span_only.w100` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `elsewhere` | 120,153 | 103,733 | 90,169 | 74,922 | 112,250 | 105,808 | 96,333 |
| `parent_without_intron` | 3,316 | 3,316 | 3,118 | 2,255 | 3,316 | 3,316 | 2,455 |
| `unclear` | 1,835 | 1,190 | 866 | 851 | 1,597 | 1,455 | 1,447 |
| `not_aligned` | 2,480 | 1,578 | 1,304 | 1,244 | 1,686 | 1,415 | 1,359 |
| `parent_with_intron` | 77,621 | 4,441 | 1,154 | 978 | 7,178 | 4,029 | 3,846 |

The rows by category (`rows_by_category`): **[ran]**

| Category | `cli.w10` | `cli.w25` | `cli.w50` | `cli.w100` | `span_only.w25` | `span_only.w50` | `span_only.w100` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `elsewhere` | 511,789 | 485,926 | 468,629 | 445,155 | 503,359 | 496,124 | 482,295 |
| `parent_without_intron` | 4,335 | 4,335 | 4,137 | 3,274 | 4,335 | 4,335 | 3,474 |
| `unclear` | 43,966 | 41,529 | 40,883 | 39,920 | 43,613 | 43,214 | 42,630 |
| `not_aligned` | 26,589 | 25,335 | 24,786 | 24,138 | 25,705 | 25,308 | 24,949 |
| `parent_with_intron` | 86,593 | 12,233 | 8,902 | 8,636 | 15,289 | 12,117 | 11,868 |
