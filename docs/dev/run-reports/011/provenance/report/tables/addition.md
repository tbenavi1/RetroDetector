**The rows of step C by whether their read is a reading of step B** (`addition/rows_and_readings.read_names_at_junctions.tsv` and `addition/rows_and_readings.tsv`). A read name at a junction is one read name with one junction of one transcript: **[ran]**

| Junction | Read | Junctions | Read names at junctions | Rows | Share of all rows | Rows for a read name at a junction | Rows `elsewhere` | of them `parent_exon+parent_exon` | of them `other_contig` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `all_examined` | examined by run 003: a reading of step B | 1,274 | 134,249 | 227,016 | 33.7% | 1.69 | 142,425 | 70,020 | 45,929 |
| `capped` | examined by run 003: a reading of step B | 227 | 45,400 | 168,653 | 25.0% | 3.71 | 131,995 | 96,908 | 25,424 |
| `capped` | not examined | 227 | 22,158 | 273,984 | 40.7% | 12.37 | 236,941 | 207,626 | 12,948 |
| `not_in_the_comparison` | not examined | 1,695 | 3,598 | 3,619 | 0.5% | 1.01 | 428 | 12 | 132 |

**The other rows of each reading** (`addition/readings_and_their_rows.tsv`). `read_by_read.py` writes one row for a reading: the first row, in the order of the table, of the category that it gives the reading. Step B says where that row lies. Here are the readings by the rows of that category that the read name has for the junction: one row, several rows that all have the pattern of the written row, or rows of several patterns. The last column is every row of those read names for their junctions, of any category: **[ran]**

| Kind | Junction | Class in run 003 | Category in run 006 | Readings | One row of the category | Several rows, one pattern | Rows of several patterns | All rows of these readings |
|---|---|---|---|---:|---:|---:|---:|---:|
| `same` | `all_examined` | `intron_present` | `parent_with_intron` | 55,924 | 55,490 | 434 | 0 | 56,369 |
| `same` | `all_examined` | `intron_deleted` | `parent_without_intron` | 1,624 | 1,624 | 0 | 0 | 1,624 |
| `same` | `all_examined` | `mapped_elsewhere` | `elsewhere` | 61,783 | 61,160 | 538 | 85 | 66,254 |
| `same` | `capped` | `intron_present` | `parent_with_intron` | 16,457 | 16,226 | 231 | 0 | 16,756 |
| `same` | `capped` | `intron_deleted` | `parent_without_intron` | 757 | 437 | 320 | 0 | 1,157 |
| `same` | `capped` | `mapped_elsewhere` | `elsewhere` | 26,008 | 21,550 | 3,982 | 476 | 62,361 |
| `opposed` | `all_examined` | `intron_present` | `elsewhere` | 9,773 | 8,086 | 1,079 | 608 | 53,959 |
| `opposed` | `capped` | `intron_present` | `parent_without_intron` | 72 | 44 | 28 | 0 | 108 |
| `opposed` | `capped` | `intron_present` | `elsewhere` | 1,464 | 803 | 322 | 339 | 59,856 |
| `other` | `all_examined` | `intron_present` | `unclear` | 682 | 673 | 3 | 6 | 798 |
| `other` | `all_examined` | `intron_present` | `not_aligned` | 1,064 | 806 | 258 | 0 | 1,337 |
| `other` | `all_examined` | `intron_deleted` | `elsewhere` | 1,009 | 262 | 519 | 228 | 12,627 |
| `other` | `all_examined` | `intron_deleted` | `unclear` | 340 | 340 | 0 | 0 | 340 |
| `other` | `all_examined` | `mapped_elsewhere` | `parent_without_intron` | 11 | 11 | 0 | 0 | 11 |
| `other` | `all_examined` | `mapped_elsewhere` | `unclear` | 376 | 367 | 9 | 0 | 394 |
| `other` | `all_examined` | `mapped_elsewhere` | `not_aligned` | 388 | 240 | 148 | 0 | 537 |
| `other` | `all_examined` | `conflicting` | `parent_with_intron` | 361 | 361 | 0 | 0 | 361 |
| `other` | `all_examined` | `conflicting` | `elsewhere` | 370 | 135 | 123 | 112 | 31,487 |
| `other` | `all_examined` | `conflicting` | `unclear` | 209 | 209 | 0 | 0 | 210 |
| `other` | `all_examined` | `unclear` | `parent_without_intron` | 136 | 136 | 0 | 0 | 136 |
| `other` | `all_examined` | `unclear` | `elsewhere` | 18 | 13 | 2 | 3 | 391 |
| `other` | `all_examined` | `unclear` | `unclear` | 85 | 85 | 0 | 0 | 85 |
| `other` | `all_examined` | `unclear` | `not_aligned` | 94 | 94 | 0 | 0 | 94 |
| `other` | `all_examined` | `no_genome_alignment` | `not_aligned` | 2 | 2 | 0 | 0 | 2 |
| `other` | `capped` | `intron_present` | `unclear` | 7 | 7 | 0 | 0 | 7 |
| `other` | `capped` | `intron_present` | `not_aligned` | 70 | 70 | 0 | 0 | 98 |
| `other` | `capped` | `intron_deleted` | `elsewhere` | 92 | 1 | 46 | 45 | 9,313 |
| `other` | `capped` | `mapped_elsewhere` | `parent_without_intron` | 1 | 1 | 0 | 0 | 1 |
| `other` | `capped` | `mapped_elsewhere` | `unclear` | 18 | 4 | 5 | 9 | 228 |
| `other` | `capped` | `mapped_elsewhere` | `not_aligned` | 180 | 180 | 0 | 0 | 180 |
| `other` | `capped` | `conflicting` | `parent_with_intron` | 1 | 1 | 0 | 0 | 1 |
| `other` | `capped` | `conflicting` | `parent_without_intron` | 44 | 0 | 44 | 0 | 116 |
| `other` | `capped` | `conflicting` | `elsewhere` | 130 | 1 | 38 | 91 | 18,312 |
| `other` | `capped` | `unclear` | `parent_without_intron` | 26 | 26 | 0 | 0 | 26 |
| `other` | `capped` | `unclear` | `unclear` | 1 | 1 | 0 | 0 | 1 |
| `other` | `capped` | `unclear` | `not_aligned` | 72 | 12 | 60 | 0 | 132 |
| All |  |  |  | 179,649 | 169,458 | 8,189 | 2,002 | 395,669 |

The readings of the category `elsewhere`, of all three kinds and both groups of junctions, by the pattern of the written row, with the rows `elsewhere` that those read names have for their junctions: **[ran]**

| Pattern of the written row | Readings | Their rows `elsewhere` | Rows for a reading |
|---|---:|---:|---:|
| `between_genes+between_genes` | 992 | 1,287 | 1.30 |
| `other_contig` | 67,709 | 71,353 | 1.05 |
| `other_exon+other_exon` | 16,180 | 16,471 | 1.02 |
| `other_exon+other_nonexon` | 8,753 | 9,338 | 1.07 |
| `other_nonexon+other_nonexon` | 914 | 914 | 1.00 |
| `parent_exon+parent_exon` | 5,570 | 170,592 | 30.63 |
| `parent_exon+parent_nonexon` | 366 | 3,225 | 8.81 |
| `parent_nonexon+parent_nonexon` | 163 | 1,240 | 7.61 |

The 2,002 readings with rows of several patterns, by the patterns that the rows of the category have (`addition/readings_and_their_rows.patterns.tsv`, summed over its other columns): **[ran]**

| Patterns of the rows of the category | Readings |
|---|---:|
| `parent_exon+parent_exon`, `parent_exon+parent_nonexon` | 1,281 |
| `parent_exon+parent_exon`, `parent_exon+parent_nonexon`, `parent_nonexon+parent_nonexon` | 406 |
| `parent_exon+parent_exon`, `parent_nonexon+parent_nonexon` | 292 |
| `other_exon+other_exon`, `other_exon+other_nonexon` | 23 |
