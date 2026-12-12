#### Line 669: `CG32602`, `NC_004354.4`, 14,282,191 to 14,282,248 (`singleton`, `joint`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 162 | 162 | 4 | 4 | 1 | 151 | 6 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 162 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | mixed | mixed | mixed | mixed | mixed | 146 | 90.1% |
| `direct` | none | . | 0 | 0 | 5+ | 4 | 2.5% |
| `other` | before | . | 14 | 0 | 0 | 3 | 1.9% |
| `other` | none | . | 0 | 0 | 3 | 3 | 1.9% |
| `crossed` | both | D | 21 | 0 | 0 | 2 | 1.2% |
| `crossed` | both | D | 6 | 0 | 3 | 2 | 1.2% |
| `possible_shift` | after | . | 1 | 0 | 5+ | 1 | 0.6% |
| `crossed` | both | D | 59 | 0 | 0 | 1 | 0.6% |

The pattern with the most molecules: `crossed` molecules whose rows of that class have more than one pattern (`mixed`). It has 146 of the 162 molecules (90.1%), and it is no one pattern. 146 molecules are `mixed`. **[ran]**

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 12,561 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `other` | none | . | 0 | 0 | 3 | `elsewhere` | 2,667 |
| `crossed` | both | D | 21 | 0 | 0 | `elsewhere` | 2,175 |
| `crossed` | both | D | 6 | 0 | 3 | `elsewhere` | 1,244 |
| `other` | after | . | 18 | 0 | 0 | `elsewhere` | 813 |
| `crossed` | both | D | 56 | 0 | 0 | `elsewhere` | 539 |
| `other` | before | . | 14 | 0 | 0 | `elsewhere` | 510 |
| `other` | none | . | 0 | 0 | 3 | `not_aligned` | 507 |
| `crossed` | both | D | 6 | 0 | 3 | `unclear` | 405 |
| `left_out` | both | D | 6 | 0 | 3 | `parent_with_intron` | 389 |
| `other` | none | . | 0 | 0 | 3 | `unclear` | 307 |
| `crossed` | both | D | 21 | 0 | 0 | `unclear` | 299 |
| `crossed` | both | D | 6 | 0 | 3 | `not_aligned` | 278 |
| `other` | after | . | 18 | 0 | 0 | `unclear` | 269 |
| `crossed` | both | D | 13 | 0 | 0 | `elsewhere` | 221 |
| `crossed` | both | D | 61 | 0 | 0 | `elsewhere` | 190 |
| `crossed` | both | D | 59 | 0 | 0 | `elsewhere` | 187 |
| `left_out` | none | . | 0 | 0 | 3 | `parent_with_intron` | 146 |
| `other` | before | . | 14 | 0 | 0 | `unclear` | 128 |
| `left_out` | after | . | 18 | 0 | 0 | `parent_with_intron` | 116 |
| `crossed` | both | D | 21 | 0 | 0 | `not_aligned` | 93 |
| `crossed` | both | D | 61 | 0 | 0 | `unclear` | 80 |
| `other` | after | . | 18 | 0 | 0 | `not_aligned` | 78 |
| `crossed` | both | D | 99 | 0 | 0 | `elsewhere` | 76 |
| `crossed` | both | D | 22 | 0 | 0 | `elsewhere` | 48 |
| `crossed` | both | D | 6 | 0 | 5+ | `elsewhere` | 44 |
| `other` | after | . | 1 | 0 | 3 | `elsewhere` | 41 |
| `crossed` | both | D | 59 | 0 | 0 | `not_aligned` | 40 |
| `other` | after | . | 4 | 0 | 3 | `elsewhere` | 40 |
| `crossed` | both | D | 138 | 0 | 0 | `elsewhere` | 31 |
| `crossed` | both | D | 13 | 0 | 0 | `not_aligned` | 30 |
| `other` | after | . | 1 | 0 | 1 | `elsewhere` | 28 |
| `crossed` | both | D | 177 | 0 | 0 | `elsewhere` | 24 |
| `crossed` | both | D | 56 | 0 | 0 | `unclear` | 22 |
| `left_out` | both | D | 61 | 0 | 0 | `parent_with_intron` | 22 |
| `crossed` | both | D | 20 | 0 | 0 | `elsewhere` | 21 |
| `crossed` | both | D | 216 | 0 | 0 | `elsewhere` | 20 |
| `crossed` | both | D | 61 | 0 | 0 | `not_aligned` | 20 |
| `crossed` | both | D | 99 | 0 | 0 | `unclear` | 17 |
| `left_out` | both | D | 21 | 0 | 0 | `parent_with_intron` | 17 |
| `crossed` | both | D | 216 | 0 | 0 | `unclear` | 16 |
| `crossed` | both | D | 59 | 0 | 0 | `unclear` | 14 |
| `left_out` | after | . | 1 | 0 | 1 | `parent_with_intron` | 14 |
| `crossed` | both | D | 567 | 0 | 0 | `elsewhere` | 12 |
| `crossed` | both | D | 22 | 0 | 0 | `unclear` | 11 |
| `crossed` | both | D | 567 | 0 | 0 | `not_aligned` | 11 |
| `crossed` | both | D | 489 | 0 | 0 | `elsewhere` | 10 |
| `other` | after | . | 1 | 0 | 1 | `unclear` | 10 |
| `other` | before | . | 216 | 0 | 0 | `elsewhere` | 10 |
| `crossed` | both | D | 56 | 0 | 0 | `not_aligned` | 9 |
| `other` | before | . | 14 | 0 | 0 | `not_aligned` | 9 |
| `other` | none | . | 0 | 0 | 4 | `elsewhere` | 9 |
| `other` | none | . | 0 | 1 | 2 | `elsewhere` | 9 |
| `crossed` | both | D | 1074 | 0 | 0 | `not_aligned` | 8 |
| `other` | before | . | 60 | 0 | 0 | `elsewhere` | 8 |
| `left_out` | both | D | 5 | 0 | 2 | `parent_with_intron` | 8 |
| `crossed` | both | D | 99 | 0 | 0 | `not_aligned` | 7 |
| `other` | after | . | 1 | 0 | 1 | `not_aligned` | 7 |
| `left_out` | before | . | 294 | 0 | 0 | `parent_with_intron` | 7 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 6 |
| `crossed` | both | D | 138 | 0 | 0 | `unclear` | 6 |
| `crossed` | both | D | 255 | 0 | 0 | `unclear` | 6 |
| `crossed` | both | D | 294 | 0 | 0 | `elsewhere` | 6 |
| `crossed` | both | D | 6 | 0 | 5+ | `unclear` | 6 |
| `crossed` | both | D | 722 | 0 | 0 | `elsewhere` | 6 |
| `crossed` | both | D | 332 | 0 | 0 | `elsewhere` | 5 |
| `crossed` | both | D | 489 | 0 | 0 | `not_aligned` | 5 |
| `crossed` | both | D | 6 | 0 | 5+ | `not_aligned` | 5 |
| `other` | after | . | 61 | 0 | 0 | `elsewhere` | 5 |
| `crossed` | both | D | 20 | 0 | 0 | `unclear` | 4 |
| `crossed` | both | D | 606 | 0 | 0 | `elsewhere` | 4 |
| `other` | after | . | 1 | 0 | 3 | `unclear` | 4 |
| `other` | before | . | 2 | 0 | 4 | `elsewhere` | 4 |
| `other` | before | . | 294 | 0 | 0 | `elsewhere` | 4 |
| `left_out` | both | D | 59 | 0 | 0 | `parent_with_intron` | 4 |
| `crossed` | both | D | 10 | 0 | 2 | `elsewhere` | 3 |
| `crossed` | both | D | 1148 | 0 | 0 | `elsewhere` | 3 |
| `crossed` | both | D | 1150 | 0 | 0 | `elsewhere` | 3 |
| `crossed` | both | D | 13 | 0 | 0 | `unclear` | 3 |
| `crossed` | both | D | 20 | 0 | 0 | `not_aligned` | 3 |
| `crossed` | both | D | 255 | 0 | 0 | `elsewhere` | 3 |
| `other` | none | . | 0 | 0 | 2 | `elsewhere` | 3 |
| `other` | none | . | 0 | 1 | 2 | `unclear` | 3 |
| `left_out` | both | D | 99 | 0 | 0 | `parent_with_intron` | 3 |
| `crossed` | both | D | 1228 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 137 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 138 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 177 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 212 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 22 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 372 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 410 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 488 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 490 | 0 | 0 | `unclear` | 2 |
| `crossed` | both | D | 528 | 0 | 0 | `unclear` | 2 |
| `crossed` | both | D | 62 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 645 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 878 | 0 | 0 | `elsewhere` | 2 |
| `other` | before | . | 3 | 0 | 4 | `unclear` | 2 |
| `possible_shift` | after | . | 1 | 0 | 5+ | `elsewhere` | 1 |
| `crossed` | both | D | 1113 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 1149 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 1149 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 1227 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 1230 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 1305 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 135 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 139 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 1500 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 1500 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 1542 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 17 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 176 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 177 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 19 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 215 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 215 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 293 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 3 | 0 | 3 | `elsewhere` | 1 |
| `crossed` | both | D | 3 | 0 | 4 | `elsewhere` | 1 |
| `crossed` | both | D | 332 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 332 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 333 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 373 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 412 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 450 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 53 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 566 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 568 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 57 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 58 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 606 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 607 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 62 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 684 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 7 | 0 | 2 | `unclear` | 1 |
| `crossed` | both | D | 724 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 840 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 879 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 957 | 0 | 0 | `unclear` | 1 |
| `other` | after | . | 1 | 0 | 4 | `unclear` | 1 |
| `other` | after | . | 4 | 0 | 3 | `unclear` | 1 |
| `other` | after | . | 7 | 0 | 3 | `elsewhere` | 1 |
| `other` | before | . | 11 | 0 | 0 | `elsewhere` | 1 |
| `other` | before | . | 2 | 0 | 1 | `elsewhere` | 1 |
| `other` | before | . | 2 | 0 | 4 | `not_aligned` | 1 |
| `other` | before | . | 216 | 0 | 0 | `unclear` | 1 |
| `other` | before | . | 58 | 0 | 0 | `elsewhere` | 1 |
| `other` | before | . | 59 | 0 | 0 | `elsewhere` | 1 |
| `other` | before | . | 60 | 0 | 0 | `not_aligned` | 1 |
| `other` | none | . | 0 | 0 | 4 | `unclear` | 1 |
| `left_out` | before | . | 60 | 0 | 0 | `parent_with_intron` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `gene_contig` | 4 |
| `possible_shift` | `gene_contig` | 1 |
| `crossed` | `conflicting` | 80 |
| `crossed` | `gene_contig` | 71 |
| `other` | `gene_contig` | 4 |
| `other` | `unplaced` | 2 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 162 molecules, 21 have five aligned bases on each side on a row that counts, 157 have both boundary bases on a row that counts, and 17 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` for this intron: the pattern of the row with five aligned bases on each side beside the pattern of the row with both boundary bases, by molecule: **[ran]**

| Flank row: base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Boundary row: base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules |
|---|---|---:|---:|---|---|---|---:|---:|---|---:|
| after | . | 1 | 0 | 5+ | none | . | 0 | 0 | 3 | 1 |
| both | D | 6 | 0 | 5+ | mixed | mixed | mixed | mixed | mixed | 5 |
| both | D | 6 | 0 | 5+ | none | . | 0 | 0 | 3 | 11 |

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 2 `direct`, 1 `possible_shift`, 1 `crossed`, 1 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

**The 5 examples of this intron have 439 rows, each of a transcript record of its own:** `SRR10238607.848034` 117, `SRR10238607.513667` 142, `SRR10238607.792775` 2, `SRR10238607.975682` 43, `SRR10238607.310664` 135. All of them are in `long/inspect.transcript_records.tsv`, one line each, with the whole CIGAR. Here the rows that agree in every column shown are one line, with the number of records, the lowest first base and the highest last base of those records on the transcript, and the lowest first and the highest last read base that they align. Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Mate | Transcript | Junction | Class of the row | Strand | Records | Bases of the transcript, over the records | Read bases aligned, over the records | Read length | `at_the_junction` |
|---|---|---|---:|---|---:|---|---|---:|---|---|---:|---|
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 10 | 1 to 10,181 | 15,599 to 25,985 | 30,124 | `19M21D20M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 10 | 434 to 8,763 | 15,466 to 24,964 | 29,266 | `30M18D1M3D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 43 | 434 to 9,925 | 15,092 to 24,964 | 29,266 | `6M21D33M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 434 to 7,114 | 17,102 to 24,960 | 29,266 | `26M21D13M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 15 | 434 to 7,954 | 174 to 7,726 | 22,829 | `6M21D33M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 8 | 434 to 9,921 | 8,115 to 16,673 | 26,170 | `30M18D1M3D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 3 | 434 to 6,957 | 8,115 to 14,406 | 26,170 | `26M21D13M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 23 | 470 to 9,925 | 15,047 to 24,257 | 29,266 | `19M21D20M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 470 to 6,335 | 17,258 to 23,171 | 29,266 | `32D28M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 12 | 470 to 7,347 | 17,849 to 24,960 | 29,266 | `30M1D1M21D7M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 15 | 470 to 8,868 | 194 to 7,727 | 22,829 | `53D7M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 27 | 470 to 9,925 | 15 to 7,727 | 22,829 | `19M21D20M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 470 to 6,099 | 2,057 to 7,723 | 22,829 | `1D4M55D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `possible_shift` | + | 1 | 470 to 4,867 | 2,289 to 6,964 | 22,829 | `6M1I24M1D5M21D3M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 10 | 470 to 7,735 | 1 to 7,637 | 22,829 | `30M18D1M3D8M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 4 | 470 to 6,099 | 18,925 to 25,725 | 30,124 | `30M18D1M3D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 17 | 470 to 9,453 | 8,236 to 17,180 | 26,170 | `30M1D3M21D5M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 22 | 470 to 9,921 | 8,478 to 18,033 | 26,170 | `6M21D33M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 9 | 476 to 9,926 | 16,379 to 25,211 | 30,124 | `6M21D33M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 2 | 476 to 7,308 | 9,365 to 16,509 | 26,170 | `12M48D` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 23 | 476 to 9,925 | 8,117 to 18,033 | 26,170 | `19M21D20M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 5 | 485 to 6,558 | 1,916 to 7,699 | 22,829 | `6M7D3M14D30M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `left_out` | - | 8 | 507 to 9,046 | 8,564 to 17,373 | 26,170 | `6M21D33M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 7 | 513 to 9,067 | 8,115 to 18,028 | 26,170 | `6M7D3M14D30M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 13 | 546 to 9,531 | 37 to 7,430 | 22,829 | `28M6D3M15D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 18 | 569 to 9,925 | 15,202 to 24,960 | 29,266 | `28M6D3M15D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `left_out` | + | 2 | 746 to 6,284 | 16,521 to 21,838 | 29,266 | `30M18D1M3D8M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 865 to 5,278 | 3,107 to 7,727 | 22,829 | `10M21D29M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 3 | 893 to 7,487 | 17,642 to 24,359 | 29,266 | `6M7D3M14D4M1D25M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `direct` | + | 1 | 1,041 to 6,270 | 20,185 to 25,428 | 30,124 | `2M7D2M10D3M3D22M1I11M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 1,100 to 9,925 | 15,047 to 21,618 | 29,266 | `19M41D` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 2 | 1,195 to 6,396 | 18,834 to 24,189 | 30,124 | `27D33M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 1,247 to 7,854 | 16,182 to 22,216 | 30,124 | `1D4M55D` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 14 | 1,303 to 9,923 | 8,178 to 17,753 | 26,170 | `1D4M55D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 1,335 to 7,311 | 85 to 5,970 | 22,829 | `1D5M7D3M14D30M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `left_out` | + | 10 | 1,348 to 10,181 | 17,044 to 25,220 | 29,266 | `28M6D3M15D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 3 | 1,360 to 7,431 | 18,615 to 24,225 | 29,266 | `6M7D3M14D30M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 5 | 1,412 to 9,921 | 16,074 to 24,673 | 30,124 | `28M6D3M15D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 14 | 1,448 to 9,925 | 8,326 to 17,938 | 26,170 | `28M6D3M15D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 1,607 to 9,925 | 15,047 to 20,912 | 29,266 | `60D` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 1,621 to 5,218 | 10,006 to 13,658 | 26,170 | `5M2D3M4D2M14D30M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `direct` | - | 2 | 1,623 to 9,623 | 9,351 to 17,119 | 26,170 | `2M7D2M10D3M3D25M1D7M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 5 | 1,631 to 9,923 | 16,003 to 23,908 | 29,266 | `1D4M55D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 3 | 1,681 to 10,181 | 1 to 7,983 | 22,829 | `27D33M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `left_out` | + | 2 | 1,761 to 9,873 | 17,359 to 25,093 | 30,124 | `28M6D3M15D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 1 | 1,768 to 9,925 | 14,035 to 18,028 | 26,170 | `60D` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 1,830 to 7,048 | 19,571 to 24,764 | 30,124 | `60D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 1,889 to 4,636 | 3,117 to 5,914 | 22,829 | `6M21D10M1D22M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 2 | 2,087 to 6,591 | 18,855 to 23,251 | 30,124 | `6M7D3M14D30M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 3 | 2,147 to 8,751 | 8,115 to 14,728 | 26,170 | `49D3M1I8M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 2,258 to 5,268 | 110 to 3,085 | 22,829 | `49D3M1I8M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 2,378 to 7,191 | 20,157 to 24,907 | 30,124 | `30D30M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 2,540 to 8,673 | 16,911 to 22,897 | 29,266 | `16M8D3M13D20M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 2,552 to 7,113 | 3,310 to 7,723 | 22,829 | `26M21D13M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 2,664 to 6,768 | 10,800 to 14,836 | 26,170 | `3M9D3M10D1M1D33M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 2,777 to 7,938 | 12,903 to 17,917 | 26,170 | `6M21D25M8D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 6 | 2,786 to 9,857 | 15 to 7,152 | 22,829 | `6M21D30M1D2M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 2,861 to 8,053 | 3,075 to 7,727 | 22,829 | `60D` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 2 | 2,867 to 9,343 | 9,631 to 15,840 | 26,170 | `16M8D3M13D20M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 2 | 2,946 to 9,925 | 10,959 to 17,943 | 26,170 | `6M21D27M1D5M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 4 | 3,002 to 9,925 | 17,157 to 24,247 | 30,124 | `16M8D3M13D20M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,023 to 5,449 | 18,835 to 21,243 | 29,266 | `49D3M1I8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 3,047 to 5,118 | 13,922 to 15,972 | 26,170 | `16M1D13M18D1M3D8M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,115 to 6,234 | 19,552 to 22,604 | 29,266 | `12M48D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,170 to 5,410 | 3,072 to 5,014 | 22,829 | `16M1D2M21D20M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,184 to 6,177 | 18,528 to 21,263 | 29,266 | `32D2M1D25M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 1 | 3,275 to 5,966 | 12,763 to 15,433 | 26,170 | `30M1D1M21D7M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 2 | 3,448 to 7,659 | 3,659 to 7,723 | 22,829 | `26M34D` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 3,510 to 9,921 | 927 to 6,747 | 22,829 | `30D27M1D2M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,543 to 7,542 | 16,939 to 20,367 | 29,266 | `31D29M` |
| `SRR10238607.513667` | `crossed` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,568 to 5,640 | 15,369 to 17,301 | 29,266 | `35D25M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,653 to 7,266 | 140 to 3,476 | 22,829 | `13M1D14M6D3M15D8M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 1 | 3,764 to 5,352 | 15,675 to 17,120 | 26,170 | `31D29M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 5 | 3,811 to 9,925 | 1 to 6,243 | 22,829 | `1D15M8D3M13D20M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,824 to 6,857 | 4,348 to 7,350 | 22,829 | `12M1D15M6D3M15D8M` |
| `SRR10238607.975682` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,935 to 9,278 | 16,339 to 21,573 | 30,124 | `4M3D3M4D2M10D3M3D28M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | + | 1 | 3,941 to 8,069 | 3 to 3,810 | 22,829 | `25M35D` |
| `SRR10238607.792775` | `other` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | - | 2 | 4,105 to 4,574 | 17,797 to 18,205 | 18,205 | `6M21D33M` |
| `SRR10238607.848034` | `possible_shift` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `other` | + | 1 | 4,130 to 8,185 | 1,199 to 5,209 | 22,829 | `6M7D3M11D1M2D30M` |
| `SRR10238607.310664` | `direct` | drawn, 14,282,191 to 14,282,248 | 0 | `lcl|NC_004354.4_mrna_NM_001382061.1_3773` | 2 | `crossed` | - | 1 | 4,182 to 8,705 | 10,152 to 14,836 | 26,170 | `16M1D11M6D3M15D8M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `2M7D2M10D3M3D25M1D7M` (2 rows), `2M7D2M10D3M3D22M1I11M` (1 row); `possible_shift`: `6M1I24M1D5M21D3M` (1 row); `crossed`: `19M21D20M` (83 rows), `28M6D3M15D8M` (50 rows), `1D4M55D` (22 rows), `53D7M` (15 rows), `16M8D3M13D20M` (8 rows), `26M21D13M` (7 rows), `1D15M8D3M13D20M` (5 rows), `49D3M1I8M` (5 rows), `60D` (5 rows), `12M48D` (3 rows), `26M34D` (2 rows), `31D29M` (2 rows), `10M21D29M` (1 row), `12M1D15M6D3M15D8M` (1 row), `13M1D14M6D3M15D8M` (1 row), `16M1D11M6D3M15D8M` (1 row), `16M1D2M21D20M` (1 row), `19M41D` (1 row), `25M35D` (1 row), `32D28M` (1 row), `32D2M1D25M` (1 row), `35D25M` (1 row), `4M3D3M4D2M10D3M3D28M` (1 row); `other`: `6M21D33M` (91 rows), `30M18D1M3D8M` (32 rows), `30M1D3M21D5M` (17 rows), `6M7D3M14D30M` (17 rows), `30M1D1M21D7M` (13 rows), `6M21D30M1D2M` (6 rows), `27D33M` (5 rows), `6M7D3M14D4M1D25M` (3 rows), `6M21D27M1D5M` (2 rows), `16M1D13M18D1M3D8M` (1 row), `1D5M7D3M14D30M` (1 row), `30D27M1D2M` (1 row), `30D30M` (1 row), `3M9D3M10D1M1D33M` (1 row), `5M2D3M4D2M14D30M` (1 row), `6M21D10M1D22M` (1 row), `6M21D25M8D` (1 row), `6M7D3M11D1M2D30M` (1 row); `left_out`: `28M6D3M15D8M` (12 rows), `6M21D33M` (8 rows), `30M18D1M3D8M` (2 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.310664` | 0 | 8906 | `NC_004354.4` | 14,270,066 to 14,295,997 | - | 1 to 26,170 | 26,170 | 60 | primary |
| `SRR10238607.513667` | 0 | 8881 | `NC_004354.4` | 14,263,169 to 14,292,215 | + | 1 to 29,266 | 29,266 | 60 | primary |
| `SRR10238607.792775` | 0 | 9007 | `NC_004354.4` | 14,287,537 to 14,311,722 | - | 1 to 18,201 | 18,205 | 60 | primary |
| `SRR10238607.848034` | 0 | 8975 | `NC_004354.4` | 14,280,116 to 14,303,033 | + | 1 to 22,829 | 22,829 | 60 | primary |
| `SRR10238607.975682` | 0 | 8874 | `NC_004354.4` | 14,262,121 to 14,292,298 | + | 1 to 30,124 | 30,124 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.848034` (`possible_shift`): 1 record on `NC_004354.4` +, read bases 1 to 22,829. **[ran]**
- `SRR10238607.513667` (`crossed`): 1 record on `NC_004354.4` +, read bases 1 to 29,266. **[ran]**
- `SRR10238607.792775` (`other`): 1 record on `NC_004354.4` -, read bases 1 to 18,201. **[ran]**
- `SRR10238607.975682` (`direct`): 1 record on `NC_004354.4` +, read bases 1 to 30,124. **[ran]**
- `SRR10238607.310664` (`direct`): 1 record on `NC_004354.4` -, read bases 1 to 26,170. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 2 direct examples have `12M48D`, `16M1D11M6D3M15D8M`, `16M1D13M18D1M3D8M`, `16M8D3M13D20M`, `19M21D20M`, `1D4M55D`, `26M21D13M`, `27D33M`, `28M6D3M15D8M`, `2M7D2M10D3M3D22M1I11M`, `2M7D2M10D3M3D25M1D7M`, `30D30M`, `30M18D1M3D8M`, `30M1D1M21D7M`, `30M1D3M21D5M`, `31D29M`, `3M9D3M10D1M1D33M`, `49D3M1I8M`, `4M3D3M4D2M10D3M3D28M`, `5M2D3M4D2M14D30M`, `60D`, `6M21D25M8D`, `6M21D27M1D5M`, `6M21D33M`, `6M7D3M14D30M`, and those of the 3 others have `10M21D29M`, `12M1D15M6D3M15D8M`, `12M48D`, `13M1D14M6D3M15D8M`, `16M1D2M21D20M`, `16M8D3M13D20M`, `19M21D20M`, `19M41D`, `1D15M8D3M13D20M`, `1D4M55D`, `1D5M7D3M14D30M`, `25M35D`, `26M21D13M`, `26M34D`, `27D33M`, `28M6D3M15D8M`, `30D27M1D2M`, `30M18D1M3D8M`, `30M1D1M21D7M`, `31D29M`, `32D28M`, `32D2M1D25M`, `35D25M`, `49D3M1I8M`, `53D7M`, `60D`, `6M1I24M1D5M21D3M`, `6M21D10M1D22M`, `6M21D30M1D2M`, `6M21D33M`, `6M7D3M11D1M2D30M`, `6M7D3M14D30M`, `6M7D3M14D4M1D25M` (14 of these are in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: the same sets of values in both groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

**The joint failure, beside what the specification gives.** The specification gives, from run 012, 21 molecules that keep the call under `aligned_5`, 157 under `boundary_aligned`, and 4 direct ones. The summary of this run has 21 with five aligned bases on each side on a row, 157 with both boundary bases on a row, 17 with each on another row and both on none, and 4 direct: the first two numbers holds, and the number of direct ones holds. **[ran]**
