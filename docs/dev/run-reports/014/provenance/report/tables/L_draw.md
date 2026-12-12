### The stratum `cross`

#### Line 732: `CG33236`, `NC_004354.4`, 14,061,328 to 14,061,384 (`draw`, `cross`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 15 | 15 | 1 | 1 | 6 | 8 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 15 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 84 | 0 | 0 | 8 | 53.3% |
| `possible_shift` | before | . | 3 | 0 | 5+ | 6 | 40.0% |
| `direct` | none | . | 0 | 0 | 5+ | 1 | 6.7% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 84, 0 read bases inserted between the two bases, smaller flank 0. It has 8 of the 15 molecules (53.3%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 30 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 3 | 0 | 5+ | `unclear` | 10 |
| `crossed` | both | D | 84 | 0 | 0 | `not_aligned` | 8 |
| `crossed` | both | D | 84 | 0 | 0 | `unclear` | 7 |
| `possible_shift` | before | . | 3 | 0 | 5+ | `not_aligned` | 2 |
| `crossed` | both | D | 84 | 0 | 0 | `elsewhere` | 2 |
| `direct` | none | . | 0 | 0 | 5+ | `unclear` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 1 |
| `possible_shift` | `another_contig` | 4 |
| `possible_shift` | `conflicting` | 1 |
| `possible_shift` | `unplaced` | 1 |
| `crossed` | `another_contig` | 3 |
| `crossed` | `conflicting` | 3 |
| `crossed` | `unplaced` | 2 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 15 molecules, 7 have five aligned bases on each side on a row that counts, 1 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 1 `direct`, 2 `possible_shift`, 2 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.180085` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2857932 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | + | 324 to 934 | 287 to 805 | 27,247 | 286, 26442 | `26M34D` |
| `SRR10238607.180085` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2857933 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | + | 324 to 934 | 5,367 to 5,885 | 27,247 | 5366, 21362 | `26M34D` |
| `SRR10238607.304146` | `possible_shift` | drawn, 14,061,328 to 14,061,384 | 2858562 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `possible_shift` | - | 324 to 698 | 3,629 to 3,921 | 18,256 | 14335, 3628 | `27M3D6M7D7M1I2M5D3M` |
| `SRR10238607.432729` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2858590 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | - | 324 to 934 | 10,328 to 10,845 | 30,451 | 19606, 10327 | `26M34D` |
| `SRR10238607.432729` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2858591 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | - | 324 to 934 | 23,408 to 23,919 | 30,451 | 6532, 23407 | `26M34D` |
| `SRR10238607.432729` | `crossed` | drawn, 14,061,328 to 14,061,384 | 2858592 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `crossed` | - | 324 to 934 | 4,756 to 5,272 | 30,451 | 25179, 4755 | `26M34D` |
| `SRR10238607.606581` | `possible_shift` | drawn, 14,061,328 to 14,061,384 | 2858759 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `possible_shift` | - | 324 to 934 | 20,273 to 20,792 | 24,759 | 3967, 20272 | `27M3D6M7D7M1I2M5D3M` |
| `SRR10238607.606581` | `possible_shift` | drawn, 14,061,328 to 14,061,384 | 2858760 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `possible_shift` | - | 324 to 934 | 13,085 to 13,604 | 24,759 | 11155, 13084 | `27M3D6M7D7M1I2M5D3M` |
| `SRR10238607.884863` | `direct` | drawn, 14,061,328 to 14,061,384 | 2858912 | 0 | `lcl|NC_004354.4_mrna_NM_206709.3_3714` | 1 | `direct` | - | 324 to 934 | 1,821 to 2,341 | 30,030 | 27689, 1820 | `27M2D7M7D7M1I2M5D3M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `27M2D7M7D7M1I2M5D3M` (1 row); `possible_shift`: `27M3D6M7D7M1I2M5D3M` (3 rows); `crossed`: `26M34D` (5 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.180085` | 0 | 82190 | `NC_024512.1` | 884,450 to 885,676 | - | 25,906 to 27,128 | 27,247 | 0 | secondary |
| `SRR10238607.180085` | 0 | 82198 | `NC_024512.1` | 889,765 to 895,558 | - | 19,337 to 24,251 | 27,247 | 60 | primary |
| `SRR10238607.180085` | 0 | 82199 | `NC_024512.1` | 889,765 to 894,229 | - | 8,368 to 12,740 | 27,247 | 60 | supplementary |
| `SRR10238607.180085` | 0 | 82205 | `NC_024512.1` | 895,123 to 895,558 | - | 7,818 to 8,252 | 27,247 | 60 | supplementary |
| `SRR10238607.180085` | 0 | 82207 | `NC_024512.1` | 896,855 to 897,837 | - | 5,255 to 6,234 | 27,247 | 60 | supplementary |
| `SRR10238607.180085` | 0 | 82211 | `NC_024512.1` | 909,340 to 910,560 | - | 394 to 1,592 | 27,247 | 26 | supplementary |
| `SRR10238607.180085` | 0 | 82212 | `NC_024512.1` | 912,597 to 913,449 | + | 5,339 to 6,047 | 27,247 | 0 | secondary |
| `SRR10238607.180085` | 0 | 82213 | `NC_024512.1` | 919,662 to 921,229 | + | 14,038 to 15,603 | 27,247 | 60 | supplementary |
| `SRR10238607.180085` | 0 | 82214 | `NC_024512.1` | 930,398 to 931,725 | + | 25,548 to 26,846 | 27,247 | 60 | supplementary |
| `SRR10238607.304146` | 0 | 4240 | `NC_004354.4` | 6,171,630 to 6,179,021 | - | 6,653 to 14,051 | 18,256 | 1 | primary |
| `SRR10238607.304146` | 0 | 6166 | `NC_004354.4` | 10,272,831 to 10,276,446 | + | 1 to 3,624 | 18,256 | 1 | supplementary |
| `SRR10238607.304146` | 0 | 33021 | `NT_033778.4` | 2,323,745 to 2,331,133 | - | 6,661 to 14,047 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 33044 | `NT_033778.4` | 2,330,480 to 2,337,872 | - | 6,653 to 14,043 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 58489 | `NT_037436.4` | 22,812,262 to 22,819,647 | + | 6,653 to 14,052 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 59060 | `NT_037436.4` | 23,157,188 to 23,164,591 | - | 6,653 to 14,052 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 59091 | `NT_037436.4` | 23,165,956 to 23,173,359 | - | 6,653 to 14,052 | 18,256 | 0 | secondary |
| `SRR10238607.304146` | 0 | 82407 | `NC_024512.1` | 2,503,957 to 2,506,804 | - | 3,797 to 6,643 | 18,256 | 30 | supplementary |
| `SRR10238607.304146` | 0 | 82411 | `NC_024512.1` | 2,513,815 to 2,517,990 | - | 14,060 to 17,811 | 18,256 | 1 | supplementary |
| `SRR10238607.304146` | 0 | 82603 | `NW_001845812.1` | 375 to 820 | + | 17,812 to 18,256 | 18,256 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 20031 | `NT_033779.5` | 3,202,794 to 3,210,165 | - | 13,745 to 21,139 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 46024 | `NT_033778.4` | 24,727,939 to 24,735,389 | + | 13,745 to 21,139 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 56538 | `NT_037436.4` | 19,117,098 to 19,124,487 | - | 13,745 to 21,139 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 62765 | `NT_033777.3` | 3,432,771 to 3,440,260 | + | 13,745 to 21,139 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 76817 | `NT_033777.3` | 28,173,725 to 28,181,098 | + | 13,745 to 21,140 | 30,451 | 0 | secondary |
| `SRR10238607.432729` | 0 | 82193 | `NC_024512.1` | 889,765 to 894,229 | + | 6,686 to 10,873 | 30,451 | 36 | supplementary |
| `SRR10238607.432729` | 0 | 82194 | `NC_024512.1` | 889,765 to 893,945 | + | 25,284 to 29,383 | 30,451 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 82202 | `NC_024512.1` | 891,223 to 894,229 | + | 21,140 to 23,947 | 30,451 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 82216 | `NC_024512.1` | 1,050,550 to 1,051,930 | + | 12,365 to 13,744 | 30,451 | 21 | supplementary |
| `SRR10238607.432729` | 0 | 82323 | `NC_024512.1` | 1,919,365 to 1,926,759 | - | 13,745 to 21,139 | 30,451 | 1 | primary |
| `SRR10238607.432729` | 0 | 82444 | `NC_024512.1` | 2,639,562 to 2,640,710 | - | 10,984 to 12,128 | 30,451 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 82449 | `NC_024512.1` | 2,652,423 to 2,656,504 | - | 5,409 to 9,410 | 30,451 | 50 | supplementary |
| `SRR10238607.432729` | 0 | 82456 | `NC_024512.1` | 2,659,664 to 2,661,951 | - | 369 to 5,167 | 30,451 | 60 | supplementary |
| `SRR10238607.432729` | 0 | 82461 | `NC_024512.1` | 2,661,209 to 2,661,951 | - | 29,631 to 30,345 | 30,451 | 21 | supplementary |
| `SRR10238607.432729` | 0 | 82608 | `NW_001846591.1` | 1 to 1,176 | - | 11,537 to 12,763 | 30,451 | 13 | supplementary |
| `SRR10238607.432729` | 0 | 82618 | `NW_001847252.1` | 1 to 310 | - | 125 to 434 | 30,451 | 60 | supplementary |
| `SRR10238607.606581` | 0 | 28529 | `NT_033779.5` | 20,159,017 to 20,164,268 | + | 4,150 to 8,562 | 24,759 | 3 | supplementary |
| `SRR10238607.606581` | 0 | 46031 | `NT_033778.4` | 24,727,939 to 24,731,888 | - | 1 to 3,947 | 24,759 | 1 | supplementary |
| `SRR10238607.606581` | 0 | 82408 | `NC_024512.1` | 2,508,943 to 2,509,145 | - | 3,948 to 4,150 | 24,759 | 1 | supplementary |
| `SRR10238607.606581` | 0 | 82416 | `NC_024512.1` | 2,530,957 to 2,543,088 | - | 8,597 to 24,759 | 24,759 | 60 | primary |
| `SRR10238607.884863` | 0 | 82414 | `NC_024512.1` | 2,522,421 to 2,528,451 | - | 23,695 to 29,487 | 30,030 | 0 | secondary |
| `SRR10238607.884863` | 0 | 82415 | `NC_024512.1` | 2,528,821 to 2,543,272 | - | 42 to 22,720 | 30,030 | 59 | primary |
| `SRR10238607.884863` | 0 | 82420 | `NC_024512.1` | 2,542,193 to 2,543,523 | - | 22,361 to 24,263 | 30,030 | 2 | supplementary |
| `SRR10238607.884863` | 0 | 82423 | `NC_024512.1` | 2,564,993 to 2,579,332 | - | 42 to 22,720 | 30,030 | 0 | secondary |
| `SRR10238607.884863` | 0 | 82425 | `NC_024512.1` | 2,567,203 to 2,573,140 | - | 23,708 to 29,487 | 30,030 | 27 | supplementary |
| `SRR10238607.884863` | 0 | 82426 | `NC_024512.1` | 2,567,832 to 2,582,172 | - | 42 to 22,720 | 30,030 | 0 | secondary |
| `SRR10238607.884863` | 0 | 82429 | `NC_024512.1` | 2,572,881 to 2,578,765 | - | 23,760 to 29,487 | 30,030 | 0 | secondary |
| `SRR10238607.884863` | 0 | 82430 | `NC_024512.1` | 2,573,522 to 2,587,881 | - | 42 to 22,720 | 30,030 | 0 | secondary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.606581` (`possible_shift`): 4 records on `NC_024512.1` - and `NT_033778.4` - and `NT_033779.5` +, read bases 4,150 to 8,562, 1 to 3,947, 3,948 to 4,150, 8,597 to 24,759. **[ran]**
- `SRR10238607.180085` (`crossed`): 9 records on `NC_024512.1` + and `NC_024512.1` -, read bases 25,906 to 27,128, 19,337 to 24,251, 8,368 to 12,740, 7,818 to 8,252, 5,255 to 6,234, 394 to 1,592, 5,339 to 6,047, 14,038 to 15,603, 25,548 to 26,846. **[ran]**
- `SRR10238607.884863` (`direct`): 8 records on `NC_024512.1` -, read bases 23,695 to 29,487, 42 to 22,720, 22,361 to 24,263, 42 to 22,720, 23,708 to 29,487, 42 to 22,720, 23,760 to 29,487, 42 to 22,720. **[ran]**
- `SRR10238607.432729` (`crossed`): 16 records on `NC_024512.1` + and `NC_024512.1` - and `NT_033777.3` + and `NT_033778.4` + and `NT_033779.5` - and `NT_037436.4` - and `NW_001846591.1` - and `NW_001847252.1` -, read bases 13,745 to 21,139, 13,745 to 21,139, 13,745 to 21,139, 13,745 to 21,139, 13,745 to 21,140, 6,686 to 10,873, 25,284 to 29,383, 21,140 to 23,947, 12,365 to 13,744, 13,745 to 21,139, 10,984 to 12,128, 5,409 to 9,410, 369 to 5,167, 29,631 to 30,345, 11,537 to 12,763, 125 to 434. **[ran]**
- `SRR10238607.304146` (`possible_shift`): 10 records on `NC_004354.4` + and `NC_004354.4` - and `NC_024512.1` - and `NT_033778.4` - and `NT_037436.4` + and `NT_037436.4` - and `NW_001845812.1` +, read bases 6,653 to 14,051, 1 to 3,624, 6,661 to 14,047, 6,653 to 14,043, 6,653 to 14,052, 6,653 to 14,052, 6,653 to 14,052, 3,797 to 6,643, 14,060 to 17,811, 17,812 to 18,256. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 1 direct example have `27M2D7M7D7M1I2M5D3M`, and those of the 4 others have `26M34D`, `27M3D6M7D7M1I2M5D3M` (none in both); the number of genome records by mate: not the same in the two groups; the contigs of the genome records: not the same in the two groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

#### Line 184: `CG12819`, `NT_033777.3`, 10,337,160 to 10,337,221 (`draw`, `cross`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 155 | 155 | 0 | 0 | 0 | 155 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 155 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 313 | 0 | 0 | 155 | 100.0% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 313, 0 read bases inserted between the two bases, smaller flank 0. It has 155 of the 155 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 316 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 313 | 0 | 0 | `elsewhere` | 316 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `gene_contig` | 155 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 155 molecules, 0 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.829924` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14076857 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | + | 2,385 to 4,775 | 337 to 2,468 | 32,326 | 336, 29858 | `60D` |
| `SRR10238607.593890` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14076989 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | + | 2,748 to 4,439 | 13,400 to 14,840 | 19,855 | 13399, 5015 | `60D` |
| `SRR10238607.923735` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077103 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | - | 3,172 to 4,775 | 25,460 to 26,813 | 26,813 | 0, 25459 | `60D` |
| `SRR10238607.278131` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077106 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | + | 3,191 to 4,775 | 16,286 to 17,617 | 20,604 | 16285, 2987 | `60D` |
| `SRR10238607.758948` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077109 | 0 | `lcl|NT_033777.3_mrna_NM_169338.2_28684` | 3 | `crossed` | + | 3,196 to 4,513 | 13,422 to 14,488 | 23,106 | 13421, 8618 | `60D` |
| `SRR10238607.829924` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077577 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | + | 2,286 to 4,676 | 337 to 2,468 | 32,326 | 336, 29858 | `60D` |
| `SRR10238607.593890` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077709 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | + | 2,649 to 4,340 | 13,400 to 14,840 | 19,855 | 13399, 5015 | `60D` |
| `SRR10238607.923735` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077823 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | - | 3,073 to 4,676 | 25,460 to 26,813 | 26,813 | 0, 25459 | `60D` |
| `SRR10238607.278131` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077826 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | + | 3,092 to 4,676 | 16,286 to 17,617 | 20,604 | 16285, 2987 | `60D` |
| `SRR10238607.758948` | `crossed` | drawn, 10,337,160 to 10,337,221 | 14077829 | 0 | `lcl|NT_033777.3_mrna_NM_169339.2_28685` | 2 | `crossed` | + | 3,097 to 4,414 | 13,422 to 14,488 | 23,106 | 13421, 8618 | `60D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `60D` (10 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.278131` | 0 | 66372 | `NT_033777.3` | 10,323,272 to 10,350,779 | + | 1 to 20,603 | 20,604 | 60 | primary |
| `SRR10238607.593890` | 0 | 66387 | `NT_033777.3` | 10,325,669 to 10,345,565 | + | 1 to 19,855 | 19,855 | 60 | primary |
| `SRR10238607.758948` | 0 | 66393 | `NT_033777.3` | 10,326,095 to 10,349,262 | + | 1 to 23,106 | 23,106 | 60 | primary |
| `SRR10238607.829924` | 0 | 66469 | `NT_033777.3` | 10,338,395 to 10,370,824 | + | 1 to 32,326 | 32,326 | 60 | primary |
| `SRR10238607.923735` | 0 | 66480 | `NT_033777.3` | 10,339,519 to 10,366,335 | - | 1 to 26,813 | 26,813 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.278131` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 20,603. **[ran]**
- `SRR10238607.593890` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 19,855. **[ran]**
- `SRR10238607.923735` (`crossed`): 1 record on `NT_033777.3` -, read bases 1 to 26,813. **[ran]**
- `SRR10238607.829924` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 32,326. **[ran]**
- `SRR10238607.758948` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 23,106. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 1345: `CG8799`, `NT_033778.4`, 9,391,421 to 9,391,476 (`draw`, `cross`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 58 | 58 | 0 | 0 | 0 | 58 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 58 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 471 | 0 | 0 | 58 | 100.0% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 471, 0 read bases inserted between the two bases, smaller flank 0. It has 58 of the 58 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 115 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 471 | 0 | 0 | `not_aligned` | 109 |
| `crossed` | both | D | 471 | 0 | 0 | `unclear` | 6 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `unplaced` | 55 |
| `crossed` | `gene_contig` | 3 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 58 molecules, 0 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.779961` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836416 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | + | 540 to 1,779 | 20,840 to 21,728 | 25,091 | 20839, 3363 | `60D` |
| `SRR10238607.257030` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836440 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | - | 540 to 2,744 | 14,056 to 15,909 | 25,066 | 9157, 14055 | `60D` |
| `SRR10238607.623805` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836456 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | - | 540 to 1,800 | 14,635 to 15,544 | 24,544 | 9000, 14634 | `60D` |
| `SRR10238607.277348` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836487 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | + | 687 to 2,744 | 8,149 to 9,735 | 25,493 | 8148, 15758 | `60D` |
| `SRR10238607.512709` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8836511 | 0 | `lcl|NT_033778.4_mrna_NM_136638.4_14269` | 4 | `crossed` | - | 687 to 1,910 | 14,105 to 14,858 | 24,409 | 9551, 14104 | `60D` |
| `SRR10238607.277348` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837222 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | + | 452 to 2,656 | 7,881 to 9,735 | 25,493 | 7880, 15758 | `60D` |
| `SRR10238607.779961` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837234 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | + | 452 to 1,691 | 20,840 to 21,728 | 25,091 | 20839, 3363 | `60D` |
| `SRR10238607.257030` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837258 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | - | 452 to 2,656 | 14,056 to 15,909 | 25,066 | 9157, 14055 | `60D` |
| `SRR10238607.512709` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837268 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | - | 452 to 1,822 | 14,105 to 15,126 | 24,409 | 9283, 14104 | `60D` |
| `SRR10238607.623805` | `crossed` | drawn, 9,391,421 to 9,391,476 | 8837274 | 0 | `lcl|NT_033778.4_mrna_NM_001273894.1_14270` | 5 | `crossed` | - | 452 to 1,712 | 14,635 to 15,544 | 24,544 | 9000, 14634 | `60D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `60D` (10 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.257030` | 0 | 37743 | `NT_033778.4` | 9,385,814 to 9,407,351 | - | 1 to 25,066 | 25,066 | 60 | primary |
| `SRR10238607.277348` | 0 | 37748 | `NT_033778.4` | 9,387,090 to 9,409,055 | + | 1 to 25,493 | 25,493 | 60 | primary |
| `SRR10238607.512709` | 0 | 37742 | `NT_033778.4` | 9,385,679 to 9,406,570 | - | 1 to 24,409 | 24,409 | 60 | primary |
| `SRR10238607.623805` | 0 | 37746 | `NT_033778.4` | 9,385,959 to 9,412,616 | - | 1 to 24,544 | 24,544 | 60 | primary |
| `SRR10238607.779961` | 0 | 37716 | `NT_033778.4` | 9,374,105 to 9,395,697 | + | 1 to 25,091 | 25,091 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.623805` (`crossed`): 1 record on `NT_033778.4` -, read bases 1 to 24,544. **[ran]**
- `SRR10238607.277348` (`crossed`): 1 record on `NT_033778.4` +, read bases 1 to 25,493. **[ran]**
- `SRR10238607.512709` (`crossed`): 1 record on `NT_033778.4` -, read bases 1 to 24,409. **[ran]**
- `SRR10238607.779961` (`crossed`): 1 record on `NT_033778.4` +, read bases 1 to 25,091. **[ran]**
- `SRR10238607.257030` (`crossed`): 1 record on `NT_033778.4` -, read bases 1 to 25,066. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

### The stratum `boundary`

#### Line 842: `CG40196`, `NT_033778.4`, 1,516,662 to 1,521,331 (`draw`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 376 | 376 | 0 | 0 | 374 | 2 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 376 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 5 | 0 | 5+ | 373 | 99.2% |
| `possible_shift` | before | . | 3 | 0 | 5+ | 1 | 0.3% |
| `crossed` | both | D | 4 | 0 | 5+ | 1 | 0.3% |
| `crossed` | both | D | 6 | 0 | 5+ | 1 | 0.3% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 5, 0 read bases inserted between the two bases, smaller flank 5+. It has 373 of the 376 molecules (99.2%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 2,592 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 5 | 0 | 5+ | `parent_without_intron` | 2,264 |
| `possible_shift` | before | . | 5 | 0 | 5+ | `not_aligned` | 292 |
| `crossed` | both | D | 6 | 0 | 5+ | `parent_without_intron` | 12 |
| `crossed` | both | D | 3 | 0 | 5+ | `parent_without_intron` | 8 |
| `possible_shift` | before | . | 3 | 0 | 5+ | `parent_without_intron` | 4 |
| `possible_shift` | before | . | 5 | 0 | 5+ | `unclear` | 4 |
| `crossed` | both | D | 4 | 0 | 5+ | `parent_without_intron` | 4 |
| `crossed` | both | D | 6 | 0 | 5+ | `not_aligned` | 4 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `gene_contig` | 328 |
| `possible_shift` | `unplaced` | 38 |
| `possible_shift` | `conflicting` | 8 |
| `crossed` | `gene_contig` | 2 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 376 molecules, 376 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 4 `possible_shift`, 1 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.275448` | `crossed` | drawn, 1,516,662 to 1,521,331 | 7848767 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `crossed` | + | 186 to 1,606 | 24,815 to 26,395 | 29,001 | 24814, 2606 | `28M4D28M` |
| `SRR10238607.516647` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7848827 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | + | 186 to 2,613 | 17,883 to 27,639 | 27,639 | 17882, 0 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7848919 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | + | 186 to 4,125 | 4,007 to 8,105 | 23,659 | 4006, 15554 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7848920 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | + | 186 to 4,125 | 11,913 to 15,812 | 23,659 | 11912, 7847 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849135 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 4,125 | 17,754 to 21,857 | 25,833 | 3976, 17753 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849136 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 4,125 | 10,053 to 13,951 | 25,833 | 11882, 10052 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849325 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 4,125 | 13,424 to 17,531 | 21,369 | 3838, 13423 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849326 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 4,125 | 5,423 to 9,518 | 21,369 | 11851, 5422 | `25M5D20M1D9M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7849327 | 0 | `lcl|NT_033778.4_mrna_NM_001110544.3_12841` | 2 | `possible_shift` | - | 186 to 1,652 | 1 to 1,622 | 21,369 | 19747, 0 | `25M5D30M` |
| `SRR10238607.275448` | `crossed` | drawn, 1,516,662 to 1,521,331 | 7854829 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `crossed` | + | 1 to 1,358 | 24,616 to 26,133 | 29,001 | 24615, 2868 | `28M4D28M` |
| `SRR10238607.516647` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7854888 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | + | 1 to 1,358 | 17,684 to 19,193 | 27,639 | 17683, 8446 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7854979 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | + | 1 to 1,358 | 3,810 to 5,316 | 23,659 | 3809, 18343 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7854980 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | + | 1 to 1,358 | 11,715 to 13,226 | 23,659 | 11714, 10433 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855193 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 12,639 to 14,149 | 25,833 | 11684, 12638 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855194 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 20,545 to 22,055 | 25,833 | 3778, 20544 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855380 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 310 to 1,821 | 21,369 | 19548, 309 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855381 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 16,218 to 17,728 | 21,369 | 3641, 16217 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7855382 | 0 | `lcl|NT_033778.4_mrna_NM_001015168.4_12842` | 1 | `possible_shift` | - | 1 to 1,358 | 8,211 to 9,716 | 21,369 | 11653, 8210 | `25M5D20M1D9M` |
| `SRR10238607.275448` | `crossed` | drawn, 1,516,662 to 1,521,331 | 7861480 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `crossed` | + | 78 to 1,102 | 24,881 to 26,060 | 29,001 | 24880, 2941 | `28M4D28M` |
| `SRR10238607.516647` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861534 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | + | 78 to 1,102 | 17,949 to 19,120 | 27,639 | 17948, 8519 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861613 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | + | 78 to 1,102 | 4,073 to 5,243 | 23,659 | 4072, 18416 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861614 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | + | 78 to 1,102 | 11,978 to 13,153 | 23,659 | 11977, 10506 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861812 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 12,712 to 13,885 | 25,833 | 11948, 12711 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861813 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 20,618 to 21,791 | 25,833 | 4042, 20617 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861985 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 16,292 to 17,465 | 21,369 | 3904, 16291 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861986 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 383 to 1,556 | 21,369 | 19813, 382 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7861987 | 0 | `lcl|NT_033778.4_mrna_NM_001170411.1_12844` | 2 | `possible_shift` | - | 78 to 1,102 | 8,284 to 9,452 | 21,369 | 11917, 8283 | `25M5D20M1D9M` |
| `SRR10238607.275448` | `crossed` | drawn, 1,516,662 to 1,521,331 | 7862561 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `crossed` | + | 91 to 1,155 | 24,837 to 26,060 | 29,001 | 24836, 2941 | `28M4D28M` |
| `SRR10238607.516647` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862620 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | + | 91 to 1,155 | 17,905 to 19,120 | 27,639 | 17904, 8519 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862710 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | + | 91 to 1,155 | 4,029 to 5,243 | 23,659 | 4028, 18416 | `25M5D30M` |
| `SRR10238607.795434` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862711 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | + | 91 to 1,155 | 11,935 to 13,153 | 23,659 | 11934, 10506 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862926 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 12,712 to 13,929 | 25,833 | 11904, 12711 | `25M5D30M` |
| `SRR10238607.300309` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7862927 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 20,618 to 21,835 | 25,833 | 3998, 20617 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7863119 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 16,292 to 17,509 | 21,369 | 3860, 16291 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7863120 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 383 to 1,600 | 21,369 | 19769, 382 | `25M5D30M` |
| `SRR10238607.853118` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 7863121 | 0 | `lcl|NT_033778.4_mrna_NM_001015167.3_12845` | 2 | `possible_shift` | - | 91 to 1,155 | 8,284 to 9,496 | 21,369 | 11873, 8283 | `25M5D20M1D9M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `25M5D30M` (28 rows), `25M5D20M1D9M` (4 rows); `crossed`: `28M4D28M` (4 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.275448` | 0 | 3088 | `NC_004354.4` | 4,828,023 to 4,830,601 | + | 26,396 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.275448` | 0 | 14755 | `NC_004354.4` | 21,680,557 to 21,683,140 | + | 26,395 to 28,994 | 29,001 | 4 | supplementary |
| `SRR10238607.275448` | 0 | 32250 | `NT_033778.4` | 1,515,329 to 1,546,188 | - | 1 to 26,395 | 29,001 | 60 | primary |
| `SRR10238607.275448` | 0 | 32663 | `NT_033778.4` | 1,717,709 to 1,720,283 | + | 26,396 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.275448` | 0 | 34229 | `NT_033778.4` | 4,174,751 to 4,177,331 | + | 26,396 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.275448` | 0 | 76418 | `NT_033777.3` | 26,563,083 to 26,565,633 | - | 26,423 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.275448` | 0 | 76918 | `NT_033777.3` | 28,763,943 to 28,766,521 | + | 26,396 to 28,994 | 29,001 | 0 | secondary |
| `SRR10238607.300309` | 0 | 31644 | `NT_033778.4` | 1,511,741 to 1,516,662 | + | 16,704 to 21,612 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 31645 | `NT_033778.4` | 1,511,741 to 1,516,662 | + | 9,002 to 13,706 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 32223 | `NT_033778.4` | 1,515,310 to 1,525,417 | + | 1 to 10,090 | 25,833 | 60 | primary |
| `SRR10238607.300309` | 0 | 32356 | `NT_033778.4` | 1,521,333 to 1,522,773 | + | 13,702 to 15,132 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 32357 | `NT_033778.4` | 1,521,333 to 1,522,773 | + | 21,608 to 23,035 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 32509 | `NT_033778.4` | 1,522,028 to 1,525,417 | + | 14,397 to 17,791 | 25,833 | 60 | supplementary |
| `SRR10238607.300309` | 0 | 32510 | `NT_033778.4` | 1,522,028 to 1,525,417 | + | 22,303 to 25,783 | 25,833 | 60 | supplementary |
| `SRR10238607.516647` | 0 | 31430 | `NT_033778.4` | 1,492,651 to 1,539,444 | - | 1 to 25,328 | 27,639 | 60 | primary |
| `SRR10238607.516647` | 0 | 32169 | `NT_033778.4` | 1,514,322 to 1,515,332 | - | 26,633 to 27,639 | 27,639 | 60 | supplementary |
| `SRR10238607.795434` | 0 | 31977 | `NT_033778.4` | 1,511,741 to 1,525,417 | - | 79 to 9,155 | 23,659 | 60 | primary |
| `SRR10238607.795434` | 0 | 31978 | `NT_033778.4` | 1,511,741 to 1,525,417 | - | 8,068 to 16,861 | 23,659 | 60 | supplementary |
| `SRR10238607.795434` | 0 | 32321 | `NT_033778.4` | 1,517,502 to 1,525,417 | - | 15,775 to 23,659 | 23,659 | 60 | supplementary |
| `SRR10238607.853118` | 0 | 31764 | `NT_033778.4` | 1,511,741 to 1,525,442 | + | 12,367 to 21,369 | 21,369 | 60 | primary |
| `SRR10238607.853118` | 0 | 31765 | `NT_033778.4` | 1,511,741 to 1,525,417 | + | 4,373 to 13,461 | 21,369 | 60 | supplementary |
| `SRR10238607.853118` | 0 | 32220 | `NT_033778.4` | 1,515,283 to 1,525,417 | + | 1 to 5,461 | 21,369 | 60 | supplementary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.516647` (`possible_shift`): 2 records on `NT_033778.4` -, read bases 1 to 25,328, 26,633 to 27,639. **[ran]**
- `SRR10238607.275448` (`crossed`): 7 records on `NC_004354.4` + and `NT_033777.3` + and `NT_033777.3` - and `NT_033778.4` + and `NT_033778.4` -, read bases 26,396 to 28,994, 26,395 to 28,994, 1 to 26,395, 26,396 to 28,994, 26,396 to 28,994, 26,423 to 28,994, 26,396 to 28,994. **[ran]**
- `SRR10238607.853118` (`possible_shift`): 3 records on `NT_033778.4` +, read bases 12,367 to 21,369, 4,373 to 13,461, 1 to 5,461. **[ran]**
- `SRR10238607.795434` (`possible_shift`): 3 records on `NT_033778.4` -, read bases 79 to 9,155, 8,068 to 16,861, 15,775 to 23,659. **[ran]**
- `SRR10238607.300309` (`possible_shift`): 7 records on `NT_033778.4` +, read bases 16,704 to 21,612, 9,002 to 13,706, 1 to 10,090, 13,702 to 15,132, 21,608 to 23,035, 14,397 to 17,791, 22,303 to 25,783. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 848: `CG4021`, `NT_033778.4`, 21,774,519 to 21,774,589 (`draw`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 107 | 107 | 0 | 0 | 107 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 107 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 3 | 0 | 5+ | 107 | 100.0% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 3, 0 read bases inserted between the two bases, smaller flank 5+. It has 107 of the 107 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 107 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 3 | 0 | 5+ | `elsewhere` | 107 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `another_contig` | 107 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 107 molecules, 107 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.720` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183283 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | + | 393 to 1,125 | 7,852 to 8,602 | 18,070 | 7851, 9468 | `6M3I2M1I19M3D5M7D4M1D7M6D` |
| `SRR10238607.319699` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183320 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | + | 393 to 1,125 | 3,341 to 4,090 | 24,370 | 3340, 20280 | `6M3I2M1I19M3D5M7D4M1D7M6D` |
| `SRR10238607.609752` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183351 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | + | 393 to 1,125 | 23,493 to 24,246 | 29,037 | 23492, 4791 | `6M3I2M1I19M3D5M7D4M1D7M6D` |
| `SRR10238607.103192` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183397 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | - | 393 to 1,125 | 7,019 to 7,771 | 24,163 | 16392, 7018 | `6M3I2M1I4M1I15M3D5M7D4M1D7M6D` |
| `SRR10238607.481773` | `possible_shift` | drawn, 21,774,519 to 21,774,589 | 10183440 | 0 | `lcl|NT_033778.4_mrna_NM_137766.3_18652` | 5 | `possible_shift` | - | 393 to 1,125 | 6,960 to 7,710 | 24,315 | 16605, 6959 | `6M3I2M1I19M3D5M7D4M1D7M6D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `6M3I2M1I19M3D5M7D4M1D7M6D` (4 rows), `6M3I2M1I4M1I15M3D5M7D4M1D7M6D` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.103192` | 0 | 29186 | `NT_033779.5` | 20,855,781 to 20,880,178 | + | 1 to 24,163 | 24,163 | 60 | primary |
| `SRR10238607.319699` | 0 | 29068 | `NT_033779.5` | 20,842,491 to 20,867,133 | - | 1 to 24,367 | 24,370 | 60 | primary |
| `SRR10238607.481773` | 0 | 29188 | `NT_033779.5` | 20,855,860 to 20,880,388 | + | 12 to 24,315 | 24,315 | 60 | primary |
| `SRR10238607.609752` | 0 | 29204 | `NT_033779.5` | 20,858,030 to 20,887,158 | - | 3 to 29,037 | 29,037 | 60 | primary |
| `SRR10238607.720` | 0 | 29166 | `NT_033779.5` | 20,853,320 to 20,871,662 | - | 1 to 18,070 | 18,070 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.103192` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 1 to 24,163. **[ran]**
- `SRR10238607.720` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 18,070. **[ran]**
- `SRR10238607.319699` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 24,367. **[ran]**
- `SRR10238607.481773` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 12 to 24,315. **[ran]**
- `SRR10238607.609752` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 3 to 29,037. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 603: `CG31668`, `NT_033779.5`, 2,205,868 to 2,205,933 (`draw`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 148 | 148 | 1 | 1 | 147 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 148 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | 145 | 98.0% |
| `possible_shift` | after | . | 2 | 0 | 5+ | 2 | 1.4% |
| `direct` | none | . | 0 | 0 | 5+ | 1 | 0.7% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+. It has 145 of the 148 molecules (98.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 148 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | `elsewhere` | 145 |
| `possible_shift` | after | . | 2 | 0 | 5+ | `elsewhere` | 2 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `gene_contig` | 1 |
| `possible_shift` | `gene_contig` | 147 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 148 molecules, 148 have five aligned bases on each side on a row that counts, 1 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 1 `direct`, 4 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.440194` | `possible_shift` | drawn, 2,205,868 to 2,205,933 | 5273685 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `possible_shift` | + | 24 to 1,837 | 4,090 to 6,313 | 27,172 | 4089, 20859 | `29M1D9M1D9M4I8M1I3M` |
| `SRR10238607.525120` | `possible_shift` | drawn, 2,205,868 to 2,205,933 | 5273773 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `possible_shift` | - | 24 to 1,837 | 17,467 to 19,690 | 27,586 | 7896, 17466 | `29M1D9M1D9M4I8M1I3M` |
| `SRR10238607.555045` | `possible_shift` | drawn, 2,205,868 to 2,205,933 | 5273777 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `possible_shift` | - | 24 to 1,837 | 2,944 to 5,196 | 30,502 | 25306, 2943 | `29M1D9M1D9M4I8M1D2M` |
| `SRR10238607.674172` | `direct` | drawn, 2,205,868 to 2,205,933 | 5273785 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `direct` | - | 24 to 1,837 | 3,699 to 5,920 | 25,291 | 19371, 3698 | `19M3I7M1I9M4I5M2I3M2D11M2D2M` |
| `SRR10238607.485899` | `possible_shift` | drawn, 2,205,868 to 2,205,933 | 5273810 | 0 | `lcl|NT_033779.5_mrna_NM_001103585.3_6748` | 1 | `possible_shift` | - | 174 to 1,837 | 23,489 to 25,562 | 25,562 | 0, 23488 | `29M1D9M1D9M4I8M1I3M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `19M3I7M1I9M4I5M2I3M2D11M2D2M` (1 row); `possible_shift`: `29M1D9M1D9M4I8M1I3M` (3 rows), `29M1D9M1D9M4I8M1D2M` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.440194` | 0 | 19520 | `NT_033779.5` | 2,185,889 to 2,213,109 | - | 1 to 27,172 | 27,172 | 60 | primary |
| `SRR10238607.485899` | 0 | 19505 | `NT_033779.5` | 2,183,309 to 2,208,871 | + | 1 to 25,562 | 25,562 | 60 | primary |
| `SRR10238607.525120` | 0 | 19537 | `NT_033779.5` | 2,189,299 to 2,216,920 | + | 1 to 27,586 | 27,586 | 60 | primary |
| `SRR10238607.555045` | 0 | 19636 | `NT_033779.5` | 2,203,894 to 2,234,184 | + | 1 to 30,502 | 30,502 | 60 | primary |
| `SRR10238607.674172` | 0 | 19626 | `NT_033779.5` | 2,203,107 to 2,228,409 | + | 1 to 25,291 | 25,291 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.525120` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 1 to 27,586. **[ran]**
- `SRR10238607.674172` (`direct`): 1 record on `NT_033779.5` +, read bases 1 to 25,291. **[ran]**
- `SRR10238607.440194` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 27,172. **[ran]**
- `SRR10238607.555045` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 1 to 30,502. **[ran]**
- `SRR10238607.485899` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 1 to 25,562. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 1 direct example have `19M3I7M1I9M4I5M2I3M2D11M2D2M`, and those of the 4 others have `29M1D9M1D9M4I8M1D2M`, `29M1D9M1D9M4I8M1I3M` (none in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

### The stratum `flank`

#### Line 648: `CG32506`, `NC_004354.4`, 20,461,597 to 20,461,650 (`draw`, `flank`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 190 | 190 | 0 | 0 | 0 | 0 | 190 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 190 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `other` | none | . | 0 | 0 | 4 | 189 | 99.5% |
| `other` | before | . | 3 | 0 | 4 | 1 | 0.5% |

The pattern with the most molecules: class `other`: neither base lacks a read base, not crossed, gap 0, 0 read bases inserted between the two bases, smaller flank 4. It has 189 of the 190 molecules (99.5%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `other` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 380 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `other` | none | . | 0 | 0 | 4 | `elsewhere` | 378 |
| `other` | before | . | 3 | 0 | 4 | `elsewhere` | 2 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `other` | `gene_contig` | 190 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 190 molecules, 0 have five aligned bases on each side on a row that counts, 189 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.69035` | `other` | drawn, 20,461,597 to 20,461,650 | 4758590 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | + | 643 to 3,993 | 2,035 to 5,863 | 21,144 | 2034, 15281 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.396860` | `other` | drawn, 20,461,597 to 20,461,650 | 4758620 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | + | 643 to 3,993 | 440 to 4,276 | 26,615 | 439, 22339 | `5D4M2D2M1I3M1I4M3D2M3D23M1D8M` |
| `SRR10238607.645264` | `other` | drawn, 20,461,597 to 20,461,650 | 4758649 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | + | 643 to 3,993 | 16,680 to 20,498 | 27,273 | 16679, 6775 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.660163` | `other` | drawn, 20,461,597 to 20,461,650 | 4758738 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | - | 643 to 3,993 | 14,634 to 18,456 | 27,093 | 8637, 14633 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.836924` | `other` | drawn, 20,461,597 to 20,461,650 | 4758756 | 0 | `lcl|NC_004354.4_mrna_NM_001298565.1_5657` | 2 | `other` | - | 643 to 3,993 | 18,580 to 22,401 | 25,181 | 2780, 18579 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.69035` | `other` | drawn, 20,461,597 to 20,461,650 | 4759363 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | + | 643 to 3,993 | 2,035 to 5,863 | 21,144 | 2034, 15281 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.396860` | `other` | drawn, 20,461,597 to 20,461,650 | 4759393 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | + | 643 to 3,993 | 440 to 4,276 | 26,615 | 439, 22339 | `5D4M2D2M1I3M1I4M3D2M3D23M1D8M` |
| `SRR10238607.645264` | `other` | drawn, 20,461,597 to 20,461,650 | 4759422 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | + | 643 to 3,993 | 16,680 to 20,498 | 27,273 | 16679, 6775 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.660163` | `other` | drawn, 20,461,597 to 20,461,650 | 4759511 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | - | 643 to 3,993 | 14,634 to 18,456 | 27,093 | 8637, 14633 | `5D4M2D2M1I3M1I4M3D2M3D32M` |
| `SRR10238607.836924` | `other` | drawn, 20,461,597 to 20,461,650 | 4759529 | 0 | `lcl|NC_004354.4_mrna_NM_134551.7_5658` | 2 | `other` | - | 643 to 3,993 | 18,580 to 22,401 | 25,181 | 2780, 18579 | `5D4M2D2M1I3M1I4M3D2M3D32M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `other`: `5D4M2D2M1I3M1I4M3D2M3D32M` (8 rows), `5D4M2D2M1I3M1I4M3D2M3D23M1D8M` (2 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.396860` | 0 | 13947 | `NC_004354.4` | 20,438,909 to 20,465,466 | + | 1 to 26,615 | 26,615 | 60 | primary |
| `SRR10238607.645264` | 0 | 13812 | `NC_004354.4` | 20,422,638 to 20,449,974 | + | 1 to 27,273 | 27,273 | 60 | primary |
| `SRR10238607.660163` | 0 | 13875 | `NC_004354.4` | 20,430,701 to 20,457,821 | - | 1 to 27,093 | 27,093 | 60 | primary |
| `SRR10238607.69035` | 0 | 13933 | `NC_004354.4` | 20,437,314 to 20,458,459 | + | 1 to 21,142 | 21,144 | 60 | primary |
| `SRR10238607.836924` | 0 | 13927 | `NC_004354.4` | 20,436,053 to 20,461,634 | - | 50 to 25,181 | 25,181 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.396860` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 26,615. **[ran]**
- `SRR10238607.645264` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 27,273. **[ran]**
- `SRR10238607.660163` (`other`): 1 record on `NC_004354.4` -, read bases 1 to 27,093. **[ran]**
- `SRR10238607.836924` (`other`): 1 record on `NC_004354.4` -, read bases 50 to 25,181. **[ran]**
- `SRR10238607.69035` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 21,142. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 693: `CG32744`, `NC_004354.4`, 6,278,754 to 6,279,135 (`draw`, `flank`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 184 | 173 | 0 | 0 | 0 | 4 | 169 | 11 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 184 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `other` | none | . | 0 | 0 | 3 | 168 | 91.3% |
| `left_out` | none | . | 0 | 0 | 5+ | 11 | 6.0% |
| `crossed` | both | D | 3 | 0 | 5+ | 4 | 2.2% |
| `other` | after | . | 6 | 0 | 2 | 1 | 0.5% |

The pattern with the most molecules: class `other`: neither base lacks a read base, not crossed, gap 0, 0 read bases inserted between the two bases, smaller flank 3. It has 168 of the 184 molecules (91.3%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `other` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 485 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `other` | none | . | 0 | 0 | 3 | `elsewhere` | 330 |
| `left_out` | none | . | 0 | 0 | 5+ | `parent_with_intron` | 146 |
| `crossed` | both | D | 3 | 0 | 5+ | `elsewhere` | 8 |
| `other` | after | . | 6 | 0 | 2 | `elsewhere` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `gene_contig` | 4 |
| `other` | `gene_contig` | 169 |
| `left_out` | `gene_contig` | 11 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 184 molecules, 4 have five aligned bases on each side on a row that counts, 168 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 2 `crossed`, 3 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.873040` | `other` | drawn, 6,278,754 to 6,279,135 | 1036295 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `left_out` | + | 1 to 1,822 | 14,023 to 15,996 | 22,743 | 14022, 6747 | `31M6I6M1I4M2D4M1D6M4I6M` |
| `SRR10238607.522239` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1036399 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `left_out` | - | 1 to 1,815 | 11,305 to 13,277 | 24,707 | 11430, 11304 | `31M6I6M1I4M2D4M1D6M4I6M` |
| `SRR10238607.748364` | `other` | drawn, 6,278,754 to 6,279,135 | 1036440 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `left_out` | - | 1 to 1,822 | 17,703 to 19,676 | 27,287 | 7611, 17702 | `31M6I6M1I4M2D4M1D6M4I6M` |
| `SRR10238607.860743` | `other` | drawn, 6,278,754 to 6,279,135 | 1036455 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `left_out` | - | 1 to 1,822 | 13,697 to 15,667 | 27,127 | 11460, 13696 | `31M6I6M1I4M2D4M1D6M4I6M` |
| `SRR10238607.873040` | `other` | drawn, 6,278,754 to 6,279,135 | 1036735 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `other` | + | 259 to 1,633 | 9,968 to 11,379 | 22,743 | 9967, 11364 | `31M5D2M3D9M10D` |
| `SRR10238607.141839` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1036763 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `crossed` | - | 259 to 1,354 | 1 to 1,130 | 21,160 | 20030, 0 | `26M1D2M3D6M3D9M10D` |
| `SRR10238607.522239` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1036787 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `crossed` | - | 259 to 1,633 | 15,927 to 17,344 | 24,707 | 7363, 15926 | `26M1D2M3D6M3D9M10D` |
| `SRR10238607.748364` | `other` | drawn, 6,278,754 to 6,279,135 | 1036809 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `other` | - | 259 to 1,633 | 22,317 to 23,726 | 27,287 | 3561, 22316 | `26M1D4M5D2M3D9M10D` |
| `SRR10238607.860743` | `other` | drawn, 6,278,754 to 6,279,135 | 1036817 | 0 | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | 1 | `other` | - | 259 to 1,633 | 18,318 to 19,729 | 27,127 | 7398, 18317 | `31M5D2M3D9M10D` |
| `SRR10238607.873040` | `other` | drawn, 6,278,754 to 6,279,135 | 1045716 | 0 | `lcl|NC_004354.4_mrna_NM_167065.3_1601` | 1 | `other` | + | 1 to 1,260 | 10,082 to 11,379 | 22,743 | 10081, 11364 | `31M5D2M3D9M10D` |
| `SRR10238607.141839` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1045771 | 0 | `lcl|NC_004354.4_mrna_NM_167065.3_1601` | 1 | `crossed` | - | 1 to 981 | 1 to 1,017 | 21,160 | 20143, 0 | `26M1D2M3D6M3D9M10D` |
| `SRR10238607.522239` | `crossed` | drawn, 6,278,754 to 6,279,135 | 1045817 | 0 | `lcl|NC_004354.4_mrna_NM_167065.3_1601` | 1 | `crossed` | - | 1 to 1,260 | 15,927 to 17,231 | 24,707 | 7476, 15926 | `26M1D2M3D6M3D9M10D` |
| `SRR10238607.860743` | `other` | drawn, 6,278,754 to 6,279,135 | 1045877 | 0 | `lcl|NC_004354.4_mrna_NM_167065.3_1601` | 1 | `other` | - | 1 to 1,260 | 18,318 to 19,615 | 27,127 | 7512, 18317 | `31M5D2M3D9M10D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `26M1D2M3D6M3D9M10D` (4 rows); `other`: `31M5D2M3D9M10D` (4 rows), `26M1D4M5D2M3D9M10D` (1 row); `left_out`: `31M6I6M1I4M2D4M1D6M4I6M` (4 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.141839` | 0 | 4451 | `NC_004354.4` | 6,282,575 to 6,303,762 | + | 1 to 21,160 | 21,160 | 60 | primary |
| `SRR10238607.522239` | 0 | 4332 | `NC_004354.4` | 6,266,391 to 6,291,068 | + | 1 to 24,703 | 24,707 | 60 | primary |
| `SRR10238607.748364` | 0 | 4287 | `NC_004354.4` | 6,259,941 to 6,287,274 | + | 1 to 27,287 | 27,287 | 60 | primary |
| `SRR10238607.860743` | 0 | 4312 | `NC_004354.4` | 6,263,963 to 6,291,108 | + | 1 to 27,127 | 27,127 | 60 | primary |
| `SRR10238607.873040` | 0 | 4370 | `NC_004354.4` | 6,270,917 to 6,293,693 | - | 1 to 22,743 | 22,743 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.141839` (`crossed`): 1 record on `NC_004354.4` +, read bases 1 to 21,160. **[ran]**
- `SRR10238607.748364` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 27,287. **[ran]**
- `SRR10238607.522239` (`crossed`): 1 record on `NC_004354.4` +, read bases 1 to 24,703. **[ran]**
- `SRR10238607.860743` (`other`): 1 record on `NC_004354.4` +, read bases 1 to 27,127. **[ran]**
- `SRR10238607.873040` (`other`): 1 record on `NC_004354.4` -, read bases 1 to 22,743. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

#### Line 159: `CG12359`, `NC_004354.4`, 19,203,992 to 19,204,063 (`draw`, `flank`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 179 | 179 | 0 | 0 | 0 | 167 | 12 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 179 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 201 | 0 | 0 | 158 | 88.3% |
| `other` | none | . | 0 | 0 | 1 | 9 | 5.0% |
| `crossed` | both | D | 209 | 0 | 0 | 7 | 3.9% |
| `other` | none | . | 0 | 0 | 2 | 3 | 1.7% |
| `crossed` | both | D | 200 | 0 | 0 | 2 | 1.1% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 201, 0 read bases inserted between the two bases, smaller flank 0. It has 158 of the 179 molecules (88.3%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 179 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 201 | 0 | 0 | `elsewhere` | 158 |
| `other` | none | . | 0 | 0 | 1 | `elsewhere` | 9 |
| `crossed` | both | D | 209 | 0 | 0 | `elsewhere` | 7 |
| `other` | none | . | 0 | 0 | 2 | `elsewhere` | 3 |
| `crossed` | both | D | 200 | 0 | 0 | `elsewhere` | 2 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `another_contig` | 167 |
| `other` | `another_contig` | 12 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 179 molecules, 0 have five aligned bases on each side on a row that counts, 12 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 4 `crossed`, 1 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.624967` | `crossed` | drawn, 19,203,992 to 19,204,063 | 4579201 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `crossed` | + | 2,874 to 5,100 | 12,980 to 15,044 | 21,626 | 12979, 6582 | `35D9M6D10M` |
| `SRR10238607.135654` | `crossed` | drawn, 19,203,992 to 19,204,063 | 4579253 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `crossed` | - | 2,874 to 5,055 | 6,495 to 8,510 | 25,332 | 16822, 6494 | `35D9M6D10M` |
| `SRR10238607.464360` | `crossed` | drawn, 19,203,992 to 19,204,063 | 4579279 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `crossed` | - | 2,874 to 5,041 | 24,872 to 26,862 | 28,767 | 1905, 24871 | `35D14M1I3M1I7M1D` |
| `SRR10238607.555206` | `crossed` | drawn, 19,203,992 to 19,204,063 | 4579293 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `crossed` | - | 2,874 to 5,100 | 24,271 to 26,340 | 27,493 | 1153, 24270 | `35D9M6D10M` |
| `SRR10238607.898036` | `other` | drawn, 19,203,992 to 19,204,063 | 4579320 | 0 | `lcl|NC_004354.4_mrna_NM_133134.3_5242` | 3 | `other` | - | 2,874 to 5,100 | 13,667 to 15,734 | 19,706 | 3972, 13666 | `28D17M2I2M6I13M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `35D9M6D10M` (3 rows), `35D14M1I3M1I7M1D` (1 row); `other`: `28D17M2I2M6I13M` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.135654` | 0 | 18513 | `NT_033779.5` | 1 to 16,108 | - | 1 to 15,803 | 25,332 | 60 | primary |
| `SRR10238607.135654` | 0 | 46112 | `NT_037436.4` | 231 to 15,198 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 46182 | `NT_037436.4` | 1,147 to 16,110 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 46235 | `NT_037436.4` | 1,605 to 16,568 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 46279 | `NT_037436.4` | 2,063 to 17,026 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 46388 | `NT_037436.4` | 3,433 to 18,400 | - | 10,867 to 23,008 | 25,332 | 0 | supplementary |
| `SRR10238607.135654` | 0 | 46469 | `NT_037436.4` | 4,807 to 19,771 | - | 10,867 to 23,008 | 25,332 | 0 | secondary |
| `SRR10238607.135654` | 0 | 82655 | `NW_007931112.1` | 11,176 to 13,144 | - | 23,009 to 24,974 | 25,332 | 15 | supplementary |
| `SRR10238607.464360` | 0 | 18644 | `NT_033779.5` | 5,656 to 34,516 | - | 1 to 28,767 | 28,767 | 60 | primary |
| `SRR10238607.555206` | 0 | 18649 | `NT_033779.5` | 6,418 to 33,075 | - | 1 to 27,493 | 27,493 | 60 | primary |
| `SRR10238607.624967` | 0 | 18479 | `NT_033779.5` | 1 to 16,229 | + | 5,408 to 21,626 | 21,626 | 60 | primary |
| `SRR10238607.624967` | 0 | 46263 | `NT_037436.4` | 1,847 to 12,450 | + | 1 to 10,609 | 21,626 | 0 | secondary |
| `SRR10238607.624967` | 0 | 46513 | `NT_037436.4` | 9,163 to 19,771 | + | 1 to 10,609 | 21,626 | 1 | supplementary |
| `SRR10238607.624967` | 0 | 46517 | `NT_037436.4` | 9,621 to 19,828 | + | 1 to 10,205 | 21,626 | 0 | secondary |
| `SRR10238607.624967` | 0 | 46523 | `NT_037436.4` | 10,079 to 19,828 | + | 1 to 9,749 | 21,626 | 0 | secondary |
| `SRR10238607.624967` | 0 | 46531 | `NT_037436.4` | 10,537 to 19,828 | + | 1 to 9,293 | 21,626 | 0 | secondary |
| `SRR10238607.624967` | 0 | 46538 | `NT_037436.4` | 10,995 to 19,828 | + | 1 to 8,835 | 21,626 | 0 | secondary |
| `SRR10238607.898036` | 0 | 18622 | `NT_033779.5` | 3,603 to 23,317 | - | 1 to 19,700 | 19,706 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.624967` (`crossed`): 7 records on `NT_033779.5` + and `NT_037436.4` +, read bases 5,408 to 21,626, 1 to 10,609, 1 to 10,609, 1 to 10,205, 1 to 9,749, 1 to 9,293, 1 to 8,835. **[ran]**
- `SRR10238607.898036` (`other`): 1 record on `NT_033779.5` -, read bases 1 to 19,700. **[ran]**
- `SRR10238607.555206` (`crossed`): 1 record on `NT_033779.5` -, read bases 1 to 27,493. **[ran]**
- `SRR10238607.135654` (`crossed`): 8 records on `NT_033779.5` - and `NT_037436.4` - and `NW_007931112.1` -, read bases 1 to 15,803, 10,867 to 23,008, 10,867 to 23,008, 10,867 to 23,008, 10,867 to 23,008, 10,867 to 23,008, 10,867 to 23,008, 23,009 to 24,974. **[ran]**
- `SRR10238607.464360` (`crossed`): 1 record on `NT_033779.5` -, read bases 1 to 28,767. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

### The stratum `underhalf`

#### Line 661: `CG32580`, `NC_004354.4`, 16,048,677 to 16,049,412 (`draw`, `underhalf`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 616 | 616 | 265 | 239 | 0 | 351 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 616 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | mixed | mixed | mixed | mixed | mixed | 216 | 35.1% |
| `crossed` | both | D | 131 | 0 | 0 | 134 | 21.8% |
| `direct` | mixed | mixed | mixed | mixed | mixed | 128 | 20.8% |
| `direct` | none | . | 0 | 0 | 5+ | 111 | 18.0% |
| `direct` | none | . | 0 | 2 | 5+ | 23 | 3.7% |
| `direct` | none | . | 0 | 3 | 5+ | 2 | 0.3% |
| `direct` | none | . | 0 | 1 | 5+ | 1 | 0.2% |
| `crossed` | both | D | 132 | 0 | 0 | 1 | 0.2% |

The pattern with the most molecules: `crossed` molecules whose rows of that class have more than one pattern (`mixed`). It has 216 of the 616 molecules (35.1%), and it is no one pattern. 344 molecules are `mixed`. **[ran]**

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 23,791 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 132 | 0 | 0 | `elsewhere` | 9,734 |
| `crossed` | both | D | 131 | 0 | 0 | `elsewhere` | 8,800 |
| `other` | none | . | 0 | 0 | 1 | `elsewhere` | 1,058 |
| `left_out` | both | D | 132 | 0 | 0 | `parent_with_intron` | 832 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 503 |
| `crossed` | both | D | 133 | 0 | 0 | `elsewhere` | 444 |
| `crossed` | both | D | 131 | 0 | 0 | `unclear` | 318 |
| `crossed` | both | D | 132 | 0 | 0 | `not_aligned` | 188 |
| `crossed` | both | D | 130 | 0 | 0 | `elsewhere` | 187 |
| `crossed` | both | D | 131 | 0 | 0 | `not_aligned` | 177 |
| `crossed` | both | D | 200 | 0 | 0 | `unclear` | 163 |
| `crossed` | both | D | 177 | 0 | 0 | `unclear` | 150 |
| `crossed` | both | D | 132 | 0 | 0 | `unclear` | 144 |
| `direct` | none | . | 0 | 2 | 5+ | `elsewhere` | 112 |
| `direct` | none | . | 0 | 3 | 5+ | `elsewhere` | 109 |
| `left_out` | none | . | 0 | 0 | 1 | `parent_with_intron` | 108 |
| `other` | none | . | 0 | 0 | 2 | `elsewhere` | 81 |
| `other` | none | . | 0 | 0 | 1 | `not_aligned` | 74 |
| `crossed` | both | D | 417 | 0 | 0 | `elsewhere` | 66 |
| `crossed` | both | D | 127 | 0 | 0 | `elsewhere` | 57 |
| `left_out` | both | D | 131 | 0 | 0 | `parent_with_intron` | 56 |
| `crossed` | both | D | 134 | 0 | 0 | `elsewhere` | 47 |
| `crossed` | both | D | 177 | 0 | 0 | `elsewhere` | 35 |
| `crossed` | both | D | 129 | 0 | 0 | `elsewhere` | 34 |
| `crossed` | both | D | 133 | 0 | 0 | `not_aligned` | 34 |
| `crossed` | both | D | 126 | 0 | 0 | `elsewhere` | 33 |
| `crossed` | both | D | 130 | 0 | 0 | `not_aligned` | 31 |
| `crossed` | both | D | 133 | 0 | 0 | `unclear` | 24 |
| `left_out` | both | D | 133 | 0 | 0 | `parent_with_intron` | 24 |
| `left_out` | none | . | 0 | 0 | 2 | `parent_with_intron` | 20 |
| `direct` | none | . | 0 | 0 | 5+ | `not_aligned` | 19 |
| `direct` | none | . | 0 | 0 | 5+ | `unclear` | 19 |
| `crossed` | both | D | 416 | 0 | 0 | `elsewhere` | 15 |
| `crossed` | both | D | 134 | 0 | 0 | `not_aligned` | 11 |
| `other` | none | . | 0 | 0 | 1 | `unclear` | 11 |
| `crossed` | both | D | 177 | 0 | 0 | `not_aligned` | 9 |
| `direct` | none | . | 0 | 2 | 5+ | `unclear` | 6 |
| `other` | before | . | 131 | 0 | 0 | `elsewhere` | 6 |
| `crossed` | both | D | 128 | 0 | 0 | `elsewhere` | 5 |
| `crossed` | both | D | 462 | 0 | 0 | `unclear` | 5 |
| `crossed` | both | D | 130 | 0 | 0 | `unclear` | 4 |
| `crossed` | both | D | 135 | 0 | 0 | `elsewhere` | 4 |
| `other` | before | . | 133 | 0 | 0 | `elsewhere` | 4 |
| `crossed` | both | D | 201 | 0 | 0 | `unclear` | 3 |
| `direct` | none | . | 0 | 3 | 5+ | `not_aligned` | 2 |
| `crossed` | both | D | 122 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 125 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 128 | 0 | 0 | `not_aligned` | 2 |
| `crossed` | both | D | 178 | 0 | 0 | `unclear` | 2 |
| `crossed` | both | D | 418 | 0 | 0 | `elsewhere` | 2 |
| `crossed` | both | D | 703 | 0 | 0 | `elsewhere` | 2 |
| `left_out` | both | D | 417 | 0 | 0 | `parent_with_intron` | 2 |
| `direct` | none | . | 0 | 1 | 5+ | `elsewhere` | 1 |
| `direct` | none | . | 0 | 1 | 5+ | `unclear` | 1 |
| `crossed` | both | D | 125 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 127 | 0 | 0 | `not_aligned` | 1 |
| `crossed` | both | D | 129 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 134 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 148 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 199 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 485 | 0 | 0 | `unclear` | 1 |
| `crossed` | both | D | 701 | 0 | 0 | `elsewhere` | 1 |
| `left_out` | both | D | 418 | 0 | 0 | `parent_with_intron` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `gene_contig` | 245 |
| `direct` | `unplaced` | 13 |
| `direct` | `conflicting` | 7 |
| `crossed` | `gene_contig` | 293 |
| `crossed` | `conflicting` | 58 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 616 molecules, 265 have five aligned bases on each side on a row that counts, 375 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 3 `direct`, 2 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

**The 5 examples of this intron have 138 rows, each of a transcript record of its own:** `SRR10238607.664744` 13, `SRR10238607.641148` 6, `SRR10238607.358854` 6, `SRR10238607.925991` 38, `SRR10238607.4856` 75. All of them are in `long/inspect.transcript_records.tsv`, one line each, with the whole CIGAR. Here the rows that agree in every column shown are one line, with the number of records, the lowest first base and the highest last base of those records on the transcript, and the lowest first and the highest last read base that they align. Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Mate | Transcript | Junction | Class of the row | Strand | Records | Bases of the transcript, over the records | Read bases aligned, over the records | Read length | `at_the_junction` |
|---|---|---|---:|---|---:|---|---|---:|---|---|---:|---|
| `SRR10238607.664744` | `crossed` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | + | 13 | 31,533 to 43,770 | 2 to 8,501 | 20,918 | `60D` |
| `SRR10238607.641148` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | + | 5 | 31,674 to 41,322 | 2,625 to 9,702 | 23,300 | `60D` |
| `SRR10238607.4856` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | + | 64 | 32,307 to 45,460 | 1 to 19,300 | 23,431 | `60D` |
| `SRR10238607.641148` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | + | 1 | 32,797 to 40,496 | 1,982 to 9,408 | 23,300 | `1M1D10M1D12M3I1M2I17M1D4M4D4M4D` |
| `SRR10238607.4856` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `left_out` | + | 3 | 33,079 to 45,460 | 5,107 to 17,876 | 23,431 | `60D` |
| `SRR10238607.925991` | `crossed` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | + | 36 | 33,396 to 48,296 | 1 to 9,964 | 28,919 | `60D` |
| `SRR10238607.358854` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `crossed` | - | 3 | 33,476 to 39,099 | 2 to 8,348 | 21,254 | `60D` |
| `SRR10238607.4856` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `other` | + | 7 | 33,592 to 44,733 | 9,773 to 18,574 | 23,431 | `29D31M` |
| `SRR10238607.358854` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | - | 1 | 33,740 to 40,559 | 2 to 6,680 | 21,254 | `1M1D8M3D12M1D4M2I2M1I7M2D5M1I7M66I7M` |
| `SRR10238607.4856` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | + | 1 | 35,391 to 40,384 | 1,096 to 6,292 | 23,431 | `5M1D6M6D2M1D2M3D11M1I5M1I6M6D3M3D` |
| `SRR10238607.358854` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | - | 1 | 35,391 to 41,424 | 787 to 6,739 | 21,254 | `1M1D10M1D10M1D6M2I2M1I21M65I7M` |
| `SRR10238607.358854` | `direct` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `direct` | - | 1 | 35,676 to 37,956 | 6,100 to 8,348 | 21,254 | `2M4D8M2I4M1D2M2I2M2D10M1I4M1D12M6I3M2D1M1D1M` |
| `SRR10238607.925991` | `crossed` | drawn, 16,048,677 to 16,049,412 | 0 | `lcl|NC_004354.4_mrna_NM_167482.4_4308` | 8 | `left_out` | + | 2 | 36,298 to 43,750 | 1 to 6,564 | 28,919 | `60D` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `1M1D10M1D10M1D6M2I2M1I21M65I7M` (1 row), `1M1D10M1D12M3I1M2I17M1D4M4D4M4D` (1 row), `1M1D8M3D12M1D4M2I2M1I7M2D5M1I7M66I7M` (1 row), `2M4D8M2I4M1D2M2I2M2D10M1I4M1D12M6I3M2D1M1D1M` (1 row), `5M1D6M6D2M1D2M3D11M1I5M1I6M6D3M3D` (1 row); `crossed`: `60D` (121 rows); `other`: `29D31M` (7 rows); `left_out`: `60D` (5 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.358854` | 0 | 10188 | `NC_004354.4` | 16,000,249 to 16,024,760 | - | 1 to 21,254 | 21,254 | 60 | primary |
| `SRR10238607.4856` | 0 | 10743 | `NC_004354.4` | 16,039,022 to 16,061,626 | + | 1 to 23,431 | 23,431 | 60 | primary |
| `SRR10238607.641148` | 0 | 10297 | `NC_004354.4` | 16,010,605 to 16,015,609 | + | 1 to 4,999 | 23,300 | 60 | supplementary |
| `SRR10238607.641148` | 0 | 10409 | `NC_004354.4` | 16,015,727 to 16,031,907 | + | 5,373 to 23,300 | 23,300 | 60 | primary |
| `SRR10238607.664744` | 0 | 10556 | `NC_004354.4` | 16,023,031 to 16,045,442 | + | 2 to 20,918 | 20,918 | 60 | primary |
| `SRR10238607.925991` | 0 | 10842 | `NC_004354.4` | 16,047,918 to 16,055,785 | + | 1 to 6,564 | 28,919 | 60 | supplementary |
| `SRR10238607.925991` | 0 | 10886 | `NC_004354.4` | 16,055,513 to 16,079,514 | + | 5,153 to 28,919 | 28,919 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.664744` (`crossed`): 1 record on `NC_004354.4` +, read bases 2 to 20,918. **[ran]**
- `SRR10238607.641148` (`direct`): 2 records on `NC_004354.4` +, read bases 1 to 4,999, 5,373 to 23,300. **[ran]**
- `SRR10238607.358854` (`direct`): 1 record on `NC_004354.4` -, read bases 1 to 21,254. **[ran]**
- `SRR10238607.925991` (`crossed`): 2 records on `NC_004354.4` +, read bases 1 to 6,564, 5,153 to 28,919. **[ran]**
- `SRR10238607.4856` (`direct`): 1 record on `NC_004354.4` +, read bases 1 to 23,431. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 3 direct examples have `1M1D10M1D10M1D6M2I2M1I21M65I7M`, `1M1D10M1D12M3I1M2I17M1D4M4D4M4D`, `1M1D8M3D12M1D4M2I2M1I7M2D5M1I7M66I7M`, `29D31M`, `2M4D8M2I4M1D2M2I2M2D10M1I4M1D12M6I3M2D1M1D1M`, `5M1D6M6D2M1D2M3D11M1I5M1I6M6D3M3D`, `60D`, and those of the 2 others have `60D` (1 of these is in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

#### Line 335: `CG1651`, `NC_004353.4`, 115,203 to 115,257 (`draw`, `underhalf`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 492 | 492 | 224 | 224 | 0 | 155 | 113 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 492 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `direct` | none | . | 0 | 0 | 5+ | 224 | 45.5% |
| `other` | none | . | 0 | 0 | 1 | 113 | 23.0% |
| `crossed` | both | D | 38 | 0 | 0 | 106 | 21.5% |
| `crossed` | both | D | 34 | 0 | 0 | 49 | 10.0% |

The pattern with the most molecules: class `direct`: neither base lacks a read base, not crossed, gap 0, 0 read bases inserted between the two bases, smaller flank 5+. It has 224 of the 492 molecules (45.5%), so **no one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]**

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 645 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 374 |
| `other` | none | . | 0 | 0 | 1 | `elsewhere` | 113 |
| `crossed` | both | D | 38 | 0 | 0 | `elsewhere` | 106 |
| `crossed` | both | D | 34 | 0 | 0 | `elsewhere` | 49 |
| `direct` | none | . | 0 | 0 | 5+ | `not_aligned` | 3 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 221 |
| `direct` | `unplaced` | 3 |
| `crossed` | `another_contig` | 155 |
| `other` | `another_contig` | 113 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 492 molecules, 224 have five aligned bases on each side on a row that counts, 337 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 2 `direct`, 2 `crossed`, 1 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.692786` | `other` | drawn, 115,203 to 115,257 | 16166153 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `other` | + | 5,211 to 5,777 | 18,570 to 19,012 | 22,892 | 18569, 3880 | `29D31M` |
| `SRR10238607.774783` | `crossed` | drawn, 115,203 to 115,257 | 16167910 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `crossed` | - | 5,211 to 5,777 | 4,310 to 4,818 | 25,613 | 20795, 4309 | `16M38D6M` |
| `SRR10238607.697750` | `crossed` | drawn, 115,203 to 115,257 | 16168861 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `crossed` | + | 5,384 to 5,765 | 21,033 to 21,380 | 22,066 | 21032, 686 | `25M34D1M` |
| `SRR10238607.398793` | `direct` | drawn, 115,203 to 115,257 | 16168947 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `direct` | + | 5,510 to 5,777 | 9,591 to 9,866 | 27,875 | 9590, 18009 | `29M4I4M5I27M` |
| `SRR10238607.400176` | `direct` | drawn, 115,203 to 115,257 | 16169049 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `direct` | - | 5,510 to 5,777 | 14,503 to 14,779 | 26,094 | 11315, 14502 | `29M4I4M5I27M` |
| `SRR10238607.400176` | `direct` | drawn, 115,203 to 115,257 | 16169138 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `direct` | + | 5,554 to 5,777 | 11,136 to 11,368 | 26,094 | 11135, 14726 | `29M4I4M5I27M` |
| `SRR10238607.398793` | `direct` | drawn, 115,203 to 115,257 | 16169216 | 0 | `lcl|NC_004353.4_mrna_NM_001169348.2_34923` | 11 | `direct` | - | 5,554 to 5,777 | 12,995 to 13,227 | 27,875 | 14648, 12994 | `29M4I4M5I27M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `29M4I4M5I27M` (4 rows); `crossed`: `16M38D6M` (1 row), `25M34D1M` (1 row); `other`: `29D31M` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.398793` | 0 | 4252 | `NC_004354.4` | 6,174,937 to 6,179,018 | + | 1 to 4,098 | 27,875 | 0 | secondary |
| `SRR10238607.398793` | 0 | 25637 | `NT_033779.5` | 13,452,818 to 13,456,908 | + | 1 to 4,106 | 27,875 | 0 | secondary |
| `SRR10238607.398793` | 0 | 29863 | `NT_033779.5` | 21,393,955 to 21,418,952 | + | 4,093 to 27,866 | 27,875 | 60 | primary |
| `SRR10238607.398793` | 0 | 58501 | `NT_037436.4` | 22,812,265 to 22,816,342 | - | 1 to 4,098 | 27,875 | 0 | secondary |
| `SRR10238607.398793` | 0 | 59079 | `NT_037436.4` | 23,160,497 to 23,164,588 | + | 1 to 4,098 | 27,875 | 0 | secondary |
| `SRR10238607.398793` | 0 | 59110 | `NT_037436.4` | 23,169,265 to 23,173,356 | + | 1 to 4,098 | 27,875 | 1 | supplementary |
| `SRR10238607.398793` | 0 | 63453 | `NT_033777.3` | 4,258,623 to 4,262,701 | - | 1 to 4,098 | 27,875 | 0 | secondary |
| `SRR10238607.400176` | 0 | 29815 | `NT_033779.5` | 21,388,106 to 21,414,204 | - | 3 to 26,094 | 26,094 | 60 | primary |
| `SRR10238607.692786` | 0 | 32839 | `NT_033778.4` | 2,063,350 to 2,086,242 | + | 1 to 22,892 | 22,892 | 60 | primary |
| `SRR10238607.697750` | 0 | 83430 | `NW_007931083.1` | 15,979 to 38,046 | - | 1 to 22,066 | 22,066 | 60 | primary |
| `SRR10238607.774783` | 0 | 61050 | `NT_033777.3` | 799,896 to 825,535 | + | 1 to 25,613 | 25,613 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.697750` (`crossed`): 1 record on `NW_007931083.1` -, read bases 1 to 22,066. **[ran]**
- `SRR10238607.692786` (`other`): 1 record on `NT_033778.4` +, read bases 1 to 22,892. **[ran]**
- `SRR10238607.400176` (`direct`): 1 record on `NT_033779.5` -, read bases 3 to 26,094. **[ran]**
- `SRR10238607.398793` (`direct`): 7 records on `NC_004354.4` + and `NT_033777.3` - and `NT_033779.5` + and `NT_037436.4` + and `NT_037436.4` -, read bases 1 to 4,098, 1 to 4,106, 4,093 to 27,866, 1 to 4,098, 1 to 4,098, 1 to 4,098, 1 to 4,098. **[ran]**
- `SRR10238607.774783` (`crossed`): 1 record on `NT_033777.3` +, read bases 1 to 25,613. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 2 direct examples have `29M4I4M5I27M`, and those of the 3 others have `16M38D6M`, `25M34D1M`, `29D31M` (none in both); the number of genome records by mate: not the same in the two groups; the contigs of the genome records: not the same in the two groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

#### Line 148: `CG12101`, `NC_004354.4`, 11,111,412 to 11,111,474 (`draw`, `underhalf`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 335 | 335 | 139 | 139 | 196 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 335 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | 194 | 57.9% |
| `direct` | none | . | 0 | 0 | 5+ | 139 | 41.5% |
| `possible_shift` | after | . | 1 | 0 | 5+ | 1 | 0.3% |
| `possible_shift` | before | . | 2 | 0 | 5+ | 1 | 0.3% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+. It has 194 of the 335 molecules (57.9%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]**

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 670 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | `elsewhere` | 388 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 278 |
| `possible_shift` | after | . | 1 | 0 | 5+ | `elsewhere` | 2 |
| `possible_shift` | before | . | 2 | 0 | 5+ | `elsewhere` | 2 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 139 |
| `possible_shift` | `another_contig` | 196 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 335 molecules, 335 have five aligned bases on each side on a row that counts, 139 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 2 `direct`, 3 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.1045190` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819030 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `possible_shift` | + | 215 to 1,784 | 267 to 1,836 | 20,305 | 266, 18469 | `13M1I16M1D4M1I26M` |
| `SRR10238607.303892` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819058 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `possible_shift` | - | 215 to 1,784 | 12,632 to 14,201 | 20,986 | 6785, 12631 | `13M1I16M1D4M1I26M` |
| `SRR10238607.468786` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819073 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `possible_shift` | - | 215 to 1,784 | 18,931 to 20,499 | 22,961 | 2462, 18930 | `13M1I16M1D4M1I26M` |
| `SRR10238607.452743` | `direct` | drawn, 11,111,412 to 11,111,474 | 1819153 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `direct` | + | 222 to 1,783 | 24,896 to 26,459 | 26,638 | 24895, 179 | `9M1D3M2D5M1D3M4I3M3I5M3D25M` |
| `SRR10238607.524858` | `direct` | drawn, 11,111,412 to 11,111,474 | 1819222 | 0 | `lcl|NC_004354.4_mrna_NM_078560.3_2863` | 2 | `direct` | - | 222 to 1,783 | 3,444 to 5,006 | 24,222 | 19216, 3443 | `9M1D3M2D5M1D3M4I3M3I5M3D25M` |
| `SRR10238607.1045190` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819523 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `possible_shift` | + | 186 to 1,755 | 267 to 1,836 | 20,305 | 266, 18469 | `13M1I16M1D4M1I26M` |
| `SRR10238607.303892` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819551 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `possible_shift` | - | 186 to 1,755 | 12,632 to 14,201 | 20,986 | 6785, 12631 | `13M1I16M1D4M1I26M` |
| `SRR10238607.468786` | `possible_shift` | drawn, 11,111,412 to 11,111,474 | 1819566 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `possible_shift` | - | 186 to 1,755 | 18,931 to 20,499 | 22,961 | 2462, 18930 | `13M1I16M1D4M1I26M` |
| `SRR10238607.452743` | `direct` | drawn, 11,111,412 to 11,111,474 | 1819646 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `direct` | + | 193 to 1,754 | 24,896 to 26,459 | 26,638 | 24895, 179 | `9M1D3M2D5M1D3M4I3M3I5M3D25M` |
| `SRR10238607.524858` | `direct` | drawn, 11,111,412 to 11,111,474 | 1819715 | 0 | `lcl|NC_004354.4_mrna_NM_167266.1_2864` | 2 | `direct` | - | 193 to 1,754 | 3,444 to 5,006 | 24,222 | 19216, 3443 | `9M1D3M2D5M1D3M4I3M3I5M3D25M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `9M1D3M2D5M1D3M4I3M3I5M3D25M` (4 rows); `possible_shift`: `13M1I16M1D4M1I26M` (6 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.1045190` | 0 | 21091 | `NT_033779.5` | 5,668,758 to 5,689,072 | + | 2 to 20,305 | 20,305 | 60 | primary |
| `SRR10238607.303892` | 0 | 21028 | `NT_033779.5` | 5,662,236 to 5,683,225 | - | 1 to 20,986 | 20,986 | 60 | primary |
| `SRR10238607.452743` | 0 | 19081 | `NT_033779.5` | 703,643 to 730,314 | + | 1 to 26,638 | 26,638 | 60 | primary |
| `SRR10238607.468786` | 0 | 21073 | `NT_033779.5` | 5,666,564 to 5,689,557 | - | 1 to 22,961 | 22,961 | 60 | primary |
| `SRR10238607.524858` | 0 | 19096 | `NT_033779.5` | 709,336 to 733,576 | - | 1 to 24,222 | 24,222 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.1045190` (`possible_shift`): 1 record on `NT_033779.5` +, read bases 2 to 20,305. **[ran]**
- `SRR10238607.452743` (`direct`): 1 record on `NT_033779.5` +, read bases 1 to 26,638. **[ran]**
- `SRR10238607.524858` (`direct`): 1 record on `NT_033779.5` -, read bases 1 to 24,222. **[ran]**
- `SRR10238607.303892` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 20,986. **[ran]**
- `SRR10238607.468786` (`possible_shift`): 1 record on `NT_033779.5` -, read bases 1 to 22,961. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 2 direct examples have `9M1D3M2D5M1D3M4I3M3I5M3D25M`, and those of the 3 others have `13M1I16M1D4M1I26M` (none in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: the same sets of values in both groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)
