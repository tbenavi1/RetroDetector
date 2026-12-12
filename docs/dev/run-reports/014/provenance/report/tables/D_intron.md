#### Line 669: `CG32602`, `NC_004354.4`, 14,282,191 to 14,282,248 (`singleton`, `joint`), the pairs of ISO1

**The molecules by class** (`short/joint.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 599 | 585 | 0 | 0 | 0 | 426 | 159 | 14 |

**What the records do at the junction, by molecule** (`short/joint.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 599 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `crossed` | both | D | 21 | 0 | 0 | 424 | 70.8% |
| `other` | none | . | 0 | 0 | 3 | 115 | 19.2% |
| `other` | before | . | 14 | 0 | 0 | 35 | 5.8% |
| `left_out` | both | D | 21 | 0 | 0 | 7 | 1.2% |
| `other` | mixed | mixed | mixed | mixed | mixed | 4 | 0.7% |
| `other` | before | . | 21 | 0 | 0 | 3 | 0.5% |
| `left_out` | mixed | mixed | mixed | mixed | mixed | 3 | 0.5% |
| `left_out` | none | . | 0 | 0 | 3 | 3 | 0.5% |
| `crossed` | both | D | 6 | 0 | 4 | 1 | 0.2% |
| `crossed` | mixed | mixed | mixed | mixed | mixed | 1 | 0.2% |
| `other` | before | . | 20 | 0 | 0 | 1 | 0.2% |
| `other` | none | . | 0 | 0 | 2 | 1 | 0.2% |
| `left_out` | both | D | 6 | 0 | 5+ | 1 | 0.2% |

The pattern with the most molecules: class `crossed`: both bases lack a read base, crossed by `D`, gap 21, 0 read bases inserted between the two bases, smaller flank 0. It has 424 of the 599 molecules (70.8%), so **one pattern holds most molecules of the intron**. 8 molecules are `mixed`. **[ran]** A common pattern of the class `crossed` is no sign of a shift. **[read]** (the specification)

**The same by row** (`short/joint.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 757 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `crossed` | both | D | 21 | 0 | 0 | `elsewhere` | 508 |
| `other` | none | . | 0 | 0 | 3 | `elsewhere` | 173 |
| `other` | before | . | 14 | 0 | 0 | `elsewhere` | 49 |
| `left_out` | both | D | 21 | 0 | 0 | `parent_with_intron` | 13 |
| `left_out` | none | . | 0 | 0 | 3 | `parent_with_intron` | 6 |
| `other` | before | . | 21 | 0 | 0 | `elsewhere` | 3 |
| `crossed` | both | D | 18 | 0 | 0 | `elsewhere` | 1 |
| `crossed` | both | D | 6 | 0 | 4 | `elsewhere` | 1 |
| `other` | before | . | 20 | 0 | 0 | `elsewhere` | 1 |
| `other` | none | . | 0 | 0 | 2 | `elsewhere` | 1 |
| `left_out` | both | D | 6 | 0 | 5+ | `parent_with_intron` | 1 |

**Where the two read bases lie, by molecule** (`short/joint.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `crossed` | `gene_contig` | 426 |
| `other` | `gene_contig` | 159 |
| `left_out` | `gene_contig` | 14 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`short/joint.summary.json`): of the 599 molecules, 0 have five aligned bases on each side on a row that counts, 161 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`short/joint.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`short/joint.examples.tsv`): 5 molecules, chosen by the script: 2 `crossed`, 3 `other`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`short/joint.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10728584.466855` | `other` | drawn, 14,282,191 to 14,282,248 | 978885 | 2 | `NM_001382061.1` | 2 | `other` | + | 4,267 to 4,437 | 1 to 150 | 150 | 0, 0 | `6M7D3M14D30M` |
| `SRR10728584.2679201` | `other` | drawn, 14,282,191 to 14,282,248 | 5672463 | 1 | `NM_001382061.1` | 2 | `other` | - | 4,214 to 4,384 | 1 to 150 | 150 | 0, 0 | `6M21D33M` |
| `SRR10728584.7884587` | `other` | drawn, 14,282,191 to 14,282,248 | 16761070 | 2 | `NM_001382061.1` | 2 | `other` | - | 4,249 to 4,419 | 1 to 150 | 150 | 0, 0 | `6M7D3M14D30M` |
| `SRR10728584.11282674` | `crossed` | drawn, 14,282,191 to 14,282,248 | 24007145 | 1 | `NM_001382061.1` | 2 | `crossed` | + | 4,239 to 4,409 | 1 to 150 | 150 | 0, 0 | `26M21D13M` |
| `SRR10728584.11282674` | `crossed` | drawn, 14,282,191 to 14,282,248 | 24007188 | 2 | `NM_001382061.1` | 2 | `crossed` | - | 4,249 to 4,419 | 1 to 150 | 150 | 0, 0 | `26M21D13M` |
| `SRR10728584.23050073` | `crossed` | drawn, 14,282,191 to 14,282,248 | 49036893 | 2 | `NM_001382061.1` | 2 | `crossed` | + | 4,246 to 4,416 | 1 to 150 | 150 | 0, 0 | `26M21D13M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `crossed`: `26M21D13M` (3 rows); `other`: `6M7D3M14D30M` (2 rows), `6M21D33M` (1 row). **[ran]**

Every genome record of the examples (`short/joint.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10728584.11282674` | 1 | 29149 | `NC_004354.4` | 14,279,129 to 14,279,278 | + | 1 to 150 | 150 | 48 | primary |
| `SRR10728584.11282674` | 2 | 29150 | `NC_004354.4` | 14,279,139 to 14,279,288 | - | 1 to 150 | 150 | 47 | primary |
| `SRR10728584.23050073` | 1 | 59960 | `NC_004354.4` | 14,280,270 to 14,280,419 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.23050073` | 2 | 59961 | `NC_004354.4` | 14,280,033 to 14,280,142 | + | 1 to 110 | 150 | 47 | primary |
| `SRR10728584.2679201` | 1 | 7046 | `NC_004354.4` | 14,278,246 to 14,278,395 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.2679201` | 2 | 7047 | `NC_004354.4` | 14,277,983 to 14,278,132 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.466855` | 1 | 1294 | `NC_004354.4` | 14,283,455 to 14,283,604 | - | 1 to 150 | 150 | 4 | primary |
| `SRR10728584.466855` | 2 | 1295 | `NC_004354.4` | 14,282,624 to 14,282,773 | + | 1 to 150 | 150 | 48 | primary |
| `SRR10728584.7884587` | 1 | 20524 | `NC_004354.4` | 14,285,656 to 14,285,805 | + | 1 to 150 | 150 | 18 | primary |
| `SRR10728584.7884587` | 2 | 20525 | `NC_004354.4` | 14,285,688 to 14,285,837 | - | 1 to 150 | 150 | 15 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10728584.11282674` (`crossed`): mate 1: 1 record on `NC_004354.4` +, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` -, read bases 1 to 150. **[ran]**
- `SRR10728584.7884587` (`other`): mate 1: 1 record on `NC_004354.4` +, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` -, read bases 1 to 150. **[ran]**
- `SRR10728584.23050073` (`crossed`): mate 1: 1 record on `NC_004354.4` -, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` +, read bases 1 to 110. **[ran]**
- `SRR10728584.466855` (`other`): mate 1: 1 record on `NC_004354.4` -, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` +, read bases 1 to 150. **[ran]**
- `SRR10728584.2679201` (`other`): mate 1: 1 record on `NC_004354.4` -, read bases 1 to 150; mate 2: 1 record on `NC_004354.4` +, read bases 1 to 150. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**
