#### Line 842: `CG40196`, `NT_033778.4`, 1,516,662 to 1,521,331 (`draw`, `boundary`), the pairs of ISO1

**The molecules by class** (`short/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 120 | 120 | 0 | 0 | 120 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`short/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 120 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 5 | 0 | 5+ | 120 | 100.0% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 5, 0 read bases inserted between the two bases, smaller flank 5+. It has 120 of the 120 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`short/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 656 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 5 | 0 | 5+ | `parent_without_intron` | 516 |
| `possible_shift` | before | . | 5 | 0 | 5+ | `not_aligned` | 140 |

**Where the two read bases lie, by molecule** (`short/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `gene_contig` | 86 |
| `possible_shift` | `unplaced` | 23 |
| `possible_shift` | `conflicting` | 11 |

**Other sites:** none. For this intron there is no other qualifying site with rows in these tables, which is not the same as no other annotated intron. Question 2 has no answer here. **[ran]**

**The two halves of the condition** (`short/inspect.summary.json`): of the 120 molecules, 120 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`short/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`short/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`short/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435547 | 1 | `NM_001015167.3` | 2 | `possible_shift` | + | 206 to 360 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435548 | 1 | `NM_001015168.4` | 1 | `possible_shift` | + | 336 to 490 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435549 | 1 | `NM_001110544.3` | 2 | `possible_shift` | + | 318 to 472 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435550 | 1 | `NM_001170411.1` | 2 | `possible_shift` | + | 153 to 307 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435552 | 2 | `NM_001015167.3` | 2 | `possible_shift` | - | 219 to 369 | 5 to 150 | 150 | 0, 4 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435553 | 2 | `NM_001170411.1` | 2 | `possible_shift` | - | 166 to 316 | 5 to 150 | 150 | 0, 4 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435554 | 2 | `NM_001110544.3` | 2 | `possible_shift` | - | 331 to 481 | 5 to 150 | 150 | 0, 4 | `25M5D30M` |
| `SRR10728584.12899135` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 27435555 | 2 | `NM_001015168.4` | 1 | `possible_shift` | - | 349 to 499 | 5 to 150 | 150 | 0, 4 | `25M5D30M` |
| `SRR10728584.19739253` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 42030322 | 2 | `NM_001170411.1` | 2 | `possible_shift` | + | 154 to 308 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.19739253` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 42030323 | 2 | `NM_001015167.3` | 2 | `possible_shift` | + | 207 to 361 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.19739253` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 42030324 | 2 | `NM_001015168.4` | 1 | `possible_shift` | + | 337 to 491 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.19739253` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 42030325 | 2 | `NM_001110544.3` | 2 | `possible_shift` | + | 319 to 473 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478726 | 1 | `NM_001170411.1` | 2 | `possible_shift` | + | 171 to 313 | 1 to 138 | 150 | 0, 12 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478727 | 1 | `NM_001110544.3` | 2 | `possible_shift` | + | 336 to 478 | 1 to 138 | 150 | 0, 12 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478728 | 1 | `NM_001015168.4` | 1 | `possible_shift` | + | 354 to 496 | 1 to 138 | 150 | 0, 12 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478729 | 1 | `NM_001015167.3` | 2 | `possible_shift` | + | 224 to 366 | 1 to 138 | 150 | 0, 12 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478731 | 2 | `NM_001015168.4` | 1 | `possible_shift` | - | 354 to 496 | 1 to 138 | 150 | 12, 0 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478732 | 2 | `NM_001110544.3` | 2 | `possible_shift` | - | 336 to 478 | 1 to 138 | 150 | 12, 0 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478733 | 2 | `NM_001170411.1` | 2 | `possible_shift` | - | 171 to 313 | 1 to 138 | 150 | 12, 0 | `25M5D30M` |
| `SRR10728584.22787468` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 48478734 | 2 | `NM_001015167.3` | 2 | `possible_shift` | - | 224 to 366 | 1 to 138 | 150 | 12, 0 | `25M5D30M` |
| `SRR10728584.38624751` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 82172836 | 1 | `NM_001170411.1` | 2 | `possible_shift` | - | 157 to 311 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.38624751` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 82172837 | 1 | `NM_001110544.3` | 2 | `possible_shift` | - | 322 to 476 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.38624751` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 82172838 | 1 | `NM_001015168.4` | 1 | `possible_shift` | - | 340 to 494 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.38624751` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 82172839 | 1 | `NM_001015167.3` | 2 | `possible_shift` | - | 210 to 364 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616421 | 1 | `NM_001015168.4` | 1 | `possible_shift` | + | 377 to 531 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616422 | 1 | `NM_001110544.3` | 2 | `possible_shift` | + | 359 to 513 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616423 | 1 | `NM_001015167.3` | 2 | `possible_shift` | + | 247 to 401 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616424 | 1 | `NM_001170411.1` | 2 | `possible_shift` | + | 194 to 348 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616426 | 2 | `NM_001110544.3` | 2 | `possible_shift` | - | 397 to 551 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616427 | 2 | `NM_001170411.1` | 2 | `possible_shift` | - | 232 to 386 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616428 | 2 | `NM_001015167.3` | 2 | `possible_shift` | - | 285 to 439 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |
| `SRR10728584.39770036` | `possible_shift` | drawn, 1,516,662 to 1,521,331 | 84616429 | 2 | `NM_001015168.4` | 1 | `possible_shift` | - | 415 to 569 | 1 to 150 | 150 | 0, 0 | `25M5D30M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `25M5D30M` (32 rows). **[ran]**

Every genome record of the examples (`short/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10728584.12899135` | 1 | 33524 | `NT_033778.4` | 1,521,333 to 1,521,445 | - | 1 to 113 | 150 | 60 | primary |
| `SRR10728584.12899135` | 1 | 33525 | `NT_033778.4` | 1,516,621 to 1,516,662 | - | 109 to 150 | 150 | 60 | supplementary |
| `SRR10728584.12899135` | 2 | 33526 | `NT_033778.4` | 1,521,333 to 1,521,432 | + | 51 to 150 | 150 | 60 | primary |
| `SRR10728584.12899135` | 2 | 33527 | `NT_033778.4` | 1,516,612 to 1,516,662 | + | 5 to 55 | 150 | 60 | supplementary |
| `SRR10728584.19739253` | 1 | 51272 | `NT_033778.4` | 1,516,514 to 1,516,663 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.19739253` | 2 | 51273 | `NT_033778.4` | 1,521,333 to 1,521,444 | - | 1 to 112 | 150 | 60 | primary |
| `SRR10728584.19739253` | 2 | 51274 | `NT_033778.4` | 1,516,620 to 1,516,662 | - | 108 to 150 | 150 | 60 | supplementary |
| `SRR10728584.22787468` | 1 | 59245 | `NT_033778.4` | 1,521,333 to 1,521,427 | - | 1 to 95 | 150 | 60 | primary |
| `SRR10728584.22787468` | 1 | 59246 | `NT_033778.4` | 1,516,615 to 1,516,662 | - | 91 to 138 | 150 | 60 | supplementary |
| `SRR10728584.22787468` | 2 | 59247 | `NT_033778.4` | 1,521,333 to 1,521,427 | + | 44 to 138 | 150 | 60 | primary |
| `SRR10728584.22787468` | 2 | 59248 | `NT_033778.4` | 1,516,615 to 1,516,662 | + | 1 to 48 | 150 | 60 | supplementary |
| `SRR10728584.38624751` | 1 | 100892 | `NT_033778.4` | 1,521,333 to 1,521,441 | + | 42 to 150 | 150 | 60 | primary |
| `SRR10728584.38624751` | 1 | 100893 | `NT_033778.4` | 1,516,617 to 1,516,662 | + | 1 to 46 | 150 | 60 | supplementary |
| `SRR10728584.38624751` | 2 | 100894 | `NT_033778.4` | 1,521,333 to 1,521,478 | - | 1 to 146 | 150 | 60 | primary |
| `SRR10728584.39770036` | 1 | 103871 | `NT_033778.4` | 1,516,580 to 1,516,662 | - | 68 to 150 | 150 | 60 | primary |
| `SRR10728584.39770036` | 1 | 103872 | `NT_033778.4` | 1,521,333 to 1,521,404 | - | 1 to 72 | 150 | 60 | supplementary |
| `SRR10728584.39770036` | 2 | 103873 | `NT_033778.4` | 1,516,542 to 1,516,662 | + | 1 to 121 | 150 | 60 | primary |
| `SRR10728584.39770036` | 2 | 103874 | `NT_033778.4` | 1,521,333 to 1,521,366 | + | 117 to 150 | 150 | 60 | supplementary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10728584.12899135` (`possible_shift`): mate 1: 2 records on `NT_033778.4` -, read bases 1 to 113, 109 to 150; mate 2: 2 records on `NT_033778.4` +, read bases 51 to 150, 5 to 55. **[ran]**
- `SRR10728584.22787468` (`possible_shift`): mate 1: 2 records on `NT_033778.4` -, read bases 1 to 95, 91 to 138; mate 2: 2 records on `NT_033778.4` +, read bases 44 to 138, 1 to 48. **[ran]**
- `SRR10728584.39770036` (`possible_shift`): mate 1: 2 records on `NT_033778.4` -, read bases 68 to 150, 1 to 72; mate 2: 2 records on `NT_033778.4` +, read bases 1 to 121, 117 to 150. **[ran]**
- `SRR10728584.38624751` (`possible_shift`): mate 1: 2 records on `NT_033778.4` +, read bases 42 to 150, 1 to 46; mate 2: 1 record on `NT_033778.4` -, read bases 1 to 146. **[ran]**
- `SRR10728584.19739253` (`possible_shift`): mate 1: 1 record on `NT_033778.4` +, read bases 1 to 150; mate 2: 2 records on `NT_033778.4` -, read bases 1 to 112, 108 to 150. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

**Beside itself in part L,** line 842. On the long reads the pattern with the most molecules is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 5, 0 read bases inserted between the two bases, smaller flank 5+, with 373 of 376 molecules (99.2%). On the pairs of ISO1 it is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 5, 0 read bases inserted between the two bases, smaller flank 5+, with 120 of 120 molecules (100.0%). **The same pattern in both samples.** **[ran]** The two samples have no molecule in common, and no molecule of one is set beside a molecule of the other. **[read]** (the specification)

#### Line 480: `CG2033`, `NC_004354.4`, 13,337,540 to 13,337,602 (`targeted`, `boundary`), the pairs of ISO1

**The molecules by class** (`short/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 58 | 58 | 1 | 1 | 57 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`short/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 58 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 4 | 0 | 5+ | 57 | 98.3% |
| `direct` | none | . | 0 | 0 | 5+ | 1 | 1.7% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 4, 0 read bases inserted between the two bases, smaller flank 5+. It has 57 of the 58 molecules (98.3%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`short/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 84 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 4 | 0 | 5+ | `elsewhere` | 80 |
| `possible_shift` | before | . | 4 | 0 | 5+ | `not_aligned` | 3 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 1 |

**Where the two read bases lie, by molecule** (`short/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 1 |
| `possible_shift` | `another_contig` | 54 |
| `possible_shift` | `conflicting` | 3 |

**Each other site, by its relation** (`short/inspect.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron: **[ran]**

| Relation | Site start | Site end | Start offset | End offset | Molecules | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` | `shared_with_drawn` | `direct_at_both` | `direct_here_and_not_at_drawn` | Of those, without an inserted base | Of those, by a mate with a row at the drawn intron |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `context` | 13,336,380 | 13,337,504 | -1160 | -98 | 56 | 56 | 56 | 0 | 0 | 0 | 0 | 48 | 1 | 47 | 47 | 45 |
| `candidate` | 13,337,540 | 13,337,606 | 0 | 4 | 59 | 59 | 59 | 0 | 0 | 0 | 0 | 58 | 1 | 57 | 57 | 57 |
| `candidate` | 13,337,540 | 13,337,610 | 0 | 8 | 38 | 38 | 1 | 0 | 0 | 0 | 0 | 38 | 0 | 38 | 1 | 38 |

The site at 13,336,380 to 13,337,504 is **context**: a neighbor, and no other boundary for the drawn intron. It ends before the drawn intron begins, with 35 bases between the two. A molecule that the two share says nothing about the drawn boundary. **[ran]**

**The distinct molecules** (`short/inspect.candidates.tsv`): of the 58 molecules of the drawn intron, 57 are not direct there. Of those, 57 also meet the direct criterion at a candidate, 57 at a candidate without an inserted base, 38 at more than one candidate, and 0 at a context site and no candidate. **[ran]**

**38 molecules are direct at two candidates: a tie.** The script does not break it, and neither does this report. No site is chosen for them. **[ran]**

**The two halves of the condition** (`short/inspect.summary.json`): of the 58 molecules, 58 have five aligned bases on each side on a row that counts, 1 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`short/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`short/inspect.examples.tsv`): 5 molecules, chosen by the script: 1 `direct`, 4 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`short/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551570 | 1 | `NM_001169267.2` | 2 | `direct` | + | 8 to 145 | 8 to 145 | 150 | 7, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 26551570 | 1 | `NM_001169267.2` | 1 | `direct` | + | 8 to 145 | 8 to 145 | 150 | 7, 5 | `55M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551571 | 1 | `NM_167360.3` | 2 | `direct` | + | 8 to 149 | 8 to 145 | 150 | 7, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 26551571 | 1 | `NM_167360.3` | 1 | `possible_shift` | + | 8 to 149 | 8 to 145 | 150 | 7, 5 | `25M4D30M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551572 | 1 | `NM_167362.3` | 2 | `direct` | + | 75 to 208 | 8 to 145 | 150 | 7, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 26551572 | 1 | `NM_167362.3` | 1 | `direct` | + | 75 to 208 | 8 to 145 | 150 | 7, 5 | `21M4I30M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551573 | 1 | `NM_079970.6` | 1 | `direct` | + | 100 to 212 | 33 to 145 | 150 | 32, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551574 | 1 | `NM_167363.3` | 1 | `direct` | + | 100 to 212 | 33 to 145 | 150 | 32, 5 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551575 | 2 | `NM_001169267.2` | 2 | `direct` | - | 8 to 147 | 1 to 140 | 150 | 10, 0 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 26551575 | 2 | `NM_001169267.2` | 1 | `direct` | - | 8 to 147 | 1 to 140 | 150 | 10, 0 | `55M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551576 | 2 | `NM_167360.3` | 2 | `direct` | - | 8 to 151 | 1 to 140 | 150 | 10, 0 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 26551576 | 2 | `NM_167360.3` | 1 | `possible_shift` | - | 8 to 151 | 1 to 140 | 150 | 10, 0 | `25M4D30M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551577 | 2 | `NM_167362.3` | 2 | `direct` | - | 75 to 210 | 1 to 140 | 150 | 10, 0 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 26551577 | 2 | `NM_167362.3` | 1 | `direct` | - | 75 to 210 | 1 to 140 | 150 | 10, 0 | `21M4I30M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551578 | 2 | `NM_167363.3` | 1 | `direct` | - | 100 to 214 | 1 to 115 | 150 | 35, 0 | `60M` |
| `SRR10728584.12485870` | `possible_shift` | context, 13,336,380 to 13,337,504 | 26551579 | 2 | `NM_079970.6` | 1 | `direct` | - | 100 to 214 | 1 to 115 | 150 | 35, 0 | `60M` |
| `SRR10728584.17754091` | `possible_shift` | context, 13,336,380 to 13,337,504 | 37816616 | 2 | `NM_001169267.2` | 2 | `direct` | - | 8 to 81 | 1 to 74 | 150 | 76, 0 | `44M` |
| `SRR10728584.17754091` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 37816616 | 2 | `NM_001169267.2` | 1 | `direct` | - | 8 to 81 | 1 to 74 | 150 | 76, 0 | `55M` |
| `SRR10728584.17754091` | `possible_shift` | context, 13,336,380 to 13,337,504 | 37816617 | 2 | `NM_167360.3` | 2 | `direct` | - | 8 to 85 | 1 to 74 | 150 | 76, 0 | `44M` |
| `SRR10728584.17754091` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 37816617 | 2 | `NM_167360.3` | 1 | `possible_shift` | - | 8 to 85 | 1 to 74 | 150 | 76, 0 | `25M4D30M` |
| `SRR10728584.22108334` | `possible_shift` | context, 13,336,380 to 13,337,504 | 47038721 | 1 | `NM_001169267.2` | 2 | `direct` | - | 8 to 84 | 1 to 77 | 150 | 73, 0 | `47M` |
| `SRR10728584.22108334` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 47038721 | 1 | `NM_001169267.2` | 1 | `direct` | - | 8 to 84 | 1 to 77 | 150 | 73, 0 | `55M` |
| `SRR10728584.22108334` | `possible_shift` | context, 13,336,380 to 13,337,504 | 47038722 | 1 | `NM_167360.3` | 2 | `direct` | - | 8 to 88 | 1 to 77 | 150 | 73, 0 | `47M` |
| `SRR10728584.22108334` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 47038722 | 1 | `NM_167360.3` | 1 | `possible_shift` | - | 8 to 88 | 1 to 77 | 150 | 73, 0 | `25M4D30M` |
| `SRR10728584.22108334` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 47038723 | 2 | `NM_001169267.2` | 1 | `direct` | + | 8 to 63 | 95 to 150 | 150 | 94, 0 | `55M` |
| `SRR10728584.22108334` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 47038724 | 2 | `NM_167360.3` | 1 | `possible_shift` | + | 8 to 67 | 95 to 150 | 150 | 94, 0 | `25M4D30M` |
| `SRR10728584.22109918` | `direct` | context, 13,336,380 to 13,337,504 | 47042340 | 1 | `NM_001169267.2` | 2 | `direct` | - | 8 to 84 | 1 to 77 | 150 | 73, 0 | `47M` |
| `SRR10728584.22109918` | `direct` | candidate, 13,337,540 to 13,337,606 | 47042340 | 1 | `NM_001169267.2` | 1 | `direct` | - | 8 to 84 | 1 to 77 | 150 | 73, 0 | `55M` |
| `SRR10728584.22109918` | `direct` | context, 13,336,380 to 13,337,504 | 47042341 | 1 | `NM_167360.3` | 2 | `direct` | - | 8 to 88 | 1 to 77 | 150 | 73, 0 | `47M` |
| `SRR10728584.22109918` | `direct` | drawn, 13,337,540 to 13,337,602 | 47042341 | 1 | `NM_167360.3` | 1 | `possible_shift` | - | 8 to 88 | 1 to 77 | 150 | 73, 0 | `25M4D30M` |
| `SRR10728584.22109918` | `direct` | candidate, 13,337,540 to 13,337,606 | 47042342 | 2 | `NM_001169267.2` | 1 | `direct` | + | 8 to 63 | 95 to 150 | 150 | 94, 0 | `55M` |
| `SRR10728584.22109918` | `direct` | drawn, 13,337,540 to 13,337,602 | 47042343 | 2 | `NM_167360.3` | 1 | `direct` | + | 8 to 67 | 95 to 150 | 150 | 94, 0 | `24M4D31M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940540 | 1 | `NM_001169267.2` | 2 | `direct` | + | 8 to 99 | 59 to 150 | 150 | 58, 0 | `60M` |
| `SRR10728584.30988496` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 65940540 | 1 | `NM_001169267.2` | 1 | `direct` | + | 8 to 99 | 59 to 150 | 150 | 58, 0 | `55M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940541 | 1 | `NM_167360.3` | 2 | `direct` | + | 8 to 103 | 59 to 150 | 150 | 58, 0 | `60M` |
| `SRR10728584.30988496` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 65940541 | 1 | `NM_167360.3` | 1 | `possible_shift` | + | 8 to 103 | 59 to 150 | 150 | 58, 0 | `25M4D30M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940542 | 1 | `NM_167362.3` | 2 | `direct` | + | 75 to 162 | 59 to 150 | 150 | 58, 0 | `60M` |
| `SRR10728584.30988496` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 65940542 | 1 | `NM_167362.3` | 1 | `direct` | + | 75 to 162 | 59 to 150 | 150 | 58, 0 | `21M4I30M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940543 | 1 | `NM_079970.6` | 1 | `direct` | + | 100 to 166 | 84 to 150 | 150 | 83, 0 | `60M` |
| `SRR10728584.30988496` | `possible_shift` | context, 13,336,380 to 13,337,504 | 65940544 | 1 | `NM_167363.3` | 1 | `direct` | + | 100 to 166 | 84 to 150 | 150 | 83, 0 | `60M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `24M4D31M` (1 row); `possible_shift`: `25M4D30M` (7 rows). **[ran]**

Every genome record of the examples (`short/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10728584.12485870` | 1 | 32463 | `NT_033778.4` | 10,821,744 to 10,821,888 | + | 1 to 145 | 150 | 60 | primary |
| `SRR10728584.12485870` | 2 | 32464 | `NT_033778.4` | 10,821,743 to 10,821,890 | - | 1 to 148 | 150 | 60 | primary |
| `SRR10728584.17754091` | 1 | 46130 | `NT_033778.4` | 10,821,633 to 10,821,782 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.17754091` | 2 | 46131 | `NT_033778.4` | 10,821,675 to 10,821,824 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.22108334` | 1 | 57473 | `NT_033778.4` | 10,821,678 to 10,821,827 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.22108334` | 2 | 57474 | `NT_033778.4` | 10,821,657 to 10,821,806 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.22109918` | 1 | 57483 | `NT_033778.4` | 10,821,678 to 10,821,827 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.22109918` | 2 | 57484 | `NT_033778.4` | 10,821,657 to 10,821,806 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.30988496` | 1 | 81272 | `NT_033778.4` | 10,821,693 to 10,821,842 | + | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.30988496` | 2 | 81273 | `NT_033778.4` | 10,821,852 to 10,822,001 | - | 1 to 150 | 150 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10728584.12485870` (`possible_shift`): mate 1: 1 record on `NT_033778.4` +, read bases 1 to 145; mate 2: 1 record on `NT_033778.4` -, read bases 1 to 148. **[ran]**
- `SRR10728584.22109918` (`direct`): mate 1: 1 record on `NT_033778.4` -, read bases 1 to 150; mate 2: 1 record on `NT_033778.4` +, read bases 1 to 150. **[ran]**
- `SRR10728584.22108334` (`possible_shift`): mate 1: 1 record on `NT_033778.4` -, read bases 1 to 150; mate 2: 1 record on `NT_033778.4` +, read bases 1 to 150. **[ran]**
- `SRR10728584.17754091` (`possible_shift`): mate 1: 1 record on `NT_033778.4` +, read bases 1 to 150; mate 2: 1 record on `NT_033778.4` -, read bases 1 to 150. **[ran]**
- `SRR10728584.30988496` (`possible_shift`): mate 1: 1 record on `NT_033778.4` +, read bases 1 to 150; mate 2: 1 record on `NT_033778.4` -, read bases 1 to 150. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 1 direct example have `24M4D31M`, `25M4D30M`, and those of the 4 others have `25M4D30M` (1 of these is in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: the same sets of values in both groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

**Beside itself in part L,** line 480. On the long reads the pattern with the most molecules is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 4, 0 read bases inserted between the two bases, smaller flank 5+, with 164 of 166 molecules (98.8%). On the pairs of ISO1 it is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 4, 0 read bases inserted between the two bases, smaller flank 5+, with 57 of 58 molecules (98.3%). **The same pattern in both samples.** **[ran]** The two samples have no molecule in common, and no molecule of one is set beside a molecule of the other. **[read]** (the specification)

**The other sites in the two samples:** on the long reads, candidate at 13,337,540 to 13,337,606, candidate at 13,337,540 to 13,337,610, context at 13,336,380 to 13,337,504. On the pairs, candidate at 13,337,540 to 13,337,606, candidate at 13,337,540 to 13,337,610, context at 13,336,380 to 13,337,504. **The same candidates and context sites.** **[ran]**

The same sites, each within its sample: **[ran]**

| Relation | Site | Long reads: molecules | `direct` | Without an inserted base | `direct_here_and_not_at_drawn` | Pairs: molecules | `direct` | Without an inserted base | `direct_here_and_not_at_drawn` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `context` | 13,336,380 to 13,337,504 | 166 | 166 | 166 | 165 | 56 | 56 | 56 | 47 |
| `candidate` | 13,337,540 to 13,337,606 | 166 | 166 | 166 | 165 | 59 | 59 | 59 | 57 |
| `candidate` | 13,337,540 to 13,337,610 | 166 | 166 | 1 | 165 | 38 | 38 | 1 | 38 |

**Direct at another site by which mate** (`short/inspect.sites.tsv`): at the context 13,336,380 to 13,337,504, 47 pairs are direct there and not at the drawn intron, 45 of them by a mate that also has a row at the drawn intron and 2 by the other mate only; at the candidate 13,337,540 to 13,337,606, 57 pairs are direct there and not at the drawn intron, 57 of them by a mate that also has a row at the drawn intron and 0 by the other mate only; at the candidate 13,337,540 to 13,337,610, 38 pairs are direct there and not at the drawn intron, 38 of them by a mate that also has a row at the drawn intron and 0 by the other mate only. **[ran]**

#### Line 533: `CG3019`, `NC_004354.4`, 1,033,408 to 1,040,986 (`targeted`, `boundary`), the pairs of ISO1

**The molecules by class** (`short/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 46 | 46 | 0 | 0 | 46 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`short/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 46 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | 46 | 100.0% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+. It has 46 of the 46 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`short/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 124 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | `parent_without_intron` | 74 |
| `possible_shift` | before | . | 1 | 0 | 5+ | `not_aligned` | 50 |

**Where the two read bases lie, by molecule** (`short/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `gene_contig` | 23 |
| `possible_shift` | `unplaced` | 14 |
| `possible_shift` | `conflicting` | 9 |

**Each other site, by its relation** (`short/inspect.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron: **[ran]**

| Relation | Site start | Site end | Start offset | End offset | Molecules | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` | `shared_with_drawn` | `direct_at_both` | `direct_here_and_not_at_drawn` | Of those, without an inserted base | Of those, by a mate with a row at the drawn intron |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `candidate` | 1,033,402 | 1,040,981 | -6 | -5 | 46 | 46 | 46 | 0 | 0 | 0 | 0 | 44 | 0 | 44 | 44 | 44 |

**The distinct molecules** (`short/inspect.candidates.tsv`): of the 46 molecules of the drawn intron, 46 are not direct there. Of those, 44 also meet the direct criterion at a candidate, 44 at a candidate without an inserted base, 0 at more than one candidate, and 0 at a context site and no candidate. **[ran]**

No molecule that is not direct at the drawn intron is direct at more than one candidate: there is no tie. **[ran]**

**The two halves of the condition** (`short/inspect.summary.json`): of the 46 molecules, 46 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`short/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`short/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`short/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10728584.16580072` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 35298696 | 1 | `NM_001272187.2` | 1 | `direct` | + | 44 to 193 | 1 to 150 | 150 | 0, 0 | `60M` |
| `SRR10728584.16580072` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 35298697 | 1 | `NM_001258528.2` | 1 | `direct` | + | 44 to 193 | 1 to 150 | 150 | 0, 0 | `60M` |
| `SRR10728584.16580072` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 35298698 | 1 | `NM_001258529.2` | 1 | `direct` | + | 44 to 193 | 1 to 150 | 150 | 0, 0 | `60M` |
| `SRR10728584.16580072` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 35298699 | 1 | `NM_057408.6` | 1 | `direct` | + | 44 to 193 | 1 to 150 | 150 | 0, 0 | `60M` |
| `SRR10728584.16580072` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 35298700 | 1 | `NM_206601.3` | 1 | `possible_shift` | + | 44 to 194 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.16580072` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 35298701 | 1 | `NM_206600.3` | 1 | `possible_shift` | + | 44 to 194 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595453 | 1 | `NM_001258529.2` | 1 | `direct` | - | 1 to 128 | 1 to 128 | 150 | 22, 0 | `60M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595454 | 1 | `NM_001272187.2` | 1 | `direct` | - | 1 to 128 | 1 to 128 | 150 | 22, 0 | `60M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595455 | 1 | `NM_001258528.2` | 1 | `direct` | - | 1 to 128 | 1 to 128 | 150 | 22, 0 | `60M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595456 | 1 | `NM_057408.6` | 1 | `direct` | - | 1 to 128 | 1 to 128 | 150 | 22, 0 | `60M` |
| `SRR10728584.29411399` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 62595457 | 1 | `NM_206600.3` | 1 | `possible_shift` | - | 1 to 129 | 1 to 128 | 150 | 22, 0 | `29M1D30M` |
| `SRR10728584.29411399` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 62595458 | 1 | `NM_206601.3` | 1 | `possible_shift` | - | 1 to 129 | 1 to 128 | 150 | 22, 0 | `29M1D30M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595459 | 2 | `NM_001258529.2` | 1 | `direct` | + | 1 to 109 | 42 to 150 | 150 | 41, 0 | `53M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595460 | 2 | `NM_001258528.2` | 1 | `direct` | + | 1 to 109 | 42 to 150 | 150 | 41, 0 | `53M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595461 | 2 | `NM_001272187.2` | 1 | `direct` | + | 1 to 109 | 42 to 150 | 150 | 41, 0 | `53M` |
| `SRR10728584.29411399` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 62595462 | 2 | `NM_057408.6` | 1 | `direct` | + | 1 to 109 | 42 to 150 | 150 | 41, 0 | `53M` |
| `SRR10728584.29411399` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 62595463 | 2 | `NM_206601.3` | 1 | `possible_shift` | + | 1 to 110 | 42 to 150 | 150 | 41, 0 | `29M1D18M` |
| `SRR10728584.29411399` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 62595464 | 2 | `NM_206600.3` | 1 | `possible_shift` | + | 1 to 110 | 42 to 150 | 150 | 41, 0 | `29M1D18M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626769 | 1 | `NM_001272187.2` | 1 | `direct` | + | 63 to 197 | 1 to 135 | 150 | 0, 15 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626770 | 1 | `NM_001258528.2` | 1 | `direct` | + | 63 to 197 | 1 to 135 | 150 | 0, 15 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626771 | 1 | `NM_057408.6` | 1 | `direct` | + | 63 to 197 | 1 to 135 | 150 | 0, 15 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626772 | 1 | `NM_001258529.2` | 1 | `direct` | + | 63 to 197 | 1 to 135 | 150 | 0, 15 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 67626773 | 1 | `NM_206601.3` | 1 | `possible_shift` | + | 63 to 198 | 1 to 135 | 150 | 0, 15 | `29M1D30M` |
| `SRR10728584.31787923` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 67626774 | 1 | `NM_206600.3` | 1 | `possible_shift` | + | 63 to 198 | 1 to 135 | 150 | 0, 15 | `29M1D30M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626775 | 2 | `NM_001258528.2` | 1 | `direct` | - | 63 to 197 | 1 to 135 | 150 | 15, 0 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626776 | 2 | `NM_001272187.2` | 1 | `direct` | - | 63 to 197 | 1 to 135 | 150 | 15, 0 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626777 | 2 | `NM_001258529.2` | 1 | `direct` | - | 63 to 197 | 1 to 135 | 150 | 15, 0 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 67626778 | 2 | `NM_057408.6` | 1 | `direct` | - | 63 to 197 | 1 to 135 | 150 | 15, 0 | `54M` |
| `SRR10728584.31787923` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 67626779 | 2 | `NM_206601.3` | 1 | `possible_shift` | - | 63 to 198 | 1 to 135 | 150 | 15, 0 | `29M1D30M` |
| `SRR10728584.31787923` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 67626780 | 2 | `NM_206600.3` | 1 | `possible_shift` | - | 63 to 198 | 1 to 135 | 150 | 15, 0 | `29M1D30M` |
| `SRR10728584.33093304` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 70389062 | 1 | `NM_206601.3` | 1 | `possible_shift` | - | 78 to 192 | 1 to 114 | 150 | 36, 0 | `14M1D30M` |
| `SRR10728584.33093304` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 70389063 | 1 | `NM_206600.3` | 1 | `possible_shift` | - | 78 to 192 | 1 to 114 | 150 | 36, 0 | `14M1D30M` |
| `SRR10728584.33093304` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 70389068 | 2 | `NM_206600.3` | 1 | `possible_shift` | + | 78 to 193 | 1 to 115 | 150 | 0, 35 | `14M1D30M` |
| `SRR10728584.33093304` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 70389069 | 2 | `NM_206601.3` | 1 | `possible_shift` | + | 78 to 193 | 1 to 115 | 150 | 0, 35 | `14M1D30M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003658 | 1 | `NM_001272187.2` | 1 | `direct` | - | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003659 | 1 | `NM_001258529.2` | 1 | `direct` | - | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003660 | 1 | `NM_057408.6` | 1 | `direct` | - | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003661 | 1 | `NM_001258528.2` | 1 | `direct` | - | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87003662 | 1 | `NM_206601.3` | 1 | `possible_shift` | - | 59 to 209 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.40890283` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87003663 | 1 | `NM_206600.3` | 1 | `possible_shift` | - | 59 to 209 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003664 | 2 | `NM_001258528.2` | 1 | `direct` | + | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003665 | 2 | `NM_001258529.2` | 1 | `direct` | + | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003666 | 2 | `NM_057408.6` | 1 | `direct` | + | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87003667 | 2 | `NM_001272187.2` | 1 | `direct` | + | 59 to 208 | 1 to 150 | 150 | 0, 0 | `58M` |
| `SRR10728584.40890283` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87003668 | 2 | `NM_206601.3` | 1 | `possible_shift` | + | 59 to 209 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |
| `SRR10728584.40890283` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87003669 | 2 | `NM_206600.3` | 1 | `possible_shift` | + | 59 to 209 | 1 to 150 | 150 | 0, 0 | `29M1D30M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `29M1D30M` (12 rows), `14M1D30M` (4 rows), `29M1D18M` (2 rows). **[ran]**

Every genome record of the examples (`short/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10728584.16580072` | 1 | 43091 | `NC_004354.4` | 1,040,982 to 1,041,088 | + | 44 to 150 | 150 | 60 | primary |
| `SRR10728584.16580072` | 1 | 43092 | `NC_004354.4` | 1,033,359 to 1,033,406 | + | 1 to 48 | 150 | 60 | supplementary |
| `SRR10728584.16580072` | 2 | 43093 | `NC_004354.4` | 1,041,059 to 1,041,208 | - | 1 to 150 | 150 | 60 | primary |
| `SRR10728584.29411399` | 1 | 77135 | `NC_004354.4` | 1,033,294 to 1,033,406 | - | 38 to 150 | 150 | 60 | primary |
| `SRR10728584.29411399` | 1 | 77136 | `NC_004354.4` | 1,040,982 to 1,041,023 | - | 1 to 42 | 150 | 60 | supplementary |
| `SRR10728584.29411399` | 2 | 77137 | `NC_004354.4` | 1,033,275 to 1,033,406 | + | 1 to 132 | 150 | 60 | primary |
| `SRR10728584.31787923` | 1 | 83276 | `NC_004354.4` | 1,040,982 to 1,041,092 | + | 25 to 135 | 150 | 60 | primary |
| `SRR10728584.31787923` | 2 | 83277 | `NC_004354.4` | 1,040,982 to 1,041,092 | - | 1 to 111 | 150 | 60 | primary |
| `SRR10728584.33093304` | 1 | 86726 | `NC_004354.4` | 1,040,982 to 1,041,086 | - | 1 to 105 | 150 | 60 | primary |
| `SRR10728584.33093304` | 2 | 86727 | `NC_004354.4` | 1,040,982 to 1,041,087 | + | 10 to 115 | 150 | 60 | primary |
| `SRR10728584.40890283` | 1 | 106737 | `NC_004354.4` | 1,040,982 to 1,041,103 | - | 1 to 122 | 150 | 60 | primary |
| `SRR10728584.40890283` | 1 | 106738 | `NC_004354.4` | 1,033,374 to 1,033,406 | - | 118 to 150 | 150 | 60 | supplementary |
| `SRR10728584.40890283` | 2 | 106739 | `NC_004354.4` | 1,040,982 to 1,041,103 | + | 29 to 150 | 150 | 60 | primary |
| `SRR10728584.40890283` | 2 | 106740 | `NC_004354.4` | 1,033,374 to 1,033,406 | + | 1 to 33 | 150 | 60 | supplementary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10728584.40890283` (`possible_shift`): mate 1: 2 records on `NC_004354.4` -, read bases 1 to 122, 118 to 150; mate 2: 2 records on `NC_004354.4` +, read bases 29 to 150, 1 to 33. **[ran]**
- `SRR10728584.33093304` (`possible_shift`): mate 1: 1 record on `NC_004354.4` -, read bases 1 to 105; mate 2: 1 record on `NC_004354.4` +, read bases 10 to 115. **[ran]**
- `SRR10728584.16580072` (`possible_shift`): mate 1: 2 records on `NC_004354.4` +, read bases 44 to 150, 1 to 48; mate 2: 1 record on `NC_004354.4` -, read bases 1 to 150. **[ran]**
- `SRR10728584.31787923` (`possible_shift`): mate 1: 1 record on `NC_004354.4` +, read bases 25 to 135; mate 2: 1 record on `NC_004354.4` -, read bases 1 to 111. **[ran]**
- `SRR10728584.29411399` (`possible_shift`): mate 1: 2 records on `NC_004354.4` -, read bases 38 to 150, 1 to 42; mate 2: 1 record on `NC_004354.4` +, read bases 1 to 132. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**

**Beside itself in part L,** line 533. On the long reads the pattern with the most molecules is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+, with 142 of 142 molecules (100.0%). On the pairs of ISO1 it is class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+, with 46 of 46 molecules (100.0%). **The same pattern in both samples.** **[ran]** The two samples have no molecule in common, and no molecule of one is set beside a molecule of the other. **[read]** (the specification)

**The other sites in the two samples:** on the long reads, candidate at 1,033,402 to 1,040,981. On the pairs, candidate at 1,033,402 to 1,040,981. **The same candidates and context sites.** **[ran]**

The same sites, each within its sample: **[ran]**

| Relation | Site | Long reads: molecules | `direct` | Without an inserted base | `direct_here_and_not_at_drawn` | Pairs: molecules | `direct` | Without an inserted base | `direct_here_and_not_at_drawn` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `candidate` | 1,033,402 to 1,040,981 | 77 | 77 | 77 | 77 | 46 | 46 | 46 | 44 |

**Direct at another site by which mate** (`short/inspect.sites.tsv`): at the candidate 1,033,402 to 1,040,981, 44 pairs are direct there and not at the drawn intron, 44 of them by a mate that also has a row at the drawn intron and 0 by the other mate only. **[ran]**
