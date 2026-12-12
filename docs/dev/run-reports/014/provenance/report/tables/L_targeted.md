#### Line 480: `CG2033`, `NC_004354.4`, 13,337,540 to 13,337,602 (`targeted`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 166 | 166 | 1 | 1 | 164 | 1 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 166 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 4 | 0 | 5+ | 164 | 98.8% |
| `direct` | none | . | 0 | 0 | 5+ | 1 | 0.6% |
| `crossed` | both | D | 3 | 0 | 5+ | 1 | 0.6% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 4, 0 read bases inserted between the two bases, smaller flank 5+. It has 164 of the 166 molecules (98.8%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 166 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 4 | 0 | 5+ | `elsewhere` | 164 |
| `direct` | none | . | 0 | 0 | 5+ | `elsewhere` | 1 |
| `crossed` | both | D | 3 | 0 | 5+ | `elsewhere` | 1 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `direct` | `another_contig` | 1 |
| `possible_shift` | `another_contig` | 164 |
| `crossed` | `another_contig` | 1 |

**Each other site, by its relation** (`long/inspect.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron: **[ran]**

| Relation | Site start | Site end | Start offset | End offset | Molecules | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` | `shared_with_drawn` | `direct_at_both` | `direct_here_and_not_at_drawn` | Of those, without an inserted base | Of those, by a mate with a row at the drawn intron |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `context` | 13,336,380 | 13,337,504 | -1160 | -98 | 166 | 166 | 166 | 0 | 0 | 0 | 0 | 166 | 1 | 165 | 165 | 165 |
| `candidate` | 13,337,540 | 13,337,606 | 0 | 4 | 166 | 166 | 166 | 0 | 0 | 0 | 0 | 166 | 1 | 165 | 165 | 165 |
| `candidate` | 13,337,540 | 13,337,610 | 0 | 8 | 166 | 166 | 1 | 0 | 0 | 0 | 0 | 166 | 1 | 165 | 1 | 165 |

The site at 13,336,380 to 13,337,504 is **context**: a neighbor, and no other boundary for the drawn intron. It ends before the drawn intron begins, with 35 bases between the two. A molecule that the two share says nothing about the drawn boundary. **[ran]**

**The distinct molecules** (`long/inspect.candidates.tsv`): of the 166 molecules of the drawn intron, 165 are not direct there. Of those, 165 also meet the direct criterion at a candidate, 165 at a candidate without an inserted base, 165 at more than one candidate, and 0 at a context site and no candidate. **[ran]**

**165 molecules are direct at two candidates: a tie.** The script does not break it, and neither does this report. No site is chosen for them. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 166 molecules, 166 have five aligned bases on each side on a row that counts, 1 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 1 `direct`, 3 `possible_shift`, 1 `crossed`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2313930 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | + | 100 to 723 | 8,302 to 8,909 | 22,586 | 8301, 13677 | `60M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2313970 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | + | 100 to 723 | 592 to 1,199 | 25,056 | 591, 23857 | `60M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2313997 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | - | 100 to 723 | 17,323 to 17,931 | 25,849 | 7918, 17322 | `60M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2314071 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | - | 101 to 723 | 1,021 to 1,628 | 24,704 | 23076, 1020 | `22M1D37M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2314072 | 0 | `lcl|NC_004354.4_mrna_NM_079970.6_3495` | 1 | `direct` | + | 105 to 723 | 9,349 to 9,951 | 20,043 | 9348, 10092 | `4M1D55M` |
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2314645 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | + | 75 to 719 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `60M` |
| `SRR10238607.263347` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 2314645 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | + | 75 to 719 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `21M4I30M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2314671 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | + | 75 to 719 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `3M1I2M4I55M` |
| `SRR10238607.571656` | `crossed` | candidate, 13,337,540 to 13,337,610 | 2314671 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | + | 75 to 719 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `21M4I3M3I5M1I2M4I20M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2314686 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | + | 75 to 719 | 567 to 1,199 | 25,056 | 566, 23857 | `60M` |
| `SRR10238607.712365` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 2314686 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | + | 75 to 719 | 567 to 1,199 | 25,056 | 566, 23857 | `21M4I30M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2314713 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | - | 75 to 719 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `60M` |
| `SRR10238607.72187` | `possible_shift` | candidate, 13,337,540 to 13,337,610 | 2314713 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | - | 75 to 719 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `21M4I30M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2314757 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 2 | `direct` | - | 75 to 719 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `22M1D37M` |
| `SRR10238607.786856` | `direct` | candidate, 13,337,540 to 13,337,610 | 2314757 | 0 | `lcl|NC_004354.4_mrna_NM_167362.3_3496` | 1 | `direct` | - | 75 to 719 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `21M4I1M1I26M1D2M` |
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315194 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | + | 8 to 656 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `60M` |
| `SRR10238607.263347` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 2315194 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | + | 8 to 656 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `55M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2315220 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | + | 8 to 656 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `3M1I2M4I55M` |
| `SRR10238607.571656` | `crossed` | candidate, 13,337,540 to 13,337,606 | 2315220 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | + | 8 to 656 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `28M3I5M1I2M4I20M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315235 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | + | 8 to 656 | 567 to 1,199 | 25,056 | 566, 23857 | `60M` |
| `SRR10238607.712365` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 2315235 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | + | 8 to 656 | 567 to 1,199 | 25,056 | 566, 23857 | `55M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315262 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | - | 8 to 656 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `60M` |
| `SRR10238607.72187` | `possible_shift` | candidate, 13,337,540 to 13,337,606 | 2315262 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | - | 8 to 656 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `55M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2315306 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 2 | `direct` | - | 8 to 656 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `22M1D37M` |
| `SRR10238607.786856` | `direct` | candidate, 13,337,540 to 13,337,606 | 2315306 | 0 | `lcl|NC_004354.4_mrna_NM_001169267.2_3497` | 1 | `direct` | - | 8 to 656 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `26M1I26M1D2M` |
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315750 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | + | 8 to 660 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `60M` |
| `SRR10238607.263347` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 2315750 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `possible_shift` | + | 8 to 660 | 8,277 to 8,909 | 22,586 | 8276, 13677 | `25M4D30M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2315776 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | + | 8 to 660 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `3M1I2M4I55M` |
| `SRR10238607.571656` | `crossed` | drawn, 13,337,540 to 13,337,602 | 2315776 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `crossed` | + | 8 to 660 | 9,310 to 9,951 | 20,043 | 9309, 10092 | `25M2I2M3D7M1I2M4I20M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315791 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | + | 8 to 660 | 567 to 1,199 | 25,056 | 566, 23857 | `60M` |
| `SRR10238607.712365` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 2315791 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `possible_shift` | + | 8 to 660 | 567 to 1,199 | 25,056 | 566, 23857 | `25M4D30M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2315818 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | - | 8 to 660 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `60M` |
| `SRR10238607.72187` | `possible_shift` | drawn, 13,337,540 to 13,337,602 | 2315818 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `possible_shift` | - | 8 to 660 | 17,323 to 17,956 | 25,849 | 7893, 17322 | `25M4D30M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2315862 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 2 | `direct` | - | 8 to 660 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `22M1D37M` |
| `SRR10238607.786856` | `direct` | drawn, 13,337,540 to 13,337,602 | 2315862 | 0 | `lcl|NC_004354.4_mrna_NM_167360.3_3498` | 1 | `direct` | - | 8 to 660 | 1,021 to 1,655 | 24,704 | 23049, 1020 | `24M3D29M1D2M` |
| `SRR10238607.263347` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2316464 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | + | 100 to 723 | 8,302 to 8,909 | 22,586 | 8301, 13677 | `60M` |
| `SRR10238607.712365` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2316504 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | + | 100 to 723 | 592 to 1,199 | 25,056 | 591, 23857 | `60M` |
| `SRR10238607.72187` | `possible_shift` | context, 13,336,380 to 13,337,504 | 2316531 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | - | 100 to 723 | 17,323 to 17,931 | 25,849 | 7918, 17322 | `60M` |
| `SRR10238607.786856` | `direct` | context, 13,336,380 to 13,337,504 | 2316605 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | - | 101 to 723 | 1,021 to 1,628 | 24,704 | 23076, 1020 | `22M1D37M` |
| `SRR10238607.571656` | `crossed` | context, 13,336,380 to 13,337,504 | 2316606 | 0 | `lcl|NC_004354.4_mrna_NM_167363.3_3499` | 1 | `direct` | + | 105 to 723 | 9,349 to 9,951 | 20,043 | 9348, 10092 | `4M1D55M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `direct`: `24M3D29M1D2M` (1 row); `possible_shift`: `25M4D30M` (3 rows); `crossed`: `25M2I2M3D7M1I2M4I20M` (1 row). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.263347` | 0 | 38826 | `NT_033778.4` | 10,813,471 to 10,836,068 | + | 1 to 22,586 | 22,586 | 60 | primary |
| `SRR10238607.571656` | 0 | 38824 | `NT_033778.4` | 10,812,431 to 10,832,476 | + | 1 to 20,043 | 20,043 | 60 | primary |
| `SRR10238607.712365` | 0 | 38874 | `NT_033778.4` | 10,821,185 to 10,846,244 | + | 1 to 25,056 | 25,056 | 60 | primary |
| `SRR10238607.72187` | 0 | 38829 | `NT_033778.4` | 10,813,856 to 10,839,694 | - | 1 to 25,849 | 25,849 | 60 | primary |
| `SRR10238607.786856` | 0 | 38730 | `NT_033778.4` | 10,798,676 to 10,823,402 | - | 1 to 24,704 | 24,704 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.712365` (`possible_shift`): 1 record on `NT_033778.4` +, read bases 1 to 25,056. **[ran]**
- `SRR10238607.571656` (`crossed`): 1 record on `NT_033778.4` +, read bases 1 to 20,043. **[ran]**
- `SRR10238607.786856` (`direct`): 1 record on `NT_033778.4` -, read bases 1 to 24,704. **[ran]**
- `SRR10238607.263347` (`possible_shift`): 1 record on `NT_033778.4` +, read bases 1 to 22,586. **[ran]**
- `SRR10238607.72187` (`possible_shift`): 1 record on `NT_033778.4` -, read bases 1 to 25,849. **[ran]**

**Direct and not direct,** in these examples: at the junction, the rows of the 1 direct example have `24M3D29M1D2M`, and those of the 4 others have `25M2I2M3D7M1I2M4I20M`, `25M4D30M` (none in both); the number of genome records by mate: the same sets of values in both groups; the contigs of the genome records: the same sets of values in both groups; the strands of the genome records: not the same in the two groups. **[ran]** Five molecules are five molecules, and this says nothing of the others. **[read]** (the specification)

#### Line 533: `CG3019`, `NC_004354.4`, 1,033,408 to 1,040,986 (`targeted`, `boundary`), the long reads of `A4xISO1_F1`

**The molecules by class** (`long/inspect.sites.tsv`, the line of the drawn intron). Those that are left out are apart from those that count: **[ran]**

| Molecules | That count | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` (do not count) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 142 | 142 | 0 | 0 | 142 | 0 | 0 | 0 |

**What the records do at the junction, by molecule** (`long/inspect.patterns.tsv`). The base that lacks a read base is named on the transcript. A share is of the 142 molecules of the intron: **[ran]**

| Class | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Molecules | Share |
|---|---|---|---:|---:|---|---:|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | 142 | 100.0% |

The pattern with the most molecules: class `possible_shift`: the base before the junction lacks a read base, not crossed, gap 1, 0 read bases inserted between the two bases, smaller flank 5+. It has 142 of the 142 molecules (100.0%), so **one pattern holds most molecules of the intron**. 0 molecules are `mixed`. **[ran]** Nearly every molecule has this one pattern of the class `possible_shift`: it is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does this report. **[inferred]** (the words are those that the specification gives for this case)

**The same by row** (`long/inspect.kinds.tsv`), with what the genome stage says of each kind of row. The intron has 284 rows: **[ran]**

| Class of the row | Base that lacks a read base | Crossed by | Gap | Inserted | Smaller flank | Category of the genome stage | Rows |
|---|---|---|---:|---:|---|---|---:|
| `possible_shift` | before | . | 1 | 0 | 5+ | `parent_without_intron` | 276 |
| `possible_shift` | before | . | 1 | 0 | 5+ | `not_aligned` | 8 |

**Where the two read bases lie, by molecule** (`long/inspect.placement.tsv`), from every row of the molecule's class: **[ran]**

| Class | Placement | Molecules |
|---|---|---:|
| `possible_shift` | `gene_contig` | 138 |
| `possible_shift` | `unplaced` | 4 |

**Each other site, by its relation** (`long/inspect.sites.tsv`). The offsets are the start and the end of the site less those of the drawn intron: **[ran]**

| Relation | Site start | Site end | Start offset | End offset | Molecules | `direct` | Direct without an inserted base | `possible_shift` | `crossed` | `other` | `left_out` | `shared_with_drawn` | `direct_at_both` | `direct_here_and_not_at_drawn` | Of those, without an inserted base | Of those, by a mate with a row at the drawn intron |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `candidate` | 1,033,402 | 1,040,981 | -6 | -5 | 77 | 77 | 77 | 0 | 0 | 0 | 0 | 77 | 0 | 77 | 77 | 77 |

**The distinct molecules** (`long/inspect.candidates.tsv`): of the 142 molecules of the drawn intron, 142 are not direct there. Of those, 77 also meet the direct criterion at a candidate, 77 at a candidate without an inserted base, 0 at more than one candidate, and 0 at a context site and no candidate. **[ran]**

No molecule that is not direct at the drawn intron is direct at more than one candidate: there is no tie. **[ran]**

**The two halves of the condition** (`long/inspect.summary.json`): of the 142 molecules, 142 have five aligned bases on each side on a row that counts, 0 have both boundary bases on a row that counts, and 0 have each on another row and both on none. **[ran]**

`long/inspect.row_pairs.tsv` has no line for this intron. **[ran]**

**The examples** (`long/inspect.examples.tsv`): 5 molecules, chosen by the script: 5 `possible_shift`. They are for looking, and no sample of a size that carries a number. **[ran]**

The rows of the examples and their transcript records (`long/inspect.transcript_records.tsv`, which also has the whole CIGAR of each record). Read bases are counted in the read as it was sequenced: **[ran]**

| Read | Class at the drawn intron | Site | Record | Mate | Transcript | Junction | Class of the row | Strand | Bases of the transcript | Read bases aligned | Read length | Clipped | `at_the_junction` |
|---|---|---|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `SRR10238607.325773` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86874 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | + | 1 to 4,836 | 4,246 to 9,371 | 23,980 | 4245, 14609 | `29M1D30M` |
| `SRR10238607.547226` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86891 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | + | 1 to 4,836 | 2,239 to 7,375 | 31,200 | 2238, 23825 | `29M1D30M` |
| `SRR10238607.493507` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86960 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | - | 1 to 1,607 | 1 to 1,602 | 24,418 | 22816, 0 | `29M1D30M` |
| `SRR10238607.918648` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86983 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | - | 1 to 4,836 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `29M1D30M` |
| `SRR10238607.1055281` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 86997 | 0 | `lcl|NC_004354.4_mrna_NM_206600.3_281` | 1 | `possible_shift` | - | 1 to 4,836 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `29M1D30M` |
| `SRR10238607.325773` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87043 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | + | 1 to 4,056 | 4,246 to 9,371 | 23,980 | 4245, 14609 | `29M1D30M` |
| `SRR10238607.547226` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87060 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | + | 1 to 4,056 | 2,239 to 7,375 | 31,200 | 2238, 23825 | `29M1D30M` |
| `SRR10238607.493507` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87129 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | - | 1 to 1,538 | 70 to 1,602 | 24,418 | 22816, 69 | `29M1D30M` |
| `SRR10238607.918648` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87152 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | - | 1 to 4,056 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `29M1D30M` |
| `SRR10238607.1055281` | `possible_shift` | drawn, 1,033,408 to 1,040,986 | 87166 | 0 | `lcl|NC_004354.4_mrna_NM_206601.3_282` | 1 | `possible_shift` | - | 1 to 4,056 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `29M1D30M` |
| `SRR10238607.493507` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87250 | 0 | `lcl|NC_004354.4_mrna_NM_001272187.2_283` | 1 | `direct` | - | 1 to 508 | 1,095 to 1,602 | 24,418 | 22816, 1094 | `60M` |
| `SRR10238607.918648` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87265 | 0 | `lcl|NC_004354.4_mrna_NM_001272187.2_283` | 1 | `direct` | - | 1 to 3,355 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `60M` |
| `SRR10238607.1055281` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87270 | 0 | `lcl|NC_004354.4_mrna_NM_001272187.2_283` | 1 | `direct` | - | 1 to 3,355 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `60M` |
| `SRR10238607.493507` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87421 | 0 | `lcl|NC_004354.4_mrna_NM_001258529.2_284` | 1 | `direct` | - | 1 to 508 | 1,095 to 1,602 | 24,418 | 22816, 1094 | `60M` |
| `SRR10238607.918648` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87436 | 0 | `lcl|NC_004354.4_mrna_NM_001258529.2_284` | 1 | `direct` | - | 1 to 3,609 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `60M` |
| `SRR10238607.1055281` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87441 | 0 | `lcl|NC_004354.4_mrna_NM_001258529.2_284` | 1 | `direct` | - | 1 to 3,609 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `60M` |
| `SRR10238607.493507` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87593 | 0 | `lcl|NC_004354.4_mrna_NM_001258528.2_285` | 1 | `direct` | - | 1 to 508 | 1,095 to 1,602 | 24,418 | 22816, 1094 | `60M` |
| `SRR10238607.918648` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87608 | 0 | `lcl|NC_004354.4_mrna_NM_001258528.2_285` | 1 | `direct` | - | 1 to 3,478 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `60M` |
| `SRR10238607.1055281` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87613 | 0 | `lcl|NC_004354.4_mrna_NM_001258528.2_285` | 1 | `direct` | - | 1 to 3,478 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `60M` |
| `SRR10238607.493507` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87766 | 0 | `lcl|NC_004354.4_mrna_NM_057408.6_286` | 1 | `direct` | - | 1 to 508 | 1,095 to 1,602 | 24,418 | 22816, 1094 | `60M` |
| `SRR10238607.918648` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87782 | 0 | `lcl|NC_004354.4_mrna_NM_057408.6_286` | 1 | `direct` | - | 1 to 3,199 | 8,028 to 13,169 | 26,522 | 13353, 8027 | `60M` |
| `SRR10238607.1055281` | `possible_shift` | candidate, 1,033,402 to 1,040,981 | 87787 | 0 | `lcl|NC_004354.4_mrna_NM_057408.6_286` | 1 | `direct` | - | 1 to 3,199 | 7,994 to 13,134 | 23,181 | 10047, 7993 | `60M` |

**At the junction,** the rows of the examples at the drawn intron, by the class of the row and what the transcript record does within 30 bases of the junction: `possible_shift`: `29M1D30M` (10 rows). **[ran]**

Every genome record of the examples (`long/inspect.genome_records.tsv`, which also has the CIGAR of each record), found by read group and read name: **[ran]**

| Read | Mate | Record | Contig | Bases of the contig | Strand | Read bases aligned | Read length | Mapping quality | Kind |
|---|---:|---:|---|---|---|---|---:|---:|---|
| `SRR10238607.1055281` | 0 | 1822 | `NC_004354.4` | 1,023,269 to 1,054,046 | - | 2 to 23,181 | 23,181 | 60 | primary |
| `SRR10238607.325773` | 0 | 1851 | `NC_004354.4` | 1,029,059 to 1,060,671 | + | 1 to 23,980 | 23,980 | 60 | primary |
| `SRR10238607.493507` | 0 | 1738 | `NC_004354.4` | 1,010,498 to 1,042,501 | - | 1 to 24,412 | 24,418 | 60 | primary |
| `SRR10238607.547226` | 0 | 1856 | `NC_004354.4` | 1,031,073 to 1,078,590 | + | 1 to 31,200 | 31,200 | 60 | primary |
| `SRR10238607.918648` | 0 | 1797 | `NC_004354.4` | 1,019,954 to 1,054,077 | - | 1 to 26,522 | 26,522 | 60 | primary |

**In the genome,** the records of each example, mate by mate where the reads are pairs:

- `SRR10238607.1055281` (`possible_shift`): 1 record on `NC_004354.4` -, read bases 2 to 23,181. **[ran]**
- `SRR10238607.547226` (`possible_shift`): 1 record on `NC_004354.4` +, read bases 1 to 31,200. **[ran]**
- `SRR10238607.493507` (`possible_shift`): 1 record on `NC_004354.4` -, read bases 1 to 24,412. **[ran]**
- `SRR10238607.325773` (`possible_shift`): 1 record on `NC_004354.4` +, read bases 1 to 23,980. **[ran]**
- `SRR10238607.918648` (`possible_shift`): 1 record on `NC_004354.4` -, read bases 1 to 26,522. **[ran]**

**Direct and not direct:** the examples of this intron are none of them direct, so there is nothing to set beside each other. **[ran]**
