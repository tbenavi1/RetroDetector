The two commands printed (`provenance/run-logs/H.records.txt` and `H.compare.txt`): **[ran]**

```
100269 rows of evidence/iso1/iso1.junction_evidence.tsv
as_now: 0 of 100269 rows rejected, 0 of 54447 molecules at an intron lost, 184 of 184 introns still called
aligned_1: 2072 of 100269 rows rejected, 1517 of 54447 molecules at an intron lost, 183 of 184 introns still called
aligned_5: 4225 of 100269 rows rejected, 3083 of 54447 molecules at an intron lost, 177 of 184 introns still called
aligned_10: 11448 of 100269 rows rejected, 7165 of 54447 molecules at an intron lost, 168 of 184 introns still called
not_crossed: 3705 of 100269 rows rejected, 2523 of 54447 molecules at an intron lost, 182 of 184 introns still called
boundary_aligned: 5674 of 100269 rows rejected, 3465 of 54447 molecules at an intron lost, 178 of 184 introns still called
junction_held: 7276 of 100269 rows rejected, 4320 of 54447 molecules at an intron lost, 173 of 184 introns still called
aligned_1_and_not_crossed: 3987 of 100269 rows rejected, 2695 of 54447 molecules at an intron lost, 182 of 184 introns still called
aligned_5_and_not_crossed: 6060 of 100269 rows rejected, 4327 of 54447 molecules at an intron lost, 176 of 184 introns still called
aligned_5_and_boundary_aligned: 7020 of 100269 rows rejected, 4591 of 54447 molecules at an intron lost, 173 of 184 introns still called
aligned_5_and_junction_held: 8622 of 100269 rows rejected, 5446 of 54447 molecules at an intron lost, 168 of 184 introns still called
```

`short/records.tsv` has 100,270 lines: the header and 100,269 rows. Its SHA-256 is `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763`, and `left-on-cluster.tsv` of run report 012 gives `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763` for the table of that run: the same. I compared the two digests and did not read the file of run 012. **[ran]**

`short/aligned.conditions.tsv`, whole: **[ran]**

| `condition` | `rows` | `rows_left` | `rows_rejected` | `counting_rows` | `counting_rows_left` | `counting_rows_rejected` | `molecule_introns` | `molecule_introns_left` | `molecule_introns_lost` | `introns_with_a_molecule_lost` | `introns_called` | `introns_called_left` | `introns_called_lost` | `genes_called` | `genes_called_left` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| as_now | 100269 | 100269 | 0 | 90619 | 90619 | 0 | 54447 | 54447 | 0 | 0 | 184 | 184 | 0 | 134 | 134 |
| aligned_1 | 100269 | 98197 | 2072 | 90619 | 88611 | 2008 | 54447 | 52930 | 1517 | 12 | 184 | 183 | 1 | 134 | 134 |
| aligned_5 | 100269 | 96044 | 4225 | 90619 | 86522 | 4097 | 54447 | 51364 | 3083 | 20 | 184 | 177 | 7 | 134 | 132 |
| aligned_10 | 100269 | 88821 | 11448 | 90619 | 80177 | 10442 | 54447 | 47282 | 7165 | 140 | 184 | 168 | 16 | 134 | 129 |
| not_crossed | 100269 | 96564 | 3705 | 90619 | 86946 | 3673 | 54447 | 51924 | 2523 | 14 | 184 | 182 | 2 | 134 | 134 |
| boundary_aligned | 100269 | 94595 | 5674 | 90619 | 85096 | 5523 | 54447 | 50982 | 3465 | 46 | 184 | 178 | 6 | 134 | 133 |
| junction_held | 100269 | 92993 | 7276 | 90619 | 83798 | 6821 | 54447 | 50127 | 4320 | 59 | 184 | 173 | 11 | 134 | 130 |
| aligned_1_and_not_crossed | 100269 | 96282 | 3987 | 90619 | 86728 | 3891 | 54447 | 51752 | 2695 | 14 | 184 | 182 | 2 | 134 | 134 |
| aligned_5_and_not_crossed | 100269 | 94209 | 6060 | 90619 | 84719 | 5900 | 54447 | 50120 | 4327 | 22 | 184 | 176 | 8 | 134 | 132 |
| aligned_5_and_boundary_aligned | 100269 | 93249 | 7020 | 90619 | 83764 | 6855 | 54447 | 49856 | 4591 | 50 | 184 | 173 | 11 | 134 | 131 |
| aligned_5_and_junction_held | 100269 | 91647 | 8622 | 90619 | 82466 | 8153 | 54447 | 49001 | 5446 | 63 | 184 | 168 | 16 | 134 | 128 |

`short/aligned.summary.json`, whole: **[ran]**

```json
{
  "records": "short/records.tsv",
  "rows": "genome/iso1/iso1.genome_evidence.tsv",
  "introns": "genome/iso1/iso1.genome_intron_support.tsv",
  "overhang": 10,
  "aligned": [
    1,
    5,
    10
  ],
  "min_support": 10,
  "junction_support": "genome/iso1/iso1.genome_support.tsv",
  "classes": null,
  "class_columns": null,
  "row_classes": null,
  "row_class_columns": null,
  "rows_by_boundary": {
    "both": 94595,
    "one": 1969,
    "neither": 3705
  },
  "rows_crossed_by": {
    "D": 3705,
    "N": 0
  },
  "rows_with_read_bases_inserted_at_the_junction": 1602,
  "rows_with_no_aligned_base_on_a_side": 2072,
  "conditions": [
    {
      "condition": "as_now",
      "rows": 100269,
      "rows_left": 100269,
      "rows_rejected": 0,
      "counting_rows": 90619,
      "counting_rows_left": 90619,
      "counting_rows_rejected": 0,
      "molecule_introns": 54447,
      "molecule_introns_left": 54447,
      "molecule_introns_lost": 0,
      "introns_with_a_molecule_lost": 0,
      "introns_called": 184,
      "introns_called_left": 184,
      "introns_called_lost": 0,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_1",
      "rows": 100269,
      "rows_left": 98197,
      "rows_rejected": 2072,
      "counting_rows": 90619,
      "counting_rows_left": 88611,
      "counting_rows_rejected": 2008,
      "molecule_introns": 54447,
      "molecule_introns_left": 52930,
      "molecule_introns_lost": 1517,
      "introns_with_a_molecule_lost": 12,
      "introns_called": 184,
      "introns_called_left": 183,
      "introns_called_lost": 1,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_5",
      "rows": 100269,
      "rows_left": 96044,
      "rows_rejected": 4225,
      "counting_rows": 90619,
      "counting_rows_left": 86522,
      "counting_rows_rejected": 4097,
      "molecule_introns": 54447,
      "molecule_introns_left": 51364,
      "molecule_introns_lost": 3083,
      "introns_with_a_molecule_lost": 20,
      "introns_called": 184,
      "introns_called_left": 177,
      "introns_called_lost": 7,
      "genes_called": 134,
      "genes_called_left": 132
    },
    {
      "condition": "aligned_10",
      "rows": 100269,
      "rows_left": 88821,
      "rows_rejected": 11448,
      "counting_rows": 90619,
      "counting_rows_left": 80177,
      "counting_rows_rejected": 10442,
      "molecule_introns": 54447,
      "molecule_introns_left": 47282,
      "molecule_introns_lost": 7165,
      "introns_with_a_molecule_lost": 140,
      "introns_called": 184,
      "introns_called_left": 168,
      "introns_called_lost": 16,
      "genes_called": 134,
      "genes_called_left": 129
    },
    {
      "condition": "not_crossed",
      "rows": 100269,
      "rows_left": 96564,
      "rows_rejected": 3705,
      "counting_rows": 90619,
      "counting_rows_left": 86946,
      "counting_rows_rejected": 3673,
      "molecule_introns": 54447,
      "molecule_introns_left": 51924,
      "molecule_introns_lost": 2523,
      "introns_with_a_molecule_lost": 14,
      "introns_called": 184,
      "introns_called_left": 182,
      "introns_called_lost": 2,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "boundary_aligned",
      "rows": 100269,
      "rows_left": 94595,
      "rows_rejected": 5674,
      "counting_rows": 90619,
      "counting_rows_left": 85096,
      "counting_rows_rejected": 5523,
      "molecule_introns": 54447,
      "molecule_introns_left": 50982,
      "molecule_introns_lost": 3465,
      "introns_with_a_molecule_lost": 46,
      "introns_called": 184,
      "introns_called_left": 178,
      "introns_called_lost": 6,
      "genes_called": 134,
      "genes_called_left": 133
    },
    {
      "condition": "junction_held",
      "rows": 100269,
      "rows_left": 92993,
      "rows_rejected": 7276,
      "counting_rows": 90619,
      "counting_rows_left": 83798,
      "counting_rows_rejected": 6821,
      "molecule_introns": 54447,
      "molecule_introns_left": 50127,
      "molecule_introns_lost": 4320,
      "introns_with_a_molecule_lost": 59,
      "introns_called": 184,
      "introns_called_left": 173,
      "introns_called_lost": 11,
      "genes_called": 134,
      "genes_called_left": 130
    },
    {
      "condition": "aligned_1_and_not_crossed",
      "rows": 100269,
      "rows_left": 96282,
      "rows_rejected": 3987,
      "counting_rows": 90619,
      "counting_rows_left": 86728,
      "counting_rows_rejected": 3891,
      "molecule_introns": 54447,
      "molecule_introns_left": 51752,
      "molecule_introns_lost": 2695,
      "introns_with_a_molecule_lost": 14,
      "introns_called": 184,
      "introns_called_left": 182,
      "introns_called_lost": 2,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_5_and_not_crossed",
      "rows": 100269,
      "rows_left": 94209,
      "rows_rejected": 6060,
      "counting_rows": 90619,
      "counting_rows_left": 84719,
      "counting_rows_rejected": 5900,
      "molecule_introns": 54447,
      "molecule_introns_left": 50120,
      "molecule_introns_lost": 4327,
      "introns_with_a_molecule_lost": 22,
      "introns_called": 184,
      "introns_called_left": 176,
      "introns_called_lost": 8,
      "genes_called": 134,
      "genes_called_left": 132
    },
    {
      "condition": "aligned_5_and_boundary_aligned",
      "rows": 100269,
      "rows_left": 93249,
      "rows_rejected": 7020,
      "counting_rows": 90619,
      "counting_rows_left": 83764,
      "counting_rows_rejected": 6855,
      "molecule_introns": 54447,
      "molecule_introns_left": 49856,
      "molecule_introns_lost": 4591,
      "introns_with_a_molecule_lost": 50,
      "introns_called": 184,
      "introns_called_left": 173,
      "introns_called_lost": 11,
      "genes_called": 134,
      "genes_called_left": 131
    },
    {
      "condition": "aligned_5_and_junction_held",
      "rows": 100269,
      "rows_left": 91647,
      "rows_rejected": 8622,
      "counting_rows": 90619,
      "counting_rows_left": 82466,
      "counting_rows_rejected": 8153,
      "molecule_introns": 54447,
      "molecule_introns_left": 49001,
      "molecule_introns_lost": 5446,
      "introns_with_a_molecule_lost": 63,
      "introns_called": 184,
      "introns_called_left": 168,
      "introns_called_lost": 16,
      "genes_called": 134,
      "genes_called_left": 128
    }
  ]
}
```

**As it is now** (`as_now`), with run report 012 beside it: 100,269 rows (run 012: 100,269), 90,619 of a category that counts (90,582), 54,447 pairs of a molecule and an intron that count (54,425), 184 introns called (184), of 134 genes (134). `as_now` calls the introns and the genes of the summary of step E: 184 and 134. **[ran]**

No condition has more rows, molecules, or calls than `as_now`. **[ran]**

**Each condition, with the number of part S of run report 012 in brackets where it differs** (`docs/dev/run-reports/012/short/aligned.conditions.tsv`). A share is of the rows, of the rows that count, or of the pairs of a molecule and an intron of this run: **[ran]**

| Condition | Rows rejected | Of them, rows whose category counts | Molecules lost at an intron (`molecule_introns_lost`) | Introns with such a molecule | Introns that keep their call | Genes that keep their call |
|---|---:|---:|---:|---:|---:|---:|
| `as_now` | 0 (0.0%) | 0 (0.0%) | 0 (0.0%) | 0 | 184 of 184 | 134 of 134 |
| `aligned_1` | 2,072 (2.1%) | 2,008 (2.2%) [1,972] | 1,517 (2.8%) [1,495] | 12 | 183 of 184 | 134 of 134 |
| `aligned_5` | 4,225 (4.2%) | 4,097 (4.5%) [4,060] | 3,083 (5.7%) [3,061] | 20 | 177 of 184 | 132 of 134 |
| `aligned_10` | 11,448 (11.4%) | 10,442 (11.5%) [10,405] | 7,165 (13.2%) [7,143] | 140 | 168 of 184 | 129 of 134 |
| `not_crossed` | 3,705 (3.7%) | 3,673 (4.1%) [3,637] | 2,523 (4.6%) [2,502] | 14 | 182 of 184 | 134 of 134 |
| `boundary_aligned` | 5,674 (5.7%) | 5,523 (6.1%) [5,486] | 3,465 (6.4%) [3,443] | 46 | 178 of 184 | 133 of 134 |
| `junction_held` | 7,276 (7.3%) | 6,821 (7.5%) [6,784] | 4,320 (7.9%) [4,298] | 59 | 173 of 184 | 130 of 134 |
| `aligned_1_and_not_crossed` | 3,987 (4.0%) | 3,891 (4.3%) [3,855] | 2,695 (4.9%) [2,674] | 14 | 182 of 184 | 134 of 134 |
| `aligned_5_and_not_crossed` | 6,060 (6.0%) | 5,900 (6.5%) [5,863] | 4,327 (7.9%) [4,305] | 22 | 176 of 184 | 132 of 134 |
| `aligned_5_and_boundary_aligned` | 7,020 (7.0%) | 6,855 (7.6%) [6,818] | 4,591 (8.4%) [4,569] | 50 | 173 of 184 | 131 of 134 |
| `aligned_5_and_junction_held` | 8,622 (8.6%) | 8,153 (9.0%) [8,116] | 5,446 (10.0%) [5,424] | 63 | 168 of 184 | 128 of 134 |

**The introns that keep their call were compared with those of run 012 as sets, and not by their counts alone** (`short/aligned.introns.tsv` of this run, which the specification does not ask for and which is not in the folder, and `docs/dev/run-reports/012/short/aligned.introns.tsv`; an intron by its gene, contig, start, and end): under each of the 11 conditions the introns that keep their call are the same introns as in run 012, and so the genes are the same genes. **[ran]**

Of the 15 columns of numbers, those that differ from run 012 on some line are `counting_rows`, `counting_rows_left`, `counting_rows_rejected`, `molecule_introns`, `molecule_introns_left`, `molecule_introns_lost`. Those that are the same on every line are `rows`, `rows_left`, `rows_rejected`, `introns_with_a_molecule_lost`, `introns_called`, `introns_called_left`, `introns_called_lost`, `genes_called`, `genes_called_left`. **[ran]**

**What the records do at the junction** (`short/aligned.summary.json` and `short/aligned.kinds.tsv`), with run 012 beside it: **[ran]**

| Rows | This run | Share of 100,269 | Run 012 |
|---|---:|---:|---:|
| `boundary` `both` | 94,595 | 94.3% | 94,595 |
| `boundary` `one` | 1,969 | 2.0% | 1,969 |
| `boundary` `neither` | 3,705 | 3.7% | 3,705 |
| `crossed_by` `D` | 3,705 | 3.7% | 3,705 |
| `crossed_by` `N` | 0 | 0.0% | 0 |
| `crossed_by` empty (not crossed) | 96,564 | 96.3% | 96,564 |
| read bases inserted at the junction | 1,602 | 1.6% | 1,602 |
| no aligned base on a side (`smaller_flank` 0) | 2,072 | 2.1% | 2,072 |

The rows by `boundary` and `crossed_by` together (summed from `short/aligned.kinds.tsv`): **[ran]**

| `boundary` | `crossed_by` | Rows | Share |
|---|---|---:|---:|
| `both` | not crossed | 94,595 | 94.3% |
| `neither` | `D` | 3,705 | 3.7% |
| `one` | not crossed | 1,969 | 2.0% |

The ten kinds with the most rows, of 89 kinds: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | Rows | Share |
|---:|---|---|---:|---|---:|---:|
| 10 | `both` | . | 0 | `elsewhere` | 75,557 | 75.4% |
| 10 | `both` | . | 0 | `parent_with_intron` | 8,340 | 8.3% |
| 10 | `both` | . | 0 | `not_aligned` | 2,730 | 2.7% |
| 9 | `both` | . | 0 | `elsewhere` | 2,169 | 2.2% |
| 0 | `neither` | `D` | 0 | `elsewhere` | 1,676 | 1.7% |
| 5 | `neither` | `D` | 0 | `elsewhere` | 1,461 | 1.5% |
| 10 | `both` | . | 1 | `elsewhere` | 993 | 1.0% |
| 8 | `both` | . | 0 | `elsewhere` | 735 | 0.7% |
| 4 | `both` | . | 0 | `elsewhere` | 617 | 0.6% |
| 4 | `one` | . | 0 | `elsewhere` | 592 | 0.6% |

`short/aligned.kinds.tsv` has 89 kinds and that of run 012 89. The kinds whose rows differ between the two, 4 of them: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | Rows, run 012 | Rows, this run |
|---|---|---|---|---|---:|---:|
| 0 | neither | D | 0 | parent_with_intron | 36 | 0 |
| 0 | neither | D | 0 | unclear | 75 | 111 |
| 4 | one | . | 0 | parent_with_intron | 48 | 47 |
| 4 | one | . | 0 | unclear | 0 | 1 |

**The transcript records of the 37 changed rows of step F** (the lines of `short/records.tsv` with their record number, read, mate, transcript, and junction). 36 of them are crossed by a deletion at the junction, and 36 have no aligned base on a side. They are the rows that moved between the kinds above: **[ran]**

| `crossed_by` | Smaller of `aligned_left` and `aligned_right` | `gap_length` | `before_aligned` | `after_aligned` | Rows |
|---|---:|---:|---|---|---:|
| `D` | 0 | 18 | no | no | 23 |
| `D` | 0 | 21 | no | no | 13 |
| not crossed | 4 | 6 | no | yes | 1 |

`short/aligned.kinds.tsv`, whole: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | `rows` |
|---|---|---|---|---|---|
| 0 | neither | D | 0 | elsewhere | 1676 |
| 0 | neither | D | 0 | unclear | 111 |
| 0 | neither | D | 0 | not_aligned | 3 |
| 0 | one | . | 0 | elsewhere | 218 |
| 0 | one | . | 0 | parent_with_intron | 64 |
| 1 | both | . | 0 | elsewhere | 404 |
| 1 | both | . | 0 | not_aligned | 12 |
| 1 | both | . | 0 | parent_without_intron | 10 |
| 1 | neither | D | 0 | elsewhere | 27 |
| 1 | neither | D | 0 | unclear | 1 |
| 1 | one | . | 0 | elsewhere | 44 |
| 2 | both | . | 0 | unclear | 37 |
| 2 | both | . | 0 | elsewhere | 9 |
| 2 | neither | D | 0 | elsewhere | 1 |
| 2 | one | . | 0 | elsewhere | 38 |
| 2 | one | . | 0 | parent_with_intron | 3 |
| 3 | both | . | 0 | elsewhere | 233 |
| 3 | both | . | 0 | parent_with_intron | 8 |
| 3 | both | . | 0 | not_aligned | 6 |
| 3 | neither | D | 0 | elsewhere | 2 |
| 3 | one | . | 0 | not_aligned | 1 |
| 4 | both | . | 0 | elsewhere | 617 |
| 4 | both | . | 0 | parent_with_intron | 6 |
| 4 | both | . | 0 | not_aligned | 4 |
| 4 | neither | D | 0 | elsewhere | 49 |
| 4 | one | . | 0 | elsewhere | 592 |
| 4 | one | . | 0 | parent_with_intron | 47 |
| 4 | one | . | 0 | not_aligned | 1 |
| 4 | one | . | 0 | unclear | 1 |
| 5 | both | . | 0 | elsewhere | 109 |
| 5 | both | . | 0 | not_aligned | 16 |
| 5 | both | . | 0 | parent_with_intron | 6 |
| 5 | neither | D | 0 | elsewhere | 1461 |
| 5 | neither | D | 0 | parent_with_intron | 31 |
| 5 | neither | D | 0 | not_aligned | 29 |
| 5 | one | . | 0 | parent_without_intron | 516 |
| 5 | one | . | 0 | not_aligned | 140 |
| 5 | one | . | 0 | elsewhere | 4 |
| 6 | both | . | 0 | elsewhere | 210 |
| 6 | both | . | 0 | unclear | 79 |
| 6 | both | . | 0 | not_aligned | 19 |
| 6 | both | . | 0 | parent_with_intron | 383 |
| 6 | neither | D | 0 | not_aligned | 1 |
| 6 | neither | D | 0 | parent_with_intron | 1 |
| 6 | one | . | 0 | elsewhere | 80 |
| 6 | one | . | 0 | not_aligned | 6 |
| 7 | both | . | 0 | parent_with_intron | 65 |
| 7 | both | . | 0 | elsewhere | 3 |
| 7 | both | . | 0 | not_aligned | 27 |
| 7 | neither | D | 0 | elsewhere | 206 |
| 7 | neither | D | 0 | not_aligned | 6 |
| 7 | one | . | 0 | parent_without_intron | 5 |
| 7 | one | . | 0 | not_aligned | 8 |
| 8 | both | . | 0 | elsewhere | 735 |
| 8 | both | . | 0 | not_aligned | 97 |
| 8 | both | . | 0 | parent_with_intron | 22 |
| 8 | neither | D | 0 | elsewhere | 100 |
| 8 | one | . | 0 | not_aligned | 55 |
| 8 | one | . | 0 | elsewhere | 3 |
| 8 | one | . | 0 | parent_with_intron | 4 |
| 9 | both | . | 0 | elsewhere | 2169 |
| 9 | both | . | 0 | parent_with_intron | 365 |
| 9 | both | . | 0 | not_aligned | 122 |
| 9 | both | . | 2 | elsewhere | 1 |
| 9 | one | . | 0 | parent_without_intron | 74 |
| 9 | one | . | 0 | not_aligned | 62 |
| 9 | one | . | 0 | parent_with_intron | 1 |
| 9 | one | . | 0 | elsewhere | 2 |
| 10 | both | . | 0 | elsewhere | 75557 |
| 10 | both | . | 0 | parent_with_intron | 8340 |
| 10 | both | . | 0 | parent_without_intron | 495 |
| 10 | both | . | 0 | not_aligned | 2730 |
| 10 | both | . | 0 | unclear | 98 |
| 10 | both | . | 1 | elsewhere | 993 |
| 10 | both | . | 1 | not_aligned | 53 |
| 10 | both | . | 1 | unclear | 63 |
| 10 | both | . | 1 | parent_without_intron | 45 |
| 10 | both | . | 1 | parent_with_intron | 105 |
| 10 | both | . | 2 | parent_with_intron | 157 |
| 10 | both | . | 3 | elsewhere | 79 |
| 10 | both | . | 3 | parent_without_intron | 1 |
| 10 | both | . | 3 | not_aligned | 2 |
| 10 | both | . | 4 | elsewhere | 45 |
| 10 | both | . | 4 | parent_with_intron | 39 |
| 10 | both | . | 4 | not_aligned | 13 |
| 10 | both | . | 5 | parent_with_intron | 3 |
| 10 | both | . | 6 | elsewhere | 1 |
| 10 | both | . | 6 | parent_without_intron | 1 |
| 10 | both | . | 6 | not_aligned | 1 |
