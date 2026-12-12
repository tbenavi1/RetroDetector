### The twelve of the draw, on the long reads

Lines 648 and 693, the two of the stratum `flank` that the review asked this for, are first. **[ran]**

The molecules that each rule leaves at the intron (`long/aligned.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 648 | `CG32506` | `flank` | 190 | 190 | 0 | 0 | 189 | 0 | 0 | 0 | 0 | 0 | 0 |
| 693 | `CG32744` | `flank` | 184 | 173 | 0 | 0 | 168 | 0 | 0 | 0 | 0 | 0 | 0 |
| 732 | `CG33236` | `cross` | 15 | 15 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 184 | `CG12819` | `cross` | 155 | 155 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1345 | `CG8799` | `cross` | 58 | 58 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 842 | `CG40196` | `boundary` | 376 | 376 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 848 | `CG4021` | `boundary` | 107 | 107 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 603 | `CG31668` | `boundary` | 148 | 148 | 1 | 1 | 1 | 1 | 1 | 0 | 0 | 0 | 0 |
| 159 | `CG12359` | `flank` | 179 | 179 | 0 | 0 | 12 | 0 | 0 | 0 | 0 | 0 | 0 |
| 661 | `CG32580` | `underhalf` | 616 | 616 | 265 | 239 | 351 | 194 | 192 | 18 | 0 | 0 | 0 |
| 335 | `CG1651` | `underhalf` | 492 | 492 | 224 | 224 | 337 | 0 | 0 | 0 | 0 | 0 | 0 |
| 148 | `CG12101` | `underhalf` | 335 | 335 | 139 | 139 | 139 | 0 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`long/aligned.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 648 | `CG32506` | 0 | 0 | 1 | 0 | 0 | 189 | 0 | 0 | 0 | 190 | 190 |
| 693 | `CG32744` | 0 | 4 | 1 | 0 | 0 | 168 | 0 | 0 | 11 | 184 | 173 |
| 732 | `CG33236` | 0 | 8 | 6 | 0 | 0 | 0 | 1 | 0 | 0 | 15 | 15 |
| 184 | `CG12819` | 0 | 155 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 155 | 155 |
| 1345 | `CG8799` | 0 | 58 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 58 | 58 |
| 842 | `CG40196` | 0 | 2 | 369 | 0 | 0 | 0 | 0 | 5 | 0 | 376 | 376 |
| 848 | `CG4021` | 0 | 0 | 107 | 0 | 0 | 0 | 0 | 0 | 0 | 107 | 107 |
| 603 | `CG31668` | 0 | 0 | 147 | 0 | 0 | 0 | 1 | 0 | 0 | 148 | 148 |
| 159 | `CG12359` | 0 | 167 | 0 | 0 | 0 | 12 | 0 | 0 | 0 | 179 | 179 |
| 661 | `CG32580` | 18 | 241 | 0 | 0 | 0 | 0 | 0 | 357 | 0 | 616 | 616 |
| 335 | `CG1651` | 0 | 155 | 0 | 0 | 0 | 113 | 224 | 0 | 0 | 492 | 492 |
| 148 | `CG12101` | 0 | 0 | 196 | 0 | 0 | 0 | 139 | 0 | 0 | 335 | 335 |

#### Line 648: `CG32506`, `draw`, stratum `flank`

`NC_004354.4`, 20,461,597 to 20,461,650. 190 molecules, of which 190 count now and 0 are `left_out`. Of the 190: 0 `gapless`, and of the others 189 `inadequate_flank`, 1 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 3 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 2 | 0 |
| `inadequate_flank` | 378 | 0 |
| all | 380 | 0 |

**Where the nearest gap lies,** for the 378 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 2 | 378 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 3 | 2 | 5+ | `left` | 376 | 188 |
| `inadequate_flank` | `left` | `D` | 6 | 2 | 5+ | `left` | 2 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 693: `CG32744`, `draw`, stratum `flank`

`NC_004354.4`, 6,278,754 to 6,279,135. 184 molecules, of which 173 count now and 11 are `left_out`. Of the 173: 0 `gapless`, and of the others 168 `inadequate_flank`, 4 `crossed`, 1 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 5 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 8 | 0 |
| `one_boundary_base` | 1 | 0 |
| `inadequate_flank` | 330 | 0 |
| `gap_beside` | 0 | 146 |
| all | 339 | 146 |

**Where the nearest gap lies,** for the 330 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `right` | `D` | 1 | 330 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `right` | `D` | 5 | 5+ | 1 | `right` | 311 | 158 |
| `inadequate_flank` | `right` | `D` | 5 | 3 | 1 | `right` | 19 | 10 |

**Apart: the 146 rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows whose category does not count |
|---|---|---|---|---:|
| `gap_beside` | `right` | `I` | 1 | 146 |

#### Line 732: `CG33236`, `draw`, stratum `cross`

`NC_004354.4`, 14,061,328 to 14,061,384. 15 molecules, of which 15 count now and 0 are `left_out`. Of the 15: 0 `gapless`, and of the others 8 `crossed`, 6 `one_boundary_base`, 1 `gap_beside`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 3 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 17 | 0 |
| `one_boundary_base` | 12 | 0 |
| `gap_beside` | 1 | 0 |
| all | 30 | 0 |

**Where the nearest gap lies,** for the 1 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `D` | 1 | 1 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `D` | 2 | 1 | 5+ | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 184: `CG12819`, `draw`, stratum `cross`

`NT_033777.3`, 10,337,160 to 10,337,221. 155 molecules, of which 155 count now and 0 are `left_out`. Of the 155: 0 `gapless`, and of the others 155 `crossed`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 316 | 0 |
| all | 316 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 1345: `CG8799`, `draw`, stratum `cross`

`NT_033778.4`, 9,391,421 to 9,391,476. 58 molecules, of which 58 count now and 0 are `left_out`. Of the 58: 0 `gapless`, and of the others 58 `crossed`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 115 | 0 |
| all | 115 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 842: `CG40196`, `draw`, stratum `boundary`

`NT_033778.4`, 1,516,662 to 1,521,331. 376 molecules, of which 376 count now and 0 are `left_out`. Of the 376: 0 `gapless`, and of the others 369 `one_boundary_base`, 5 `mixed`, 2 `crossed`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 5 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 28 | 0 |
| `one_boundary_base` | 2,564 | 0 |
| all | 2,592 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 848: `CG4021`, `draw`, stratum `boundary`

`NT_033778.4`, 21,774,519 to 21,774,589. 107 molecules, of which 107 count now and 0 are `left_out`. Of the 107: 0 `gapless`, and of the others 107 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 107 | 0 |
| all | 107 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 603: `CG31668`, `draw`, stratum `boundary`

`NT_033779.5`, 2,205,868 to 2,205,933. 148 molecules, of which 148 count now and 0 are `left_out`. Of the 148: 0 `gapless`, and of the others 147 `one_boundary_base`, 1 `gap_beside`. Under `gapless_3` 1, under `gapless_4` 1, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 3 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 147 | 0 |
| `gap_beside` | 1 | 0 |
| all | 148 | 0 |

**Where the nearest gap lies,** for the 1 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `I` | 4 | 1 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `I` | 1 | 4 | 5+ | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 159: `CG12359`, `draw`, stratum `flank`

`NC_004354.4`, 19,203,992 to 19,204,063. 179 molecules, of which 179 count now and 0 are `left_out`. Of the 179: 0 `gapless`, and of the others 167 `crossed`, 12 `inadequate_flank`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 4 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 167 | 0 |
| `inadequate_flank` | 12 | 0 |
| all | 179 | 0 |

**Where the nearest gap lies,** for the 12 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 1 | 9 | 75.0% |
| `inadequate_flank` | `left` | `D` | 2 | 3 | 25.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 11+ | 1 | 4 | `left` | 9 | 9 |
| `inadequate_flank` | `left` | `D` | 11+ | 2 | 5+ | `left` | 3 | 3 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 661: `CG32580`, `draw`, stratum `underhalf`

`NC_004354.4`, 16,048,677 to 16,049,412. 616 molecules, of which 616 count now and 0 are `left_out`. Of the 616: 18 `gapless`, and of the others 357 `mixed`, 241 `crossed`. Under `gapless_3` 194, under `gapless_4` 192, and under `gapless_5` 18 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 35 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `gapless` | 21 | 0 |
| `crossed` | 20,742 | 915 |
| `one_boundary_base` | 10 | 0 |
| `inserted_at_boundary` | 231 | 0 |
| `inadequate_flank` | 1,224 | 128 |
| `gap_beside` | 520 | 0 |
| all | 22,748 | 1,043 |

**Where the nearest gap lies,** for the 1,744 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 1 | 1,156 | 66.3% |
| `gap_beside` | `left` | `I` | 4 | 170 | 9.7% |
| `gap_beside` | `left` | `D` | 1 | 168 | 9.6% |
| `gap_beside` | `left` | `D` | 4 | 97 | 5.6% |
| `inadequate_flank` | `left` | `D` | 2 | 68 | 3.9% |
| `gap_beside` | `tie` | `D/I` | 4 | 65 | 3.7% |
| `gap_beside` | `left` | `I` | 3 | 6 | 0.3% |
| `gap_beside` | `left` | `I` | 1 | 4 | 0.2% |
| `gap_beside` | `left` | `I` | 2 | 3 | 0.2% |
| `gap_beside` | `tie` | `I/I` | 2 | 2 | 0.1% |
| `gap_beside` | `tie` | `I/I` | 3 | 2 | 0.1% |
| `gap_beside` | `tie` | `I/I` | 4 | 2 | 0.1% |
| `gap_beside` | `right` | `I` | 4 | 1 | 0.1% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 11+ | 1 | 5+ | `left` | 1,143 | 165 |
| `gap_beside` | `left` | `D` | 1 | 1 | 5+ | `.` | 164 | 98 |
| `gap_beside` | `left` | `D` | 3 | 4 | 5+ | `.` | 97 | 55 |
| `gap_beside` | `left` | `I` | 2 | 4 | 5+ | `.` | 86 | 79 |
| `gap_beside` | `left` | `I` | 4 | 4 | 5+ | `.` | 83 | 64 |
| `inadequate_flank` | `left` | `D` | 11+ | 2 | 5+ | `left` | 68 | 68 |
| `gap_beside` | `tie` | `D/I` | 2/4 | 4 | 4 | `.` | 63 | 40 |
| `inadequate_flank` | `left` | `D` | 1 | 1 | 5+ | `left` | 13 | 13 |
| `gap_beside` | `left` | `D` | 1 | 1 | 2 | `.` | 4 | 3 |
| `gap_beside` | `left` | `I` | 1 | 1 | 5+ | `.` | 3 | 2 |
| `gap_beside` | `left` | `I` | 1 | 3 | 5+ | `.` | 3 | 2 |
| `gap_beside` | `left` | `I` | 2 | 3 | 5+ | `.` | 3 | 2 |
| `gap_beside` | `left` | `I` | 6 | 2 | 5+ | `.` | 3 | 3 |
| `gap_beside` | `tie` | `D/I` | 1/4 | 4 | 4 | `.` | 2 | 1 |
| `gap_beside` | `tie` | `I/I` | 1/8 | 3 | 3 | `.` | 2 | 2 |
| `gap_beside` | `tie` | `I/I` | 2/3 | 2 | 2 | `.` | 2 | 1 |
| `gap_beside` | `left` | `I` | 3 | 1 | 4 | `.` | 1 | 1 |
| `gap_beside` | `left` | `I` | 3 | 4 | 5+ | `.` | 1 | 1 |
| `gap_beside` | `right` | `I` | 2 | 5+ | 4 | `.` | 1 | 1 |
| `gap_beside` | `tie` | `I/I` | 2/1 | 4 | 4 | `.` | 1 | 1 |
| `gap_beside` | `tie` | `I/I` | 3/1 | 4 | 4 | `.` | 1 | 1 |

**Apart: the 128 rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows whose category does not count |
|---|---|---|---|---:|
| `inadequate_flank` | `left` | `D` | 1 | 108 |
| `inadequate_flank` | `left` | `D` | 2 | 20 |

#### Line 335: `CG1651`, `draw`, stratum `underhalf`

`NC_004353.4`, 115,203 to 115,257. 492 molecules, of which 492 count now and 0 are `left_out`. Of the 492: 0 `gapless`, and of the others 224 `gap_beside`, 155 `crossed`, 113 `inadequate_flank`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 10 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 155 | 0 |
| `inadequate_flank` | 113 | 0 |
| `gap_beside` | 377 | 0 |
| all | 645 | 0 |

**Where the nearest gap lies,** for the 490 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `I` | 1 | 377 | 76.9% |
| `inadequate_flank` | `left` | `D` | 1 | 113 | 23.1% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `I` | 4 | 1 | 3 | `.` | 328 | 208 |
| `inadequate_flank` | `left` | `D` | 11+ | 1 | 5+ | `left` | 113 | 113 |
| `gap_beside` | `left` | `I` | 3 | 1 | 3 | `.` | 34 | 31 |
| `gap_beside` | `left` | `I` | 1 | 1 | 5+ | `.` | 8 | 8 |
| `gap_beside` | `left` | `I` | 4 | 1 | 4 | `.` | 3 | 3 |
| `gap_beside` | `left` | `I` | 2 | 1 | 3 | `.` | 2 | 2 |
| `gap_beside` | `left` | `I` | 10 | 1 | 5+ | `.` | 1 | 1 |
| `gap_beside` | `left` | `I` | 3 | 1 | 4 | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 148: `CG12101`, `draw`, stratum `underhalf`

`NC_004354.4`, 11,111,412 to 11,111,474. 335 molecules, of which 335 count now and 0 are `left_out`. Of the 335: 0 `gapless`, and of the others 196 `one_boundary_base`, 139 `gap_beside`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 6 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 392 | 0 |
| `gap_beside` | 278 | 0 |
| all | 670 | 0 |

**Where the nearest gap lies,** for the 278 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `right` | `D` | 2 | 276 | 99.3% |
| `gap_beside` | `right` | `D` | 1 | 2 | 0.7% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `right` | `D` | 3 | 3 | 2 | `.` | 276 | 138 |
| `gap_beside` | `right` | `D` | 3 | 3 | 1 | `.` | 2 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

### The one joint failure, on the long reads

The molecules that each rule leaves at the intron (`long/aligned.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 669 | `CG32602` | `joint` | 162 | 162 | 4 | 4 | 157 | 157 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`long/aligned.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 669 | `CG32602` | 0 | 0 | 3 | 0 | 0 | 3 | 0 | 156 | 0 | 162 | 162 |

#### Line 669: `CG32602`, `singleton`, stratum `joint`

`NC_004354.4`, 14,282,191 to 14,282,248. 162 molecules, of which 162 count now and 0 are `left_out`. Of the 162: 0 `gapless`, and of the others 156 `mixed`, 3 `one_boundary_base`, 3 `inadequate_flank`. Under `gapless_3` 157, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 37 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 6,341 | 443 |
| `one_boundary_base` | 1,981 | 138 |
| `inserted_at_boundary` | 12 | 0 |
| `inadequate_flank` | 3,494 | 146 |
| `gap_beside` | 6 | 0 |
| all | 11,834 | 727 |

**Where the nearest gap lies,** for the 3,500 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 3 | 3,479 | 99.4% |
| `inadequate_flank` | `right` | `D` | 2 | 11 | 0.3% |
| `gap_beside` | `left` | `D` | 3 | 6 | 0.2% |
| `inadequate_flank` | `left` | `D` | 2 | 2 | 0.1% |
| `inadequate_flank` | `right` | `I` | 2 | 2 | 0.1% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 11+ | 3 | 5+ | `left` | 3,462 | 157 |
| `inadequate_flank` | `left` | `D` | 1 | 3 | 5+ | `left` | 10 | 5 |
| `inadequate_flank` | `right` | `D` | 1 | 3 | 2 | `left` | 10 | 6 |
| `inadequate_flank` | `left` | `D` | 11+ | 3 | 4 | `left` | 7 | 5 |
| `gap_beside` | `left` | `D` | 3 | 3 | 5+ | `.` | 6 | 4 |
| `inadequate_flank` | `left` | `D` | 11+ | 2 | 5+ | `left` | 2 | 2 |
| `inadequate_flank` | `right` | `I` | 1 | 3 | 2 | `left` | 2 | 2 |
| `inadequate_flank` | `right` | `D` | 11+ | 5+ | 2 | `right` | 1 | 1 |

**Apart: the 146 rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows whose category does not count |
|---|---|---|---|---:|
| `inadequate_flank` | `left` | `D` | 3 | 146 |

### The two targeted introns, on the long reads

The molecules that each rule leaves at the intron (`long/aligned.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | `boundary` | 166 | 166 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 533 | `CG3019` | `boundary` | 142 | 142 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`long/aligned.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | 0 | 1 | 164 | 0 | 0 | 0 | 1 | 0 | 0 | 166 | 166 |
| 533 | `CG3019` | 0 | 0 | 142 | 0 | 0 | 0 | 0 | 0 | 0 | 142 | 142 |

#### Line 480: `CG2033`, `targeted`, stratum `boundary`

`NC_004354.4`, 13,337,540 to 13,337,602. 166 molecules, of which 166 count now and 0 are `left_out`. Of the 166: 0 `gapless`, and of the others 164 `one_boundary_base`, 1 `crossed`, 1 `gap_beside`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 4 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 1 | 0 |
| `one_boundary_base` | 164 | 0 |
| `gap_beside` | 1 | 0 |
| all | 166 | 0 |

**Where the nearest gap lies,** for the 1 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `D` | 2 | 1 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `D` | 3 | 2 | 5+ | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 533: `CG3019`, `targeted`, stratum `boundary`

`NC_004354.4`, 1,033,408 to 1,040,986. 142 molecules, of which 142 count now and 0 are `left_out`. Of the 142: 0 `gapless`, and of the others 142 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`long/aligned.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 284 | 0 |
| all | 284 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**
