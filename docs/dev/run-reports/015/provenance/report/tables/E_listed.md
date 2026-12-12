### Of the twelve of the draw, the one with rows here, on the pairs of ISO1, rows of run 013

The molecules that each rule leaves at the intron (`short/aligned.run013.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 842 | `CG40196` | `boundary` | 120 | 120 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`short/aligned.run013.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 842 | `CG40196` | 0 | 0 | 120 | 0 | 0 | 0 | 0 | 0 | 0 | 120 | 120 |

#### Line 842: `CG40196`, `draw`, stratum `boundary`

`NT_033778.4`, 1,516,662 to 1,521,331. 120 molecules, of which 120 count now and 0 are `left_out`. Of the 120: 0 `gapless`, and of the others 120 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`short/aligned.run013.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 656 | 0 |
| all | 656 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**

### The one joint failure, on the pairs of ISO1, rows of run 013

The molecules that each rule leaves at the intron (`short/aligned.run013.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 669 | `CG32602` | `joint` | 599 | 595 | 0 | 0 | 161 | 160 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`short/aligned.run013.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 669 | `CG32602` | 0 | 387 | 38 | 0 | 0 | 115 | 0 | 55 | 4 | 599 | 595 |

#### Line 669: `CG32602`, `singleton`, stratum `joint`

`NC_004354.4`, 14,282,191 to 14,282,248. 599 molecules, of which 595 count now and 4 are `left_out`. Of the 595: 0 `gapless`, and of the others 387 `crossed`, 115 `inadequate_flank`, 55 `mixed`, 38 `one_boundary_base`. Under `gapless_3` 160, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`short/aligned.run013.intron_gaps.tsv`, 9 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `crossed` | 523 | 1 |
| `one_boundary_base` | 53 | 0 |
| `inadequate_flank` | 174 | 6 |
| all | 750 | 7 |

**Where the nearest gap lies,** for the 174 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `inadequate_flank` | `left` | `D` | 3 | 173 | 99.4% |
| `inadequate_flank` | `left` | `D` | 2 | 1 | 0.6% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `left` | `D` | 11+ | 3 | 5+ | `left` | 173 | 160 |
| `inadequate_flank` | `left` | `D` | 9 | 2 | 4 | `both` | 1 | 1 |

**Apart: the 6 rows of the two classes whose category does not count.** They supply nothing, and their molecules are added to those of no rule: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows whose category does not count |
|---|---|---|---|---:|
| `inadequate_flank` | `left` | `D` | 3 | 6 |

### The two targeted introns, on the pairs of ISO1, rows of run 013

The molecules that each rule leaves at the intron (`short/aligned.run013.introns.tsv`). The specification asks for `gapless_3`, `gapless_4`, and `gapless_5`, and the others are beside them. An intron is called with ten molecules or more: **[ran]**

| Line | Gene | Stratum | Molecules | Count now | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_1` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | `boundary` | 58 | 58 | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| 533 | `CG3019` | `boundary` | 46 | 46 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

The molecules by class, one class for a molecule at an intron (`short/aligned.run013.intron_breakdown.tsv`). A molecule that is `left_out` has no support now and lost none: **[ran]**

| Line | Gene | `gapless` | `crossed` | `one_boundary_base` | `no_boundary_base` | `inserted_at_boundary` | `inadequate_flank` | `gap_beside` | `mixed` | `left_out` | All | Without `left_out` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 480 | `CG2033` | 0 | 0 | 57 | 0 | 0 | 0 | 0 | 1 | 0 | 58 | 58 |
| 533 | `CG3019` | 0 | 0 | 46 | 0 | 0 | 0 | 0 | 0 | 0 | 46 | 46 |

#### Line 480: `CG2033`, `targeted`, stratum `boundary`

`NC_004354.4`, 13,337,540 to 13,337,602. 58 molecules, of which 58 count now and 0 are `left_out`. Of the 58: 0 `gapless`, and of the others 57 `one_boundary_base`, 1 `mixed`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`short/aligned.run013.intron_gaps.tsv`, 2 lines for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 83 | 0 |
| `gap_beside` | 1 | 0 |
| all | 84 | 0 |

**Where the nearest gap lies,** for the 1 rows that count of the classes `inadequate_flank` and `gap_beside`, over all lengths of the gap. The run is the distance of the gap from the junction, in aligned transcript bases, and `5+` is five or more. On a `tie` the two runs are the same, and what ends each is given, the left one first: **[ran]**

| Class | Side with the shorter run | What ends it | Run on that side | Rows that count | Of the rows of the two classes |
|---|---|---|---|---:|---:|
| `gap_beside` | `left` | `D` | 1 | 1 | 100.0% |

The same rows by every column of the table. **The last column does not add up:** a molecule with rows on two lines is on both. It is not added here, and molecules by class are read from the table of classes above: **[ran]**

| Class | Side | Ends with | Length | `run_left` | `run_right` | `short_side` | Rows | `molecules_with_such_a_row` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `gap_beside` | `left` | `D` | 4 | 1 | 5+ | `.` | 1 | 1 |

No row of the two classes has a category that does not count at this intron. **[ran]**

#### Line 533: `CG3019`, `targeted`, stratum `boundary`

`NC_004354.4`, 1,033,408 to 1,040,986. 46 molecules, of which 46 count now and 0 are `left_out`. Of the 46: 0 `gapless`, and of the others 46 `one_boundary_base`. Under `gapless_3` 0, under `gapless_4` 0, and under `gapless_5` 0 molecules are left. **[ran]**

The rows by class (`short/aligned.run013.intron_gaps.tsv`, 1 line for this intron). **A row whose category does not count supplies nothing,** and is in the last column only: **[ran]**

| Class | Rows whose category counts | Rows whose category does not count |
|---|---:|---:|
| `one_boundary_base` | 124 | 0 |
| all | 124 | 0 |

No row that counts is of the class `inadequate_flank` or `gap_beside` at this intron, so there is no gap to place. **[ran]**

No row of the two classes has a category that does not count at this intron. **[ran]**
