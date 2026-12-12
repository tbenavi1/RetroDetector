**The gaps** (`short/aligned.run013.gaps.tsv`, 63 lines): the rows that count of the classes `inadequate_flank` (1,332 rows) and `gap_beside` (11,800 rows), each row once, by the side with the shorter run. `left` and `right` are on the transcript. A row whose two runs are the same is a `tie`, and is given apart below. No run ends at clipped bases or at the end of an alignment. **[ran]**

By side: **[ran]**

| Class | Rows that count | Shorter run on the `left` | On the `right` | `tie` |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 1,332 | 1,224 | 105 | 3 |
| `gap_beside` | 11,800 | 11,523 | 276 | 1 |

What ends the shorter run, for the rows that are no tie: **[ran]**

| Class | Rows with one shorter run | Ended by an insertion (`I`) | By a deletion (`D`) | By a skip (`N`) |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 1,329 | 0 (0.0%) | 1,329 (100.0%) | 0 (0.0%) |
| `gap_beside` | 11,799 | 11,047 (93.6%) | 752 (6.4%) | 0 (0.0%) |

Its length, in reference bases for a deletion or a skip and in read bases for an insertion. Lengths above 10 are `11+`: **[ran]**

| Class | Ends with | Length 1 | Length 2 | Length 3 | Length 4 | Length 5 | Length 6 | Length 7 | Length 8 | Length 9 | Length 11+ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `D` | 0 | 0 | 0 | 0 | 0 | 31 | 41 | 1 | 425 | 831 |
| `gap_beside` | `I` | 603 | 0 | 10,322 | 23 | 0 | 0 | 0 | 0 | 99 | 0 |
| `gap_beside` | `D` | 302 | 98 | 29 | 307 | 16 | 0 | 0 | 0 | 0 | 0 |

Its distance from the junction (`run`: the transcript bases next to the junction on that side that the record aligns in one stretch, so a run of 0 means that the gap lies at the base at the junction itself, which a row of these two classes cannot have, and a run of 2 that two bases are aligned before the gap): **[ran]**

| Class | Ends with | Run 1 | Run 2 | Run 3 | Run 4 |
|---|---|---:|---:|---:|---:|
| `inadequate_flank` | `D` | 475 | 51 | 198 | 605 |
| `gap_beside` | `I` | 10,327 | 579 | 131 | 10 |
| `gap_beside` | `D` | 399 | 278 | 36 | 39 |

`short_side`, the side with fewer than five aligned bases in the window, which need not be the side with the shorter run. All rows of the two classes, ties too: **[ran]**

| Class | Short side `left` | `right` | `both` | neither (`.`) |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 1,226 | 105 | 1 | 0 |
| `gap_beside` | 0 | 0 | 0 | 11,800 |

**The ties:** 4 rows have two runs of the same length. What ends each, the left one first, over all lengths of the gaps: **[ran]**

| Class | What ends the left run / the right run | Both runs | Rows that count |
|---|---|---:|---:|
| `gap_beside` | `I/I` | 1 | 1 |
| `inadequate_flank` | `D/I` | 1 | 3 |
