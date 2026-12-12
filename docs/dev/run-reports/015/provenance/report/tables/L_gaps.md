**The gaps** (`long/aligned.gaps.tsv`, 185 lines): the rows that count of the classes `inadequate_flank` (128,493 rows) and `gap_beside` (46,718 rows), each row once, by the side with the shorter run. `left` and `right` are on the transcript. A row whose two runs are the same is a `tie`, and is given apart below. No run ends at clipped bases or at the end of an alignment. **[ran]**

By side: **[ran]**

| Class | Rows that count | Shorter run on the `left` | On the `right` | `tie` |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 128,493 | 125,637 | 2,696 | 160 |
| `gap_beside` | 46,718 | 35,334 | 10,646 | 738 |

What ends the shorter run, for the rows that are no tie: **[ran]**

| Class | Rows with one shorter run | Ended by an insertion (`I`) | By a deletion (`D`) | By a skip (`N`) |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 128,333 | 24 (0.0%) | 128,309 (100.0%) | 0 (0.0%) |
| `gap_beside` | 45,980 | 34,435 (74.9%) | 11,545 (25.1%) | 0 (0.0%) |

Its length, in reference bases for a deletion or a skip and in read bases for an insertion. Lengths above 10 are `11+`: **[ran]**

| Class | Ends with | Length 1 | Length 2 | Length 3 | Length 4 | Length 5 | Length 6 | Length 7 | Length 8 | Length 9 | Length 10 | Length 11+ |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `inadequate_flank` | `I` | 21 | 1 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `inadequate_flank` | `D` | 486 | 1,447 | 837 | 96 | 330 | 1,446 | 2 | 59 | 5 | 310 | 123,291 |
| `gap_beside` | `I` | 24,566 | 1,808 | 3,408 | 3,257 | 862 | 277 | 24 | 212 | 20 | 1 | 0 |
| `gap_beside` | `D` | 7,306 | 1,238 | 2,063 | 87 | 851 | 0 | 0 | 0 | 0 | 0 | 0 |

Its distance from the junction (`run`: the transcript bases next to the junction on that side that the record aligns in one stretch, so a run of 0 means that the gap lies at the base at the junction itself, which a row of these two classes cannot have, and a run of 2 that two bases are aligned before the gap): **[ran]**

| Class | Ends with | Run 1 | Run 2 | Run 3 | Run 4 |
|---|---|---:|---:|---:|---:|
| `inadequate_flank` | `I` | 4 | 20 | 0 | 0 |
| `inadequate_flank` | `D` | 3,677 | 1,294 | 58,083 | 65,255 |
| `gap_beside` | `I` | 6,758 | 21,821 | 4,551 | 1,305 |
| `gap_beside` | `D` | 3,578 | 3,884 | 2,091 | 1,992 |

`short_side`, the side with fewer than five aligned bases in the window, which need not be the side with the shorter run. All rows of the two classes, ties too: **[ran]**

| Class | Short side `left` | `right` | `both` | neither (`.`) |
|---|---:|---:|---:|---:|
| `inadequate_flank` | 127,241 | 1,245 | 7 | 0 |
| `gap_beside` | 0 | 0 | 0 | 46,718 |

**The ties:** 898 rows have two runs of the same length. What ends each, the left one first, over all lengths of the gaps: **[ran]**

| Class | What ends the left run / the right run | Both runs | Rows that count |
|---|---|---:|---:|
| `gap_beside` | `I/I` | 1 | 295 |
| `gap_beside` | `I/I` | 2 | 213 |
| `gap_beside` | `I/I` | 3 | 95 |
| `gap_beside` | `D/I` | 4 | 69 |
| `gap_beside` | `D/I` | 1 | 28 |
| `gap_beside` | `D/D` | 2 | 21 |
| `gap_beside` | `D/D` | 1 | 7 |
| `gap_beside` | `D/D` | 4 | 4 |
| `gap_beside` | `I/I` | 4 | 4 |
| `gap_beside` | `I/D` | 3 | 1 |
| `gap_beside` | `I/D` | 4 | 1 |
| `inadequate_flank` | `I/D` | 1 | 104 |
| `inadequate_flank` | `D/D` | 1 | 24 |
| `inadequate_flank` | `D/D` | 4 | 18 |
| `inadequate_flank` | `D/D` | 2 | 8 |
| `inadequate_flank` | `D/D` | 3 | 3 |
| `inadequate_flank` | `D/I` | 3 | 3 |
