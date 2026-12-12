**The sites.** The specification gives 19 sites in all, 2 drawn introns with a candidate, and 1 with a context site. The run found 19, 2, and 1: this holds. **[ran]**

**The two with a candidate are the targeted ones:** the drawn introns with a candidate are those of line 480 (`CG2033`, `targeted`), line 533 (`CG3019`, `targeted`). This holds. **[ran]**

The two targeted introns and the other thirteen, statement by statement: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| `CG2033` has two candidates, with the same start as the drawn intron and their ends 4 and 8 bases on | candidates at the offsets (0, 4), (0, 8) | holds |
| Each has 166 molecules, all of them direct | 166 molecules and 166 direct; 166 and 166 | holds |
| At the one 4 bases on, all 166 are direct without an inserted base | 166 | holds |
| At the one 8 bases on, 1 is, and the other 165 are direct only by a record with read bases inserted between the two bases | 1 without an inserted base, of 166 direct | holds |
| The drawn intron has 166 molecules too | 166 | holds |
| One context site: an intron of the gene that ends before the drawn one begins, with 35 bases between the two | 1 context site, with 35 bases between its end and the drawn start | holds |
| `CG3019` has one candidate, 6 and 5 bases before at its two ends | candidate at the offsets (-6, -5) | holds |
| with 77 molecules, all direct, and all without an inserted base | 77 molecules, 77 direct, 77 without an inserted base | holds |
| The drawn intron has 142 | 142 | holds |
| None of the twelve drawn introns and not the joint one has another site | 13 of the 13 have no other site | holds |

**The molecules at each drawn intron,** as the run found them, with the number of the specification in brackets. The last two columns set `aligned_5_and_not_crossed_in_the_table` of the summary beside the direct and the shifted molecules together: **[ran]**

| Line | Gene | Stratum | Molecules | That count | `direct` | `possible_shift` |  | `aligned_5_and_not_crossed_in_the_table` | Beside `direct` and `possible_shift` together |
|---:|---|---|---:|---:|---:|---:|---|---:|---|
| 732 | `CG33236` | cross | 15 (15) | 15 (15) | 1 (1) | 6 (6) | holds | 7 | the same |
| 184 | `CG12819` | cross | 155 (155) | 155 (155) | 0 (0) | 0 (0) | holds | 0 | the same |
| 1345 | `CG8799` | cross | 58 (58) | 58 (58) | 0 (0) | 0 (0) | holds | 0 | the same |
| 842 | `CG40196` | boundary | 376 (376) | 376 (376) | 0 (0) | 374 (374) | holds | 374 | the same |
| 848 | `CG4021` | boundary | 107 (107) | 107 (107) | 0 (0) | 107 (107) | holds | 107 | the same |
| 603 | `CG31668` | boundary | 148 (148) | 148 (148) | 1 (1) | 147 (147) | holds | 148 | the same |
| 648 | `CG32506` | flank | 190 (190) | 190 (190) | 0 (0) | 0 (0) | holds | 0 | the same |
| 693 | `CG32744` | flank | 184 (184) | 173 (173) | 0 (0) | 0 (0) | holds | 0 | the same |
| 159 | `CG12359` | flank | 179 (179) | 179 (179) | 0 (0) | 0 (0) | holds | 0 | the same |
| 661 | `CG32580` | underhalf | 616 (616) | 616 (616) | 265 (265) | 0 (0) | holds | 265 | the same |
| 335 | `CG1651` | underhalf | 492 (492) | 492 (492) | 224 (224) | 0 (0) | holds | 224 | the same |
| 148 | `CG12101` | underhalf | 335 (335) | 335 (335) | 139 (139) | 196 (196) | holds | 335 | the same |
| 669 | `CG32602` | joint | 162 (162) | 162 (162) | 4 (4) | 1 (1) | holds | 5 | the same |
| 480 | `CG2033` | boundary, targeted | 166 (166) | 166 (166) | 1 (1) | 164 (164) | holds | 165 | the same |
| 533 | `CG3019` | boundary, targeted | 142 (142) | 142 (142) | 0 (0) | 142 (142) | holds | 142 | the same |

**A molecule that does not count is `left_out`, and is apart from the support:** line 693 has 184 molecules, of which 173 count and 11 are left out. **[ran]**
