**The draw of the review agent, applied to the loss sets of `gapless_1` to `gapless_5`** (`long/shared.draw.tsv`). The sample stays provisional, and nobody looks at a sequence of any site until the review agent has checked both tables. **[read]** (the specification)

**12 of the 13 initial choices stand, and 1 was replaced.** The initial choice `lower_share` rank 6 (`CG9580`, `NC_004354.4` 20,174,865 to 20,174,931, 13 lost molecules) was passed over. Its conflicts when its stratum closed: shared molecules. 1 line taken by then has 12 of its 13 lost molecules (`lower_share` rank 1). In its place the rule took the reserve of rank 7 of that stratum (`CG5887`, `NT_033777.3` 12,446,315 to 12,446,375, 11 lost molecules). **No stratum stayed short:** 13 lines are taken, as many as the strata have initial choices. No line that is taken shares a lost molecule with a line taken before it, so the second pass accepted no sharing. **[ran]**

By stratum, in the order of the table: **[ran]**

| Stratum | Lines | Initial choices | Taken | Initial choices that stand | Reserves taken | Passed over | Not reached |
|---|---:|---:|---:|---:|---|---:|---:|
| `cluster` | 21 | 1 | 1 | 1 | . | 0 | 20 |
| `insertion` | 28 | 3 | 3 | 3 | . | 0 | 25 |
| `deletion` | 24 | 3 | 3 | 3 | . | 0 | 21 |
| `junction` | 6 | 2 | 2 | 2 | . | 0 | 4 |
| `lower_share` | 9 | 2 | 2 | 1 | rank 7 | 5 | 2 |
| `retained` | 5 | 2 | 2 | 2 | . | 1 | 2 |

**Every line that was taken, in the order of taking** (13 lines): **[ran]**

| Order of taking | Stratum | Rank | Status in the draw | Gene | Contig | Intron start | Intron end | Lost molecules | Lines taken before that share a molecule | Its molecules that they have |
|---:|---|---:|---|---|---|---:|---:|---:|---:|---:|
| 1 | `cluster` | 1 | initial | `CG46509` | `NC_004354.4` | 22,173,001 | 22,173,073 | 61 | 0 | 0 |
| 2 | `insertion` | 1 | initial | `CG8331` | `NT_033778.4` | 14,170,723 | 14,172,289 | 221 | 0 | 0 |
| 3 | `insertion` | 2 | initial | `CG4766` | `NC_004354.4` | 5,998,823 | 5,998,946 | 133 | 0 | 0 |
| 4 | `insertion` | 3 | initial | `CG4021` | `NT_033778.4` | 21,774,168 | 21,774,250 | 100 | 0 | 0 |
| 5 | `deletion` | 1 | initial | `CG17632` | `NT_033778.4` | 23,529,627 | 23,537,148 | 95 | 0 | 0 |
| 6 | `deletion` | 2 | initial | `CG7589` | `NT_037436.4` | 17,473,447 | 17,473,691 | 166 | 0 | 0 |
| 7 | `deletion` | 3 | initial | `CG33556` | `NT_037436.4` | 7,095,401 | 7,111,063 | 71 | 0 | 0 |
| 8 | `junction` | 1 | initial | `CG7900` | `NT_033777.3` | 8,101,814 | 8,104,845 | 94 | 0 | 0 |
| 9 | `junction` | 2 | initial | `CG32443` | `NT_037436.4` | 21,306,199 | 21,315,305 | 200 | 0 | 0 |
| 10 | `lower_share` | 1 | initial | `CG46275` | `NC_004354.4` | 20,198,132 | 20,198,198 | 31 | 0 | 0 |
| 11 | `lower_share` | 7 | reserve | `CG5887` | `NT_033777.3` | 12,446,315 | 12,446,375 | 11 | 0 | 0 |
| 12 | `retained` | 1 | initial | `CG10327` | `NT_033778.4` | 23,860,516 | 23,860,570 | 11 | 0 | 0 |
| 13 | `retained` | 3 | initial | `CG32602` | `NC_004354.4` | 14,281,416 | 14,281,530 | 78 | 0 | 0 |

**Every line that was passed over** (6 lines), with its conflicts when its stratum closed, which can be more than kept it out when it was first asked. The other 74 lines are `not_reached`: their stratum was full before their rank came: **[ran]**

| Stratum | Rank | Status in the draw | Gene | Contig | Intron start | Intron end | Lost molecules | Its conflicts when its stratum closed | Lines taken by then that share a molecule | Its molecules that they have |
|---|---:|---|---|---|---:|---:|---:|---|---:|---:|
| `lower_share` | 2 | reserve | `CG46276` | `NC_004354.4` | 20,205,856 | 20,205,922 | 31 | the same summary, shared molecules | 1 | 31 |
| `lower_share` | 3 | reserve | `CG33497` | `NC_004354.4` | 20,182,692 | 20,182,758 | 31 | the same summary, shared molecules | 1 | 31 |
| `lower_share` | 4 | reserve | `CG18000` | `NC_004354.4` | 20,229,073 | 20,229,139 | 31 | the same summary, shared molecules | 1 | 31 |
| `lower_share` | 5 | reserve | `CG32823` | `NC_004354.4` | 20,190,416 | 20,190,482 | 31 | the same summary, shared molecules | 1 | 31 |
| `lower_share` | 6 | initial | `CG9580` | `NC_004354.4` | 20,174,865 | 20,174,931 | 13 | shared molecules | 1 | 12 |
| `retained` | 2 | reserve | `CG8331` | `NT_033778.4` | 14,172,684 | 14,172,746 | 10 | the gene, shared molecules | 1 | 9 |

**`long/shared.draw_pairs.tsv`, whole** (6 lines): the pairs of lines that share a lost molecule, of a line and a line that it was set against: **[ran]**

| First line | Second line | Lost molecules of the first | Of the second | In both | Both taken |
|---|---|---:|---:|---:|---|
| `insertion` rank 1 | `retained` rank 2 | 221 | 10 | 9 | no |
| `lower_share` rank 1 | `lower_share` rank 2 | 31 | 31 | 31 | no |
| `lower_share` rank 1 | `lower_share` rank 3 | 31 | 31 | 31 | no |
| `lower_share` rank 1 | `lower_share` rank 4 | 31 | 31 | 31 | no |
| `lower_share` rank 1 | `lower_share` rank 5 | 31 | 31 | 31 | no |
| `lower_share` rank 1 | `lower_share` rank 6 | 31 | 13 | 12 | no |

**The overlap among the sites that are taken:** 0 lines of `long/shared.draw_pairs.tsv` have `both_taken` = `yes`. All 6 lines of the table are of a line that was passed over, and are there so that the table can be checked. **[ran]**
