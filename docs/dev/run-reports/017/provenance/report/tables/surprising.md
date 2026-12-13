**Nothing stopped, and every number that the specification says is known beforehand holds,** in steps A and B. `shared_adds_up.py` ran twice and printed 209 lines on standard output: 59 begin with `holds` and 150 with `counted`. On standard error it printed `every check holds` each time, and nothing else. No records table was made again. **[ran]**

**One of the 13 initial choices of the draw does not stand.** The specification says that with no molecule shared the script takes exactly those 13. With the loss sets of this run it takes 12 of them: `lower_share` rank 6 (`CG9580`) was passed over for shared molecules, since 12 of its 13 lost molecules are lost molecules of a line taken before it, and the reserve of rank 7 of that stratum (`CG5887`) is taken in its place. No stratum stayed short, and no two lines that are taken share a lost molecule (section 7, the draw). The sample stays provisional until the review agent has checked both tables of the draw. **[ran]**

**What was not known beforehand: the lost molecules, once each.** A count of distinct molecules cannot by itself establish independent loci, or accuracy, and a set that two introns share has more than one possible cause, of which this run tells none from another. **[read]** (the specification)

**The molecules at an intron and the molecules, and the genes that lose their last call** (`long/shared.shared.tsv` and `short/shared.run013.shared.tsv`). The pairs of rules are never added, and neither are the two samples: **[ran]**

| Sample | Pair of rules | Molecules at an intron lost | Molecules lost | Lost at more than one intron | Lost in more than one gene | Genes that lose their last call | Of those, share a lost molecule with another such gene |
|---|---|---:|---:|---:|---:|---:|---:|
| the long reads | `as_now` to `gapless_5` | 24,008 | 15,173 | 3,700 | 808 | 94 | 40 |
| the long reads | `gapless_1` to `gapless_3` | 9,301 | 7,398 | 682 | 323 | 62 | 35 |
| the long reads | `gapless_1` to `gapless_5` | 14,695 | 10,536 | 1,756 | 488 | 75 | 38 |
| the long reads | `aligned_5_and_boundary_aligned` to `gapless_5` | 14,028 | 10,611 | 1,616 | 489 | 75 | 38 |
| the pairs of ISO1, rows of run 013 | `as_now` to `gapless_5` | 13,749 | 12,701 | 904 | 111 | 10 | 0 |
| the pairs of ISO1, rows of run 013 | `gapless_1` to `gapless_3` | 8,616 | 8,559 | 57 | 56 | 3 | 0 |
| the pairs of ISO1, rows of run 013 | `gapless_1` to `gapless_5` | 9,477 | 9,373 | 104 | 56 | 6 | 0 |
| the pairs of ISO1, rows of run 013 | `aligned_5_and_boundary_aligned` to `gapless_5` | 9,208 | 9,152 | 56 | 55 | 7 | 0 |

**The four groups of run 016, on the long reads** (`long/shared.shared_groups.tsv`; section 7 has the other three pairs of rules): **[ran]**

- **`left_insertion_of_3_after_2`,** `gapless_1` to `gapless_5`: its 21 introns (21 distinct intervals) have 8 distinct loss sets that overlap, every two of them, by 29 to 61 molecules. 14 of the introns have one set. The 1,220 molecules at an intron are 61 molecules, and no molecule is in all of the sets. **[ran]**
- **`same_summary_of_14`,** `gapless_1` to `gapless_5`: its 14 introns (14 distinct intervals) have one loss set: the 854 molecules at an intron are 61 molecules, each lost at every one of them. **[ran]**
- **`same_summary_of_5`,** `gapless_1` to `gapless_5`: its 5 introns (5 distinct intervals) have one loss set: the 155 molecules at an intron are 31 molecules, each lost at every one of them. **[ran]**
- **`same_summary_of_2`,** `gapless_1` to `gapless_5`: its 2 introns (1 distinct interval) have one loss set: the 112 molecules at an intron are 56 molecules, each lost at every one of them. **[ran]**

**On the pairs, few molecules are lost at more than one intron.** From `gapless_1` to `gapless_5` the 9,477 molecules at an intron are 9,373 molecules, and `Dmel_CR45851` loses 7,340 of them, 7,284 at that intron alone. No gene that loses its last call on the pairs shares a lost molecule with another gene that loses its last call, under any of the four pairs of rules. **[ran]**
