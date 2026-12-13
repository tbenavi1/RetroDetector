**The molecules at an intron that each group loses, known beforehand:** in each cell the number of the specification and then that of this run (`long/shared.shared_groups.tsv`, the column `lost_sum`): **[ran]**

| Group | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |  |
|---|---:|---:|---:|---:|---|
| `left_insertion_of_3_after_2` | 1,220, 1,220 | 1,220, 1,220 | 1,220, 1,220 | 1,220, 1,220 | holds |
| `same_summary_of_14` | 854, 854 | 854, 854 | 854, 854 | 854, 854 | holds |
| `same_summary_of_5` | 160, 160 | 150, 150 | 155, 155 | 155, 155 | holds |
| `same_summary_of_2` | 112, 112 | 0, 0 | 112, 112 | 112, 112 | holds |

**The four groups, under each pair of rules** (`long/shared.shared_groups.tsv`). Every intron of every group is called under the first rule of each pair, so every one has a loss set and a line. The smallest overlap is over all pairs of introns of the group, and is 0 when two of them share nothing: **[ran]**

| Pair of rules | Group | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap of two | Largest overlap of two |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | `left_insertion_of_3_after_2` | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| `as_now` to `gapless_5` | `same_summary_of_14` | 14 | 14 | 14 | 14 | 0 | 854 | 61 | 61 | 1 | 14 | 91 | 91 | 61 | 61 |
| `as_now` to `gapless_5` | `same_summary_of_5` | 5 | 5 | 5 | 5 | 0 | 160 | 32 | 32 | 1 | 5 | 10 | 10 | 32 | 32 |
| `as_now` to `gapless_5` | `same_summary_of_2` | 2 | 1 | 2 | 2 | 0 | 112 | 56 | 56 | 1 | 2 | 1 | 1 | 56 | 56 |
| `gapless_1` to `gapless_3` | `left_insertion_of_3_after_2` | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| `gapless_1` to `gapless_3` | `same_summary_of_14` | 14 | 14 | 14 | 14 | 0 | 854 | 61 | 61 | 1 | 14 | 91 | 91 | 61 | 61 |
| `gapless_1` to `gapless_3` | `same_summary_of_5` | 5 | 5 | 5 | 5 | 0 | 150 | 30 | 30 | 1 | 5 | 10 | 10 | 30 | 30 |
| `gapless_1` to `gapless_3` | `same_summary_of_2` | 2 | 1 | 2 | 0 | 2 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 |
| `gapless_1` to `gapless_5` | `left_insertion_of_3_after_2` | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| `gapless_1` to `gapless_5` | `same_summary_of_14` | 14 | 14 | 14 | 14 | 0 | 854 | 61 | 61 | 1 | 14 | 91 | 91 | 61 | 61 |
| `gapless_1` to `gapless_5` | `same_summary_of_5` | 5 | 5 | 5 | 5 | 0 | 155 | 31 | 31 | 1 | 5 | 10 | 10 | 31 | 31 |
| `gapless_1` to `gapless_5` | `same_summary_of_2` | 2 | 1 | 2 | 2 | 0 | 112 | 56 | 56 | 1 | 2 | 1 | 1 | 56 | 56 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `left_insertion_of_3_after_2` | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `same_summary_of_14` | 14 | 14 | 14 | 14 | 0 | 854 | 61 | 61 | 1 | 14 | 91 | 91 | 61 | 61 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `same_summary_of_5` | 5 | 5 | 5 | 5 | 0 | 155 | 31 | 31 | 1 | 5 | 10 | 10 | 31 | 31 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | `same_summary_of_2` | 2 | 1 | 2 | 2 | 0 | 112 | 56 | 56 | 1 | 2 | 1 | 1 | 56 | 56 |

**What the counts show for each group, and no more.** `gapless_1` to `gapless_5` is the comparison that the groups were made from, and the other three pairs say how much the answer depends on the pair. That introns have one loss set does not say why, and the run says of no gene that it is a copy of another. **[read]** (the specification)

- **`left_insertion_of_3_after_2`,** `gapless_1` to `gapless_5`: its 21 introns (21 distinct intervals) have 8 distinct loss sets that overlap, every two of them, by 29 to 61 molecules. 14 of the introns have one set. The 1,220 molecules at an intron are 61 molecules, and no molecule is in all of the sets. The counts are the same under the other three pairs of rules. **[ran]**
- **`same_summary_of_14`,** `gapless_1` to `gapless_5`: its 14 introns (14 distinct intervals) have one loss set: the 854 molecules at an intron are 61 molecules, each lost at every one of them. The counts are the same under the other three pairs of rules. **[ran]**
- **`same_summary_of_5`,** `gapless_1` to `gapless_5`: its 5 introns (5 distinct intervals) have one loss set: the 155 molecules at an intron are 31 molecules, each lost at every one of them. The counts are the same under `aligned_5_and_boundary_aligned` to `gapless_5`. Under `as_now` to `gapless_5`: its 5 introns (5 distinct intervals) have one loss set: the 160 molecules at an intron are 32 molecules, each lost at every one of them. Under `gapless_1` to `gapless_3`: its 5 introns (5 distinct intervals) have one loss set: the 150 molecules at an intron are 30 molecules, each lost at every one of them. **[ran]**
- **`same_summary_of_2`,** `gapless_1` to `gapless_5`: its 2 introns (1 distinct interval) have one loss set: the 112 molecules at an intron are 56 molecules, each lost at every one of them. The counts are the same under `as_now` to `gapless_5` and `aligned_5_and_boundary_aligned` to `gapless_5`. Under `gapless_1` to `gapless_3`: both sets are empty: its 2 introns (1 distinct interval) lose no molecule under this pair of rules, so the counts do not say that they lost the same molecules. **[ran]**

**Where the introns of the groups lie among the components and the same sets** (`long/shared.shared_introns.tsv`, the columns `component` and `same_set`, and `long/shared.shared_components.tsv`). A component can hold an intron that is in no group: **[ran]**

| Group | Pair of rules | Its introns by component | By same set |
|---|---|---|---|
| `left_insertion_of_3_after_2` | `as_now` to `gapless_5` | 21 in component 29, which has 22 introns | 14 in one same set |
| `left_insertion_of_3_after_2` | `gapless_1` to `gapless_3` | 21 in component 18, which has 21 introns | 14 in one same set |
| `left_insertion_of_3_after_2` | `gapless_1` to `gapless_5` | 21 in component 22, which has 22 introns | 14 in one same set |
| `left_insertion_of_3_after_2` | `aligned_5_and_boundary_aligned` to `gapless_5` | 21 in component 24, which has 22 introns | 14 in one same set |
| `same_summary_of_14` | `as_now` to `gapless_5` | 14 in component 29, which has 22 introns | 14 in one same set |
| `same_summary_of_14` | `gapless_1` to `gapless_3` | 14 in component 18, which has 21 introns | 14 in one same set |
| `same_summary_of_14` | `gapless_1` to `gapless_5` | 14 in component 22, which has 22 introns | 14 in one same set |
| `same_summary_of_14` | `aligned_5_and_boundary_aligned` to `gapless_5` | 14 in component 24, which has 22 introns | 14 in one same set |
| `same_summary_of_5` | `as_now` to `gapless_5` | 5 in component 15, which has 6 introns | 5 in one same set |
| `same_summary_of_5` | `gapless_1` to `gapless_3` | 5 in component 11, which has 6 introns | 5 in one same set |
| `same_summary_of_5` | `gapless_1` to `gapless_5` | 5 in component 14, which has 6 introns | 5 in one same set |
| `same_summary_of_5` | `aligned_5_and_boundary_aligned` to `gapless_5` | 5 in component 14, which has 6 introns | 5 in one same set |
| `same_summary_of_2` | `as_now` to `gapless_5` | 2 in component 17, which has 2 introns | 2 in one same set |
| `same_summary_of_2` | `gapless_1` to `gapless_3` | 2 in no component | none in a same set |
| `same_summary_of_2` | `gapless_1` to `gapless_5` | 2 in component 15, which has 2 introns | 2 in one same set |
| `same_summary_of_2` | `aligned_5_and_boundary_aligned` to `gapless_5` | 2 in component 15, which has 2 introns | 2 in one same set |

**The six lines of `long/shared.shared_group_pairs.tsv` for `gapless_1` to `gapless_5`,** which set the unions of every two groups side by side: **[ran]**

| First group | Second group | Introns in both groups | Union of the first (molecules) | Union of the second (molecules) | Molecules in both unions |
|---|---|---:|---:|---:|---:|
| `left_insertion_of_3_after_2` | `same_summary_of_14` | 14 | 61 | 61 | 61 |
| `left_insertion_of_3_after_2` | `same_summary_of_5` | 0 | 61 | 31 | 0 |
| `left_insertion_of_3_after_2` | `same_summary_of_2` | 0 | 61 | 56 | 0 |
| `same_summary_of_14` | `same_summary_of_5` | 0 | 61 | 31 | 0 |
| `same_summary_of_14` | `same_summary_of_2` | 0 | 61 | 56 | 0 |
| `same_summary_of_5` | `same_summary_of_2` | 0 | 31 | 56 | 0 |
