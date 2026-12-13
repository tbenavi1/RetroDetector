**The same sets and the overlaps** (`short/shared.run013.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, and `.shared_components.tsv`). Two introns have the same set when each has every lost molecule of the other. A component is every intron that is joined to another by an overlap, directly or through others, and a chain of overlaps need not have a molecule in common: the column "in all of them" says whether a component has: **[ran]**

|  | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| Pairs of introns that share a lost molecule | 8 | 2 | 5 | 2 |
| Of them, with the same set | 1 | 0 | 1 | 1 |
| Introns that share a lost molecule with another | 13 | 4 | 7 | 4 |
| Same sets with two introns or more | 1 | 0 | 1 | 1 |
| Introns that they hold | 2 | 0 | 2 | 2 |
| Introns of each same set | 2 | . | 2 | 2 |
| Components | 6 | 2 | 3 | 2 |
| Introns in components | 13 | 4 | 7 | 4 |
| Components of three introns or more | 1 | 0 | 1 | 0 |

`as_now` to `gapless_5`: a line for every component of three introns or more, 1 of 6 (`short/shared.run013.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 4 | 3 | 3 | 1 | 3 | 0 | 2,932 | 2,061 | 144 | 3 | 1 | 3 | 3 | 268 | 426 |

`gapless_1` to `gapless_3`: no component has three introns or more. **[ran]**

`gapless_1` to `gapless_5`: a line for every component of three introns or more, 1 of 3 (`short/shared.run013.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 3 | 1 | 3 | 0 | 656 | 609 | 0 | 3 | 1 | 3 | 3 | 2 | 42 |

`aligned_5_and_boundary_aligned` to `gapless_5`: no component has three introns or more. **[ran]**
