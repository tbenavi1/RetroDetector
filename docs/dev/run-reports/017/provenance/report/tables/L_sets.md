**The same sets and the overlaps** (`long/shared.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, and `.shared_components.tsv`). Two introns have the same set when each has every lost molecule of the other. A component is every intron that is joined to another by an overlap, directly or through others, and a chain of overlaps need not have a molecule in common: the column "in all of them" says whether a component has: **[ran]**

|  | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| Pairs of introns that share a lost molecule | 517 | 292 | 383 | 395 |
| Of them, with the same set | 115 | 106 | 110 | 110 |
| Introns that share a lost molecule with another | 191 | 100 | 147 | 154 |
| Same sets with two introns or more | 14 | 5 | 7 | 7 |
| Introns that they hold | 44 | 26 | 31 | 31 |
| Introns of each same set | 14, 5, 3, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2, 2 | 14, 5, 3, 2, 2 | 14, 5, 3, 3, 2, 2, 2 | 14, 5, 3, 3, 2, 2, 2 |
| Components | 45 | 27 | 36 | 38 |
| Introns in components | 191 | 100 | 147 | 154 |
| Components of three introns or more | 27 | 12 | 22 | 23 |

`as_now` to `gapless_5`: a line for every component of three introns or more, 27 of 45 (`long/shared.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 | 0 | 3 | 74 | 44 | 1 | 3 | 1 | 3 | 3 | 1 | 29 |
| 2 | 5 | 5 | 1 | 1 | 4 | 180 | 153 | 0 | 5 | 1 | 10 | 6 | 1 | 10 |
| 3 | 3 | 3 | 3 | 1 | 2 | 163 | 155 | 2 | 3 | 1 | 3 | 3 | 2 | 5 |
| 4 | 10 | 10 | 1 | 2 | 8 | 1,042 | 280 | 0 | 10 | 1 | 45 | 38 | 1 | 261 |
| 6 | 3 | 3 | 2 | 3 | 0 | 415 | 191 | 66 | 3 | 1 | 3 | 3 | 66 | 153 |
| 7 | 3 | 3 | 2 | 1 | 2 | 180 | 176 | 1 | 3 | 1 | 3 | 3 | 1 | 3 |
| 8 | 5 | 5 | 1 | 1 | 4 | 230 | 199 | 0 | 5 | 1 | 10 | 6 | 1 | 14 |
| 9 | 8 | 8 | 1 | 3 | 5 | 752 | 237 | 0 | 7 | 2 | 28 | 20 | 1 | 236 |
| 11 | 4 | 4 | 1 | 2 | 2 | 303 | 180 | 0 | 4 | 1 | 6 | 5 | 2 | 114 |
| 14 | 3 | 3 | 1 | 2 | 1 | 154 | 129 | 8 | 3 | 1 | 3 | 3 | 8 | 16 |
| 15 | 6 | 6 | 6 | 6 | 0 | 173 | 33 | 12 | 2 | 5 | 15 | 15 | 12 | 32 |
| 18 | 5 | 5 | 2 | 3 | 2 | 366 | 182 | 0 | 4 | 2 | 10 | 7 | 3 | 166 |
| 20 | 6 | 6 | 4 | 2 | 4 | 229 | 216 | 0 | 6 | 1 | 15 | 8 | 1 | 5 |
| 22 | 3 | 3 | 1 | 1 | 2 | 187 | 183 | 0 | 3 | 1 | 3 | 2 | 1 | 3 |
| 23 | 5 | 5 | 2 | 4 | 1 | 431 | 165 | 0 | 5 | 1 | 10 | 8 | 1 | 137 |
| 26 | 9 | 9 | 1 | 1 | 8 | 3,558 | 650 | 0 | 9 | 1 | 36 | 36 | 3 | 528 |
| 27 | 3 | 3 | 1 | 2 | 1 | 410 | 168 | 80 | 3 | 1 | 3 | 3 | 80 | 162 |
| 28 | 9 | 9 | 1 | 3 | 6 | 444 | 145 | 0 | 8 | 2 | 36 | 22 | 1 | 141 |
| 29 | 22 | 22 | 22 | 22 | 0 | 2,043 | 823 | 0 | 9 | 14 | 231 | 231 | 29 | 61 |
| 32 | 3 | 3 | 1 | 3 | 0 | 307 | 153 | 66 | 3 | 1 | 3 | 3 | 68 | 78 |
| 33 | 15 | 15 | 5 | 2 | 13 | 797 | 368 | 0 | 11 | 2 | 105 | 47 | 1 | 338 |
| 34 | 5 | 5 | 2 | 4 | 1 | 513 | 201 | 2 | 5 | 1 | 10 | 10 | 2 | 105 |
| 35 | 3 | 3 | 1 | 3 | 0 | 435 | 377 | 25 | 3 | 1 | 3 | 3 | 25 | 31 |
| 37 | 5 | 5 | 2 | 3 | 2 | 601 | 349 | 0 | 5 | 1 | 10 | 7 | 1 | 137 |
| 40 | 3 | 3 | 3 | 0 | 3 | 9 | 3 | 3 | 1 | 3 | 3 | 3 | 3 | 3 |
| 41 | 3 | 3 | 1 | 1 | 2 | 191 | 177 | 0 | 3 | 1 | 3 | 2 | 1 | 13 |
| 43 | 3 | 3 | 1 | 1 | 2 | 233 | 223 | 0 | 3 | 1 | 3 | 2 | 1 | 9 |

`gapless_1` to `gapless_3`: a line for every component of three introns or more, 12 of 27 (`long/shared.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 2 | 3 | 3 | 1 | 0 | 3 | 9 | 7 | 1 | 3 | 1 | 3 | 3 | 1 | 1 |
| 3 | 8 | 8 | 1 | 1 | 7 | 291 | 271 | 0 | 8 | 1 | 28 | 11 | 1 | 6 |
| 5 | 3 | 3 | 2 | 1 | 2 | 176 | 174 | 1 | 2 | 2 | 3 | 3 | 1 | 1 |
| 7 | 5 | 5 | 1 | 2 | 3 | 444 | 236 | 0 | 5 | 1 | 10 | 8 | 1 | 168 |
| 8 | 3 | 3 | 1 | 1 | 2 | 185 | 180 | 0 | 3 | 1 | 3 | 2 | 2 | 3 |
| 11 | 6 | 6 | 6 | 6 | 0 | 162 | 30 | 12 | 2 | 5 | 15 | 15 | 12 | 30 |
| 13 | 8 | 8 | 1 | 0 | 8 | 530 | 452 | 0 | 8 | 1 | 28 | 14 | 1 | 25 |
| 18 | 21 | 21 | 21 | 21 | 0 | 1,220 | 61 | 0 | 8 | 14 | 210 | 210 | 29 | 61 |
| 21 | 3 | 3 | 1 | 0 | 3 | 17 | 11 | 1 | 3 | 1 | 3 | 3 | 1 | 5 |
| 22 | 3 | 3 | 1 | 0 | 3 | 17 | 13 | 0 | 3 | 1 | 3 | 2 | 1 | 3 |
| 24 | 3 | 3 | 3 | 0 | 3 | 9 | 3 | 3 | 1 | 3 | 3 | 3 | 3 | 3 |
| 25 | 4 | 4 | 3 | 2 | 2 | 199 | 192 | 0 | 4 | 1 | 6 | 3 | 1 | 5 |

`gapless_1` to `gapless_5`: a line for every component of three introns or more, 22 of 36 (`long/shared.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 | 0 | 3 | 71 | 43 | 1 | 3 | 1 | 3 | 3 | 1 | 27 |
| 2 | 5 | 5 | 1 | 1 | 4 | 176 | 153 | 0 | 5 | 1 | 10 | 6 | 1 | 10 |
| 3 | 3 | 3 | 3 | 1 | 2 | 107 | 99 | 2 | 3 | 1 | 3 | 3 | 2 | 5 |
| 4 | 10 | 10 | 1 | 2 | 8 | 451 | 272 | 0 | 10 | 1 | 45 | 17 | 1 | 153 |
| 6 | 3 | 3 | 2 | 1 | 2 | 178 | 174 | 1 | 3 | 1 | 3 | 3 | 1 | 3 |
| 7 | 5 | 5 | 1 | 1 | 4 | 221 | 199 | 0 | 5 | 1 | 10 | 5 | 1 | 10 |
| 8 | 7 | 7 | 1 | 2 | 5 | 449 | 236 | 0 | 7 | 1 | 21 | 12 | 1 | 168 |
| 10 | 3 | 3 | 1 | 1 | 2 | 188 | 180 | 0 | 3 | 1 | 3 | 2 | 4 | 4 |
| 14 | 6 | 6 | 6 | 6 | 0 | 168 | 32 | 12 | 2 | 5 | 15 | 15 | 12 | 31 |
| 16 | 6 | 6 | 4 | 2 | 4 | 225 | 213 | 0 | 6 | 1 | 15 | 7 | 1 | 5 |
| 17 | 3 | 3 | 1 | 1 | 2 | 187 | 183 | 0 | 3 | 1 | 3 | 2 | 1 | 3 |
| 18 | 4 | 4 | 2 | 3 | 1 | 283 | 161 | 0 | 4 | 1 | 6 | 4 | 1 | 67 |
| 19 | 8 | 8 | 1 | 0 | 8 | 2,312 | 641 | 0 | 8 | 1 | 28 | 28 | 1 | 397 |
| 20 | 3 | 3 | 1 | 2 | 1 | 263 | 160 | 4 | 3 | 1 | 3 | 3 | 4 | 75 |
| 21 | 6 | 6 | 1 | 1 | 5 | 149 | 137 | 0 | 5 | 2 | 15 | 6 | 1 | 3 |
| 22 | 22 | 22 | 22 | 22 | 0 | 2,043 | 823 | 0 | 9 | 14 | 231 | 231 | 29 | 61 |
| 24 | 7 | 7 | 3 | 0 | 7 | 58 | 32 | 0 | 5 | 3 | 21 | 10 | 1 | 8 |
| 29 | 3 | 3 | 2 | 1 | 2 | 167 | 164 | 0 | 3 | 1 | 3 | 2 | 1 | 2 |
| 31 | 3 | 3 | 1 | 0 | 3 | 28 | 18 | 1 | 3 | 1 | 3 | 3 | 1 | 7 |
| 32 | 3 | 3 | 3 | 0 | 3 | 9 | 3 | 3 | 1 | 3 | 3 | 3 | 3 | 3 |
| 33 | 3 | 3 | 1 | 1 | 2 | 182 | 173 | 0 | 3 | 1 | 3 | 2 | 1 | 8 |
| 35 | 3 | 3 | 1 | 1 | 2 | 232 | 222 | 0 | 3 | 1 | 3 | 2 | 1 | 9 |

`aligned_5_and_boundary_aligned` to `gapless_5`: a line for every component of three introns or more, 23 of 38 (`long/shared.shared_components.tsv`): **[ran]**

| Component | Introns | Distinct intervals | Genes | Lose the call | Keep it | Sum of the loss sets (molecules at an intron) | Their union (molecules) | In all of them | Distinct sets | Most introns with one set | Pairs of introns | That overlap | Smallest overlap | Largest overlap |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 3 | 3 | 3 | 0 | 3 | 71 | 43 | 1 | 3 | 1 | 3 | 3 | 1 | 27 |
| 2 | 5 | 5 | 1 | 1 | 4 | 180 | 153 | 0 | 5 | 1 | 10 | 6 | 1 | 10 |
| 3 | 3 | 3 | 3 | 1 | 2 | 109 | 101 | 2 | 3 | 1 | 3 | 3 | 2 | 5 |
| 4 | 10 | 10 | 1 | 2 | 8 | 458 | 272 | 0 | 10 | 1 | 45 | 20 | 1 | 153 |
| 5 | 3 | 3 | 2 | 3 | 0 | 415 | 191 | 66 | 3 | 1 | 3 | 3 | 66 | 153 |
| 6 | 3 | 3 | 2 | 1 | 2 | 180 | 176 | 1 | 3 | 1 | 3 | 3 | 1 | 3 |
| 7 | 5 | 5 | 1 | 1 | 4 | 224 | 199 | 0 | 5 | 1 | 10 | 6 | 1 | 10 |
| 8 | 7 | 7 | 1 | 2 | 5 | 405 | 235 | 0 | 7 | 1 | 21 | 12 | 1 | 125 |
| 10 | 3 | 3 | 1 | 1 | 2 | 188 | 180 | 0 | 3 | 1 | 3 | 2 | 4 | 4 |
| 14 | 6 | 6 | 6 | 6 | 0 | 168 | 32 | 12 | 2 | 5 | 15 | 15 | 12 | 31 |
| 16 | 4 | 4 | 2 | 2 | 2 | 199 | 182 | 0 | 4 | 1 | 6 | 3 | 3 | 7 |
| 17 | 6 | 6 | 4 | 2 | 4 | 225 | 213 | 0 | 6 | 1 | 15 | 7 | 1 | 5 |
| 19 | 3 | 3 | 1 | 1 | 2 | 187 | 183 | 0 | 3 | 1 | 3 | 2 | 1 | 3 |
| 20 | 4 | 4 | 2 | 3 | 1 | 283 | 161 | 0 | 4 | 1 | 6 | 4 | 1 | 67 |
| 21 | 8 | 8 | 1 | 0 | 8 | 1,291 | 538 | 0 | 8 | 1 | 28 | 26 | 1 | 185 |
| 23 | 7 | 7 | 1 | 2 | 5 | 297 | 143 | 0 | 6 | 2 | 21 | 12 | 1 | 138 |
| 24 | 22 | 22 | 22 | 22 | 0 | 2,043 | 823 | 0 | 9 | 14 | 231 | 231 | 29 | 61 |
| 26 | 7 | 7 | 3 | 0 | 7 | 58 | 32 | 0 | 5 | 3 | 21 | 10 | 1 | 8 |
| 31 | 3 | 3 | 2 | 1 | 2 | 169 | 166 | 0 | 3 | 1 | 3 | 2 | 1 | 2 |
| 33 | 3 | 3 | 1 | 0 | 3 | 28 | 18 | 1 | 3 | 1 | 3 | 3 | 1 | 7 |
| 34 | 3 | 3 | 3 | 0 | 3 | 9 | 3 | 3 | 1 | 3 | 3 | 3 | 3 | 3 |
| 35 | 3 | 3 | 1 | 1 | 2 | 186 | 177 | 0 | 3 | 1 | 3 | 2 | 1 | 8 |
| 37 | 3 | 3 | 1 | 1 | 2 | 232 | 223 | 0 | 3 | 1 | 3 | 2 | 1 | 8 |
