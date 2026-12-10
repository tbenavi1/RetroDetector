#### E1. Places, places set aside, and flanks written

| Setting | Assembly | Places | Set aside | Not set aside | Flanks written | Places in run 004 (archived `places/SETTING.NAME.places.tsv`) |
|---|---|---:|---:|---:|---:|---:|
| `k11_w3` | `ref` | 953 | 63 | 890 | 1,854 | 953 |
| `k11_w3` | `iso1` | 1,693 | 62 | 1,631 | 3,375 | 1,693 |
| `k11_w3` | `a4` | 1,680 | 64 | 1,616 | 3,348 | 1,680 |
| `k11_w3` | `a4old` | 1,369 | 64 | 1,305 | 2,716 | 1,369 |
| `k13_w5` | `ref` | 793 | 63 | 730 | 1,537 | 793 |
| `k13_w5` | `iso1` | 1,573 | 62 | 1,511 | 3,135 | 1,573 |
| `k13_w5` | `a4` | 1,571 | 64 | 1,507 | 3,130 | 1,571 |
| `k13_w5` | `a4old` | 1,251 | 64 | 1,187 | 2,481 | 1,251 |

#### E1. The places of this run against the archived places of run 004, place by place

| Setting | Assembly | Places now | Places in run 004 | Same `place_id` in both | Only now | Only in run 004 | Of the shared, every column that both tables have is the same | Columns that both tables have | Places set aside | Places that name a member that is set aside (`members_set_aside`) | Of them not set aside |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `ref` | 953 | 953 | 953 | 0 | 0 | 953 | 19 | 63 | 63 | 0 |
| `k11_w3` | `iso1` | 1,693 | 1,693 | 1,693 | 0 | 0 | 1,693 | 19 | 62 | 62 | 0 |
| `k11_w3` | `a4` | 1,680 | 1,680 | 1,680 | 0 | 0 | 1,680 | 19 | 64 | 64 | 0 |
| `k11_w3` | `a4old` | 1,369 | 1,369 | 1,369 | 0 | 0 | 1,369 | 19 | 64 | 64 | 0 |
| `k13_w5` | `ref` | 793 | 793 | 793 | 0 | 0 | 793 | 19 | 63 | 63 | 0 |
| `k13_w5` | `iso1` | 1,573 | 1,573 | 1,573 | 0 | 0 | 1,573 | 19 | 62 | 62 | 0 |
| `k13_w5` | `a4` | 1,571 | 1,571 | 1,571 | 0 | 0 | 1,571 | 19 | 64 | 64 | 0 |
| `k13_w5` | `a4old` | 1,251 | 1,251 | 1,251 | 0 | 0 | 1,251 | 19 | 64 | 64 | 0 |

The states and reasons of `k11_w3`, place by place, against the archived `alleles/A.at_B.alleles.tsv` of run 004:

| Places of | In | Places | `state` differs | `reason` differs |
|---|---|---:|---:|---:|
| `ref` | `iso1` | 953 | 0 | 0 |
| `ref` | `a4` | 953 | 0 | 0 |
| `ref` | `a4old` | 953 | 0 | 0 |
| `iso1` | `ref` | 1,693 | 0 | 0 |
| `iso1` | `a4` | 1,693 | 0 | 0 |
| `iso1` | `a4old` | 1,693 | 0 | 0 |
| `a4` | `ref` | 1,680 | 0 | 0 |
| `a4` | `iso1` | 1,680 | 0 | 0 |
| `a4` | `a4old` | 1,680 | 0 | 0 |
| `a4old` | `ref` | 1,369 | 0 | 0 |
| `a4old` | `iso1` | 1,369 | 0 | 0 |
| `a4old` | `a4` | 1,369 | 0 | 0 |

#### E2. States, one row per comparison, `k11_w3` (`alleles/k11_w3/A.at_B.summary.json`)

| Places of | In | Places | Set aside | all: `occupied` | all: `empty` | all: `with_introns` | all: `unresolved` | all: `unknown` | not set aside: `occupied` | not set aside: `empty` | not set aside: `with_introns` | not set aside: `unresolved` | not set aside: `unknown` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ref` | `iso1` | 953 | 63 | 336 | 0 | 0 | 13 | 604 | 282 | 0 | 0 | 13 | 595 |
| `ref` | `a4` | 953 | 63 | 296 | 10 | 0 | 24 | 623 | 246 | 10 | 0 | 23 | 611 |
| `ref` | `a4old` | 953 | 63 | 299 | 10 | 0 | 17 | 627 | 250 | 10 | 0 | 16 | 614 |
| `iso1` | `ref` | 1,693 | 62 | 336 | 2 | 3 | 19 | 1,333 | 282 | 2 | 3 | 19 | 1,325 |
| `iso1` | `a4` | 1,693 | 62 | 306 | 12 | 0 | 25 | 1,350 | 256 | 12 | 0 | 24 | 1,339 |
| `iso1` | `a4old` | 1,693 | 62 | 300 | 12 | 0 | 27 | 1,354 | 251 | 12 | 0 | 26 | 1,342 |
| `a4` | `ref` | 1,680 | 64 | 293 | 8 | 31 | 35 | 1,313 | 244 | 8 | 31 | 31 | 1,302 |
| `a4` | `iso1` | 1,680 | 64 | 302 | 8 | 28 | 31 | 1,311 | 253 | 8 | 28 | 27 | 1,300 |
| `a4` | `a4old` | 1,680 | 64 | 373 | 0 | 0 | 9 | 1,298 | 317 | 0 | 0 | 9 | 1,290 |
| `a4old` | `ref` | 1,369 | 64 | 295 | 7 | 31 | 32 | 1,004 | 247 | 7 | 31 | 28 | 992 |
| `a4old` | `iso1` | 1,369 | 64 | 295 | 7 | 28 | 36 | 1,003 | 247 | 7 | 28 | 32 | 991 |
| `a4old` | `a4` | 1,369 | 64 | 373 | 0 | 0 | 10 | 986 | 317 | 0 | 0 | 10 | 978 |

#### E2. States, one row per comparison, `k13_w5` (`alleles/k13_w5/A.at_B.summary.json`)

| Places of | In | Places | Set aside | all: `occupied` | all: `empty` | all: `with_introns` | all: `unresolved` | all: `unknown` | not set aside: `occupied` | not set aside: `empty` | not set aside: `with_introns` | not set aside: `unresolved` | not set aside: `unknown` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ref` | `iso1` | 793 | 63 | 239 | 0 | 0 | 4 | 550 | 185 | 0 | 0 | 4 | 541 |
| `ref` | `a4` | 793 | 63 | 217 | 0 | 0 | 11 | 565 | 167 | 0 | 0 | 10 | 553 |
| `ref` | `a4old` | 793 | 63 | 217 | 0 | 0 | 10 | 566 | 168 | 0 | 0 | 9 | 553 |
| `iso1` | `ref` | 1,573 | 62 | 239 | 2 | 3 | 19 | 1,310 | 185 | 2 | 3 | 19 | 1,302 |
| `iso1` | `a4` | 1,573 | 62 | 224 | 12 | 0 | 12 | 1,325 | 174 | 12 | 0 | 11 | 1,314 |
| `iso1` | `a4old` | 1,573 | 62 | 223 | 12 | 0 | 11 | 1,327 | 174 | 12 | 0 | 10 | 1,315 |
| `a4` | `ref` | 1,571 | 64 | 215 | 7 | 32 | 24 | 1,293 | 166 | 7 | 32 | 20 | 1,282 |
| `a4` | `iso1` | 1,571 | 64 | 222 | 7 | 29 | 22 | 1,291 | 173 | 7 | 29 | 18 | 1,280 |
| `a4` | `a4old` | 1,571 | 64 | 289 | 0 | 0 | 3 | 1,279 | 233 | 0 | 0 | 3 | 1,271 |
| `a4old` | `ref` | 1,251 | 64 | 215 | 6 | 32 | 24 | 974 | 167 | 6 | 32 | 20 | 962 |
| `a4old` | `iso1` | 1,251 | 64 | 221 | 6 | 29 | 22 | 973 | 173 | 6 | 29 | 18 | 961 |
| `a4old` | `a4` | 1,251 | 64 | 289 | 0 | 0 | 4 | 958 | 233 | 0 | 0 | 4 | 950 |

#### E2, for comparison: the states of run 004, `k11_w3` (archived `alleles/A.at_B.summary.json`, table G1 of that report)

| Places of | In | Places | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` | Same five numbers as `states` of this run |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `ref` | `iso1` | 953 | 336 | 0 | 0 | 13 | 604 | yes |
| `ref` | `a4` | 953 | 296 | 10 | 0 | 24 | 623 | yes |
| `ref` | `a4old` | 953 | 299 | 10 | 0 | 17 | 627 | yes |
| `iso1` | `ref` | 1,693 | 336 | 2 | 3 | 19 | 1,333 | yes |
| `iso1` | `a4` | 1,693 | 306 | 12 | 0 | 25 | 1,350 | yes |
| `iso1` | `a4old` | 1,693 | 300 | 12 | 0 | 27 | 1,354 | yes |
| `a4` | `ref` | 1,680 | 293 | 8 | 31 | 35 | 1,313 | yes |
| `a4` | `iso1` | 1,680 | 302 | 8 | 28 | 31 | 1,311 | yes |
| `a4` | `a4old` | 1,680 | 373 | 0 | 0 | 9 | 1,298 | yes |
| `a4old` | `ref` | 1,369 | 295 | 7 | 31 | 32 | 1,004 | yes |
| `a4old` | `iso1` | 1,369 | 295 | 7 | 28 | 36 | 1,003 | yes |
| `a4old` | `a4` | 1,369 | 373 | 0 | 0 | 10 | 986 | yes |

#### E3. Reasons for `unresolved` and `unknown`, per comparison, `k11_w3`

| Reason | `ref` in `iso1` | `ref` in `a4` | `ref` in `a4old` | `iso1` in `ref` | `iso1` in `a4` | `iso1` in `a4old` | `a4` in `ref` | `a4` in `iso1` | `a4` in `a4old` | `a4old` in `ref` | `a4old` in `iso1` | `a4old` in `a4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `unknown:gap_between_flanks` | 0 | 0 | 0 | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| `unknown:left_flank_at_contig_end` | 28 | 28 | 28 | 6 | 6 | 6 | 5 | 5 | 5 | 8 | 8 | 8 |
| `unknown:left_flank_not_placed` | 2 | 10 | 15 | 2 | 22 | 26 | 21 | 30 | 9 | 24 | 40 | 14 |
| `unknown:left_flank_not_placed_in_source` | 34 | 34 | 34 | 212 | 212 | 212 | 178 | 178 | 178 | 77 | 77 | 77 |
| `unknown:left_flank_not_unique` | 8 | 10 | 12 | 9 | 4 | 5 | 13 | 3 | 6 | 22 | 3 | 6 |
| `unknown:left_flank_not_unique_in_source` | 406 | 406 | 406 | 971 | 971 | 971 | 979 | 979 | 979 | 761 | 761 | 761 |
| `unknown:left_flank_with_gap` | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 3 | 3 |
| `unknown:right_flank_at_contig_end` | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unknown:right_flank_not_placed` | 0 | 8 | 8 | 0 | 8 | 8 | 9 | 9 | 0 | 9 | 10 | 0 |
| `unknown:right_flank_not_placed_in_source` | 24 | 24 | 24 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 1 |
| `unknown:right_flank_not_unique` | 9 | 11 | 12 | 0 | 2 | 3 | 1 | 1 | 1 | 1 | 1 | 0 |
| `unknown:right_flank_not_unique_in_source` | 87 | 86 | 84 | 132 | 125 | 123 | 106 | 106 | 118 | 99 | 100 | 116 |
| `unknown:right_flank_with_gap` | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:junctions_in_other_and_size_differs` | 0 | 4 | 4 | 0 | 4 | 4 | 3 | 4 | 0 | 3 | 4 | 1 |
| `unresolved:junctions_with_and_without_introns_in_other` | 2 | 1 | 1 | 2 | 0 | 0 | 4 | 4 | 1 | 4 | 4 | 1 |
| `unresolved:not_the_source_with_one_stretch_left_out` | 0 | 1 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:place_in_other_at_empty_site` | 0 | 1 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:sequence_in_other_without_junction_rows` | 11 | 17 | 10 | 17 | 18 | 20 | 28 | 23 | 8 | 25 | 28 | 8 |
| `unresolved:size_differs` | 0 | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |

The reasons count every place, set aside or not, as the `reasons` of the summary files do. **[ran]**

#### E3. Reasons for `unresolved` and `unknown`, per comparison, `k13_w5`

| Reason | `ref` in `iso1` | `ref` in `a4` | `ref` in `a4old` | `iso1` in `ref` | `iso1` in `a4` | `iso1` in `a4old` | `a4` in `ref` | `a4` in `iso1` | `a4` in `a4old` | `a4old` in `ref` | `a4old` in `iso1` | `a4old` in `a4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `unknown:gap_between_flanks` | 0 | 0 | 0 | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| `unknown:left_flank_at_contig_end` | 27 | 27 | 27 | 6 | 6 | 6 | 5 | 5 | 5 | 8 | 8 | 8 |
| `unknown:left_flank_not_placed` | 1 | 9 | 11 | 2 | 22 | 26 | 17 | 26 | 10 | 19 | 35 | 14 |
| `unknown:left_flank_not_placed_in_source` | 32 | 32 | 32 | 213 | 213 | 213 | 178 | 178 | 178 | 76 | 76 | 76 |
| `unknown:left_flank_not_unique` | 10 | 11 | 12 | 11 | 5 | 5 | 12 | 2 | 5 | 23 | 4 | 5 |
| `unknown:left_flank_not_unique_in_source` | 355 | 355 | 355 | 935 | 935 | 935 | 956 | 956 | 956 | 729 | 729 | 729 |
| `unknown:left_flank_with_gap` | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 3 | 3 |
| `unknown:right_flank_at_contig_end` | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unknown:right_flank_not_placed` | 0 | 7 | 7 | 0 | 7 | 7 | 8 | 8 | 0 | 7 | 8 | 0 |
| `unknown:right_flank_not_placed_in_source` | 30 | 30 | 30 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 1 |
| `unknown:right_flank_not_unique` | 8 | 9 | 10 | 0 | 2 | 3 | 1 | 1 | 1 | 1 | 1 | 0 |
| `unknown:right_flank_not_unique_in_source` | 81 | 79 | 78 | 142 | 135 | 132 | 115 | 115 | 122 | 108 | 109 | 122 |
| `unknown:right_flank_with_gap` | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:junctions_in_other_and_size_differs` | 0 | 3 | 3 | 0 | 4 | 4 | 2 | 3 | 0 | 2 | 3 | 1 |
| `unresolved:junctions_with_and_without_introns_in_other` | 2 | 1 | 1 | 2 | 1 | 1 | 3 | 3 | 1 | 3 | 3 | 1 |
| `unresolved:place_in_other_at_empty_site` | 0 | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:sequence_in_other_without_junction_rows` | 2 | 7 | 6 | 17 | 6 | 5 | 19 | 16 | 2 | 19 | 16 | 2 |

The reasons count every place, set aside or not, as the `reasons` of the summary files do. **[ran]**

#### E4. Places of `a4` that are not set aside: state in `ref` (rows) against state in `iso1` (columns), `k11_w3`

| In `ref` / in `iso1` | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` | total |
|---|---:|---:|---:|---:|---:|---:|
| `occupied` | 243 | 0 | 0 | 1 | 0 | 244 |
| `empty` | 0 | 8 | 0 | 0 | 0 | 8 |
| `with_introns` | 3 | 0 | 28 | 0 | 0 | 31 |
| `unresolved` | 5 | 0 | 0 | 26 | 0 | 31 |
| `unknown` | 2 | 0 | 0 | 0 | 1,300 | 1,302 |
| total | 253 | 8 | 28 | 27 | 1,300 | 1,616 |

Places of `a4` that are `empty` in `ref`, `k11_w3`: 8, of them not set aside 8. By gene group of run 004 (the first group that a gene of the place is in), not set aside: `lncRNA:CR46482` 8. Outside the five groups: 0. **[ran]**

| Place of `a4` | Length | `gene_ids` | Symbols | `set_aside` | `members` | `reason` in `ref` | State in `iso1` |
|---|---:|---|---|---|---|---|---|
| `a4:CM090839.1:13694861-13695308` | 448 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090840.1:23285094-23285511` | 418 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090841.1:20507989-20508395` | 407 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090842.1:2657024-2657471` | 448 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090842.1:4944905-4945311` | 407 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090842.1:18659135-18659552` | 418 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090843.1:14598626-14599043` | 418 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090843.1:26905413-26905845` | 433 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |

#### E4. Places of `a4` that are not set aside: state in `ref` (rows) against state in `iso1` (columns), `k13_w5`

| In `ref` / in `iso1` | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` | total |
|---|---:|---:|---:|---:|---:|---:|
| `occupied` | 166 | 0 | 0 | 0 | 0 | 166 |
| `empty` | 0 | 7 | 0 | 0 | 0 | 7 |
| `with_introns` | 3 | 0 | 29 | 0 | 0 | 32 |
| `unresolved` | 2 | 0 | 0 | 18 | 0 | 20 |
| `unknown` | 2 | 0 | 0 | 0 | 1,280 | 1,282 |
| total | 173 | 7 | 29 | 18 | 1,280 | 1,507 |

Places of `a4` that are `empty` in `ref`, `k13_w5`: 7, of them not set aside 7. By gene group of run 004 (the first group that a gene of the place is in), not set aside: `lncRNA:CR46482` 7. Outside the five groups: 0. **[ran]**

| Place of `a4` | Length | `gene_ids` | Symbols | `set_aside` | `members` | `reason` in `ref` | State in `iso1` |
|---|---:|---|---|---|---|---|---|
| `a4:CM090839.1:3905941-3906370` | 430 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090839.1:13694861-13695308` | 448 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090840.1:23285094-23285596` | 503 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090842.1:2657024-2657452` | 429 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090842.1:4944905-4945332` | 428 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090842.1:18659135-18659556` | 422 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |
| `a4:CM090843.1:26905413-26905840` | 428 | `Dmel_CR46482` | lncRNA:CR46482 | . | `NR_167870.1:1` | `.` | `empty` |

#### E5. The two new reasons, and `introns_in_other_and_size_fits_another_transcript`, per comparison

| Setting | Places of | In | `only_junctions_that_are_set_aside_in_other` | `only_set_aside_junction_rows_at_an_empty_site` | `introns_in_other_and_size_fits_another_transcript` |
|---|---|---|---:|---:|---:|
| `k11_w3` | `ref` | `iso1` | 0 | 0 | 0 |
| `k11_w3` | `ref` | `a4` | 0 | 0 | 0 |
| `k11_w3` | `ref` | `a4old` | 0 | 0 | 0 |
| `k11_w3` | `iso1` | `ref` | 0 | 0 | 0 |
| `k11_w3` | `iso1` | `a4` | 0 | 0 | 0 |
| `k11_w3` | `iso1` | `a4old` | 0 | 0 | 0 |
| `k11_w3` | `a4` | `ref` | 0 | 0 | 0 |
| `k11_w3` | `a4` | `iso1` | 0 | 0 | 0 |
| `k11_w3` | `a4` | `a4old` | 0 | 0 | 0 |
| `k11_w3` | `a4old` | `ref` | 0 | 0 | 0 |
| `k11_w3` | `a4old` | `iso1` | 0 | 0 | 0 |
| `k11_w3` | `a4old` | `a4` | 0 | 0 | 0 |
| `k13_w5` | `ref` | `iso1` | 0 | 0 | 0 |
| `k13_w5` | `ref` | `a4` | 0 | 0 | 0 |
| `k13_w5` | `ref` | `a4old` | 0 | 0 | 0 |
| `k13_w5` | `iso1` | `ref` | 0 | 0 | 0 |
| `k13_w5` | `iso1` | `a4` | 0 | 0 | 0 |
| `k13_w5` | `iso1` | `a4old` | 0 | 0 | 0 |
| `k13_w5` | `a4` | `ref` | 0 | 0 | 0 |
| `k13_w5` | `a4` | `iso1` | 0 | 0 | 0 |
| `k13_w5` | `a4` | `a4old` | 0 | 0 | 0 |
| `k13_w5` | `a4old` | `ref` | 0 | 0 | 0 |
| `k13_w5` | `a4old` | `iso1` | 0 | 0 | 0 |
| `k13_w5` | `a4old` | `a4` | 0 | 0 | 0 |

Summed over the 24 comparisons, with the state that each reason goes with: none of the three occurs. **[ran]**

#### E6. Places of the two seed settings against each other (`compare_places.py`)

| Assembly | Comparison | Places `k11_w3` | Shared | Only `k11_w3` | Junctions in them | Places `k13_w5` | Shared | Only `k13_w5` | Junctions in them |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ref` | every place | 953 | 746 | 207 | 242 | 793 | 745 | 48 | 51 |
| `ref` | not set aside | 890 | 683 | 207 | 242 | 730 | 682 | 48 | 51 |
| `ref` | run 004, every place | 953 | 746 | 207 | 242 | 793 | 745 | 48 | 51 |
| `iso1` | every place | 1,693 | 1,515 | 178 | 207 | 1,573 | 1,517 | 56 | 59 |
| `iso1` | not set aside | 1,631 | 1,453 | 178 | 207 | 1,511 | 1,455 | 56 | 59 |
| `iso1` | run 004, every place | 1,693 | 1,515 | 178 | 207 | 1,573 | 1,517 | 56 | 59 |
| `a4` | every place | 1,680 | 1,518 | 162 | 191 | 1,571 | 1,518 | 53 | 57 |
| `a4` | not set aside | 1,616 | 1,454 | 162 | 191 | 1,507 | 1,454 | 53 | 57 |
| `a4` | run 004, every place | 1,680 | 1,518 | 162 | 191 | 1,571 | 1,518 | 53 | 57 |
| `a4old` | every place | 1,369 | 1,201 | 168 | 201 | 1,251 | 1,201 | 50 | 54 |
| `a4old` | not set aside | 1,305 | 1,137 | 168 | 201 | 1,187 | 1,137 | 50 | 54 |
| `a4old` | run 004, every place | 1,369 | 1,201 | 168 | 201 | 1,251 | 1,201 | 50 | 54 |

- `ref`: the second comparison leaves out 63 places of `k11_w3` and 63 of `k13_w5` that are set aside. The two differ in `places_first` 953 and 890, `shared_first` 746 and 683, `places_second` 793 and 730, `shared_second` 745 and 682. The same in both: `only_first`, `junctions_in_places_only_first`, `only_second`, `junctions_in_places_only_second`. The two `only_first.tsv` and the two `only_second.tsv` files are the same files. **[ran]**
- `iso1`: the second comparison leaves out 62 places of `k11_w3` and 62 of `k13_w5` that are set aside. The two differ in `places_first` 1693 and 1631, `shared_first` 1515 and 1453, `places_second` 1573 and 1511, `shared_second` 1517 and 1455. The same in both: `only_first`, `junctions_in_places_only_first`, `only_second`, `junctions_in_places_only_second`. The two `only_first.tsv` and the two `only_second.tsv` files are the same files. **[ran]**
- `a4`: the second comparison leaves out 64 places of `k11_w3` and 64 of `k13_w5` that are set aside. The two differ in `places_first` 1680 and 1616, `shared_first` 1518 and 1454, `places_second` 1571 and 1507, `shared_second` 1518 and 1454. The same in both: `only_first`, `junctions_in_places_only_first`, `only_second`, `junctions_in_places_only_second`. The two `only_first.tsv` and the two `only_second.tsv` files are the same files. **[ran]**
- `a4old`: the second comparison leaves out 64 places of `k11_w3` and 64 of `k13_w5` that are set aside. The two differ in `places_first` 1369 and 1305, `shared_first` 1201 and 1137, `places_second` 1251 and 1187, `shared_second` 1201 and 1137. The same in both: `only_first`, `junctions_in_places_only_first`, `only_second`, `junctions_in_places_only_second`. The two `only_first.tsv` and the two `only_second.tsv` files are the same files. **[ran]**

The eight files as they are:

`places/k11_w3_vs_k13_w5.ref.json`

```json
{
  "first": "places/k11_w3.ref.places.tsv",
  "second": "places/k13_w5.ref.places.tsv",
  "places_first": 953,
  "shared_first": 746,
  "only_first": 207,
  "junctions_in_places_only_first": 242,
  "places_second": 793,
  "shared_second": 745,
  "only_second": 48,
  "junctions_in_places_only_second": 51
}
```

`places/k11_w3_vs_k13_w5.ref.not_set_aside.json`

```json
{
  "first": "places/k11_w3.ref.places.tsv",
  "second": "places/k13_w5.ref.places.tsv",
  "places_set_aside_left_out": {
    "first": 63,
    "second": 63
  },
  "places_first": 890,
  "shared_first": 683,
  "only_first": 207,
  "junctions_in_places_only_first": 242,
  "places_second": 730,
  "shared_second": 682,
  "only_second": 48,
  "junctions_in_places_only_second": 51
}
```

`places/k11_w3_vs_k13_w5.iso1.json`

```json
{
  "first": "places/k11_w3.iso1.places.tsv",
  "second": "places/k13_w5.iso1.places.tsv",
  "places_first": 1693,
  "shared_first": 1515,
  "only_first": 178,
  "junctions_in_places_only_first": 207,
  "places_second": 1573,
  "shared_second": 1517,
  "only_second": 56,
  "junctions_in_places_only_second": 59
}
```

`places/k11_w3_vs_k13_w5.iso1.not_set_aside.json`

```json
{
  "first": "places/k11_w3.iso1.places.tsv",
  "second": "places/k13_w5.iso1.places.tsv",
  "places_set_aside_left_out": {
    "first": 62,
    "second": 62
  },
  "places_first": 1631,
  "shared_first": 1453,
  "only_first": 178,
  "junctions_in_places_only_first": 207,
  "places_second": 1511,
  "shared_second": 1455,
  "only_second": 56,
  "junctions_in_places_only_second": 59
}
```

`places/k11_w3_vs_k13_w5.a4.json`

```json
{
  "first": "places/k11_w3.a4.places.tsv",
  "second": "places/k13_w5.a4.places.tsv",
  "places_first": 1680,
  "shared_first": 1518,
  "only_first": 162,
  "junctions_in_places_only_first": 191,
  "places_second": 1571,
  "shared_second": 1518,
  "only_second": 53,
  "junctions_in_places_only_second": 57
}
```

`places/k11_w3_vs_k13_w5.a4.not_set_aside.json`

```json
{
  "first": "places/k11_w3.a4.places.tsv",
  "second": "places/k13_w5.a4.places.tsv",
  "places_set_aside_left_out": {
    "first": 64,
    "second": 64
  },
  "places_first": 1616,
  "shared_first": 1454,
  "only_first": 162,
  "junctions_in_places_only_first": 191,
  "places_second": 1507,
  "shared_second": 1454,
  "only_second": 53,
  "junctions_in_places_only_second": 57
}
```

`places/k11_w3_vs_k13_w5.a4old.json`

```json
{
  "first": "places/k11_w3.a4old.places.tsv",
  "second": "places/k13_w5.a4old.places.tsv",
  "places_first": 1369,
  "shared_first": 1201,
  "only_first": 168,
  "junctions_in_places_only_first": 201,
  "places_second": 1251,
  "shared_second": 1201,
  "only_second": 50,
  "junctions_in_places_only_second": 54
}
```

`places/k11_w3_vs_k13_w5.a4old.not_set_aside.json`

```json
{
  "first": "places/k11_w3.a4old.places.tsv",
  "second": "places/k13_w5.a4old.places.tsv",
  "places_set_aside_left_out": {
    "first": 64,
    "second": 64
  },
  "places_first": 1305,
  "shared_first": 1137,
  "only_first": 168,
  "junctions_in_places_only_first": 201,
  "places_second": 1187,
  "shared_second": 1137,
  "only_second": 50,
  "junctions_in_places_only_second": 54
}
```
