#### F1. Soft-masking of the four assemblies

| Assembly | `assembly_bases` | `soft_masked` | `lowercase_share_of_the_assembly` | Same in the files of both settings |
|---|---:|---|---:|---|
| `ref` | 143,726,002 | yes | 0.2231 | yes |
| `iso1` | 168,557,140 | yes | 0.2907 | yes |
| `a4` | 170,239,231 | yes | 0.2979 | yes |
| `a4old` | 144,125,362 | yes | 0.2322 | yes |

In the tables below, the columns of each other assembly are the states of the places there: occ `occupied`, emp `empty`, intr `with_introns`, unres `unresolved`, unk `unknown`. **[read]**

#### F2. `strata/k11_w3.a4.strata.json`: 1,680 places, 1,616 not set aside

##### `strata`, by `set_aside` (every place), `k11_w3`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `not_set_aside` | 1,616 | 244 | 8 | 31 | 31 | 1,302 | 253 | 8 | 28 | 27 | 1,300 | 317 | 0 | 0 | 9 | 1,290 |
| `short_adjacent_exon` | 64 | 49 | 0 | 0 | 4 | 11 | 49 | 0 | 0 | 4 | 11 | 56 | 0 | 0 | 0 | 8 |

##### `strata`, by `lowercase_in_the_flanks` (every place), `k11_w3`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1_to_0.5` | 516 | 221 | 7 | 18 | 22 | 248 | 230 | 7 | 16 | 17 | 246 | 274 | 0 | 0 | 6 | 236 |
| `0.5_or_more` | 1,037 | 2 | 1 | 0 | 3 | 1,031 | 2 | 1 | 0 | 3 | 1,031 | 5 | 0 | 0 | 2 | 1,030 |
| `a_flank_not_written` | 12 | 0 | 0 | 0 | 0 | 12 | 0 | 0 | 0 | 0 | 12 | 0 | 0 | 0 | 0 | 12 |
| `under_0.1` | 115 | 70 | 0 | 13 | 10 | 22 | 70 | 0 | 12 | 11 | 22 | 94 | 0 | 0 | 1 | 20 |

##### `strata`, by `gene_types` (places that are not set aside, from members that are not set aside), `k11_w3`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `antisense_RNA` | 2 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 1 |
| `antisense_RNA,protein_coding` | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 | 0 |
| `lncRNA` | 683 | 7 | 8 | 1 | 2 | 665 | 8 | 8 | 1 | 2 | 664 | 21 | 0 | 0 | 1 | 661 |
| `lncRNA,rRNA_pseudogene` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |
| `protein_coding` | 589 | 237 | 0 | 29 | 28 | 295 | 245 | 0 | 26 | 24 | 294 | 294 | 0 | 0 | 8 | 287 |
| `rRNA_pseudogene` | 340 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 | 0 | 340 |

##### `strata`, by `places_of_gene` (places that are not set aside, from members that are not set aside), `k11_w3`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 203 | 135 | 0 | 30 | 17 | 21 | 142 | 0 | 27 | 14 | 20 | 181 | 0 | 0 | 5 | 17 |
| `2-5` | 141 | 91 | 0 | 1 | 12 | 37 | 92 | 0 | 1 | 11 | 37 | 103 | 0 | 0 | 3 | 35 |
| `21+` | 1,226 | 5 | 8 | 0 | 1 | 1,212 | 6 | 8 | 0 | 1 | 1,211 | 17 | 0 | 0 | 1 | 1,208 |
| `6-20` | 46 | 13 | 0 | 0 | 1 | 32 | 13 | 0 | 0 | 1 | 32 | 16 | 0 | 0 | 0 | 30 |

##### `strata`, by `nearest_shared_junction` (places that are not set aside, from members that are not set aside), `k11_w3`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `beyond_10000` | 392 | 32 | 8 | 1 | 3 | 348 | 33 | 8 | 1 | 3 | 347 | 48 | 0 | 0 | 1 | 343 |
| `none_on_the_contig` | 315 | 199 | 0 | 30 | 27 | 59 | 207 | 0 | 27 | 23 | 58 | 255 | 0 | 0 | 8 | 52 |
| `within_10000` | 909 | 13 | 0 | 0 | 1 | 895 | 13 | 0 | 0 | 1 | 895 | 14 | 0 | 0 | 0 | 895 |

##### `strata_all_members`, by `gene_types` (every place, from every member), `k11_w3`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `antisense_RNA` | 2 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 1 |
| `antisense_RNA,protein_coding` | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 | 0 |
| `lncRNA` | 683 | 7 | 8 | 1 | 2 | 665 | 8 | 8 | 1 | 2 | 664 | 21 | 0 | 0 | 1 | 661 |
| `lncRNA,protein_coding` | 1 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 |
| `lncRNA,rRNA_pseudogene` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |
| `protein_coding` | 652 | 285 | 0 | 29 | 32 | 306 | 293 | 0 | 26 | 28 | 305 | 349 | 0 | 0 | 8 | 295 |
| `rRNA_pseudogene` | 340 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 | 0 | 340 |

##### `strata_all_members`, by `places_of_gene` (every place, from every member), `k11_w3`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 248 | 177 | 0 | 28 | 17 | 26 | 184 | 0 | 25 | 14 | 25 | 225 | 0 | 0 | 4 | 19 |
| `2-5` | 154 | 98 | 0 | 3 | 16 | 37 | 99 | 0 | 3 | 15 | 37 | 115 | 0 | 0 | 4 | 35 |
| `21+` | 1,226 | 5 | 8 | 0 | 1 | 1,212 | 6 | 8 | 0 | 1 | 1,211 | 17 | 0 | 0 | 1 | 1,208 |
| `6-20` | 52 | 13 | 0 | 0 | 1 | 38 | 13 | 0 | 0 | 1 | 38 | 16 | 0 | 0 | 0 | 36 |

##### `strata_all_members`, by `nearest_shared_junction` (every place, from every member), `k11_w3`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `beyond_10000` | 394 | 34 | 8 | 1 | 3 | 348 | 35 | 8 | 1 | 3 | 347 | 50 | 0 | 0 | 1 | 343 |
| `none_on_the_contig` | 371 | 246 | 0 | 30 | 31 | 64 | 254 | 0 | 27 | 27 | 63 | 309 | 0 | 0 | 8 | 54 |
| `within_10000` | 915 | 13 | 0 | 0 | 1 | 901 | 13 | 0 | 0 | 1 | 901 | 14 | 0 | 0 | 0 | 901 |

#### F2. `strata/k11_w3.ref.strata.json`: 953 places, 890 not set aside

##### `strata`, by `set_aside` (every place), `k11_w3`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `not_set_aside` | 890 | 282 | 0 | 0 | 13 | 595 | 246 | 10 | 0 | 23 | 611 | 250 | 10 | 0 | 16 | 614 |
| `short_adjacent_exon` | 63 | 54 | 0 | 0 | 0 | 9 | 50 | 0 | 0 | 1 | 12 | 49 | 0 | 0 | 1 | 13 |

##### `strata`, by `lowercase_in_the_flanks` (every place), `k11_w3`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1_to_0.5` | 381 | 260 | 0 | 0 | 9 | 112 | 223 | 10 | 0 | 21 | 127 | 225 | 10 | 0 | 17 | 129 |
| `0.5_or_more` | 430 | 3 | 0 | 0 | 0 | 427 | 1 | 0 | 0 | 0 | 429 | 1 | 0 | 0 | 0 | 429 |
| `a_flank_not_written` | 51 | 0 | 0 | 0 | 0 | 51 | 0 | 0 | 0 | 0 | 51 | 0 | 0 | 0 | 0 | 51 |
| `under_0.1` | 91 | 73 | 0 | 0 | 4 | 14 | 72 | 0 | 0 | 3 | 16 | 73 | 0 | 0 | 0 | 18 |

##### `strata`, by `gene_types` (places that are not set aside, from members that are not set aside), `k11_w3`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `antisense_RNA` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |
| `antisense_RNA,protein_coding` | 1 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 |
| `lncRNA` | 508 | 24 | 0 | 0 | 0 | 484 | 7 | 10 | 0 | 3 | 488 | 7 | 10 | 0 | 3 | 488 |
| `lncRNA,protein_coding` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |
| `protein_coding` | 365 | 258 | 0 | 0 | 12 | 95 | 238 | 0 | 0 | 20 | 107 | 242 | 0 | 0 | 13 | 110 |
| `rRNA_pseudogene` | 14 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 | 0 | 14 |

##### `strata`, by `places_of_gene` (places that are not set aside, from members that are not set aside), `k11_w3`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 168 | 139 | 0 | 0 | 9 | 20 | 130 | 0 | 0 | 10 | 28 | 131 | 0 | 0 | 8 | 29 |
| `2-5` | 132 | 108 | 0 | 0 | 3 | 21 | 100 | 0 | 0 | 9 | 23 | 102 | 0 | 0 | 5 | 25 |
| `21+` | 540 | 22 | 0 | 0 | 0 | 518 | 5 | 10 | 0 | 3 | 522 | 5 | 10 | 0 | 3 | 522 |
| `6-20` | 50 | 13 | 0 | 0 | 1 | 36 | 11 | 0 | 0 | 1 | 38 | 12 | 0 | 0 | 0 | 38 |

##### `strata`, by `nearest_shared_junction` (places that are not set aside, from members that are not set aside), `k11_w3`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `beyond_10000` | 177 | 49 | 0 | 0 | 1 | 127 | 34 | 9 | 0 | 4 | 130 | 35 | 9 | 0 | 3 | 130 |
| `none_on_the_contig` | 328 | 219 | 0 | 0 | 12 | 97 | 201 | 0 | 0 | 19 | 108 | 204 | 0 | 0 | 13 | 111 |
| `within_10000` | 385 | 14 | 0 | 0 | 0 | 371 | 11 | 1 | 0 | 0 | 373 | 11 | 1 | 0 | 0 | 373 |

##### `strata_all_members`, by `gene_types` (every place, from every member), `k11_w3`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `antisense_RNA` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |
| `antisense_RNA,protein_coding` | 1 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 |
| `lncRNA` | 508 | 24 | 0 | 0 | 0 | 484 | 7 | 10 | 0 | 3 | 488 | 7 | 10 | 0 | 3 | 488 |
| `lncRNA,protein_coding` | 2 | 1 | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 1 |
| `protein_coding` | 427 | 311 | 0 | 0 | 12 | 104 | 287 | 0 | 0 | 21 | 119 | 290 | 0 | 0 | 14 | 123 |
| `rRNA_pseudogene` | 14 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 | 0 | 14 |

##### `strata_all_members`, by `places_of_gene` (every place, from every member), `k11_w3`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 219 | 189 | 0 | 0 | 9 | 21 | 176 | 0 | 0 | 11 | 32 | 176 | 0 | 0 | 9 | 34 |
| `2-5` | 136 | 112 | 0 | 0 | 3 | 21 | 104 | 0 | 0 | 9 | 23 | 106 | 0 | 0 | 5 | 25 |
| `21+` | 540 | 22 | 0 | 0 | 0 | 518 | 5 | 10 | 0 | 3 | 522 | 5 | 10 | 0 | 3 | 522 |
| `6-20` | 58 | 13 | 0 | 0 | 1 | 44 | 11 | 0 | 0 | 1 | 46 | 12 | 0 | 0 | 0 | 46 |

##### `strata_all_members`, by `nearest_shared_junction` (every place, from every member), `k11_w3`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `beyond_10000` | 179 | 51 | 0 | 0 | 1 | 127 | 36 | 9 | 0 | 4 | 130 | 37 | 9 | 0 | 3 | 130 |
| `none_on_the_contig` | 381 | 271 | 0 | 0 | 12 | 98 | 249 | 0 | 0 | 20 | 112 | 251 | 0 | 0 | 14 | 116 |
| `within_10000` | 393 | 14 | 0 | 0 | 0 | 379 | 11 | 1 | 0 | 0 | 381 | 11 | 1 | 0 | 0 | 381 |

#### F2. `strata/k11_w3.iso1.strata.json`: 1,693 places, 1,631 not set aside

##### `strata`, by `set_aside`, `k11_w3`, `iso1`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `not_set_aside` | 1,631 | 282 | 2 | 3 | 19 | 1,325 | 256 | 12 | 0 | 24 | 1,339 | 251 | 12 | 0 | 26 | 1,342 |
| `short_adjacent_exon` | 62 | 54 | 0 | 0 | 0 | 8 | 50 | 0 | 0 | 1 | 11 | 49 | 0 | 0 | 1 | 12 |

##### `strata`, by `places_of_gene`, `k11_w3`, `iso1`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 175 | 142 | 0 | 3 | 11 | 19 | 141 | 0 | 0 | 8 | 26 | 137 | 0 | 0 | 10 | 28 |
| `2-5` | 139 | 111 | 0 | 0 | 1 | 27 | 103 | 0 | 0 | 7 | 29 | 103 | 0 | 0 | 6 | 30 |
| `21+` | 1,275 | 22 | 2 | 0 | 1 | 1,250 | 6 | 12 | 0 | 4 | 1,253 | 6 | 12 | 0 | 4 | 1,253 |
| `6-20` | 42 | 7 | 0 | 0 | 6 | 29 | 6 | 0 | 0 | 5 | 31 | 5 | 0 | 0 | 6 | 31 |

#### F2. `strata/k11_w3.a4old.strata.json`: 1,369 places, 1,305 not set aside

##### `strata`, by `set_aside`, `k11_w3`, `a4old`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `not_set_aside` | 1,305 | 247 | 7 | 31 | 28 | 992 | 247 | 7 | 28 | 32 | 991 | 317 | 0 | 0 | 10 | 978 |
| `short_adjacent_exon` | 64 | 48 | 0 | 0 | 4 | 12 | 48 | 0 | 0 | 4 | 12 | 56 | 0 | 0 | 0 | 8 |

##### `strata`, by `places_of_gene`, `k11_w3`, `a4old`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 192 | 131 | 0 | 30 | 16 | 15 | 133 | 0 | 27 | 17 | 15 | 177 | 0 | 0 | 6 | 9 |
| `2-5` | 142 | 96 | 0 | 1 | 10 | 35 | 94 | 0 | 1 | 12 | 35 | 106 | 0 | 0 | 3 | 33 |
| `21+` | 929 | 5 | 7 | 0 | 1 | 916 | 6 | 7 | 0 | 1 | 915 | 17 | 0 | 0 | 0 | 912 |
| `6-20` | 42 | 15 | 0 | 0 | 1 | 26 | 14 | 0 | 0 | 2 | 26 | 17 | 0 | 0 | 1 | 24 |

#### F2. `strata/k13_w5.a4.strata.json`: 1,571 places, 1,507 not set aside

##### `strata`, by `set_aside` (every place), `k13_w5`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `not_set_aside` | 1,507 | 166 | 7 | 32 | 20 | 1,282 | 173 | 7 | 29 | 18 | 1,280 | 233 | 0 | 0 | 3 | 1,271 |
| `short_adjacent_exon` | 64 | 49 | 0 | 0 | 4 | 11 | 49 | 0 | 0 | 4 | 11 | 56 | 0 | 0 | 0 | 8 |

##### `strata`, by `lowercase_in_the_flanks` (every place), `k13_w5`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1_to_0.5` | 438 | 160 | 6 | 19 | 17 | 236 | 166 | 6 | 17 | 15 | 234 | 211 | 0 | 0 | 2 | 225 |
| `0.5_or_more` | 1,024 | 1 | 1 | 0 | 1 | 1,021 | 1 | 1 | 0 | 1 | 1,021 | 3 | 0 | 0 | 1 | 1,020 |
| `a_flank_not_written` | 12 | 0 | 0 | 0 | 0 | 12 | 0 | 0 | 0 | 0 | 12 | 0 | 0 | 0 | 0 | 12 |
| `under_0.1` | 97 | 54 | 0 | 13 | 6 | 24 | 55 | 0 | 12 | 6 | 24 | 75 | 0 | 0 | 0 | 22 |

##### `strata`, by `gene_types` (places that are not set aside, from members that are not set aside), `k13_w5`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `antisense_RNA` | 2 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 1 |
| `antisense_RNA,protein_coding` | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 | 0 |
| `lncRNA` | 662 | 2 | 7 | 1 | 4 | 648 | 5 | 7 | 1 | 2 | 647 | 16 | 0 | 0 | 2 | 644 |
| `lncRNA,rRNA_pseudogene` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |
| `protein_coding` | 501 | 164 | 0 | 30 | 15 | 292 | 168 | 0 | 27 | 15 | 291 | 215 | 0 | 0 | 1 | 285 |
| `rRNA_pseudogene` | 340 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 | 0 | 340 |

##### `strata`, by `places_of_gene` (places that are not set aside, from members that are not set aside), `k13_w5`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 153 | 92 | 0 | 31 | 12 | 18 | 96 | 0 | 28 | 12 | 17 | 136 | 0 | 0 | 1 | 16 |
| `2-5` | 106 | 69 | 0 | 1 | 5 | 31 | 69 | 0 | 1 | 5 | 31 | 78 | 0 | 0 | 0 | 28 |
| `21+` | 1,207 | 1 | 7 | 0 | 3 | 1,196 | 4 | 7 | 0 | 1 | 1,195 | 13 | 0 | 0 | 2 | 1,192 |
| `6-20` | 41 | 4 | 0 | 0 | 0 | 37 | 4 | 0 | 0 | 0 | 37 | 6 | 0 | 0 | 0 | 35 |

##### `strata`, by `nearest_shared_junction` (places that are not set aside, from members that are not set aside), `k13_w5`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `beyond_10000` | 383 | 24 | 7 | 1 | 2 | 349 | 26 | 7 | 1 | 1 | 348 | 37 | 0 | 0 | 2 | 344 |
| `none_on_the_contig` | 240 | 138 | 0 | 31 | 16 | 55 | 142 | 0 | 28 | 16 | 54 | 190 | 0 | 0 | 1 | 49 |
| `within_10000` | 884 | 4 | 0 | 0 | 2 | 878 | 5 | 0 | 0 | 1 | 878 | 6 | 0 | 0 | 0 | 878 |

##### `strata_all_members`, by `gene_types` (every place, from every member), `k13_w5`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `antisense_RNA` | 2 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 1 |
| `antisense_RNA,protein_coding` | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 1 | 0 | 0 | 0 | 0 |
| `lncRNA` | 662 | 2 | 7 | 1 | 4 | 648 | 5 | 7 | 1 | 2 | 647 | 16 | 0 | 0 | 2 | 644 |
| `lncRNA,protein_coding` | 1 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 |
| `lncRNA,rRNA_pseudogene` | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 |
| `protein_coding` | 564 | 212 | 0 | 30 | 19 | 303 | 216 | 0 | 27 | 19 | 302 | 270 | 0 | 0 | 1 | 293 |
| `rRNA_pseudogene` | 340 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 | 0 | 340 | 0 | 0 | 0 | 0 | 340 |

##### `strata_all_members`, by `places_of_gene` (every place, from every member), `k13_w5`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 200 | 133 | 0 | 29 | 15 | 23 | 137 | 0 | 26 | 15 | 22 | 181 | 0 | 0 | 1 | 18 |
| `2-5` | 117 | 77 | 0 | 3 | 6 | 31 | 77 | 0 | 3 | 6 | 31 | 89 | 0 | 0 | 0 | 28 |
| `21+` | 1,207 | 1 | 7 | 0 | 3 | 1,196 | 4 | 7 | 0 | 1 | 1,195 | 13 | 0 | 0 | 2 | 1,192 |
| `6-20` | 47 | 4 | 0 | 0 | 0 | 43 | 4 | 0 | 0 | 0 | 43 | 6 | 0 | 0 | 0 | 41 |

##### `strata_all_members`, by `nearest_shared_junction` (every place, from every member), `k13_w5`, `a4`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `beyond_10000` | 385 | 26 | 7 | 1 | 2 | 349 | 28 | 7 | 1 | 1 | 348 | 39 | 0 | 0 | 2 | 344 |
| `none_on_the_contig` | 296 | 185 | 0 | 31 | 20 | 60 | 189 | 0 | 28 | 20 | 59 | 244 | 0 | 0 | 1 | 51 |
| `within_10000` | 890 | 4 | 0 | 0 | 2 | 884 | 5 | 0 | 0 | 1 | 884 | 6 | 0 | 0 | 0 | 884 |

#### F2. `strata/k13_w5.ref.strata.json`: 793 places, 730 not set aside

##### `strata`, by `set_aside` (every place), `k13_w5`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `not_set_aside` | 730 | 185 | 0 | 0 | 4 | 541 | 167 | 0 | 0 | 10 | 553 | 168 | 0 | 0 | 9 | 553 |
| `short_adjacent_exon` | 63 | 54 | 0 | 0 | 0 | 9 | 50 | 0 | 0 | 1 | 12 | 49 | 0 | 0 | 1 | 13 |

##### `strata`, by `lowercase_in_the_flanks` (every place), `k13_w5`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `0.1_to_0.5` | 276 | 179 | 0 | 0 | 3 | 94 | 161 | 0 | 0 | 10 | 105 | 162 | 0 | 0 | 9 | 105 |
| `0.5_or_more` | 396 | 2 | 0 | 0 | 0 | 394 | 1 | 0 | 0 | 0 | 395 | 1 | 0 | 0 | 0 | 395 |
| `a_flank_not_written` | 48 | 0 | 0 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | 48 | 0 | 0 | 0 | 0 | 48 |
| `under_0.1` | 73 | 58 | 0 | 0 | 1 | 14 | 55 | 0 | 0 | 1 | 17 | 54 | 0 | 0 | 1 | 18 |

##### `strata`, by `gene_types` (places that are not set aside, from members that are not set aside), `k13_w5`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `antisense_RNA` | 2 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 |
| `antisense_RNA,protein_coding` | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 |
| `lncRNA` | 443 | 4 | 0 | 0 | 2 | 437 | 2 | 0 | 0 | 3 | 438 | 3 | 0 | 0 | 2 | 438 |
| `protein_coding` | 270 | 181 | 0 | 0 | 1 | 88 | 165 | 0 | 0 | 6 | 99 | 165 | 0 | 0 | 6 | 99 |
| `rRNA_pseudogene` | 14 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 | 0 | 14 |

##### `strata`, by `places_of_gene` (places that are not set aside, from members that are not set aside), `k13_w5`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 117 | 103 | 0 | 0 | 2 | 12 | 93 | 0 | 0 | 6 | 18 | 93 | 0 | 0 | 6 | 18 |
| `2-5` | 97 | 72 | 0 | 0 | 1 | 24 | 68 | 0 | 0 | 2 | 27 | 68 | 0 | 0 | 2 | 27 |
| `21+` | 473 | 3 | 0 | 0 | 1 | 469 | 1 | 0 | 0 | 2 | 470 | 2 | 0 | 0 | 1 | 470 |
| `6-20` | 43 | 7 | 0 | 0 | 0 | 36 | 5 | 0 | 0 | 0 | 38 | 5 | 0 | 0 | 0 | 38 |

##### `strata`, by `nearest_shared_junction` (places that are not set aside, from members that are not set aside), `k13_w5`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `beyond_10000` | 155 | 27 | 0 | 0 | 1 | 127 | 24 | 0 | 0 | 2 | 129 | 25 | 0 | 0 | 1 | 129 |
| `none_on_the_contig` | 242 | 154 | 0 | 0 | 3 | 85 | 139 | 0 | 0 | 8 | 95 | 139 | 0 | 0 | 8 | 95 |
| `within_10000` | 333 | 4 | 0 | 0 | 0 | 329 | 4 | 0 | 0 | 0 | 329 | 4 | 0 | 0 | 0 | 329 |

##### `strata_all_members`, by `gene_types` (every place, from every member), `k13_w5`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `antisense_RNA` | 2 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 |
| `antisense_RNA,protein_coding` | 1 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 |
| `lncRNA` | 443 | 4 | 0 | 0 | 2 | 437 | 2 | 0 | 0 | 3 | 438 | 3 | 0 | 0 | 2 | 438 |
| `lncRNA,protein_coding` | 1 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 |
| `protein_coding` | 332 | 234 | 0 | 0 | 1 | 97 | 214 | 0 | 0 | 7 | 111 | 213 | 0 | 0 | 7 | 112 |
| `rRNA_pseudogene` | 14 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 | 0 | 14 | 0 | 0 | 0 | 0 | 14 |

##### `strata_all_members`, by `places_of_gene` (every place, from every member), `k13_w5`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 165 | 150 | 0 | 0 | 2 | 13 | 136 | 0 | 0 | 7 | 22 | 135 | 0 | 0 | 7 | 23 |
| `2-5` | 104 | 79 | 0 | 0 | 1 | 24 | 75 | 0 | 0 | 2 | 27 | 75 | 0 | 0 | 2 | 27 |
| `21+` | 473 | 3 | 0 | 0 | 1 | 469 | 1 | 0 | 0 | 2 | 470 | 2 | 0 | 0 | 1 | 470 |
| `6-20` | 51 | 7 | 0 | 0 | 0 | 44 | 5 | 0 | 0 | 0 | 46 | 5 | 0 | 0 | 0 | 46 |

##### `strata_all_members`, by `nearest_shared_junction` (every place, from every member), `k13_w5`, `ref`

| Class | Places | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `beyond_10000` | 157 | 29 | 0 | 0 | 1 | 127 | 26 | 0 | 0 | 2 | 129 | 27 | 0 | 0 | 1 | 129 |
| `none_on_the_contig` | 295 | 206 | 0 | 0 | 3 | 86 | 187 | 0 | 0 | 9 | 99 | 186 | 0 | 0 | 9 | 100 |
| `within_10000` | 341 | 4 | 0 | 0 | 0 | 337 | 4 | 0 | 0 | 0 | 337 | 4 | 0 | 0 | 0 | 337 |

#### F2. `strata/k13_w5.iso1.strata.json`: 1,573 places, 1,511 not set aside

##### `strata`, by `set_aside`, `k13_w5`, `iso1`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `not_set_aside` | 1,511 | 185 | 2 | 3 | 19 | 1,302 | 174 | 12 | 0 | 11 | 1,314 | 174 | 12 | 0 | 10 | 1,315 |
| `short_adjacent_exon` | 62 | 54 | 0 | 0 | 0 | 8 | 50 | 0 | 0 | 1 | 11 | 49 | 0 | 0 | 1 | 12 |

##### `strata`, by `places_of_gene`, `k13_w5`, `iso1`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk | `a4old`: occ | `a4old`: emp | `a4old`: intr | `a4old`: unres | `a4old`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 122 | 103 | 0 | 3 | 3 | 13 | 97 | 0 | 0 | 7 | 18 | 96 | 0 | 0 | 7 | 19 |
| `2-5` | 98 | 72 | 0 | 0 | 0 | 26 | 68 | 0 | 0 | 1 | 29 | 68 | 0 | 0 | 1 | 29 |
| `21+` | 1,254 | 3 | 2 | 0 | 16 | 1,233 | 4 | 12 | 0 | 3 | 1,235 | 5 | 12 | 0 | 2 | 1,235 |
| `6-20` | 37 | 7 | 0 | 0 | 0 | 30 | 5 | 0 | 0 | 0 | 32 | 5 | 0 | 0 | 0 | 32 |

#### F2. `strata/k13_w5.a4old.strata.json`: 1,251 places, 1,187 not set aside

##### `strata`, by `set_aside`, `k13_w5`, `a4old`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `not_set_aside` | 1,187 | 167 | 6 | 32 | 20 | 962 | 173 | 6 | 29 | 18 | 961 | 233 | 0 | 0 | 4 | 950 |
| `short_adjacent_exon` | 64 | 48 | 0 | 0 | 4 | 12 | 48 | 0 | 0 | 4 | 12 | 56 | 0 | 0 | 0 | 8 |

##### `strata`, by `places_of_gene`, `k13_w5`, `a4old`

| Class | Places | `ref`: occ | `ref`: emp | `ref`: intr | `ref`: unres | `ref`: unk | `iso1`: occ | `iso1`: emp | `iso1`: intr | `iso1`: unres | `iso1`: unk | `a4`: occ | `a4`: emp | `a4`: intr | `a4`: unres | `a4`: unk |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `1` | 147 | 92 | 0 | 31 | 12 | 12 | 95 | 0 | 28 | 12 | 12 | 136 | 0 | 0 | 2 | 9 |
| `2-5` | 110 | 69 | 0 | 1 | 5 | 35 | 69 | 0 | 1 | 5 | 35 | 78 | 0 | 0 | 0 | 32 |
| `21+` | 901 | 2 | 6 | 0 | 3 | 890 | 5 | 6 | 0 | 1 | 889 | 13 | 0 | 0 | 2 | 886 |
| `6-20` | 29 | 4 | 0 | 0 | 0 | 25 | 4 | 0 | 0 | 0 | 25 | 6 | 0 | 0 | 0 | 23 |

#### F3. Places of `a4` that are not set aside, with `gene_types` `protein_coding` and `places_of_gene` of at most 5

Counted with this command, with `OTHER` as `ref` and as `iso1`, in the run directory: **[ran]**

```sh
awk -F '\t' -v other=OTHER 'NR == 1 {for (i = 1; i <= NF; i++) c[$i] = i; next}
    $c["set_aside"] == "." && $c["gene_types"] == "protein_coding" && $c["places_of_gene"] + 0 <= 5 {n[$c["state_in_" other]]++}
    END {for (s in n) print s "\t" n[s]}' strata/SETTING.a4.strata.tsv | sort
```

| Setting | Places of `a4` in | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` | Total |
|---|---|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `ref` | 225 | 0 | 29 | 27 | 46 | 327 |
| `k11_w3` | `iso1` | 233 | 0 | 26 | 23 | 45 | 327 |
| `k13_w5` | `ref` | 161 | 0 | 30 | 15 | 40 | 246 |
| `k13_w5` | `iso1` | 165 | 0 | 27 | 15 | 39 | 246 |

Places whose `gene_types` is not their `gene_types_all_members`. A place that is set aside holds a dot in `gene_types`, so it differs by construction: **[ran]**

| Setting | Assembly | Places | `gene_types` differs | Places not set aside | Of them `gene_types` differs | Of them `places_of_gene` differs from `places_of_gene_all_members` |
|---|---|---:|---:|---:|---:|---:|
| `k11_w3` | `ref` | 953 | 63 | 890 | 0 | 3 |
| `k11_w3` | `iso1` | 1,693 | 62 | 1,631 | 0 | 3 |
| `k11_w3` | `a4` | 1,680 | 64 | 1,616 | 0 | 6 |
| `k11_w3` | `a4old` | 1,369 | 64 | 1,305 | 0 | 5 |
| `k13_w5` | `ref` | 793 | 63 | 730 | 0 | 3 |
| `k13_w5` | `iso1` | 1,573 | 62 | 1,511 | 0 | 3 |
| `k13_w5` | `a4` | 1,571 | 64 | 1,507 | 0 | 5 |
| `k13_w5` | `a4old` | 1,251 | 64 | 1,187 | 0 | 5 |

#### F4. The 20 genes with the most places

On the left by `genes` of `strata/SETTING.NAME.strata.tsv`, over the places that are not set aside. On the right by `gene_ids`, over every place, as in run 004. A place that names several genes is counted for each of them, and ties are in the order of the gene identifier. Symbol and biotype are from the GTF. **[ran]** for the counts, **[read]** for the names

##### `k11_w3`, `ref`: 262 genes named by `genes` of places that are not set aside, 316 by `gene_ids` of every place

| Rank | By `genes` | Symbol | Biotype | Places not set aside | By `gene_ids` | Symbol | Biotype | Places |
|---:|---|---|---|---:|---|---|---|---:|
| 1 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 276 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 276 |
| 2 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 217 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 217 |
| 3 | `Dmel_CG5825` | `His3.3A` | protein_coding | 24 | `Dmel_CG5825` | `His3.3A` | protein_coding | 24 |
| 4 | `Dmel_CG8989` | `His3.3B` | protein_coding | 24 | `Dmel_CG8989` | `His3.3B` | protein_coding | 24 |
| 5 | `Dmel_CG3379` | `His4r` | protein_coding | 23 | `Dmel_CG3379` | `His4r` | protein_coding | 23 |
| 6 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 10 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 10 |
| 7 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 10 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 10 |
| 8 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 10 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 10 |
| 9 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 9 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 9 |
| 10 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 9 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 9 |
| 11 | `Dmel_CG18000` | `sw` | protein_coding | 8 | `Dmel_CG18000` | `sw` | protein_coding | 8 |
| 12 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 7 | `Dmel_CG9579` | `AnxB10` | protein_coding | 8 |
| 13 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 7 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 7 |
| 14 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 7 |
| 15 | `Dmel_CG1242` | `Hsp83` | protein_coding | 5 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 |
| 16 | `Dmel_CG2096` | `flw` | protein_coding | 5 | `Dmel_CG1242` | `Hsp83` | protein_coding | 5 |
| 17 | `Dmel_CG3339` | `CG3339` | protein_coding | 5 | `Dmel_CG2096` | `flw` | protein_coding | 5 |
| 18 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 | `Dmel_CG3339` | `CG3339` | protein_coding | 5 |
| 19 | `Dmel_CG9270` | `CG9270` | protein_coding | 5 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 |
| 20 | `Dmel_CG32580` | `Muc14A` | protein_coding | 4 | `Dmel_CG9270` | `CG9270` | protein_coding | 5 |

##### `k11_w3`, `iso1`: 275 genes named by `genes` of places that are not set aside, 329 by `gene_ids` of every place

| Rank | By `genes` | Symbol | Biotype | Places not set aside | By `gene_ids` | Symbol | Biotype | Places |
|---:|---|---|---|---:|---|---|---|---:|
| 1 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 350 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 350 |
| 2 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 314 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 314 |
| 3 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 299 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 299 |
| 4 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 205 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 205 |
| 5 | `Dmel_CG5825` | `His3.3A` | protein_coding | 114 | `Dmel_CG5825` | `His3.3A` | protein_coding | 114 |
| 6 | `Dmel_CG8989` | `His3.3B` | protein_coding | 114 | `Dmel_CG8989` | `His3.3B` | protein_coding | 114 |
| 7 | `Dmel_CG3379` | `His4r` | protein_coding | 111 | `Dmel_CG3379` | `His4r` | protein_coding | 111 |
| 8 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 11 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 11 |
| 9 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 10 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 10 |
| 10 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 10 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 10 |
| 11 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 10 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 10 |
| 12 | `Dmel_CG18000` | `sw` | protein_coding | 7 | `Dmel_CG18000` | `sw` | protein_coding | 7 |
| 13 | `Dmel_CG1242` | `Hsp83` | protein_coding | 6 | `Dmel_CG9579` | `AnxB10` | protein_coding | 7 |
| 14 | `Dmel_CG4013` | `Smr` | protein_coding | 6 | `Dmel_CG1242` | `Hsp83` | protein_coding | 6 |
| 15 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 | `Dmel_CG4013` | `Smr` | protein_coding | 6 |
| 16 | `Dmel_CG2096` | `flw` | protein_coding | 5 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 |
| 17 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 | `Dmel_CG2096` | `flw` | protein_coding | 5 |
| 18 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 5 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 |
| 19 | `Dmel_CG9270` | `CG9270` | protein_coding | 5 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 5 |
| 20 | `Dmel_CR46477` | `lncRNA:CR46477` | lncRNA | 5 | `Dmel_CG9270` | `CG9270` | protein_coding | 5 |

##### `k11_w3`, `a4`: 307 genes named by `genes` of places that are not set aside, 360 by `gene_ids` of every place

| Rank | By `genes` | Symbol | Biotype | Places not set aside | By `gene_ids` | Symbol | Biotype | Places |
|---:|---|---|---|---:|---|---|---|---:|
| 1 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 346 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 346 |
| 2 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 317 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 317 |
| 3 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 269 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 269 |
| 4 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 206 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 206 |
| 5 | `Dmel_CG5825` | `His3.3A` | protein_coding | 112 | `Dmel_CG5825` | `His3.3A` | protein_coding | 112 |
| 6 | `Dmel_CG8989` | `His3.3B` | protein_coding | 112 | `Dmel_CG8989` | `His3.3B` | protein_coding | 112 |
| 7 | `Dmel_CG3379` | `His4r` | protein_coding | 111 | `Dmel_CG3379` | `His4r` | protein_coding | 111 |
| 8 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 13 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 13 |
| 9 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 13 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 13 |
| 10 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 13 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 13 |
| 11 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 7 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 7 |
| 12 | `Dmel_CG1242` | `Hsp83` | protein_coding | 6 | `Dmel_CG1242` | `Hsp83` | protein_coding | 6 |
| 13 | `Dmel_CG18000` | `sw` | protein_coding | 6 | `Dmel_CG18000` | `sw` | protein_coding | 6 |
| 14 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 6 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 6 |
| 15 | `Dmel_CG9270` | `CG9270` | protein_coding | 6 | `Dmel_CG9270` | `CG9270` | protein_coding | 6 |
| 16 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 | `Dmel_CG9579` | `AnxB10` | protein_coding | 6 |
| 17 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 |
| 18 | `Dmel_CR46477` | `lncRNA:CR46477` | lncRNA | 5 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 |
| 19 | `Dmel_CG2096` | `flw` | protein_coding | 4 | `Dmel_CR46477` | `lncRNA:CR46477` | lncRNA | 5 |
| 20 | `Dmel_CG3164` | `CG3164` | protein_coding | 4 | `Dmel_CG2096` | `flw` | protein_coding | 4 |

##### `k11_w3`, `a4old`: 299 genes named by `genes` of places that are not set aside, 353 by `gene_ids` of every place

| Rank | By `genes` | Symbol | Biotype | Places not set aside | By `gene_ids` | Symbol | Biotype | Places |
|---:|---|---|---|---:|---|---|---|---:|
| 1 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 293 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 293 |
| 2 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 211 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 211 |
| 3 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 149 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 149 |
| 4 | `Dmel_CG3379` | `His4r` | protein_coding | 120 | `Dmel_CG3379` | `His4r` | protein_coding | 120 |
| 5 | `Dmel_CG5825` | `His3.3A` | protein_coding | 120 | `Dmel_CG5825` | `His3.3A` | protein_coding | 120 |
| 6 | `Dmel_CG8989` | `His3.3B` | protein_coding | 120 | `Dmel_CG8989` | `His3.3B` | protein_coding | 120 |
| 7 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 113 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 113 |
| 8 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 13 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 13 |
| 9 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 13 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 13 |
| 10 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 13 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 13 |
| 11 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 8 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 8 |
| 12 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 7 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 7 |
| 13 | `Dmel_CG18000` | `sw` | protein_coding | 6 | `Dmel_CG18000` | `sw` | protein_coding | 6 |
| 14 | `Dmel_CG9270` | `CG9270` | protein_coding | 6 | `Dmel_CG9270` | `CG9270` | protein_coding | 6 |
| 15 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 | `Dmel_CG9579` | `AnxB10` | protein_coding | 6 |
| 16 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 |
| 17 | `Dmel_CG2096` | `flw` | protein_coding | 4 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 |
| 18 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 | `Dmel_CG2096` | `flw` | protein_coding | 4 |
| 19 | `Dmel_CG5178` | `Act88F` | protein_coding | 4 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 |
| 20 | `Dmel_CG7478` | `Act79B` | protein_coding | 4 | `Dmel_CG5178` | `Act88F` | protein_coding | 4 |

##### `k13_w5`, `ref`: 188 genes named by `genes` of places that are not set aside, 241 by `gene_ids` of every place

| Rank | By `genes` | Symbol | Biotype | Places not set aside | By `gene_ids` | Symbol | Biotype | Places |
|---:|---|---|---|---:|---|---|---|---:|
| 1 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 242 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 242 |
| 2 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 184 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 184 |
| 3 | `Dmel_CG5825` | `His3.3A` | protein_coding | 24 | `Dmel_CG5825` | `His3.3A` | protein_coding | 24 |
| 4 | `Dmel_CG3379` | `His4r` | protein_coding | 23 | `Dmel_CG3379` | `His4r` | protein_coding | 23 |
| 5 | `Dmel_CG8989` | `His3.3B` | protein_coding | 23 | `Dmel_CG8989` | `His3.3B` | protein_coding | 23 |
| 6 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 10 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 10 |
| 7 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 10 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 10 |
| 8 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 9 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 9 |
| 9 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 9 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 9 |
| 10 | `Dmel_CG18000` | `sw` | protein_coding | 8 | `Dmel_CG18000` | `sw` | protein_coding | 8 |
| 11 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 7 | `Dmel_CG9579` | `AnxB10` | protein_coding | 8 |
| 12 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 6 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 7 |
| 13 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 6 |
| 14 | `Dmel_CG1242` | `Hsp83` | protein_coding | 5 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 |
| 15 | `Dmel_CG17150` | `Dnah3` | protein_coding | 5 | `Dmel_CG1242` | `Hsp83` | protein_coding | 5 |
| 16 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 | `Dmel_CG17150` | `Dnah3` | protein_coding | 5 |
| 17 | `Dmel_CG2096` | `flw` | protein_coding | 4 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 |
| 18 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 | `Dmel_CG2096` | `flw` | protein_coding | 4 |
| 19 | `Dmel_CG5178` | `Act88F` | protein_coding | 4 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 |
| 20 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 4 | `Dmel_CG5178` | `Act88F` | protein_coding | 4 |

##### `k13_w5`, `iso1`: 197 genes named by `genes` of places that are not set aside, 250 by `gene_ids` of every place

| Rank | By `genes` | Symbol | Biotype | Places not set aside | By `gene_ids` | Symbol | Biotype | Places |
|---:|---|---|---|---:|---|---|---|---:|
| 1 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 337 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 337 |
| 2 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 313 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 313 |
| 3 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 292 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 292 |
| 4 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 206 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 206 |
| 5 | `Dmel_CG5825` | `His3.3A` | protein_coding | 114 | `Dmel_CG5825` | `His3.3A` | protein_coding | 114 |
| 6 | `Dmel_CG8989` | `His3.3B` | protein_coding | 112 | `Dmel_CG8989` | `His3.3B` | protein_coding | 112 |
| 7 | `Dmel_CG3379` | `His4r` | protein_coding | 110 | `Dmel_CG3379` | `His4r` | protein_coding | 110 |
| 8 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 12 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 12 |
| 9 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 10 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 10 |
| 10 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 10 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 10 |
| 11 | `Dmel_CG18000` | `sw` | protein_coding | 7 | `Dmel_CG18000` | `sw` | protein_coding | 7 |
| 12 | `Dmel_CG1242` | `Hsp83` | protein_coding | 6 | `Dmel_CG9579` | `AnxB10` | protein_coding | 7 |
| 13 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 6 | `Dmel_CG1242` | `Hsp83` | protein_coding | 6 |
| 14 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 6 |
| 15 | `Dmel_CG17150` | `Dnah3` | protein_coding | 5 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 |
| 16 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 | `Dmel_CG17150` | `Dnah3` | protein_coding | 5 |
| 17 | `Dmel_CG2096` | `flw` | protein_coding | 4 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 |
| 18 | `Dmel_CG3164` | `CG3164` | protein_coding | 4 | `Dmel_CG2096` | `flw` | protein_coding | 4 |
| 19 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 | `Dmel_CG3164` | `CG3164` | protein_coding | 4 |
| 20 | `Dmel_CG5178` | `Act88F` | protein_coding | 4 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 |

##### `k13_w5`, `a4`: 234 genes named by `genes` of places that are not set aside, 288 by `gene_ids` of every place

| Rank | By `genes` | Symbol | Biotype | Places not set aside | By `gene_ids` | Symbol | Biotype | Places |
|---:|---|---|---|---:|---|---|---|---:|
| 1 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 340 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 340 |
| 2 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 305 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 305 |
| 3 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 269 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 269 |
| 4 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 206 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 206 |
| 5 | `Dmel_CG3379` | `His4r` | protein_coding | 111 | `Dmel_CG3379` | `His4r` | protein_coding | 111 |
| 6 | `Dmel_CG5825` | `His3.3A` | protein_coding | 111 | `Dmel_CG5825` | `His3.3A` | protein_coding | 111 |
| 7 | `Dmel_CG8989` | `His3.3B` | protein_coding | 110 | `Dmel_CG8989` | `His3.3B` | protein_coding | 110 |
| 8 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 13 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 13 |
| 9 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 13 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 13 |
| 10 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 8 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 8 |
| 11 | `Dmel_CG1242` | `Hsp83` | protein_coding | 6 | `Dmel_CG1242` | `Hsp83` | protein_coding | 6 |
| 12 | `Dmel_CG18000` | `sw` | protein_coding | 6 | `Dmel_CG18000` | `sw` | protein_coding | 6 |
| 13 | `Dmel_CG3164` | `CG3164` | protein_coding | 6 | `Dmel_CG3164` | `CG3164` | protein_coding | 6 |
| 14 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 6 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 6 |
| 15 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 | `Dmel_CG9579` | `AnxB10` | protein_coding | 6 |
| 16 | `Dmel_CG17150` | `Dnah3` | protein_coding | 5 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 |
| 17 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 | `Dmel_CG17150` | `Dnah3` | protein_coding | 5 |
| 18 | `Dmel_CG2096` | `flw` | protein_coding | 4 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 |
| 19 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 | `Dmel_CG2096` | `flw` | protein_coding | 4 |
| 20 | `Dmel_CG5178` | `Act88F` | protein_coding | 4 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 |

##### `k13_w5`, `a4old`: 228 genes named by `genes` of places that are not set aside, 282 by `gene_ids` of every place

| Rank | By `genes` | Symbol | Biotype | Places not set aside | By `gene_ids` | Symbol | Biotype | Places |
|---:|---|---|---|---:|---|---|---|---:|
| 1 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 292 | `Dmel_CR46482` | `lncRNA:CR46482` | lncRNA | 292 |
| 2 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 194 | `Dmel_CR46037` | `lncRNA:flam` | lncRNA | 194 |
| 3 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 149 | `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | rRNA_pseudogene | 149 |
| 4 | `Dmel_CG5825` | `His3.3A` | protein_coding | 116 | `Dmel_CG5825` | `His3.3A` | protein_coding | 116 |
| 5 | `Dmel_CG8989` | `His3.3B` | protein_coding | 115 | `Dmel_CG8989` | `His3.3B` | protein_coding | 115 |
| 6 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 114 | `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | rRNA_pseudogene | 114 |
| 7 | `Dmel_CG3379` | `His4r` | protein_coding | 112 | `Dmel_CG3379` | `His4r` | protein_coding | 112 |
| 8 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 13 | `Dmel_CG7756` | `Hsc70-2` | protein_coding | 13 |
| 9 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 13 | `Dmel_CG8937` | `Hsc70-1` | protein_coding | 13 |
| 10 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 8 | `Dmel_CR46483` | `lncRNA:CR46483` | lncRNA | 8 |
| 11 | `Dmel_CG18000` | `sw` | protein_coding | 6 | `Dmel_CG18000` | `sw` | protein_coding | 6 |
| 12 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 6 | `Dmel_CG4147` | `Hsc70-3` | protein_coding | 6 |
| 13 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 | `Dmel_CG9579` | `AnxB10` | protein_coding | 6 |
| 14 | `Dmel_CG17150` | `Dnah3` | protein_coding | 5 | `Dmel_CG10067` | `Act57B` | protein_coding | 5 |
| 15 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 | `Dmel_CG17150` | `Dnah3` | protein_coding | 5 |
| 16 | `Dmel_CG2096` | `flw` | protein_coding | 4 | `Dmel_CG4869` | `betaTub97EF` | protein_coding | 5 |
| 17 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 | `Dmel_CG2096` | `flw` | protein_coding | 4 |
| 18 | `Dmel_CG5178` | `Act88F` | protein_coding | 4 | `Dmel_CG3401` | `betaTub60D` | protein_coding | 4 |
| 19 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 4 | `Dmel_CG5178` | `Act88F` | protein_coding | 4 |
| 20 | `Dmel_CG7478` | `Act79B` | protein_coding | 4 | `Dmel_CG6593` | `Pp1alpha-96A` | protein_coding | 4 |
