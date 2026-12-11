| Count of `all/probe50.summary.json` | Rows |
|---|---:|
| `rows` | 673,272 |
| `rows_not_in_the_annotation`: the annotation does not have the transcript | 0 |
| `rows_with_another_gene_in_the_annotation` | 0 |
| `rows_whose_intron_differs_from_the_annotation` | 0 |

The summary has 60,986 read names, 1,413 introns, and 1,059 genes. 0 rows fall out, of 673,272, which is none. **[ran]**

The rows by group. A group is what most reads of the row's junction were in run 003, and whether the junction is still called after the genome stage of run 006. `no_place` is a row whose read has no genome record that could be used (`not_aligned`). No row is under `not_in_the_annotation`: **[ran]**

| Group: majority in run 003, and run 006 | Rows | With a place | `no_place` | `not_in_the_annotation` |
|---|---:|---:|---:|---:|
| `mapped_elsewhere`, still called | 480,100 | 462,416 | 17,684 | 0 |
| `intron_present`, no longer called | 72,888 | 72,697 | 191 | 0 |
| `intron_present`, still called | 39,131 | 37,047 | 2,084 | 0 |
| `intron_deleted`, still called | 9,795 | 9,323 | 472 | 0 |
| `conflicting`, still called | 856 | 853 | 3 | 0 |
| `none`, still called | 66,804 | 61,045 | 5,759 | 0 |
| `unclear`, still called | 79 | 79 | 0 | 0 |
| `not_in_the_comparison` | 3,619 | 3,223 | 396 | 0 |
| All | 673,272 | 646,683 | 26,589 | 0 |

The rows by group and category. The line `not_in_the_comparison` is the rows of the junctions that run 006 did not compare: **[ran]**

| Group | `parent_with_intron` | `parent_without_intron` | `elsewhere` | `unclear` | `not_aligned` | All |
|---|---:|---:|---:|---:|---:|---:|
| `mapped_elsewhere`, still called | 4,926 | 0 | 427,567 | 29,923 | 17,684 | 480,100 |
| `intron_present`, no longer called | 72,682 | 0 | 0 | 15 | 191 | 72,888 |
| `intron_present`, still called | 4,661 | 0 | 29,159 | 3,227 | 2,084 | 39,131 |
| `intron_deleted`, still called | 53 | 4,335 | 4,070 | 865 | 472 | 9,795 |
| `conflicting`, still called | 209 | 0 | 325 | 319 | 3 | 856 |
| `none`, still called | 1,346 | 0 | 50,240 | 9,459 | 5,759 | 66,804 |
| `unclear`, still called | 0 | 0 | 0 | 79 | 0 | 79 |
| `not_in_the_comparison` | 2,716 | 0 | 428 | 79 | 396 | 3,619 |
| All | 86,593 | 4,335 | 511,789 | 43,966 | 26,589 | 673,272 |

The rows by category, pattern, and group, as the summary has them (`rows_by_category_and_pattern`): **[ran]**

| Category | Pattern | `mapped_elsewhere`, still called | `intron_present`, no longer called | `intron_present`, still called | `intron_deleted`, still called | `conflicting`, still called | `none`, still called | `unclear`, still called | `not_in_the_comparison` | All |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_with_intron` | `other_exon+parent_nonexon` | . | . | . | . | . | . | . | 2 | 2 |
| `parent_with_intron` | `parent_exon+other_exon` | . | 1,218 | . | . | . | . | . | 27 | 1,245 |
| `parent_with_intron` | `parent_exon+parent_exon` | 1 | 3,956 | 1,577 | 53 | 209 | 2 | . | 245 | 6,043 |
| `parent_with_intron` | `parent_exon+parent_nonexon` | 3,755 | 67,281 | 3,081 | . | . | 1,344 | . | 2,434 | 77,895 |
| `parent_with_intron` | `parent_nonexon+between_genes` | . | . | . | . | . | . | . | 1 | 1 |
| `parent_with_intron` | `parent_nonexon+other_nonexon` | . | 159 | . | . | . | . | . | . | 159 |
| `parent_with_intron` | `parent_nonexon+parent_nonexon` | 1,170 | 68 | 3 | . | . | . | . | 7 | 1,248 |
| `parent_without_intron` | `parent_exon+parent_exon` | . | . | . | 4,137 | . | . | . | . | 4,137 |
| `parent_without_intron` | `parent_exon+parent_nonexon` | . | . | . | 198 | . | . | . | . | 198 |
| `elsewhere` | `between_genes+between_genes` | 943 | . | 345 | . | . | . | . | 10 | 1,298 |
| `elsewhere` | `other_contig` | 84,298 | . | 3 | . | . | . | . | 132 | 84,433 |
| `elsewhere` | `other_exon+other_exon` | 16,283 | . | 3,867 | . | 64 | . | . | 54 | 20,268 |
| `elsewhere` | `other_exon+other_nonexon` | 5,614 | . | 5,549 | . | 72 | 280 | . | 178 | 11,693 |
| `elsewhere` | `other_nonexon+other_nonexon` | 989 | . | . | . | . | . | . | 2 | 991 |
| `elsewhere` | `parent_exon+parent_exon` | 304,312 | . | 18,169 | 3,874 | 189 | 48,010 | . | 12 | 374,566 |
| `elsewhere` | `parent_exon+parent_nonexon` | 6,314 | . | 1,032 | 196 | . | 1,885 | . | 22 | 9,449 |
| `elsewhere` | `parent_nonexon+parent_nonexon` | 8,814 | . | 194 | . | . | 65 | . | 18 | 9,091 |
| `unclear` | `other_contig` | 130 | . | . | . | . | . | . | 24 | 154 |
| `unclear` | `other_exon+other_exon` | 259 | . | 10 | . | 91 | . | . | . | 360 |
| `unclear` | `parent_exon+between_genes` | . | . | . | . | . | 2 | . | . | 2 |
| `unclear` | `parent_exon+other_nonexon` | . | . | . | . | . | 1 | . | . | 1 |
| `unclear` | `parent_exon+parent_exon` | 25,057 | . | 2,134 | 865 | 228 | 8,751 | 79 | 35 | 37,149 |
| `unclear` | `parent_exon+parent_nonexon` | 1,989 | 15 | 1,073 | . | . | 705 | . | 18 | 3,800 |
| `unclear` | `parent_nonexon+parent_nonexon` | 2,488 | . | 10 | . | . | . | . | 2 | 2,500 |
| `not_aligned` | `no_place` | 17,684 | 191 | 2,084 | 472 | 3 | 5,759 | . | 396 | 26,589 |

The rows by category, distance from the intron, and group (`rows_by_category_and_distance_from_the_intron`). A row on another contig or without a place has no distance and is not in this table: **[ran]**

| Category | Distance, bases | `mapped_elsewhere`, still called | `intron_present`, no longer called | `intron_present`, still called | `intron_deleted`, still called | `conflicting`, still called | `none`, still called | `unclear`, still called | `not_in_the_comparison` | All |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_with_intron` | In the intron | 4,925 | 72,658 | 4,659 | 53 | 206 | 1,344 | . | 2,707 | 86,552 |
| `parent_with_intron` | Up to 100 | 1 | 24 | 2 | . | 3 | 2 | . | 9 | 41 |
| `parent_without_intron` | Up to 100 | . | . | . | 4,335 | . | . | . | . | 4,335 |
| `elsewhere` | Up to 100 | 2,228 | . | 307 | 128 | 183 | 660 | . | 6 | 3,512 |
| `elsewhere` | Up to 1,000 | 21,847 | . | 3,567 | 487 | 6 | 13,684 | . | 42 | 39,633 |
| `elsewhere` | Up to 10,000 | 178,950 | . | 22,850 | 3,455 | 35 | 35,616 | . | 200 | 241,106 |
| `elsewhere` | Up to 100,000 | 120,854 | . | 2,432 | . | 101 | 280 | . | 6 | 123,673 |
| `elsewhere` | Farther | 19,390 | . | . | . | . | . | . | 42 | 19,432 |
| `unclear` | In the intron | 772 | 15 | 1,046 | 13 | 92 | 198 | . | 16 | 2,152 |
| `unclear` | Up to 100 | 475 | . | 87 | 380 | 136 | 436 | 79 | 29 | 1,622 |
| `unclear` | Up to 1,000 | 1,702 | . | 342 | 437 | . | 2,280 | . | 3 | 4,764 |
| `unclear` | Up to 10,000 | 9,330 | . | 1,742 | 35 | 48 | 6,545 | . | 7 | 17,707 |
| `unclear` | Up to 100,000 | 17,510 | . | 10 | . | 43 | . | . | . | 17,563 |
| `unclear` | Farther | 4 | . | . | . | . | . | . | . | 4 |

The rows with an exon and an annotated intron of one other gene, by category, the length of that intron, and group: **[ran]**

| Category | Length of the intron | `mapped_elsewhere`, still called | `intron_present`, no longer called | `intron_present`, still called | `intron_deleted`, still called | `conflicting`, still called | `none`, still called | `unclear`, still called | `not_in_the_comparison` | All |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_with_intron` | `up_to_150` | . | 242 | . | . | . | . | . | 10 | 252 |
| `parent_with_intron` | `up_to_1000` | . | 1,563 | . | 49 | 206 | . | . | 42 | 1,860 |
| `parent_with_intron` | `longer` | . | 3,862 | . | . | . | . | . | 2 | 3,864 |
| `parent_without_intron` | `up_to_1000` | . | . | . | 79 | . | . | . | . | 79 |
| `elsewhere` | `up_to_150` | 5,477 | . | 5,045 | . | 72 | 280 | . | 177 | 11,051 |
| `elsewhere` | `up_to_1000` | 4 | . | 504 | 285 | 178 | . | . | 4 | 975 |
| `elsewhere` | `longer` | 133 | . | 168 | 7 | 5 | . | . | 1 | 314 |
| `unclear` | `up_to_1000` | . | . | . | 34 | 92 | . | . | . | 126 |
| `unclear` | `longer` | . | . | . | . | . | . | . | 3 | 3 |

The rows with exons of one other gene at both bases, by category, whether an annotated intron of that gene lies between the bases, and group: **[ran]**

| Category | Introns of that gene between the bases | `mapped_elsewhere`, still called | `intron_present`, no longer called | `intron_present`, still called | `intron_deleted`, still called | `conflicting`, still called | `none`, still called | `unclear`, still called | `not_in_the_comparison` | All |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_with_intron` | `none` | . | 1,059 | . | 49 | 206 | . | . | 28 | 1,342 |
| `parent_with_intron` | `one_or_more` | . | 678 | . | . | . | . | . | 1 | 679 |
| `parent_without_intron` | `none` | . | . | . | 79 | . | . | . | . | 79 |
| `parent_without_intron` | `one_or_more` | . | . | . | 64 | . | . | . | . | 64 |
| `elsewhere` | `none` | 16,225 | . | 3,622 | 301 | 253 | . | . | 29 | 20,430 |
| `elsewhere` | `one_or_more` | 58 | . | 245 | . | . | . | . | 25 | 328 |
| `unclear` | `none` | . | . | . | 34 | 92 | . | . | 1 | 127 |
| `unclear` | `one_or_more` | 259 | . | 10 | . | 91 | . | . | . | 360 |

The introns by how many of their junctions are in the comparison (`introns_by_junctions_in_the_comparison`): **[ran]**

| Junctions of the intron in the comparison | Introns |
|---|---:|
| Every one | 615 |
| Some | 12 |
| None | 786 |
| All | 1,413 |

Of the 615 introns with every junction in the comparison, the table of the summary (`introns_with_every_junction_in_the_comparison`), whole. `most_read_names` is the one pattern that more than half of the read names of the intron have: **[ran]**

| `majorities_in_run_003` | `a_junction_still_called` | `most_read_names` | Introns |
|---|---|---|---:|
| `conflicting` | yes | `no_majority` | 1 |
| `conflicting` | yes | `other_exon+other_exon` | 3 |
| `conflicting` | yes | `parent_exon+parent_exon` | 2 |
| `intron_deleted` | yes | `parent_exon+parent_exon` | 21 |
| `intron_deleted` | yes | `parent_exon+parent_nonexon` | 1 |
| `intron_present` | no | `parent_exon+other_exon` | 5 |
| `intron_present` | no | `parent_exon+parent_exon` | 25 |
| `intron_present` | no | `parent_exon+parent_nonexon` | 233 |
| `intron_present` | no | `parent_nonexon+other_nonexon` | 1 |
| `intron_present` | no | `parent_nonexon+parent_nonexon` | 1 |
| `intron_present` | yes | `between_genes+between_genes` | 2 |
| `intron_present` | yes | `no_place` | 4 |
| `intron_present` | yes | `other_exon+other_exon` | 16 |
| `intron_present` | yes | `other_exon+other_nonexon` | 38 |
| `intron_present` | yes | `parent_exon+parent_exon` | 6 |
| `intron_present` | yes | `parent_exon+parent_nonexon` | 6 |
| `intron_present` | yes | `parent_nonexon+parent_nonexon` | 1 |
| `intron_present` | yes | `several` | 3 |
| `intron_present,mapped_elsewhere` | yes | `no_place` | 1 |
| `intron_present,mapped_elsewhere` | yes | `other_exon+other_nonexon` | 1 |
| `mapped_elsewhere` | yes | `between_genes+between_genes` | 4 |
| `mapped_elsewhere` | yes | `no_place` | 1 |
| `mapped_elsewhere` | yes | `other_contig` | 163 |
| `mapped_elsewhere` | yes | `other_exon+other_exon` | 42 |
| `mapped_elsewhere` | yes | `other_exon+other_nonexon` | 21 |
| `mapped_elsewhere` | yes | `other_nonexon+other_nonexon` | 1 |
| `mapped_elsewhere` | yes | `parent_exon+parent_exon` | 4 |
| `mapped_elsewhere` | yes | `several` | 4 |
| `none` | yes | `other_exon+other_nonexon` | 1 |
| `none` | yes | `several` | 2 |
| `unclear` | yes | `parent_exon+parent_exon` | 1 |

All introns by the pattern of most read names, whatever their junctions (`introns_by_the_pattern_of_most_read_names`): **[ran]**

| Pattern of most read names | Introns |
|---|---:|
| `between_genes+between_genes` | 9 |
| `no_majority` | 20 |
| `no_place` | 89 |
| `other_contig` | 186 |
| `other_exon+other_exon` | 76 |
| `other_exon+other_nonexon` | 103 |
| `other_exon+parent_nonexon` | 1 |
| `other_nonexon+other_nonexon` | 2 |
| `parent_exon+other_exon` | 16 |
| `parent_exon+parent_exon` | 152 |
| `parent_exon+parent_nonexon` | 736 |
| `parent_nonexon+between_genes` | 1 |
| `parent_nonexon+other_nonexon` | 1 |
| `parent_nonexon+parent_nonexon` | 12 |
| `several` | 9 |
