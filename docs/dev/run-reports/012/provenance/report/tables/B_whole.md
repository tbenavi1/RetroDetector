`long/aligned.conditions.tsv`, whole (11 lines and the header): **[ran]**

| `condition` | `rows` | `rows_left` | `rows_rejected` | `counting_rows` | `counting_rows_left` | `counting_rows_rejected` | `molecule_introns` | `molecule_introns_left` | `molecule_introns_lost` | `introns_with_a_molecule_lost` | `introns_called` | `introns_called_left` | `introns_called_lost` | `genes_called` | `genes_called_left` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 673,272 | 673,272 | 0 | 586,679 | 586,679 | 0 | 62,217 | 62,217 | 0 | 0 | 351 | 351 | 0 | 219 | 219 |
| `aligned_1` | 673,272 | 437,824 | 235,448 | 586,679 | 354,806 | 231,873 | 62,217 | 58,623 | 3,594 | 66 | 351 | 330 | 21 | 219 | 209 |
| `aligned_5` | 673,272 | 285,966 | 387,306 | 586,679 | 207,253 | 379,426 | 62,217 | 55,245 | 6,972 | 90 | 351 | 317 | 34 | 219 | 202 |
| `aligned_10` | 673,272 | 176,868 | 496,404 | 586,679 | 138,332 | 448,347 | 62,217 | 41,639 | 20,578 | 494 | 351 | 253 | 98 | 219 | 167 |
| `not_crossed` | 673,272 | 407,901 | 265,371 | 586,679 | 325,439 | 261,240 | 62,217 | 57,813 | 4,404 | 78 | 351 | 329 | 22 | 219 | 210 |
| `boundary_aligned` | 673,272 | 375,198 | 298,074 | 586,679 | 298,865 | 287,814 | 62,217 | 54,332 | 7,885 | 190 | 351 | 317 | 34 | 219 | 206 |
| `junction_held` | 673,272 | 352,672 | 320,600 | 586,679 | 282,300 | 304,379 | 62,217 | 52,783 | 9,434 | 244 | 351 | 307 | 44 | 219 | 200 |
| `aligned_1_and_not_crossed` | 673,272 | 397,004 | 276,268 | 586,679 | 314,782 | 271,897 | 62,217 | 57,115 | 5,102 | 84 | 351 | 326 | 25 | 219 | 208 |
| `aligned_5_and_not_crossed` | 673,272 | 255,756 | 417,516 | 586,679 | 177,417 | 409,262 | 62,217 | 54,551 | 7,666 | 96 | 351 | 316 | 35 | 219 | 202 |
| `aligned_5_and_boundary_aligned` | 673,272 | 243,202 | 430,070 | 586,679 | 170,266 | 416,413 | 62,217 | 52,144 | 10,073 | 197 | 351 | 308 | 43 | 219 | 200 |
| `aligned_5_and_junction_held` | 673,272 | 220,782 | 452,490 | 586,679 | 153,807 | 432,872 | 62,217 | 50,633 | 11,584 | 251 | 351 | 299 | 52 | 219 | 194 |

`long/aligned.by_class.tsv`, whole (88 lines and the header): **[ran]**

| `majority_in_run_003` | `still_called` | `condition` | `junctions` | `junctions_with_rows` | `genes` | `called` | `genes_called` | `molecules` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `conflicting` | `yes` | `as_now` | 10 | 10 | 6 | 10 | 6 | 457 |
| `conflicting` | `yes` | `aligned_1` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `aligned_5` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `aligned_10` | 10 | 10 | 6 | 10 | 6 | 437 |
| `conflicting` | `yes` | `not_crossed` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `boundary_aligned` | 10 | 10 | 6 | 10 | 6 | 442 |
| `conflicting` | `yes` | `junction_held` | 10 | 10 | 6 | 10 | 6 | 442 |
| `conflicting` | `yes` | `aligned_1_and_not_crossed` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `aligned_5_and_not_crossed` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `aligned_5_and_boundary_aligned` | 10 | 10 | 6 | 10 | 6 | 442 |
| `conflicting` | `yes` | `aligned_5_and_junction_held` | 10 | 10 | 6 | 10 | 6 | 442 |
| `intron_deleted` | `yes` | `as_now` | 45 | 45 | 21 | 45 | 21 | 5,505 |
| `intron_deleted` | `yes` | `aligned_1` | 45 | 45 | 21 | 30 | 17 | 3,717 |
| `intron_deleted` | `yes` | `aligned_5` | 45 | 45 | 21 | 29 | 16 | 3,642 |
| `intron_deleted` | `yes` | `aligned_10` | 45 | 45 | 21 | 19 | 13 | 1,457 |
| `intron_deleted` | `yes` | `not_crossed` | 45 | 45 | 21 | 31 | 18 | 3,785 |
| `intron_deleted` | `yes` | `boundary_aligned` | 45 | 45 | 21 | 22 | 15 | 1,765 |
| `intron_deleted` | `yes` | `junction_held` | 45 | 45 | 21 | 19 | 12 | 1,382 |
| `intron_deleted` | `yes` | `aligned_1_and_not_crossed` | 45 | 45 | 21 | 30 | 17 | 3,709 |
| `intron_deleted` | `yes` | `aligned_5_and_not_crossed` | 45 | 45 | 21 | 29 | 16 | 3,634 |
| `intron_deleted` | `yes` | `aligned_5_and_boundary_aligned` | 45 | 45 | 21 | 21 | 14 | 1,690 |
| `intron_deleted` | `yes` | `aligned_5_and_junction_held` | 45 | 45 | 21 | 18 | 11 | 1,307 |
| `intron_present` | `no` | `as_now` | 734 | 734 | 254 | 0 | 0 | 206 |
| `intron_present` | `no` | `aligned_1` | 734 | 734 | 254 | 0 | 0 | 206 |
| `intron_present` | `no` | `aligned_5` | 734 | 734 | 254 | 0 | 0 | 204 |
| `intron_present` | `no` | `aligned_10` | 734 | 734 | 254 | 0 | 0 | 96 |
| `intron_present` | `no` | `not_crossed` | 734 | 734 | 254 | 0 | 0 | 206 |
| `intron_present` | `no` | `boundary_aligned` | 734 | 734 | 254 | 0 | 0 | 188 |
| `intron_present` | `no` | `junction_held` | 734 | 734 | 254 | 0 | 0 | 179 |
| `intron_present` | `no` | `aligned_1_and_not_crossed` | 734 | 734 | 254 | 0 | 0 | 206 |
| `intron_present` | `no` | `aligned_5_and_not_crossed` | 734 | 734 | 254 | 0 | 0 | 204 |
| `intron_present` | `no` | `aligned_5_and_boundary_aligned` | 734 | 734 | 254 | 0 | 0 | 188 |
| `intron_present` | `no` | `aligned_5_and_junction_held` | 734 | 734 | 254 | 0 | 0 | 179 |
| `intron_present` | `yes` | `as_now` | 133 | 133 | 69 | 133 | 69 | 13,480 |
| `intron_present` | `yes` | `aligned_1` | 133 | 133 | 69 | 107 | 63 | 11,132 |
| `intron_present` | `yes` | `aligned_5` | 133 | 133 | 69 | 93 | 61 | 9,651 |
| `intron_present` | `yes` | `aligned_10` | 133 | 133 | 69 | 55 | 40 | 5,822 |
| `intron_present` | `yes` | `not_crossed` | 133 | 133 | 69 | 107 | 63 | 11,136 |
| `intron_present` | `yes` | `boundary_aligned` | 133 | 133 | 69 | 105 | 62 | 10,640 |
| `intron_present` | `yes` | `junction_held` | 133 | 133 | 69 | 103 | 61 | 10,177 |
| `intron_present` | `yes` | `aligned_1_and_not_crossed` | 133 | 133 | 69 | 107 | 63 | 11,121 |
| `intron_present` | `yes` | `aligned_5_and_not_crossed` | 133 | 133 | 69 | 92 | 60 | 9,626 |
| `intron_present` | `yes` | `aligned_5_and_boundary_aligned` | 133 | 133 | 69 | 90 | 59 | 9,269 |
| `intron_present` | `yes` | `aligned_5_and_junction_held` | 133 | 133 | 69 | 88 | 58 | 8,806 |
| `mapped_elsewhere` | `yes` | `as_now` | 574 | 574 | 130 | 574 | 130 | 106,562 |
| `mapped_elsewhere` | `yes` | `aligned_1` | 574 | 574 | 130 | 549 | 127 | 101,549 |
| `mapped_elsewhere` | `yes` | `aligned_5` | 574 | 574 | 130 | 533 | 123 | 97,839 |
| `mapped_elsewhere` | `yes` | `aligned_10` | 574 | 574 | 130 | 449 | 109 | 76,531 |
| `mapped_elsewhere` | `yes` | `not_crossed` | 574 | 574 | 130 | 547 | 127 | 100,044 |
| `mapped_elsewhere` | `yes` | `boundary_aligned` | 574 | 574 | 130 | 534 | 126 | 95,814 |
| `mapped_elsewhere` | `yes` | `junction_held` | 574 | 574 | 130 | 529 | 124 | 94,874 |
| `mapped_elsewhere` | `yes` | `aligned_1_and_not_crossed` | 574 | 574 | 130 | 541 | 126 | 99,042 |
| `mapped_elsewhere` | `yes` | `aligned_5_and_not_crossed` | 574 | 574 | 130 | 533 | 123 | 96,699 |
| `mapped_elsewhere` | `yes` | `aligned_5_and_boundary_aligned` | 574 | 574 | 130 | 528 | 123 | 93,818 |
| `mapped_elsewhere` | `yes` | `aligned_5_and_junction_held` | 574 | 574 | 130 | 523 | 121 | 92,845 |
| `none` | `yes` | `as_now` | 4 | 4 | 2 | 4 | 2 | 612 |
| `none` | `yes` | `aligned_1` | 4 | 4 | 2 | 4 | 2 | 610 |
| `none` | `yes` | `aligned_5` | 4 | 4 | 2 | 4 | 2 | 609 |
| `none` | `yes` | `aligned_10` | 4 | 4 | 2 | 3 | 2 | 434 |
| `none` | `yes` | `not_crossed` | 4 | 4 | 2 | 4 | 2 | 593 |
| `none` | `yes` | `boundary_aligned` | 4 | 4 | 2 | 4 | 2 | 471 |
| `none` | `yes` | `junction_held` | 4 | 4 | 2 | 4 | 2 | 470 |
| `none` | `yes` | `aligned_1_and_not_crossed` | 4 | 4 | 2 | 4 | 2 | 593 |
| `none` | `yes` | `aligned_5_and_not_crossed` | 4 | 4 | 2 | 4 | 2 | 496 |
| `none` | `yes` | `aligned_5_and_boundary_aligned` | 4 | 4 | 2 | 4 | 2 | 452 |
| `none` | `yes` | `aligned_5_and_junction_held` | 4 | 4 | 2 | 4 | 2 | 452 |
| `not_in_the_table` | `not_in_the_table` | `as_now` | 1,695 | 1,695 | 682 | 0 | 0 | 883 |
| `not_in_the_table` | `not_in_the_table` | `aligned_1` | 1,695 | 1,695 | 682 | 0 | 0 | 803 |
| `not_in_the_table` | `not_in_the_table` | `aligned_5` | 1,695 | 1,695 | 682 | 0 | 0 | 792 |
| `not_in_the_table` | `not_in_the_table` | `aligned_10` | 1,695 | 1,695 | 682 | 0 | 0 | 362 |
| `not_in_the_table` | `not_in_the_table` | `not_crossed` | 1,695 | 1,695 | 682 | 0 | 0 | 813 |
| `not_in_the_table` | `not_in_the_table` | `boundary_aligned` | 1,695 | 1,695 | 682 | 0 | 0 | 688 |
| `not_in_the_table` | `not_in_the_table` | `junction_held` | 1,695 | 1,695 | 682 | 0 | 0 | 635 |
| `not_in_the_table` | `not_in_the_table` | `aligned_1_and_not_crossed` | 1,695 | 1,695 | 682 | 0 | 0 | 799 |
| `not_in_the_table` | `not_in_the_table` | `aligned_5_and_not_crossed` | 1,695 | 1,695 | 682 | 0 | 0 | 790 |
| `not_in_the_table` | `not_in_the_table` | `aligned_5_and_boundary_aligned` | 1,695 | 1,695 | 682 | 0 | 0 | 683 |
| `not_in_the_table` | `not_in_the_table` | `aligned_5_and_junction_held` | 1,695 | 1,695 | 682 | 0 | 0 | 630 |
| `unclear` | `yes` | `as_now` | 1 | 1 | 1 | 1 | 1 | 79 |
| `unclear` | `yes` | `aligned_1` | 1 | 1 | 1 | 1 | 1 | 76 |
| `unclear` | `yes` | `aligned_5` | 1 | 1 | 1 | 0 | 0 | 1 |
| `unclear` | `yes` | `aligned_10` | 1 | 1 | 1 | 0 | 0 | 0 |
| `unclear` | `yes` | `not_crossed` | 1 | 1 | 1 | 1 | 1 | 79 |
| `unclear` | `yes` | `boundary_aligned` | 1 | 1 | 1 | 1 | 1 | 76 |
| `unclear` | `yes` | `junction_held` | 1 | 1 | 1 | 0 | 0 | 5 |
| `unclear` | `yes` | `aligned_1_and_not_crossed` | 1 | 1 | 1 | 1 | 1 | 76 |
| `unclear` | `yes` | `aligned_5_and_not_crossed` | 1 | 1 | 1 | 0 | 0 | 1 |
| `unclear` | `yes` | `aligned_5_and_boundary_aligned` | 1 | 1 | 1 | 0 | 0 | 1 |
| `unclear` | `yes` | `aligned_5_and_junction_held` | 1 | 1 | 1 | 0 | 0 | 1 |

`long/aligned.by_row_class.tsv`, whole (25 lines and the header): **[ran]**

| `pattern` | `category` | `rows` | `left_aligned_1` | `left_aligned_5` | `left_aligned_10` | `left_not_crossed` | `left_boundary_aligned` | `left_junction_held` | `left_aligned_1_and_not_crossed` | `left_aligned_5_and_not_crossed` | `left_aligned_5_and_boundary_aligned` | `left_aligned_5_and_junction_held` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `between_genes+between_genes` | `elsewhere` | 1,298 | 1,156 | 1,108 | 885 | 1,108 | 1,105 | 1,105 | 1,108 | 1,108 | 1,105 | 1,105 |
| `no_place` | `not_aligned` | 26,589 | 17,373 | 8,650 | 5,311 | 15,107 | 13,316 | 12,102 | 14,553 | 6,447 | 6,027 | 4,817 |
| `other_contig` | `elsewhere` | 84,433 | 81,111 | 79,372 | 62,434 | 79,731 | 77,324 | 76,439 | 79,138 | 78,372 | 76,561 | 75,676 |
| `other_contig` | `unclear` | 154 | 147 | 147 | 29 | 147 | 137 | 137 | 147 | 147 | 137 | 137 |
| `other_exon+other_exon` | `elsewhere` | 20,268 | 19,066 | 18,379 | 14,941 | 18,761 | 18,346 | 18,338 | 18,761 | 18,379 | 17,966 | 17,958 |
| `other_exon+other_exon` | `unclear` | 360 | 360 | 360 | 348 | 360 | 360 | 360 | 360 | 360 | 360 | 360 |
| `other_exon+other_nonexon` | `elsewhere` | 11,693 | 11,649 | 10,811 | 4,781 | 11,636 | 10,001 | 9,513 | 11,636 | 10,802 | 9,637 | 9,149 |
| `other_exon+parent_nonexon` | `parent_with_intron` | 2 | 2 | 2 | 0 | 2 | 2 | 2 | 2 | 2 | 2 | 2 |
| `other_nonexon+other_nonexon` | `elsewhere` | 991 | 86 | 86 | 84 | 86 | 84 | 84 | 86 | 86 | 84 | 84 |
| `parent_exon+between_genes` | `unclear` | 2 | 2 | 2 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `parent_exon+other_exon` | `parent_with_intron` | 1,245 | 1,245 | 1,245 | 1,054 | 1,245 | 1,088 | 1,084 | 1,245 | 1,245 | 1,088 | 1,084 |
| `parent_exon+other_nonexon` | `unclear` | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `parent_exon+parent_exon` | `elsewhere` | 374,566 | 177,897 | 55,990 | 28,331 | 157,642 | 143,655 | 133,615 | 149,544 | 34,450 | 33,930 | 23,910 |
| `parent_exon+parent_exon` | `parent_with_intron` | 6,043 | 6,040 | 6,034 | 3,765 | 6,038 | 6,011 | 5,842 | 6,037 | 6,032 | 6,008 | 5,839 |
| `parent_exon+parent_exon` | `parent_without_intron` | 4,137 | 4,137 | 4,137 | 1,374 | 4,113 | 1,415 | 1,041 | 4,113 | 4,113 | 1,415 | 1,041 |
| `parent_exon+parent_exon` | `unclear` | 37,149 | 27,000 | 21,319 | 16,366 | 23,927 | 21,553 | 18,293 | 23,107 | 18,134 | 18,051 | 14,872 |
| `parent_exon+parent_nonexon` | `elsewhere` | 9,449 | 5,460 | 2,325 | 648 | 4,026 | 3,346 | 3,120 | 3,901 | 922 | 911 | 685 |
| `parent_exon+parent_nonexon` | `parent_with_intron` | 77,895 | 75,453 | 71,193 | 33,487 | 74,911 | 68,968 | 63,340 | 74,672 | 70,821 | 65,601 | 59,973 |
| `parent_exon+parent_nonexon` | `parent_without_intron` | 198 | 198 | 198 | 4 | 198 | 194 | 194 | 198 | 198 | 194 | 194 |
| `parent_exon+parent_nonexon` | `unclear` | 3,800 | 2,471 | 1,937 | 1,197 | 2,413 | 2,247 | 2,189 | 2,280 | 1,800 | 1,791 | 1,734 |
| `parent_nonexon+between_genes` | `parent_with_intron` | 1 | 1 | 1 | 1 | 1 | 1 | 0 | 1 | 1 | 1 | 0 |
| `parent_nonexon+other_nonexon` | `parent_with_intron` | 159 | 159 | 159 | 159 | 159 | 159 | 1 | 159 | 159 | 159 | 1 |
| `parent_nonexon+parent_nonexon` | `elsewhere` | 9,091 | 4,807 | 745 | 113 | 4,297 | 3,909 | 3,907 | 3,966 | 413 | 411 | 409 |
| `parent_nonexon+parent_nonexon` | `parent_with_intron` | 1,248 | 118 | 79 | 70 | 106 | 104 | 103 | 106 | 79 | 77 | 76 |
| `parent_nonexon+parent_nonexon` | `unclear` | 2,500 | 1,885 | 1,686 | 1,484 | 1,885 | 1,871 | 1,861 | 1,882 | 1,684 | 1,684 | 1,674 |

`long/aligned.kinds.tsv`, whole (196 lines and the header): **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | `rows` |
|---:|---|---|---:|---|---:|
| 0 | `neither` | `D` | 0 | `elsewhere` | 201,410 |
| 0 | `neither` | `D` | 0 | `not_aligned` | 8,662 |
| 0 | `neither` | `D` | 0 | `unclear` | 11,144 |
| 0 | `neither` | `D` | 0 | `parent_with_intron` | 3,335 |
| 0 | `one` | . | 0 | `unclear` | 956 |
| 0 | `one` | . | 0 | `elsewhere` | 9,147 |
| 0 | `one` | . | 0 | `parent_with_intron` | 240 |
| 0 | `one` | . | 0 | `not_aligned` | 554 |
| 1 | `both` | . | 0 | `elsewhere` | 1,450 |
| 1 | `both` | . | 0 | `unclear` | 14 |
| 1 | `both` | . | 0 | `not_aligned` | 78 |
| 1 | `both` | . | 0 | `parent_with_intron` | 108 |
| 1 | `neither` | `D` | 0 | `unclear` | 8 |
| 1 | `neither` | `D` | 0 | `elsewhere` | 429 |
| 1 | `neither` | `D` | 0 | `parent_with_intron` | 2 |
| 1 | `neither` | `D` | 0 | `not_aligned` | 4 |
| 1 | `one` | . | 0 | `elsewhere` | 965 |
| 1 | `one` | . | 0 | `parent_with_intron` | 266 |
| 1 | `one` | . | 0 | `not_aligned` | 7 |
| 1 | `one` | . | 0 | `unclear` | 17 |
| 2 | `both` | . | 0 | `parent_with_intron` | 42 |
| 2 | `both` | . | 0 | `unclear` | 62 |
| 2 | `both` | . | 0 | `elsewhere` | 1,786 |
| 2 | `both` | . | 0 | `not_aligned` | 90 |
| 2 | `both` | . | 1 | `unclear` | 4 |
| 2 | `both` | . | 1 | `elsewhere` | 13 |
| 2 | `both` | . | 1 | `not_aligned` | 1 |
| 2 | `neither` | `D` | 0 | `elsewhere` | 261 |
| 2 | `neither` | `D` | 0 | `parent_with_intron` | 20 |
| 2 | `neither` | `D` | 0 | `unclear` | 1 |
| 2 | `neither` | `D` | 0 | `not_aligned` | 22 |
| 2 | `one` | . | 0 | `elsewhere` | 893 |
| 2 | `one` | . | 0 | `unclear` | 21 |
| 2 | `one` | . | 0 | `not_aligned` | 245 |
| 2 | `one` | . | 0 | `parent_with_intron` | 5 |
| 3 | `both` | . | 0 | `parent_with_intron` | 2,695 |
| 3 | `both` | . | 0 | `elsewhere` | 50,086 |
| 3 | `both` | . | 0 | `not_aligned` | 4,812 |
| 3 | `both` | . | 0 | `unclear` | 2,143 |
| 3 | `both` | . | 1 | `unclear` | 1 |
| 3 | `neither` | `D` | 0 | `elsewhere` | 7,247 |
| 3 | `neither` | `D` | 0 | `unclear` | 712 |
| 3 | `neither` | `D` | 0 | `not_aligned` | 561 |
| 3 | `neither` | `D` | 0 | `parent_with_intron` | 390 |
| 3 | `one` | . | 0 | `elsewhere` | 525 |
| 3 | `one` | . | 0 | `unclear` | 51 |
| 3 | `one` | . | 0 | `parent_with_intron` | 189 |
| 3 | `one` | . | 0 | `not_aligned` | 41 |
| 4 | `both` | . | 0 | `parent_with_intron` | 552 |
| 4 | `both` | . | 0 | `elsewhere` | 63,823 |
| 4 | `both` | . | 0 | `unclear` | 1,844 |
| 4 | `both` | . | 0 | `not_aligned` | 2,305 |
| 4 | `both` | . | 1 | `elsewhere` | 7 |
| 4 | `both` | . | 1 | `unclear` | 6 |
| 4 | `both` | . | 1 | `not_aligned` | 3 |
| 4 | `both` | . | 2 | `unclear` | 67 |
| 4 | `both` | . | 3 | `unclear` | 4 |
| 4 | `neither` | `D` | 0 | `elsewhere` | 871 |
| 4 | `neither` | `D` | 0 | `unclear` | 42 |
| 4 | `neither` | `D` | 0 | `not_aligned` | 30 |
| 4 | `neither` | `D` | 0 | `parent_with_intron` | 10 |
| 4 | `one` | . | 0 | `parent_with_intron` | 26 |
| 4 | `one` | . | 0 | `unclear` | 1,417 |
| 4 | `one` | . | 0 | `elsewhere` | 4,060 |
| 4 | `one` | . | 0 | `not_aligned` | 524 |
| 5 | `both` | . | 0 | `parent_with_intron` | 221 |
| 5 | `both` | . | 0 | `elsewhere` | 2,660 |
| 5 | `both` | . | 0 | `not_aligned` | 70 |
| 5 | `both` | . | 0 | `unclear` | 1,322 |
| 5 | `both` | . | 4 | `parent_with_intron` | 2 |
| 5 | `neither` | `D` | 0 | `elsewhere` | 23,374 |
| 5 | `neither` | `D` | 0 | `unclear` | 3,223 |
| 5 | `neither` | `D` | 0 | `parent_with_intron` | 250 |
| 5 | `neither` | `D` | 0 | `not_aligned` | 2,176 |
| 5 | `neither` | `D` | 0 | `parent_without_intron` | 12 |
| 5 | `one` | . | 0 | `parent_with_intron` | 112 |
| 5 | `one` | . | 0 | `elsewhere` | 299 |
| 5 | `one` | . | 0 | `not_aligned` | 301 |
| 5 | `one` | . | 0 | `unclear` | 64 |
| 5 | `one` | . | 0 | `parent_without_intron` | 2,264 |
| 6 | `both` | . | 0 | `parent_with_intron` | 2,821 |
| 6 | `both` | . | 0 | `elsewhere` | 2,434 |
| 6 | `both` | . | 0 | `unclear` | 13 |
| 6 | `both` | . | 0 | `not_aligned` | 95 |
| 6 | `both` | . | 1 | `parent_with_intron` | 3 |
| 6 | `both` | . | 2 | `elsewhere` | 3 |
| 6 | `both` | . | 3 | `elsewhere` | 2 |
| 6 | `neither` | `D` | 0 | `elsewhere` | 376 |
| 6 | `neither` | `D` | 0 | `unclear` | 81 |
| 6 | `neither` | `D` | 0 | `not_aligned` | 15 |
| 6 | `neither` | `D` | 0 | `parent_with_intron` | 5 |
| 6 | `one` | . | 0 | `elsewhere` | 427 |
| 6 | `one` | . | 0 | `unclear` | 20 |
| 6 | `one` | . | 0 | `not_aligned` | 18 |
| 6 | `one` | . | 0 | `parent_with_intron` | 241 |
| 7 | `both` | . | 0 | `elsewhere` | 2,277 |
| 7 | `both` | . | 0 | `parent_with_intron` | 4,684 |
| 7 | `both` | . | 0 | `not_aligned` | 45 |
| 7 | `both` | . | 0 | `unclear` | 143 |
| 7 | `both` | . | 1 | `elsewhere` | 40 |
| 7 | `both` | . | 1 | `parent_with_intron` | 192 |
| 7 | `both` | . | 2 | `parent_with_intron` | 1 |
| 7 | `both` | . | 2 | `elsewhere` | 1 |
| 7 | `both` | . | 3 | `elsewhere` | 144 |
| 7 | `both` | . | 6 | `elsewhere` | 4 |
| 7 | `both` | . | 7 | `elsewhere` | 16 |
| 7 | `both` | . | 8 | `elsewhere` | 248 |
| 7 | `neither` | `D` | 0 | `unclear` | 20 |
| 7 | `neither` | `D` | 0 | `elsewhere` | 501 |
| 7 | `neither` | `D` | 0 | `not_aligned` | 11 |
| 7 | `neither` | `D` | 0 | `parent_with_intron` | 11 |
| 7 | `one` | . | 0 | `parent_with_intron` | 1,621 |
| 7 | `one` | . | 0 | `elsewhere` | 430 |
| 7 | `one` | . | 0 | `not_aligned` | 49 |
| 7 | `one` | . | 0 | `parent_without_intron` | 4 |
| 8 | `both` | . | 0 | `parent_with_intron` | 8,831 |
| 8 | `both` | . | 0 | `not_aligned` | 107 |
| 8 | `both` | . | 0 | `elsewhere` | 7,281 |
| 8 | `both` | . | 0 | `unclear` | 248 |
| 8 | `both` | . | 0 | `parent_without_intron` | 4 |
| 8 | `both` | . | 1 | `parent_with_intron` | 5 |
| 8 | `both` | . | 1 | `elsewhere` | 16 |
| 8 | `both` | . | 2 | `parent_with_intron` | 24 |
| 8 | `both` | . | 2 | `elsewhere` | 13 |
| 8 | `both` | . | 3 | `elsewhere` | 5 |
| 8 | `both` | . | 3 | `parent_with_intron` | 1 |
| 8 | `both` | . | 4 | `elsewhere` | 2 |
| 8 | `both` | . | 4 | `parent_with_intron` | 49 |
| 8 | `both` | . | 5 | `parent_with_intron` | 1 |
| 8 | `neither` | `D` | 0 | `parent_with_intron` | 106 |
| 8 | `neither` | `D` | 0 | `elsewhere` | 30 |
| 8 | `neither` | `D` | 0 | `not_aligned` | 1 |
| 8 | `neither` | `D` | 0 | `unclear` | 1 |
| 8 | `neither` | `D` | 0 | `parent_without_intron` | 12 |
| 8 | `one` | . | 0 | `parent_without_intron` | 164 |
| 8 | `one` | . | 0 | `not_aligned` | 24 |
| 8 | `one` | . | 0 | `parent_with_intron` | 1,629 |
| 8 | `one` | . | 0 | `elsewhere` | 403 |
| 8 | `one` | . | 0 | `unclear` | 4 |
| 9 | `both` | . | 0 | `elsewhere` | 12,669 |
| 9 | `both` | . | 0 | `parent_with_intron` | 16,977 |
| 9 | `both` | . | 0 | `parent_without_intron` | 219 |
| 9 | `both` | . | 0 | `not_aligned` | 356 |
| 9 | `both` | . | 0 | `unclear` | 814 |
| 9 | `both` | . | 1 | `elsewhere` | 306 |
| 9 | `both` | . | 1 | `unclear` | 26 |
| 9 | `both` | . | 1 | `not_aligned` | 35 |
| 9 | `both` | . | 1 | `parent_with_intron` | 26 |
| 9 | `both` | . | 1 | `parent_without_intron` | 8 |
| 9 | `both` | . | 2 | `elsewhere` | 129 |
| 9 | `both` | . | 2 | `unclear` | 21 |
| 9 | `both` | . | 2 | `parent_with_intron` | 551 |
| 9 | `both` | . | 2 | `not_aligned` | 6 |
| 9 | `both` | . | 3 | `elsewhere` | 117 |
| 9 | `both` | . | 3 | `not_aligned` | 2 |
| 9 | `both` | . | 3 | `parent_with_intron` | 2 |
| 9 | `both` | . | 4 | `elsewhere` | 19 |
| 9 | `both` | . | 5 | `unclear` | 12 |
| 9 | `both` | . | 5 | `elsewhere` | 1 |
| 9 | `both` | . | 5 | `parent_with_intron` | 9 |
| 9 | `both` | . | 6 | `elsewhere` | 1 |
| 9 | `neither` | `D` | 0 | `parent_with_intron` | 2 |
| 9 | `neither` | `D` | 0 | `elsewhere` | 3 |
| 9 | `one` | . | 0 | `parent_without_intron` | 270 |
| 9 | `one` | . | 0 | `not_aligned` | 28 |
| 9 | `one` | . | 0 | `elsewhere` | 2,368 |
| 9 | `one` | . | 0 | `parent_with_intron` | 1,800 |
| 9 | `one` | . | 0 | `unclear` | 14 |
| 10 | `both` | . | 0 | `parent_with_intron` | 33,441 |
| 10 | `both` | . | 0 | `elsewhere` | 101,655 |
| 10 | `both` | . | 0 | `parent_without_intron` | 1,012 |
| 10 | `both` | . | 0 | `not_aligned` | 4,144 |
| 10 | `both` | . | 0 | `unclear` | 16,239 |
| 10 | `both` | . | 1 | `parent_without_intron` | 365 |
| 10 | `both` | . | 1 | `elsewhere` | 9,596 |
| 10 | `both` | . | 1 | `parent_with_intron` | 556 |
| 10 | `both` | . | 1 | `not_aligned` | 1,151 |
| 10 | `both` | . | 1 | `unclear` | 1,563 |
| 10 | `both` | . | 2 | `parent_with_intron` | 752 |
| 10 | `both` | . | 2 | `elsewhere` | 643 |
| 10 | `both` | . | 2 | `unclear` | 9 |
| 10 | `both` | . | 2 | `not_aligned` | 3 |
| 10 | `both` | . | 2 | `parent_without_intron` | 1 |
| 10 | `both` | . | 3 | `parent_with_intron` | 185 |
| 10 | `both` | . | 3 | `elsewhere` | 152 |
| 10 | `both` | . | 3 | `unclear` | 1,447 |
| 10 | `both` | . | 3 | `not_aligned` | 5 |
| 10 | `both` | . | 4 | `parent_with_intron` | 2,998 |
| 10 | `both` | . | 4 | `elsewhere` | 167 |
| 10 | `both` | . | 4 | `unclear` | 24 |
| 10 | `both` | . | 5 | `unclear` | 139 |
| 10 | `both` | . | 5 | `not_aligned` | 8 |
| 10 | `both` | . | 5 | `parent_with_intron` | 598 |
| 10 | `both` | . | 5 | `elsewhere` | 4 |
| 10 | `both` | . | 6 | `unclear` | 5 |
| 10 | `both` | . | 6 | `parent_with_intron` | 6 |

`long/aligned.summary.json`, whole: **[ran]**

```json
{
  "records": "long/records.tsv",
  "rows": "/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv",
  "introns": "/scratch/rranallo-benavidez/retrodetector-work/run012/RetroDetector/docs/dev/run-reports/009/genome/cli.w10/cli.w10.genome_intron_support.tsv",
  "overhang": 10,
  "aligned": [
    1,
    5,
    10
  ],
  "min_support": 10,
  "junction_support": "/scratch/rranallo-benavidez/retrodetector-work/run012/RetroDetector/docs/dev/run-reports/009/genome/cli.w10/cli.w10.genome_support.tsv",
  "classes": "/scratch/rranallo-benavidez/retrodetector-work/run012/RetroDetector/docs/dev/run-reports/006/compare/probe50.junctions.tsv",
  "class_columns": [
    "majority_in_run_003",
    "still_called"
  ],
  "row_classes": "/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv",
  "row_class_columns": [
    "pattern"
  ],
  "rows_by_boundary": {
    "both": 375198,
    "one": 32703,
    "neither": 265371
  },
  "rows_crossed_by": {
    "D": 265371,
    "N": 0
  },
  "rows_with_read_bases_inserted_at_the_junction": 22526,
  "rows_with_no_aligned_base_on_a_side": 235448,
  "conditions": [
    {
      "condition": "as_now",
      "rows": 673272,
      "rows_left": 673272,
      "rows_rejected": 0,
      "counting_rows": 586679,
      "counting_rows_left": 586679,
      "counting_rows_rejected": 0,
      "molecule_introns": 62217,
      "molecule_introns_left": 62217,
      "molecule_introns_lost": 0,
      "introns_with_a_molecule_lost": 0,
      "introns_called": 351,
      "introns_called_left": 351,
      "introns_called_lost": 0,
      "genes_called": 219,
      "genes_called_left": 219
    },
    {
      "condition": "aligned_1",
      "rows": 673272,
      "rows_left": 437824,
      "rows_rejected": 235448,
      "counting_rows": 586679,
      "counting_rows_left": 354806,
      "counting_rows_rejected": 231873,
      "molecule_introns": 62217,
      "molecule_introns_left": 58623,
      "molecule_introns_lost": 3594,
      "introns_with_a_molecule_lost": 66,
      "introns_called": 351,
      "introns_called_left": 330,
      "introns_called_lost": 21,
      "genes_called": 219,
      "genes_called_left": 209
    },
    {
      "condition": "aligned_5",
      "rows": 673272,
      "rows_left": 285966,
      "rows_rejected": 387306,
      "counting_rows": 586679,
      "counting_rows_left": 207253,
      "counting_rows_rejected": 379426,
      "molecule_introns": 62217,
      "molecule_introns_left": 55245,
      "molecule_introns_lost": 6972,
      "introns_with_a_molecule_lost": 90,
      "introns_called": 351,
      "introns_called_left": 317,
      "introns_called_lost": 34,
      "genes_called": 219,
      "genes_called_left": 202
    },
    {
      "condition": "aligned_10",
      "rows": 673272,
      "rows_left": 176868,
      "rows_rejected": 496404,
      "counting_rows": 586679,
      "counting_rows_left": 138332,
      "counting_rows_rejected": 448347,
      "molecule_introns": 62217,
      "molecule_introns_left": 41639,
      "molecule_introns_lost": 20578,
      "introns_with_a_molecule_lost": 494,
      "introns_called": 351,
      "introns_called_left": 253,
      "introns_called_lost": 98,
      "genes_called": 219,
      "genes_called_left": 167
    },
    {
      "condition": "not_crossed",
      "rows": 673272,
      "rows_left": 407901,
      "rows_rejected": 265371,
      "counting_rows": 586679,
      "counting_rows_left": 325439,
      "counting_rows_rejected": 261240,
      "molecule_introns": 62217,
      "molecule_introns_left": 57813,
      "molecule_introns_lost": 4404,
      "introns_with_a_molecule_lost": 78,
      "introns_called": 351,
      "introns_called_left": 329,
      "introns_called_lost": 22,
      "genes_called": 219,
      "genes_called_left": 210
    },
    {
      "condition": "boundary_aligned",
      "rows": 673272,
      "rows_left": 375198,
      "rows_rejected": 298074,
      "counting_rows": 586679,
      "counting_rows_left": 298865,
      "counting_rows_rejected": 287814,
      "molecule_introns": 62217,
      "molecule_introns_left": 54332,
      "molecule_introns_lost": 7885,
      "introns_with_a_molecule_lost": 190,
      "introns_called": 351,
      "introns_called_left": 317,
      "introns_called_lost": 34,
      "genes_called": 219,
      "genes_called_left": 206
    },
    {
      "condition": "junction_held",
      "rows": 673272,
      "rows_left": 352672,
      "rows_rejected": 320600,
      "counting_rows": 586679,
      "counting_rows_left": 282300,
      "counting_rows_rejected": 304379,
      "molecule_introns": 62217,
      "molecule_introns_left": 52783,
      "molecule_introns_lost": 9434,
      "introns_with_a_molecule_lost": 244,
      "introns_called": 351,
      "introns_called_left": 307,
      "introns_called_lost": 44,
      "genes_called": 219,
      "genes_called_left": 200
    },
    {
      "condition": "aligned_1_and_not_crossed",
      "rows": 673272,
      "rows_left": 397004,
      "rows_rejected": 276268,
      "counting_rows": 586679,
      "counting_rows_left": 314782,
      "counting_rows_rejected": 271897,
      "molecule_introns": 62217,
      "molecule_introns_left": 57115,
      "molecule_introns_lost": 5102,
      "introns_with_a_molecule_lost": 84,
      "introns_called": 351,
      "introns_called_left": 326,
      "introns_called_lost": 25,
      "genes_called": 219,
      "genes_called_left": 208
    },
    {
      "condition": "aligned_5_and_not_crossed",
      "rows": 673272,
      "rows_left": 255756,
      "rows_rejected": 417516,
      "counting_rows": 586679,
      "counting_rows_left": 177417,
      "counting_rows_rejected": 409262,
      "molecule_introns": 62217,
      "molecule_introns_left": 54551,
      "molecule_introns_lost": 7666,
      "introns_with_a_molecule_lost": 96,
      "introns_called": 351,
      "introns_called_left": 316,
      "introns_called_lost": 35,
      "genes_called": 219,
      "genes_called_left": 202
    },
    {
      "condition": "aligned_5_and_boundary_aligned",
      "rows": 673272,
      "rows_left": 243202,
      "rows_rejected": 430070,
      "counting_rows": 586679,
      "counting_rows_left": 170266,
      "counting_rows_rejected": 416413,
      "molecule_introns": 62217,
      "molecule_introns_left": 52144,
      "molecule_introns_lost": 10073,
      "introns_with_a_molecule_lost": 197,
      "introns_called": 351,
      "introns_called_left": 308,
      "introns_called_lost": 43,
      "genes_called": 219,
      "genes_called_left": 200
    },
    {
      "condition": "aligned_5_and_junction_held",
      "rows": 673272,
      "rows_left": 220782,
      "rows_rejected": 452490,
      "counting_rows": 586679,
      "counting_rows_left": 153807,
      "counting_rows_rejected": 432872,
      "molecule_introns": 62217,
      "molecule_introns_left": 50633,
      "molecule_introns_lost": 11584,
      "introns_with_a_molecule_lost": 251,
      "introns_called": 351,
      "introns_called_left": 299,
      "introns_called_lost": 52,
      "genes_called": 219,
      "genes_called_left": 194
    }
  ]
}
```
