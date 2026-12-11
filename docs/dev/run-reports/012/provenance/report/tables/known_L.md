`provenance/run-logs/B.known_beforehand.tsv`, from `known_beforehand.py`, which reads the tables of the step. 21 of 21 checks hold: **[ran]**

| Check | Expected | Found | Holds |
|---|---|---|---|
| conditions.tsv: lines on which rows is not 673,272 | 0 | 0 | yes |
| conditions.tsv: rows that aligned_10 leaves | 176868 | 176868 | yes |
| conditions.tsv: rows that aligned_1 rejects | 235448 | 235448 | yes |
| as_now: introns called | 351 | 351 | yes |
| as_now: genes called | 219 | 219 | yes |
| by_class.tsv, as_now: the junctions of the seven pairs, in the order of the table | 10, 45, 734, 133, 574, 4, 1 | 10, 45, 734, 133, 574, 4, 1 | yes |
| by_class.tsv, as_now: the pairs | conflicting/yes, intron_deleted/yes, intron_present/no, intron_present/yes, mapped_elsewhere/yes, none/yes, unclear/yes | conflicting/yes, intron_deleted/yes, intron_present/no, intron_present/yes, mapped_elsewhere/yes, none/yes, unclear/yes | yes |
| by_class.tsv, as_now: junctions under not_in_the_table | 1695 | 1695 | yes |
| by_class.tsv, as_now: pairs with yes whose junctions are not all called | 0 | 0 | yes |
| by_class.tsv, as_now: called junctions of the pairs with yes, together | 767 | 767 | yes |
| by_class.tsv, as_now: called junctions of the pair with no (the 734) | 0 | 0 | yes |
| by_class.tsv, as_now: called junctions under not_in_the_table | 0 | 0 | yes |
| by_row_class.tsv: rows under not_in_the_table | 0 | 0 | yes |
| by_row_class.tsv: pairs of a category and a pattern | 25 | 25 | yes |
| by_row_class.tsv: pairs whose rows are not those of rows_by_category_and_pattern of run 011 | 0 | 0 | yes |
| by_row_class.tsv: rows in all | 673272 | 673272 | yes |
| by_class.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| by_row_class.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| conditions.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| introns.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| junctions.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
