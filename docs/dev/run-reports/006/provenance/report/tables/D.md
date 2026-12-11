`compare/probe50.by_class.tsv`, whole:

| `majority_in_run_003` | `group` | `junctions` | `still_called` | `still_called_on_resolved` | `still_called_only_with_unresolved` | `molecules` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conflicting` | `all` | 10 | 10 | 9 | 1 | 527 | 229 | 0 | 225 | 3 | 70 |
| `conflicting` | `distant` | 2 | 2 | 2 | 0 | 66 | 34 | 0 | 32 | 0 | 0 |
| `conflicting` | `parent_only` | 8 | 8 | 7 | 1 | 461 | 195 | 0 | 193 | 3 | 70 |
| `intron_deleted` | `all` | 45 | 45 | 41 | 4 | 5520 | 1498 | 3316 | 375 | 316 | 15 |
| `intron_deleted` | `parent_only` | 45 | 45 | 41 | 4 | 5520 | 1498 | 3316 | 375 | 316 | 15 |
| `intron_present` | `all` | 867 | 133 | 115 | 18 | 88506 | 12094 | 0 | 657 | 935 | 74820 |
| `intron_present` | `distant` | 10 | 7 | 7 | 0 | 1050 | 559 | 0 | 0 | 1 | 490 |
| `intron_present` | `none` | 4 | 4 | 0 | 4 | 230 | 0 | 0 | 12 | 218 | 0 |
| `intron_present` | `parent_only` | 853 | 122 | 108 | 14 | 87226 | 11535 | 0 | 645 | 716 | 74330 |
| `mapped_elsewhere` | `all` | 574 | 574 | 570 | 4 | 106563 | 105317 | 0 | 417 | 828 | 1 |
| `mapped_elsewhere` | `distant` | 528 | 528 | 527 | 1 | 99800 | 99030 | 0 | 352 | 417 | 1 |
| `mapped_elsewhere` | `none` | 3 | 3 | 2 | 1 | 49 | 36 | 0 | 10 | 3 | 0 |
| `mapped_elsewhere` | `parent_only` | 43 | 43 | 41 | 2 | 6714 | 6251 | 0 | 55 | 408 | 0 |
| `none` | `all` | 4 | 4 | 4 | 0 | 612 | 605 | 0 | 3 | 4 | 0 |
| `none` | `distant` | 2 | 2 | 2 | 0 | 282 | 280 | 0 | 0 | 2 | 0 |
| `none` | `parent_only` | 2 | 2 | 2 | 0 | 330 | 325 | 0 | 3 | 2 | 0 |
| `unclear` | `all` | 1 | 1 | 0 | 1 | 79 | 0 | 0 | 79 | 0 | 0 |
| `unclear` | `parent_only` | 1 | 1 | 0 | 1 | 79 | 0 | 0 | 79 | 0 | 0 |

The `all` lines of `compare/probe25.by_class.tsv`:

| `majority_in_run_003` | `group` | `junctions` | `still_called` | `still_called_on_resolved` | `still_called_only_with_unresolved` | `molecules` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conflicting` | `all` | 10 | 9 | 9 | 0 | 527 | 234 | 0 | 132 | 2 | 159 |
| `intron_deleted` | `all` | 45 | 45 | 41 | 4 | 5520 | 1504 | 3316 | 357 | 328 | 15 |
| `intron_present` | `all` | 867 | 130 | 115 | 15 | 88506 | 12269 | 0 | 298 | 737 | 75202 |
| `mapped_elsewhere` | `all` | 574 | 574 | 570 | 4 | 106563 | 105396 | 0 | 383 | 782 | 2 |
| `none` | `all` | 4 | 4 | 4 | 0 | 612 | 610 | 0 | 0 | 2 | 0 |
| `unclear` | `all` | 1 | 1 | 0 | 1 | 79 | 0 | 0 | 79 | 0 | 0 |

The `all` lines of `compare/probe100.by_class.tsv`:

| `majority_in_run_003` | `group` | `junctions` | `still_called` | `still_called_on_resolved` | `still_called_only_with_unresolved` | `molecules` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conflicting` | `all` | 10 | 10 | 9 | 1 | 527 | 149 | 0 | 304 | 4 | 70 |
| `intron_deleted` | `all` | 45 | 45 | 41 | 4 | 5520 | 1497 | 3316 | 377 | 309 | 21 |
| `intron_present` | `all` | 867 | 151 | 104 | 47 | 88506 | 11433 | 0 | 2064 | 1582 | 73427 |
| `mapped_elsewhere` | `all` | 574 | 574 | 546 | 28 | 106563 | 103355 | 0 | 2074 | 1133 | 1 |
| `none` | `all` | 4 | 4 | 4 | 0 | 612 | 475 | 0 | 134 | 3 | 0 |
| `unclear` | `all` | 1 | 1 | 0 | 1 | 79 | 0 | 0 | 79 | 0 | 0 |

The same for the three majorities and the groups that the specification names, counted from `compare/probeN.junctions.tsv`. The lines for the group `none` and for all called junctions are not asked for.

| Junctions of run 003 | Junctions | Probe | `still_called` | `still_called_on_resolved` | `still_called_only_with_unresolved` | No longer called |
|---|---:|---:|---:|---:|---:|---:|
| majority `intron_present` | 867 | 50 | 133 | 115 | 18 | 734 |
| majority `intron_present` | 867 | 25 | 130 | 115 | 15 | 737 |
| majority `intron_present` | 867 | 100 | 151 | 104 | 47 | 716 |
| majority `mapped_elsewhere` | 574 | 50 | 574 | 570 | 4 | 0 |
| majority `mapped_elsewhere` | 574 | 25 | 574 | 570 | 4 | 0 |
| majority `mapped_elsewhere` | 574 | 100 | 574 | 546 | 28 | 0 |
| majority `intron_deleted` | 45 | 50 | 45 | 41 | 4 | 0 |
| majority `intron_deleted` | 45 | 25 | 45 | 41 | 4 | 0 |
| majority `intron_deleted` | 45 | 100 | 45 | 41 | 4 | 0 |
| group `parent_only` | 952 | 50 | 221 | 199 | 22 | 731 |
| group `parent_only` | 952 | 25 | 217 | 199 | 18 | 735 |
| group `parent_only` | 952 | 100 | 239 | 188 | 51 | 713 |
| group `distant` | 542 | 50 | 539 | 538 | 1 | 3 |
| group `distant` | 542 | 25 | 539 | 538 | 1 | 3 |
| group `distant` | 542 | 100 | 539 | 514 | 25 | 3 |
| group `none` | 7 | 50 | 7 | 2 | 5 | 0 |
| group `none` | 7 | 25 | 7 | 2 | 5 | 0 |
| group `none` | 7 | 100 | 7 | 2 | 5 | 0 |
| all called junctions | 1,501 | 50 | 767 | 739 | 28 | 734 |
| all called junctions | 1,501 | 25 | 763 | 739 | 24 | 738 |
| all called junctions | 1,501 | 100 | 785 | 704 | 81 | 716 |

Not asked for: the junctions with the majority `intron_present` that still meet the minimum, set against what the table of run 003 itself holds for them (`introns/ont_run001.junctions.tsv` of run report 003). The specification names the junctions with that majority, all of whose reads were examined, that have ten or more reads `mapped_elsewhere` or `intron_deleted` in that table. Counted here, they are 82.

| Probe | Junctions with the majority `intron_present` | Junctions | `still_called` | `still_called_on_resolved` | No longer called |
|---:|---|---:|---:|---:|---:|
| 50 | all reads examined, ten or more `mapped_elsewhere` or `intron_deleted` in run 003 | 82 | 82 | 81 | 0 |
| 50 | all reads examined, fewer than ten | 697 | 42 | 27 | 655 |
| 50 | stopped at 200 reads | 88 | 9 | 7 | 79 |
| 25 | all reads examined, ten or more `mapped_elsewhere` or `intron_deleted` in run 003 | 82 | 82 | 81 | 0 |
| 25 | all reads examined, fewer than ten | 697 | 39 | 27 | 658 |
| 25 | stopped at 200 reads | 88 | 9 | 7 | 79 |
| 100 | all reads examined, ten or more `mapped_elsewhere` or `intron_deleted` in run 003 | 82 | 82 | 78 | 0 |
| 100 | all reads examined, fewer than ten | 697 | 60 | 19 | 637 |
| 100 | stopped at 200 reads | 88 | 9 | 7 | 79 |
