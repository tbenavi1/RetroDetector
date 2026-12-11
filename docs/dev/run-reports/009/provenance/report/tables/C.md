`windows/records.summary.json`, whole. It holds the check of the script against the package, for each window: **[ran]**

```
{
  "evidence": "evidence/w10/w10.junction_evidence.tsv",
  "overhangs": [
    10,
    25,
    50,
    100
  ],
  "max_insertions": 10,
  "alignment_records": 16783462,
  "rows": 673272,
  "records_with_a_row": 532079,
  "same_rows_as_the_package": {
    "10": {
      "table": "evidence/w10/w10.junction_evidence.tsv",
      "rows_of_the_table": 673272,
      "rows_twice_in_the_table": 0,
      "rows_that_pass_here": 673272,
      "only_in_the_table": 0,
      "only_here": 0,
      "rows_with_other_inserted_or_aligned_bases": 0,
      "same": true
    },
    "25": {
      "table": "evidence/w25/w25.junction_evidence.tsv",
      "rows_of_the_table": 569358,
      "rows_twice_in_the_table": 0,
      "rows_that_pass_here": 569358,
      "only_in_the_table": 0,
      "only_here": 0,
      "rows_with_other_inserted_or_aligned_bases": 0,
      "same": true
    },
    "50": {
      "table": "evidence/w50/w50.junction_evidence.tsv",
      "rows_of_the_table": 547337,
      "rows_twice_in_the_table": 0,
      "rows_that_pass_here": 547337,
      "only_in_the_table": 0,
      "only_here": 0,
      "rows_with_other_inserted_or_aligned_bases": 0,
      "same": true
    },
    "100": {
      "table": "evidence/w100/w100.junction_evidence.tsv",
      "rows_of_the_table": 521123,
      "rows_twice_in_the_table": 0,
      "rows_that_pass_here": 521123,
      "only_in_the_table": 0,
      "only_here": 0,
      "rows_with_other_inserted_or_aligned_bases": 0,
      "same": true
    }
  },
  "readings_of_the_draw": 12
}
```

`windows/records.summary.tsv`, whole: **[ran]**

| `overhang` | `rows` | `with_span` | `with_span_over_the_allowance` | `pass` | `without_span_over_the_allowance` | `with_an_insertion_of_20_or_more` |
|---|---:|---:|---:|---:|---:|---:|
| `10` | 673,272 | 673,272 | 0 | 673,272 | 0 | 0 |
| `25` | 673,272 | 592,301 | 22,943 | 569,358 | 1 | 14,238 |
| `50` | 673,272 | 581,098 | 33,761 | 547,337 | 199 | 19,063 |
| `100` | 673,272 | 565,216 | 44,093 | 521,123 | 2,236 | 25,544 |

The tabulations that the specification asks for (`windows/records.tabulation.tsv`, made by `provenance/scripts/window_tabulate.py` from `windows/records.rows.tsv`). The script stops if its counts of the rows that cover, are over the allowance, and pass are not those of `records.summary.tsv`, and it did not stop. **[ran]**

What stops a row, for each window: **[ran]**

| Window | Rows of the window of 10 | Cover the window | Share | Do not cover it | Cover it and are over the allowance | Share of those that cover | Cover it and pass | Share of all rows |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 673,272 | 592,301 | 88.0% | 80,971 | 22,943 | 3.9% | 569,358 | 84.6% |
| 50 | 673,272 | 581,098 | 86.3% | 92,174 | 33,761 | 5.8% | 547,337 | 81.3% |
| 100 | 673,272 | 565,216 | 84.0% | 108,056 | 44,093 | 7.8% | 521,123 | 77.4% |

Of the rows that cover the window and are over the allowance, those with a single insertion of 20 bases or more in the window: **[ran]**

| Window | Cover it and are over the allowance | With a single insertion of 20 bases or more | Share | Without one: smaller insertions add up to more than 10 |
|---|---:|---:|---:|---:|
| 25 | 22,943 | 14,238 | 62.1% | 8,705 |
| 50 | 33,761 | 19,049 | 56.4% | 14,712 |
| 100 | 44,093 | 24,268 | 55.0% | 19,825 |

The distance of that insertion from the junction, as the absolute value of `largest_insertion_offset`, in steps of 10 bases (`windows/records.distance_of_the_largest_insertion.tsv`). The largest insertion is the longest in the window, and the first of them when two are as long: **[ran]**

| Bases from the junction | Window of 25 | Window of 50 | Window of 100 |
|---|---:|---:|---:|
| 0 to 9 | 0 | 0 | 0 |
| 10 to 19 | 9,445 | 9,441 | 8,878 |
| 20 to 29 | 4,793 | 6,354 | 6,319 |
| 30 to 39 | . | 2,259 | 2,238 |
| 40 to 49 | . | 995 | 870 |
| 50 to 59 | . | . | 621 |
| 60 to 69 | . | . | 455 |
| 70 to 79 | . | . | 1,892 |
| 80 to 89 | . | . | 1,267 |
| 90 to 99 | . | . | 1,728 |
| all | 14,238 | 19,049 | 24,268 |

No row has such an insertion nearer than 10 bases, which follows from the window of 10: a row of that window has at most 10 inserted bases within 10 bases of the junction. At a window of 25, 14,238 of 14,238 lie 10 to 29 bases from the junction; at a window of 50, 15,795 of 19,049 lie 10 to 29 bases from the junction; at a window of 100, 15,197 of 24,268 lie 10 to 29 bases from the junction. **[ran]**

Of the rows that cover the window and pass, those with fewer aligned bases than the window on a side (`aligned_left`, `aligned_right`): **[ran]**

| Window | Cover it and pass | Fewer aligned bases than the window on a side | Share | On the left only | On the right only | On both sides |
|---|---:|---:|---:|---:|---:|---:|
| 25 | 569,358 | 464,141 | 81.5% | 162,575 | 21,211 | 280,355 |
| 50 | 547,337 | 467,785 | 85.5% | 156,461 | 23,105 | 288,219 |
| 100 | 521,123 | 467,903 | 89.8% | 145,790 | 22,441 | 299,672 |

**An addition, which the specification does not ask for.** "Fewer than the window" is one missing base for some rows and the whole side for others, so I counted the rows that pass by the side with fewer aligned bases (`windows/records.aligned_bases.tsv`, made by `provenance/scripts/window_aligned.py` in job 41708067, from `windows/records.rows.tsv`). The window of 10 is in it too, since the same holds for the default. All rows that pass: **[ran]**

| Window | Rows that pass | The whole window aligned on both sides | Fewer on a side, and half of the window or more | Fewer than half, and at least one | No aligned base on a side | Share | No aligned base on either side | Share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 673,272 | 176,868 | 109,098 | 151,858 | 235,448 | 35.0% | 174,299 | 25.9% |
| 25 | 569,358 | 105,217 | 104,267 | 156,473 | 203,401 | 35.7% | 86,265 | 15.2% |
| 50 | 547,337 | 79,552 | 197,498 | 73,931 | 196,356 | 35.9% | 40,894 | 7.5% |
| 100 | 521,123 | 53,220 | 211,024 | 144,320 | 112,559 | 21.6% | 4,924 | 0.9% |

The rows without an aligned base on a side, by what runs 003 and 006 said of the junction of the row (the same file, whole in the folder). The last group is the rows of junctions that run 003 did not call: **[ran]**

| Junctions | Window of 10: rows without an aligned base on a side, of the rows that pass | Window of 25: rows without an aligned base on a side, of the rows that pass | Window of 50: rows without an aligned base on a side, of the rows that pass | Window of 100: rows without an aligned base on a side, of the rows that pass |
|---|---:|---:|---:|---:|
| Reads align elsewhere | 214,463 of 480,100 | 187,674 of 457,448 | 184,944 of 443,122 | 102,346 of 423,932 |
| Reads mostly hold the intron, kept by run 006 | 12,099 of 39,131 | 7,122 of 31,749 | 5,063 of 29,385 | 4,616 of 27,724 |
| Reads mostly hold the intron, dropped by run 006 | 0 of 72,888 | 0 of 3,249 | 0 of 175 | 0 of 9 |
| Reads lack the intron at the gene | 4,757 of 9,795 | 4,594 of 9,785 | 4,594 of 9,570 | 4,588 of 8,655 |
| Conflicting | 180 of 856 | 180 of 524 | 180 of 508 | 160 of 398 |
| No majority | 3,866 of 66,804 | 3,755 of 66,243 | 1,511 of 64,317 | 801 of 60,205 |
| Unclear | 3 of 79 | 3 of 79 | 3 of 79 | 3 of 79 |
| Junction not called by run 003 | 80 of 3,619 | 73 of 281 | 61 of 181 | 45 of 121 |
