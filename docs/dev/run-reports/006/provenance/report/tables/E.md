`reads/probe50.cross.tsv`, whole:

| `junctions` | `class_in_run_003` | `reads` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|
| `all_examined` | `intron_present` | 67443 | 9773 | 0 | 682 | 1064 | 55924 |
| `all_examined` | `intron_deleted` | 2973 | 1009 | 1624 | 340 | 0 | 0 |
| `all_examined` | `conflicting` | 940 | 370 | 0 | 209 | 0 | 361 |
| `all_examined` | `unclear` | 333 | 18 | 136 | 85 | 94 | 0 |
| `all_examined` | `mapped_elsewhere` | 62558 | 61783 | 11 | 376 | 388 | 0 |
| `all_examined` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |
| `capped` | `intron_present` | 18070 | 1464 | 72 | 7 | 70 | 16457 |
| `capped` | `intron_deleted` | 849 | 92 | 757 | 0 | 0 | 0 |
| `capped` | `conflicting` | 175 | 130 | 44 | 0 | 0 | 1 |
| `capped` | `unclear` | 99 | 0 | 26 | 1 | 72 | 0 |
| `capped` | `mapped_elsewhere` | 26207 | 26008 | 1 | 18 | 180 | 0 |
| `capped` | `no_genome_alignment` | 0 | 0 | 0 | 0 | 0 | 0 |
| `both` | `intron_present` | 85513 | 11237 | 72 | 689 | 1134 | 72381 |
| `both` | `intron_deleted` | 3822 | 1101 | 2381 | 340 | 0 | 0 |
| `both` | `conflicting` | 1115 | 500 | 44 | 209 | 0 | 362 |
| `both` | `unclear` | 432 | 18 | 162 | 86 | 166 | 0 |
| `both` | `mapped_elsewhere` | 88765 | 87791 | 12 | 394 | 568 | 0 |
| `both` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |

`reads/probe50.summary.json`, whole:

```
{
  "max_reads": 200,
  "junctions": 1501,
  "junctions_all_examined": 1274,
  "junctions_capped": 227,
  "readings": 179649,
  "readings_by_kind": {
    "all_examined": {
      "same": 119331,
      "opposed": 9773,
      "other": 5145
    },
    "capped": {
      "same": 43222,
      "opposed": 1536,
      "other": 642
    }
  },
  "opposed_run_003_says_intron_present": 11309,
  "opposed_new_stage_says_parent_with_intron": 0,
  "for_review": 10
}
```

`reads/probe25.summary.json`, whole:

```
{
  "max_reads": 200,
  "junctions": 1501,
  "junctions_all_examined": 1274,
  "junctions_capped": 227,
  "readings": 179649,
  "readings_by_kind": {
    "all_examined": {
      "same": 119779,
      "opposed": 9907,
      "other": 4563
    },
    "capped": {
      "same": 43257,
      "opposed": 1543,
      "other": 600
    }
  },
  "opposed_run_003_says_intron_present": 11450,
  "opposed_new_stage_says_parent_with_intron": 0,
  "for_review": 10
}
```

`reads/probe100.summary.json`, whole:

```
{
  "max_reads": 200,
  "junctions": 1501,
  "junctions_all_examined": 1274,
  "junctions_capped": 227,
  "readings": 179649,
  "readings_by_kind": {
    "all_examined": {
      "same": 116166,
      "opposed": 8991,
      "other": 9092
    },
    "capped": {
      "same": 43106,
      "opposed": 1534,
      "other": 760
    }
  },
  "opposed_run_003_says_intron_present": 10525,
  "opposed_new_stage_says_parent_with_intron": 0,
  "for_review": 10
}
```

The readings that are the same, opposed, and other, for the two groups of junctions, from the three summaries. The share is that of the opposed readings among the readings of the line.

| Probe | Junctions of run 003 | Junctions | Readings | `same` | `opposed` | `other` | Opposed, share |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | every read examined | 1,274 | 134,249 | 119,331 | 9,773 | 5,145 | 7.28% |
| 50 | stopped at 200 reads | 227 | 45,400 | 43,222 | 1,536 | 642 | 3.38% |
| 50 | both | 1,501 | 179,649 | 162,553 | 11,309 | 5,787 | 6.30% |
| 25 | every read examined | 1,274 | 134,249 | 119,779 | 9,907 | 4,563 | 7.38% |
| 25 | stopped at 200 reads | 227 | 45,400 | 43,257 | 1,543 | 600 | 3.40% |
| 25 | both | 1,501 | 179,649 | 163,036 | 11,450 | 5,163 | 6.37% |
| 100 | every read examined | 1,274 | 134,249 | 116,166 | 8,991 | 9,092 | 6.70% |
| 100 | stopped at 200 reads | 227 | 45,400 | 43,106 | 1,534 | 760 | 3.38% |
| 100 | both | 1,501 | 179,649 | 159,272 | 10,525 | 9,852 | 5.86% |

Of the reads that run 003 called `intron_present`, the category of the new stage, from the three cross tables. The share is that of `parent_with_intron`.

| Probe | Junctions | Reads | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` | `parent_with_intron`, share |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | `all_examined` | 67,443 | 9,773 | 0 | 682 | 1,064 | 55,924 | 82.92% |
| 50 | `capped` | 18,070 | 1,464 | 72 | 7 | 70 | 16,457 | 91.07% |
| 50 | `both` | 85,513 | 11,237 | 72 | 689 | 1,134 | 72,381 | 84.64% |
| 25 | `all_examined` | 67,443 | 9,907 | 0 | 359 | 881 | 56,296 | 83.47% |
| 25 | `capped` | 18,070 | 1,471 | 72 | 0 | 59 | 16,468 | 91.13% |
| 25 | `both` | 85,513 | 11,378 | 72 | 359 | 940 | 72,764 | 85.09% |
| 100 | `all_examined` | 67,443 | 8,991 | 0 | 2,210 | 1,629 | 54,613 | 80.98% |
| 100 | `capped` | 18,070 | 1,462 | 72 | 15 | 132 | 16,389 | 90.70% |
| 100 | `both` | 85,513 | 10,453 | 72 | 2,225 | 1,761 | 71,002 | 83.03% |

Of the reads that the new stage puts in `parent_with_intron`, the class of run 003, from the same tables.

| Probe | Junctions | Reads in `parent_with_intron` | `intron_present` | `intron_deleted` | `conflicting` | `unclear` | `mapped_elsewhere` | `no_genome_alignment` | Called something else |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | `all_examined` | 56,285 | 55,924 | 0 | 361 | 0 | 0 | 0 | 361 |
| 50 | `capped` | 16,458 | 16,457 | 0 | 1 | 0 | 0 | 0 | 1 |
| 50 | `both` | 72,743 | 72,381 | 0 | 362 | 0 | 0 | 0 | 362 |
| 25 | `all_examined` | 56,745 | 56,296 | 0 | 449 | 0 | 0 | 0 | 449 |
| 25 | `capped` | 16,469 | 16,468 | 0 | 1 | 0 | 0 | 0 | 1 |
| 25 | `both` | 73,214 | 72,764 | 0 | 450 | 0 | 0 | 0 | 450 |
| 100 | `all_examined` | 54,968 | 54,613 | 0 | 355 | 0 | 0 | 0 | 355 |
| 100 | `capped` | 16,390 | 16,389 | 0 | 1 | 0 | 0 | 0 | 1 |
| 100 | `both` | 71,358 | 71,002 | 0 | 356 | 0 | 0 | 0 | 356 |

Not asked for: `reads/probe25.cross.tsv`, whole:

| `junctions` | `class_in_run_003` | `reads` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|
| `all_examined` | `intron_present` | 67443 | 9907 | 0 | 359 | 881 | 56296 |
| `all_examined` | `intron_deleted` | 2973 | 1009 | 1624 | 340 | 0 | 0 |
| `all_examined` | `conflicting` | 940 | 370 | 0 | 121 | 0 | 449 |
| `all_examined` | `unclear` | 333 | 18 | 136 | 85 | 94 | 0 |
| `all_examined` | `mapped_elsewhere` | 62558 | 61859 | 11 | 317 | 371 | 0 |
| `all_examined` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |
| `capped` | `intron_present` | 18070 | 1471 | 72 | 0 | 59 | 16468 |
| `capped` | `intron_deleted` | 849 | 92 | 757 | 0 | 0 | 0 |
| `capped` | `conflicting` | 175 | 130 | 44 | 0 | 0 | 1 |
| `capped` | `unclear` | 99 | 0 | 26 | 1 | 72 | 0 |
| `capped` | `mapped_elsewhere` | 26207 | 26032 | 1 | 8 | 166 | 0 |
| `capped` | `no_genome_alignment` | 0 | 0 | 0 | 0 | 0 | 0 |
| `both` | `intron_present` | 85513 | 11378 | 72 | 359 | 940 | 72764 |
| `both` | `intron_deleted` | 3822 | 1101 | 2381 | 340 | 0 | 0 |
| `both` | `conflicting` | 1115 | 500 | 44 | 121 | 0 | 450 |
| `both` | `unclear` | 432 | 18 | 162 | 86 | 166 | 0 |
| `both` | `mapped_elsewhere` | 88765 | 87891 | 12 | 325 | 537 | 0 |
| `both` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |

Not asked for: `reads/probe100.cross.tsv`, whole:

| `junctions` | `class_in_run_003` | `reads` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|
| `all_examined` | `intron_present` | 67443 | 8991 | 0 | 2210 | 1629 | 54613 |
| `all_examined` | `intron_deleted` | 2973 | 1001 | 1624 | 348 | 0 | 0 |
| `all_examined` | `conflicting` | 940 | 293 | 0 | 292 | 0 | 355 |
| `all_examined` | `unclear` | 333 | 18 | 136 | 85 | 94 | 0 |
| `all_examined` | `mapped_elsewhere` | 62558 | 59929 | 11 | 2007 | 611 | 0 |
| `all_examined` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |
| `capped` | `intron_present` | 18070 | 1462 | 72 | 15 | 132 | 16389 |
| `capped` | `intron_deleted` | 849 | 92 | 757 | 0 | 0 | 0 |
| `capped` | `conflicting` | 175 | 130 | 44 | 0 | 0 | 1 |
| `capped` | `unclear` | 99 | 0 | 26 | 1 | 72 | 0 |
| `capped` | `mapped_elsewhere` | 26207 | 25960 | 1 | 19 | 227 | 0 |
| `capped` | `no_genome_alignment` | 0 | 0 | 0 | 0 | 0 | 0 |
| `both` | `intron_present` | 85513 | 10453 | 72 | 2225 | 1761 | 71002 |
| `both` | `intron_deleted` | 3822 | 1093 | 2381 | 348 | 0 | 0 |
| `both` | `conflicting` | 1115 | 423 | 44 | 292 | 0 | 356 |
| `both` | `unclear` | 432 | 18 | 162 | 86 | 166 | 0 |
| `both` | `mapped_elsewhere` | 88765 | 85889 | 12 | 2026 | 838 | 0 |
| `both` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |
