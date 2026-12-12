`short/aligned.conditions.tsv`, whole (11 lines and the header): **[ran]**

| `condition` | `rows` | `rows_left` | `rows_rejected` | `counting_rows` | `counting_rows_left` | `counting_rows_rejected` | `molecule_introns` | `molecule_introns_left` | `molecule_introns_lost` | `introns_with_a_molecule_lost` | `introns_called` | `introns_called_left` | `introns_called_lost` | `genes_called` | `genes_called_left` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 100,269 | 100,269 | 0 | 90,582 | 90,582 | 0 | 54,425 | 54,425 | 0 | 0 | 184 | 184 | 0 | 134 | 134 |
| `aligned_1` | 100,269 | 98,197 | 2,072 | 90,582 | 88,610 | 1,972 | 54,425 | 52,930 | 1,495 | 12 | 184 | 183 | 1 | 134 | 134 |
| `aligned_5` | 100,269 | 96,044 | 4,225 | 90,582 | 86,522 | 4,060 | 54,425 | 51,364 | 3,061 | 20 | 184 | 177 | 7 | 134 | 132 |
| `aligned_10` | 100,269 | 88,821 | 11,448 | 90,582 | 80,177 | 10,405 | 54,425 | 47,282 | 7,143 | 140 | 184 | 168 | 16 | 134 | 129 |
| `not_crossed` | 100,269 | 96,564 | 3,705 | 90,582 | 86,945 | 3,637 | 54,425 | 51,923 | 2,502 | 14 | 184 | 182 | 2 | 134 | 134 |
| `boundary_aligned` | 100,269 | 94,595 | 5,674 | 90,582 | 85,096 | 5,486 | 54,425 | 50,982 | 3,443 | 46 | 184 | 178 | 6 | 134 | 133 |
| `junction_held` | 100,269 | 92,993 | 7,276 | 90,582 | 83,798 | 6,784 | 54,425 | 50,127 | 4,298 | 59 | 184 | 173 | 11 | 134 | 130 |
| `aligned_1_and_not_crossed` | 100,269 | 96,282 | 3,987 | 90,582 | 86,727 | 3,855 | 54,425 | 51,751 | 2,674 | 14 | 184 | 182 | 2 | 134 | 134 |
| `aligned_5_and_not_crossed` | 100,269 | 94,209 | 6,060 | 90,582 | 84,719 | 5,863 | 54,425 | 50,120 | 4,305 | 22 | 184 | 176 | 8 | 134 | 132 |
| `aligned_5_and_boundary_aligned` | 100,269 | 93,249 | 7,020 | 90,582 | 83,764 | 6,818 | 54,425 | 49,856 | 4,569 | 50 | 184 | 173 | 11 | 134 | 131 |
| `aligned_5_and_junction_held` | 100,269 | 91,647 | 8,622 | 90,582 | 82,466 | 8,116 | 54,425 | 49,001 | 5,424 | 63 | 184 | 168 | 16 | 134 | 128 |

`short/aligned.kinds.tsv`, whole (89 lines and the header): **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | `rows` |
|---:|---|---|---:|---|---:|
| 0 | `neither` | `D` | 0 | `elsewhere` | 1,676 |
| 0 | `neither` | `D` | 0 | `parent_with_intron` | 36 |
| 0 | `neither` | `D` | 0 | `unclear` | 75 |
| 0 | `neither` | `D` | 0 | `not_aligned` | 3 |
| 0 | `one` | . | 0 | `elsewhere` | 218 |
| 0 | `one` | . | 0 | `parent_with_intron` | 64 |
| 1 | `both` | . | 0 | `elsewhere` | 404 |
| 1 | `both` | . | 0 | `not_aligned` | 12 |
| 1 | `both` | . | 0 | `parent_without_intron` | 10 |
| 1 | `neither` | `D` | 0 | `elsewhere` | 27 |
| 1 | `neither` | `D` | 0 | `unclear` | 1 |
| 1 | `one` | . | 0 | `elsewhere` | 44 |
| 2 | `both` | . | 0 | `unclear` | 37 |
| 2 | `both` | . | 0 | `elsewhere` | 9 |
| 2 | `neither` | `D` | 0 | `elsewhere` | 1 |
| 2 | `one` | . | 0 | `elsewhere` | 38 |
| 2 | `one` | . | 0 | `parent_with_intron` | 3 |
| 3 | `both` | . | 0 | `elsewhere` | 233 |
| 3 | `both` | . | 0 | `parent_with_intron` | 8 |
| 3 | `both` | . | 0 | `not_aligned` | 6 |
| 3 | `neither` | `D` | 0 | `elsewhere` | 2 |
| 3 | `one` | . | 0 | `not_aligned` | 1 |
| 4 | `both` | . | 0 | `elsewhere` | 617 |
| 4 | `both` | . | 0 | `parent_with_intron` | 6 |
| 4 | `both` | . | 0 | `not_aligned` | 4 |
| 4 | `neither` | `D` | 0 | `elsewhere` | 49 |
| 4 | `one` | . | 0 | `elsewhere` | 592 |
| 4 | `one` | . | 0 | `parent_with_intron` | 48 |
| 4 | `one` | . | 0 | `not_aligned` | 1 |
| 5 | `both` | . | 0 | `elsewhere` | 109 |
| 5 | `both` | . | 0 | `not_aligned` | 16 |
| 5 | `both` | . | 0 | `parent_with_intron` | 6 |
| 5 | `neither` | `D` | 0 | `elsewhere` | 1,461 |
| 5 | `neither` | `D` | 0 | `parent_with_intron` | 31 |
| 5 | `neither` | `D` | 0 | `not_aligned` | 29 |
| 5 | `one` | . | 0 | `parent_without_intron` | 516 |
| 5 | `one` | . | 0 | `not_aligned` | 140 |
| 5 | `one` | . | 0 | `elsewhere` | 4 |
| 6 | `both` | . | 0 | `elsewhere` | 210 |
| 6 | `both` | . | 0 | `unclear` | 79 |
| 6 | `both` | . | 0 | `not_aligned` | 19 |
| 6 | `both` | . | 0 | `parent_with_intron` | 383 |
| 6 | `neither` | `D` | 0 | `not_aligned` | 1 |
| 6 | `neither` | `D` | 0 | `parent_with_intron` | 1 |
| 6 | `one` | . | 0 | `elsewhere` | 80 |
| 6 | `one` | . | 0 | `not_aligned` | 6 |
| 7 | `both` | . | 0 | `parent_with_intron` | 65 |
| 7 | `both` | . | 0 | `elsewhere` | 3 |
| 7 | `both` | . | 0 | `not_aligned` | 27 |
| 7 | `neither` | `D` | 0 | `elsewhere` | 206 |
| 7 | `neither` | `D` | 0 | `not_aligned` | 6 |
| 7 | `one` | . | 0 | `parent_without_intron` | 5 |
| 7 | `one` | . | 0 | `not_aligned` | 8 |
| 8 | `both` | . | 0 | `elsewhere` | 735 |
| 8 | `both` | . | 0 | `not_aligned` | 97 |
| 8 | `both` | . | 0 | `parent_with_intron` | 22 |
| 8 | `neither` | `D` | 0 | `elsewhere` | 100 |
| 8 | `one` | . | 0 | `not_aligned` | 55 |
| 8 | `one` | . | 0 | `elsewhere` | 3 |
| 8 | `one` | . | 0 | `parent_with_intron` | 4 |
| 9 | `both` | . | 0 | `elsewhere` | 2,169 |
| 9 | `both` | . | 0 | `parent_with_intron` | 365 |
| 9 | `both` | . | 0 | `not_aligned` | 122 |
| 9 | `both` | . | 2 | `elsewhere` | 1 |
| 9 | `one` | . | 0 | `parent_without_intron` | 74 |
| 9 | `one` | . | 0 | `not_aligned` | 62 |
| 9 | `one` | . | 0 | `parent_with_intron` | 1 |
| 9 | `one` | . | 0 | `elsewhere` | 2 |
| 10 | `both` | . | 0 | `elsewhere` | 75,557 |
| 10 | `both` | . | 0 | `parent_with_intron` | 8,340 |
| 10 | `both` | . | 0 | `parent_without_intron` | 495 |
| 10 | `both` | . | 0 | `not_aligned` | 2,730 |
| 10 | `both` | . | 0 | `unclear` | 98 |
| 10 | `both` | . | 1 | `elsewhere` | 993 |
| 10 | `both` | . | 1 | `not_aligned` | 53 |
| 10 | `both` | . | 1 | `unclear` | 63 |
| 10 | `both` | . | 1 | `parent_without_intron` | 45 |
| 10 | `both` | . | 1 | `parent_with_intron` | 105 |
| 10 | `both` | . | 2 | `parent_with_intron` | 157 |
| 10 | `both` | . | 3 | `elsewhere` | 79 |
| 10 | `both` | . | 3 | `parent_without_intron` | 1 |
| 10 | `both` | . | 3 | `not_aligned` | 2 |
| 10 | `both` | . | 4 | `elsewhere` | 45 |
| 10 | `both` | . | 4 | `parent_with_intron` | 39 |
| 10 | `both` | . | 4 | `not_aligned` | 13 |
| 10 | `both` | . | 5 | `parent_with_intron` | 3 |
| 10 | `both` | . | 6 | `elsewhere` | 1 |
| 10 | `both` | . | 6 | `parent_without_intron` | 1 |
| 10 | `both` | . | 6 | `not_aligned` | 1 |

`short/aligned.summary.json`, whole: **[ran]**

```json
{
  "records": "short/records.tsv",
  "rows": "/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv",
  "introns": "/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_intron_support.tsv",
  "overhang": 10,
  "aligned": [
    1,
    5,
    10
  ],
  "min_support": 10,
  "junction_support": "/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_support.tsv",
  "classes": null,
  "class_columns": null,
  "row_classes": null,
  "row_class_columns": null,
  "rows_by_boundary": {
    "both": 94595,
    "one": 1969,
    "neither": 3705
  },
  "rows_crossed_by": {
    "D": 3705,
    "N": 0
  },
  "rows_with_read_bases_inserted_at_the_junction": 1602,
  "rows_with_no_aligned_base_on_a_side": 2072,
  "conditions": [
    {
      "condition": "as_now",
      "rows": 100269,
      "rows_left": 100269,
      "rows_rejected": 0,
      "counting_rows": 90582,
      "counting_rows_left": 90582,
      "counting_rows_rejected": 0,
      "molecule_introns": 54425,
      "molecule_introns_left": 54425,
      "molecule_introns_lost": 0,
      "introns_with_a_molecule_lost": 0,
      "introns_called": 184,
      "introns_called_left": 184,
      "introns_called_lost": 0,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_1",
      "rows": 100269,
      "rows_left": 98197,
      "rows_rejected": 2072,
      "counting_rows": 90582,
      "counting_rows_left": 88610,
      "counting_rows_rejected": 1972,
      "molecule_introns": 54425,
      "molecule_introns_left": 52930,
      "molecule_introns_lost": 1495,
      "introns_with_a_molecule_lost": 12,
      "introns_called": 184,
      "introns_called_left": 183,
      "introns_called_lost": 1,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_5",
      "rows": 100269,
      "rows_left": 96044,
      "rows_rejected": 4225,
      "counting_rows": 90582,
      "counting_rows_left": 86522,
      "counting_rows_rejected": 4060,
      "molecule_introns": 54425,
      "molecule_introns_left": 51364,
      "molecule_introns_lost": 3061,
      "introns_with_a_molecule_lost": 20,
      "introns_called": 184,
      "introns_called_left": 177,
      "introns_called_lost": 7,
      "genes_called": 134,
      "genes_called_left": 132
    },
    {
      "condition": "aligned_10",
      "rows": 100269,
      "rows_left": 88821,
      "rows_rejected": 11448,
      "counting_rows": 90582,
      "counting_rows_left": 80177,
      "counting_rows_rejected": 10405,
      "molecule_introns": 54425,
      "molecule_introns_left": 47282,
      "molecule_introns_lost": 7143,
      "introns_with_a_molecule_lost": 140,
      "introns_called": 184,
      "introns_called_left": 168,
      "introns_called_lost": 16,
      "genes_called": 134,
      "genes_called_left": 129
    },
    {
      "condition": "not_crossed",
      "rows": 100269,
      "rows_left": 96564,
      "rows_rejected": 3705,
      "counting_rows": 90582,
      "counting_rows_left": 86945,
      "counting_rows_rejected": 3637,
      "molecule_introns": 54425,
      "molecule_introns_left": 51923,
      "molecule_introns_lost": 2502,
      "introns_with_a_molecule_lost": 14,
      "introns_called": 184,
      "introns_called_left": 182,
      "introns_called_lost": 2,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "boundary_aligned",
      "rows": 100269,
      "rows_left": 94595,
      "rows_rejected": 5674,
      "counting_rows": 90582,
      "counting_rows_left": 85096,
      "counting_rows_rejected": 5486,
      "molecule_introns": 54425,
      "molecule_introns_left": 50982,
      "molecule_introns_lost": 3443,
      "introns_with_a_molecule_lost": 46,
      "introns_called": 184,
      "introns_called_left": 178,
      "introns_called_lost": 6,
      "genes_called": 134,
      "genes_called_left": 133
    },
    {
      "condition": "junction_held",
      "rows": 100269,
      "rows_left": 92993,
      "rows_rejected": 7276,
      "counting_rows": 90582,
      "counting_rows_left": 83798,
      "counting_rows_rejected": 6784,
      "molecule_introns": 54425,
      "molecule_introns_left": 50127,
      "molecule_introns_lost": 4298,
      "introns_with_a_molecule_lost": 59,
      "introns_called": 184,
      "introns_called_left": 173,
      "introns_called_lost": 11,
      "genes_called": 134,
      "genes_called_left": 130
    },
    {
      "condition": "aligned_1_and_not_crossed",
      "rows": 100269,
      "rows_left": 96282,
      "rows_rejected": 3987,
      "counting_rows": 90582,
      "counting_rows_left": 86727,
      "counting_rows_rejected": 3855,
      "molecule_introns": 54425,
      "molecule_introns_left": 51751,
      "molecule_introns_lost": 2674,
      "introns_with_a_molecule_lost": 14,
      "introns_called": 184,
      "introns_called_left": 182,
      "introns_called_lost": 2,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_5_and_not_crossed",
      "rows": 100269,
      "rows_left": 94209,
      "rows_rejected": 6060,
      "counting_rows": 90582,
      "counting_rows_left": 84719,
      "counting_rows_rejected": 5863,
      "molecule_introns": 54425,
      "molecule_introns_left": 50120,
      "molecule_introns_lost": 4305,
      "introns_with_a_molecule_lost": 22,
      "introns_called": 184,
      "introns_called_left": 176,
      "introns_called_lost": 8,
      "genes_called": 134,
      "genes_called_left": 132
    },
    {
      "condition": "aligned_5_and_boundary_aligned",
      "rows": 100269,
      "rows_left": 93249,
      "rows_rejected": 7020,
      "counting_rows": 90582,
      "counting_rows_left": 83764,
      "counting_rows_rejected": 6818,
      "molecule_introns": 54425,
      "molecule_introns_left": 49856,
      "molecule_introns_lost": 4569,
      "introns_with_a_molecule_lost": 50,
      "introns_called": 184,
      "introns_called_left": 173,
      "introns_called_lost": 11,
      "genes_called": 134,
      "genes_called_left": 131
    },
    {
      "condition": "aligned_5_and_junction_held",
      "rows": 100269,
      "rows_left": 91647,
      "rows_rejected": 8622,
      "counting_rows": 90582,
      "counting_rows_left": 82466,
      "counting_rows_rejected": 8116,
      "molecule_introns": 54425,
      "molecule_introns_left": 49001,
      "molecule_introns_lost": 5424,
      "introns_with_a_molecule_lost": 63,
      "introns_called": 184,
      "introns_called_left": 168,
      "introns_called_lost": 16,
      "genes_called": 134,
      "genes_called_left": 128
    }
  ]
}
```
