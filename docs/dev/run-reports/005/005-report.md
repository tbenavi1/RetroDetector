# Run report 005: the short-exon rule, both seed settings, and what run 004 left open

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 9 December 2026. Extended the same evening with the library of FlyBase for step I (section 16.1).
Specification: `docs/dev/run-specs/005-short-exons-strata-and-follow-ups.md`

Commit: `1c9721320b5155e1c7ab549049867d6f1c78c6d5` on `dev`, the merge of pull request 25, in a new clone. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what I ran or read. **[proposed]** a suggestion, not done. Every table in this report is **[ran]** unless the line above it says otherwise. All files named without a leading `/` are in this directory, `docs/dev/run-reports/005/`.

No check ended a job script. Step 0 and steps A to I ran once each, in the order of the specification, and every check that can end the script passed (section 3). After that, the two library commands of step I were run once more with the set that FlyBase distributes, which Rhyker downloaded by browser (section 16.1). **[ran]**

This run builds no truth set and measures no accuracy. This report does not say which cutoff for short exons is right, and it does not choose between the two seed settings. **[read]** (the specification)

## 1. The control by exon length (step D)

These are the four tables of step D, whole, as the script wrote them: first `k11_w3`, by cutoff and by length, then the same for `k13_w5`. The docstring of `docs/dev/run-specs/005/control_by_exon_length.py` defines the columns. A junction is filed under the shorter of its two exons, and `right` means `exact` or `exact_after_shift`. **[read]**

#### `control/k11_w3.ref.by_cutoff.tsv`: the control on Release 6, by cutoff, `k11_w3`

| `kind` | `cutoff` | `set_aside` | `set_aside_not_right` | `set_aside_no_intron_at_gene` | `set_aside_any_no_intron_at_gene` | `counted` | `counted_not_right` | `counted_no_intron_at_gene` | `counted_any_no_intron_at_gene` |
|---|---|---|---|---|---|---|---|---|---|
| internal | 0 | 0 | 0 | 0 | 0 | 131837 | 574 | 130 | 142 |
| internal | 5 | 90 | 90 | 4 | 4 | 131747 | 484 | 126 | 138 |
| internal | 10 | 268 | 268 | 51 | 51 | 131569 | 306 | 79 | 91 |
| internal | 15 | 374 | 350 | 72 | 72 | 131463 | 224 | 58 | 70 |
| internal | 16 | 444 | 412 | 90 | 90 | 131393 | 162 | 40 | 52 |
| internal | 18 | 477 | 441 | 96 | 96 | 131360 | 133 | 34 | 46 |
| internal | 20 | 601 | 499 | 114 | 114 | 131236 | 75 | 16 | 28 |
| internal | 22 | 829 | 527 | 126 | 126 | 131008 | 47 | 4 | 16 |
| internal | 24 | 906 | 529 | 126 | 126 | 130931 | 45 | 4 | 16 |
| internal | 26 | 1052 | 529 | 126 | 126 | 130785 | 45 | 4 | 16 |
| internal | 28 | 1389 | 529 | 126 | 126 | 130448 | 45 | 4 | 16 |
| internal | 30 | 1471 | 529 | 126 | 126 | 130366 | 45 | 4 | 16 |
| internal | 40 | 3201 | 531 | 126 | 126 | 128636 | 43 | 4 | 16 |
| internal | 50 | 5426 | 532 | 126 | 126 | 126411 | 42 | 4 | 16 |
| terminal | 0 | 0 | 0 | 0 | 0 | 22906 | 77 | 9 | 10 |
| terminal | 5 | 3 | 3 | 3 | 3 | 22903 | 74 | 6 | 7 |
| terminal | 10 | 15 | 15 | 3 | 3 | 22891 | 62 | 6 | 7 |
| terminal | 15 | 37 | 29 | 3 | 3 | 22869 | 48 | 6 | 7 |
| terminal | 16 | 41 | 30 | 3 | 3 | 22865 | 47 | 6 | 7 |
| terminal | 18 | 55 | 31 | 3 | 3 | 22851 | 46 | 6 | 7 |
| terminal | 20 | 63 | 31 | 3 | 3 | 22843 | 46 | 6 | 7 |
| terminal | 22 | 153 | 31 | 3 | 3 | 22753 | 46 | 6 | 7 |
| terminal | 24 | 199 | 31 | 3 | 3 | 22707 | 46 | 6 | 7 |
| terminal | 26 | 233 | 31 | 3 | 3 | 22673 | 46 | 6 | 7 |
| terminal | 28 | 269 | 31 | 3 | 3 | 22637 | 46 | 6 | 7 |
| terminal | 30 | 339 | 31 | 3 | 3 | 22567 | 46 | 6 | 7 |
| terminal | 40 | 810 | 51 | 4 | 4 | 22096 | 26 | 5 | 6 |
| terminal | 50 | 1327 | 51 | 4 | 4 | 21579 | 26 | 5 | 6 |
| all | 0 | 0 | 0 | 0 | 0 | 154743 | 651 | 139 | 152 |
| all | 5 | 93 | 93 | 7 | 7 | 154650 | 558 | 132 | 145 |
| all | 10 | 283 | 283 | 54 | 54 | 154460 | 368 | 85 | 98 |
| all | 15 | 411 | 379 | 75 | 75 | 154332 | 272 | 64 | 77 |
| all | 16 | 485 | 442 | 93 | 93 | 154258 | 209 | 46 | 59 |
| all | 18 | 532 | 472 | 99 | 99 | 154211 | 179 | 40 | 53 |
| all | 20 | 664 | 530 | 117 | 117 | 154079 | 121 | 22 | 35 |
| all | 22 | 982 | 558 | 129 | 129 | 153761 | 93 | 10 | 23 |
| all | 24 | 1105 | 560 | 129 | 129 | 153638 | 91 | 10 | 23 |
| all | 26 | 1285 | 560 | 129 | 129 | 153458 | 91 | 10 | 23 |
| all | 28 | 1658 | 560 | 129 | 129 | 153085 | 91 | 10 | 23 |
| all | 30 | 1810 | 560 | 129 | 129 | 152933 | 91 | 10 | 23 |
| all | 40 | 4011 | 582 | 130 | 130 | 150732 | 69 | 9 | 22 |
| all | 50 | 6753 | 583 | 130 | 130 | 147990 | 68 | 9 | 22 |

#### `control/k11_w3.ref.by_length.tsv`: the control on Release 6, by the length of the shorter exon, `k11_w3`

| `kind` | `shorter_exon` | `junctions` | `right` | `exact` | `exact_after_shift` | `uninformative` | `intron_elsewhere_in_gene` | `no_intron_at_gene` | `other_gap_at_gene` | `no_row_at_gene` | `any_no_intron_at_gene` | `right_and_any_no_intron_at_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| internal | 1-4 | 90 | 0 | 0 | 0 | 0 | 0 | 4 | 4 | 82 | 4 | 0 |
| internal | 5-9 | 178 | 0 | 0 | 0 | 0 | 8 | 47 | 39 | 84 | 47 | 0 |
| internal | 10-14 | 106 | 24 | 24 | 0 | 0 | 1 | 21 | 20 | 40 | 21 | 0 |
| internal | 15-19 | 227 | 78 | 78 | 0 | 0 | 3 | 42 | 39 | 65 | 42 | 0 |
| internal | 20-24 | 424 | 394 | 394 | 0 | 0 | 1 | 12 | 11 | 6 | 12 | 0 |
| internal | 25-29 | 446 | 446 | 446 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| internal | 30-39 | 1730 | 1728 | 1728 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 0 |
| internal | 40-49 | 2225 | 2224 | 2224 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| internal | 50-99 | 23204 | 23194 | 23174 | 20 | 0 | 6 | 0 | 4 | 0 | 0 | 0 |
| internal | 100+ | 103207 | 103175 | 103134 | 41 | 0 | 6 | 4 | 19 | 3 | 16 | 12 |
| terminal | 1-4 | 3 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 3 | 0 |
| terminal | 5-9 | 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 | 0 | 0 |
| terminal | 10-14 | 22 | 8 | 8 | 0 | 0 | 0 | 0 | 0 | 14 | 0 | 0 |
| terminal | 15-19 | 26 | 24 | 24 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 |
| terminal | 20-24 | 158 | 158 | 158 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| terminal | 25-29 | 118 | 118 | 117 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| terminal | 30-39 | 471 | 451 | 451 | 0 | 0 | 0 | 1 | 3 | 16 | 1 | 0 |
| terminal | 40-49 | 517 | 517 | 517 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| terminal | 50-99 | 3633 | 3628 | 3620 | 8 | 0 | 0 | 0 | 5 | 0 | 0 | 0 |
| terminal | 100+ | 17946 | 17925 | 17900 | 25 | 0 | 4 | 5 | 9 | 3 | 6 | 1 |
| all | 1-4 | 93 | 0 | 0 | 0 | 0 | 0 | 7 | 4 | 82 | 7 | 0 |
| all | 5-9 | 190 | 0 | 0 | 0 | 0 | 8 | 47 | 39 | 96 | 47 | 0 |
| all | 10-14 | 128 | 32 | 32 | 0 | 0 | 1 | 21 | 20 | 54 | 21 | 0 |
| all | 15-19 | 253 | 102 | 102 | 0 | 0 | 3 | 42 | 39 | 67 | 42 | 0 |
| all | 20-24 | 582 | 552 | 552 | 0 | 0 | 1 | 12 | 11 | 6 | 12 | 0 |
| all | 25-29 | 564 | 564 | 563 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| all | 30-39 | 2201 | 2179 | 2179 | 0 | 0 | 2 | 1 | 3 | 16 | 1 | 0 |
| all | 40-49 | 2742 | 2741 | 2741 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| all | 50-99 | 26837 | 26822 | 26794 | 28 | 0 | 6 | 0 | 9 | 0 | 0 | 0 |
| all | 100+ | 121153 | 121100 | 121034 | 66 | 0 | 10 | 9 | 28 | 6 | 22 | 13 |

#### `control/k13_w5.ref.by_cutoff.tsv`: the control on Release 6, by cutoff, `k13_w5`

| `kind` | `cutoff` | `set_aside` | `set_aside_not_right` | `set_aside_no_intron_at_gene` | `set_aside_any_no_intron_at_gene` | `counted` | `counted_not_right` | `counted_no_intron_at_gene` | `counted_any_no_intron_at_gene` |
|---|---|---|---|---|---|---|---|---|---|
| internal | 0 | 0 | 0 | 0 | 0 | 131837 | 579 | 129 | 134 |
| internal | 5 | 90 | 90 | 4 | 4 | 131747 | 489 | 125 | 130 |
| internal | 10 | 268 | 268 | 51 | 51 | 131569 | 311 | 78 | 83 |
| internal | 15 | 374 | 364 | 72 | 72 | 131463 | 215 | 57 | 62 |
| internal | 16 | 444 | 426 | 90 | 90 | 131393 | 153 | 39 | 44 |
| internal | 18 | 477 | 455 | 96 | 96 | 131360 | 124 | 33 | 38 |
| internal | 20 | 601 | 513 | 114 | 114 | 131236 | 66 | 15 | 20 |
| internal | 22 | 829 | 541 | 126 | 126 | 131008 | 38 | 3 | 8 |
| internal | 24 | 906 | 543 | 126 | 126 | 130931 | 36 | 3 | 8 |
| internal | 26 | 1052 | 543 | 126 | 126 | 130785 | 36 | 3 | 8 |
| internal | 28 | 1389 | 543 | 126 | 126 | 130448 | 36 | 3 | 8 |
| internal | 30 | 1471 | 543 | 126 | 126 | 130366 | 36 | 3 | 8 |
| internal | 40 | 3201 | 545 | 126 | 126 | 128636 | 34 | 3 | 8 |
| internal | 50 | 5426 | 546 | 126 | 126 | 126411 | 33 | 3 | 8 |
| terminal | 0 | 0 | 0 | 0 | 0 | 22906 | 78 | 9 | 10 |
| terminal | 5 | 3 | 3 | 3 | 3 | 22903 | 75 | 6 | 7 |
| terminal | 10 | 15 | 15 | 3 | 3 | 22891 | 63 | 6 | 7 |
| terminal | 15 | 37 | 33 | 3 | 3 | 22869 | 45 | 6 | 7 |
| terminal | 16 | 41 | 34 | 3 | 3 | 22865 | 44 | 6 | 7 |
| terminal | 18 | 55 | 35 | 3 | 3 | 22851 | 43 | 6 | 7 |
| terminal | 20 | 63 | 35 | 3 | 3 | 22843 | 43 | 6 | 7 |
| terminal | 22 | 153 | 35 | 3 | 3 | 22753 | 43 | 6 | 7 |
| terminal | 24 | 199 | 35 | 3 | 3 | 22707 | 43 | 6 | 7 |
| terminal | 26 | 233 | 35 | 3 | 3 | 22673 | 43 | 6 | 7 |
| terminal | 28 | 269 | 35 | 3 | 3 | 22637 | 43 | 6 | 7 |
| terminal | 30 | 339 | 35 | 3 | 3 | 22567 | 43 | 6 | 7 |
| terminal | 40 | 810 | 55 | 4 | 4 | 22096 | 23 | 5 | 6 |
| terminal | 50 | 1327 | 55 | 4 | 4 | 21579 | 23 | 5 | 6 |
| all | 0 | 0 | 0 | 0 | 0 | 154743 | 657 | 138 | 144 |
| all | 5 | 93 | 93 | 7 | 7 | 154650 | 564 | 131 | 137 |
| all | 10 | 283 | 283 | 54 | 54 | 154460 | 374 | 84 | 90 |
| all | 15 | 411 | 397 | 75 | 75 | 154332 | 260 | 63 | 69 |
| all | 16 | 485 | 460 | 93 | 93 | 154258 | 197 | 45 | 51 |
| all | 18 | 532 | 490 | 99 | 99 | 154211 | 167 | 39 | 45 |
| all | 20 | 664 | 548 | 117 | 117 | 154079 | 109 | 21 | 27 |
| all | 22 | 982 | 576 | 129 | 129 | 153761 | 81 | 9 | 15 |
| all | 24 | 1105 | 578 | 129 | 129 | 153638 | 79 | 9 | 15 |
| all | 26 | 1285 | 578 | 129 | 129 | 153458 | 79 | 9 | 15 |
| all | 28 | 1658 | 578 | 129 | 129 | 153085 | 79 | 9 | 15 |
| all | 30 | 1810 | 578 | 129 | 129 | 152933 | 79 | 9 | 15 |
| all | 40 | 4011 | 600 | 130 | 130 | 150732 | 57 | 8 | 14 |
| all | 50 | 6753 | 601 | 130 | 130 | 147990 | 56 | 8 | 14 |

#### `control/k13_w5.ref.by_length.tsv`: the control on Release 6, by the length of the shorter exon, `k13_w5`

| `kind` | `shorter_exon` | `junctions` | `right` | `exact` | `exact_after_shift` | `uninformative` | `intron_elsewhere_in_gene` | `no_intron_at_gene` | `other_gap_at_gene` | `no_row_at_gene` | `any_no_intron_at_gene` | `right_and_any_no_intron_at_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| internal | 1-4 | 90 | 0 | 0 | 0 | 0 | 0 | 4 | 4 | 82 | 4 | 0 |
| internal | 5-9 | 178 | 0 | 0 | 0 | 0 | 8 | 47 | 39 | 84 | 47 | 0 |
| internal | 10-14 | 106 | 10 | 10 | 0 | 0 | 1 | 21 | 20 | 54 | 21 | 0 |
| internal | 15-19 | 227 | 78 | 78 | 0 | 0 | 3 | 42 | 39 | 65 | 42 | 0 |
| internal | 20-24 | 424 | 394 | 394 | 0 | 0 | 1 | 12 | 11 | 6 | 12 | 0 |
| internal | 25-29 | 446 | 446 | 446 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| internal | 30-39 | 1730 | 1728 | 1728 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 0 |
| internal | 40-49 | 2225 | 2224 | 2224 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| internal | 50-99 | 23204 | 23194 | 23190 | 4 | 0 | 6 | 0 | 4 | 0 | 0 | 0 |
| internal | 100+ | 103207 | 103184 | 103153 | 31 | 0 | 5 | 3 | 11 | 4 | 8 | 5 |
| terminal | 1-4 | 3 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 3 | 0 |
| terminal | 5-9 | 12 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 12 | 0 | 0 |
| terminal | 10-14 | 22 | 4 | 4 | 0 | 0 | 0 | 0 | 0 | 18 | 0 | 0 |
| terminal | 15-19 | 26 | 24 | 24 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 |
| terminal | 20-24 | 158 | 158 | 158 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| terminal | 25-29 | 118 | 118 | 117 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| terminal | 30-39 | 471 | 451 | 451 | 0 | 0 | 0 | 1 | 3 | 16 | 1 | 0 |
| terminal | 40-49 | 517 | 517 | 517 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| terminal | 50-99 | 3633 | 3629 | 3621 | 8 | 0 | 0 | 0 | 4 | 0 | 0 | 0 |
| terminal | 100+ | 17946 | 17927 | 17905 | 22 | 0 | 5 | 5 | 8 | 1 | 6 | 1 |
| all | 1-4 | 93 | 0 | 0 | 0 | 0 | 0 | 7 | 4 | 82 | 7 | 0 |
| all | 5-9 | 190 | 0 | 0 | 0 | 0 | 8 | 47 | 39 | 96 | 47 | 0 |
| all | 10-14 | 128 | 14 | 14 | 0 | 0 | 1 | 21 | 20 | 72 | 21 | 0 |
| all | 15-19 | 253 | 102 | 102 | 0 | 0 | 3 | 42 | 39 | 67 | 42 | 0 |
| all | 20-24 | 582 | 552 | 552 | 0 | 0 | 1 | 12 | 11 | 6 | 12 | 0 |
| all | 25-29 | 564 | 564 | 563 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| all | 30-39 | 2201 | 2179 | 2179 | 0 | 0 | 2 | 1 | 3 | 16 | 1 | 0 |
| all | 40-49 | 2742 | 2741 | 2741 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| all | 50-99 | 26837 | 26823 | 26811 | 12 | 0 | 6 | 0 | 8 | 0 | 0 | 0 |
| all | 100+ | 121153 | 121111 | 121058 | 53 | 0 | 10 | 8 | 19 | 5 | 14 | 6 |


What the tables show, for `k11_w3` and all kinds together, with `k13_w5` in brackets where it differs. Of 154,743 junctions, 651 (657) are not right. Under 15 bases, 379 (397) of 411 junctions are not right, and all that are right have a shorter exon of 10 to 14 bases. From 15 to 19 bases, 151 of 253 are not right, and they are not spread evenly over the kinds: 149 of 227 internal ones and 2 of 26 terminal ones. From 20 to 24 bases, 30 of 582 are not right, all of them internal: a cutoff of 22 sets aside 318 junctions more than a cutoff of 20, 28 of them not right, and a cutoff of 24 sets aside 123 more than that, 2 of them not right. From 25 to 29 bases, none of 564 is not right, so the cutoffs of 24, 26, 28, and 30 leave the same 91 (79) junctions that count and are not right. From 30 to 39 bases, 22 of 2,201 are not right, 20 of them terminal, and 16 of those are tRNA genes without any row (section 11). From 40 bases on, 69 (57) of 150,732 are not right. The second count behaves the same way: at a cutoff of 20, 117 junctions with any row without the intron at their gene are set aside and 35 (27) still count, and at 22 it is 129 and 23 (15). The tables describe one annotation on one assembly with one aligner, and I draw no conclusion about the cutoff from them. **[ran]** for the numbers, which are all read off the four tables above

## 2. Short answers to the six questions

Each answer carries the label of the section that establishes it. **[read]**

1. **The control by exon length.** For `k11_w3`, 530 of the 664 junctions with a shorter exon under 20 bases are not right, and 121 of the other 154,079. For `k13_w5` it is 548 and 109. Between 20 and 24 bases 30 of 582 are not right, between 25 and 29 none of 564, and between 30 and 39, 22 of 2,201. The number of junctions that are `exact` and have another row without the intron at their gene is 13 for `k11_w3` and 6 for `k13_w5`, the same as `also_without_intron_at_gene` of the summary files. **[ran]** (sections 1 and 11)
2. **What the rule changes.** The rule sets aside 664 junctions in every table, and 364 to 393 rows. The places are the same places as in run 004 in all eight tables, with the same identifiers and the same values in every column that both tables have, and 62 to 64 places per table are set aside. No place that counts names a member that is set aside. The states and reasons of all places of `k11_w3` are those of run 004, place by place, in all twelve comparisons. Of the places of `a4` that are not set aside, `ref` holds 244 `occupied`, 8 `empty`, 31 `with_introns`, 31 `unresolved`, and 1,302 `unknown` with `k11_w3` (of 1,616), and 166, 7, 32, 20, and 1,282 with `k13_w5` (of 1,507). The two new reasons and `introns_in_other_and_size_fits_another_transcript` do not occur in any of the 24 comparisons. **[ran]** (sections 10 and 12). The specification expected the number of places to differ from run 004. It does not (section 18). **[ran]**
3. **Which kinds of place can be judged.** All four assembly files are soft-masked, with 22% to 30% of their bases in lowercase. Of the 1,616 places of `a4` that are not set aside (`k11_w3`), 1,226 belong to a gene with more than 20 places, and 1,212 of those are `unknown` in `ref`. Of the 203 places of a gene with one place, 21 are `unknown`. Of 1,037 places with half or more of their flanks in lowercase, 1,031 are `unknown`, and of 115 with under a tenth, 22 are. The places that are not set aside, `protein_coding`, and of a gene with at most 5 places number 327: 225 `occupied`, 0 `empty`, 29 `with_introns`, 27 `unresolved`, and 46 `unknown` in `ref`. With `k13_w5` they number 246: 161, 0, 30, 15, and 40. **[ran]** (section 13)
4. **Why flanks fail in their own assembly.** Of the 3,348 flanks of `k11_w3.a4`, 1,056 are `placed_once`, 1,860 lie in full at several places (926 of them at more than 100), 115 have a second copy of part of the flank, and 317 got no alignment at all. The four outcomes in which the alignment at the flank's own place fails do not occur in any of the eight tables. Of the 317 flanks without an alignment, 302 belong to places of the two 28S rRNA pseudogenes. **[ran]** (section 14)
5. **Places whose sequence is in the other assembly without a junction row.** Step H did not stop: no record gives a row between the flanks, in any of the eight comparisons. For the 25 places of `a4` in `ref` that are not set aside (`k11_w3`), with 49 junctions, the alignment to the whole assembly has no aligned base between the flanks for 23 junctions, holds the junction outside the flanks for 14, covers one side only for 6, has too few aligned bases in a flank for 3, a flank identity under the threshold for 2, and lies beside the place for 1. The close-up alignment shows the junction without its intron where the place would lie for 14 of the 49 junctions, in 5 of the 25 places, and none with its intron. Junction by junction, those 14 are 3 of the 3 `flank_not_aligned`, 8 of the 14 `junction_aligned_outside_the_flanks`, and 3 of the 23 `no_alignment_between_the_flanks`. For the table of `k13_w5`, the close-up with `-k 13 -w 5` shows 5 of 48 junctions without the intron there, and the second pass with `-k 11 -w 3` shows 29. **[ran]** (section 15)
6. **The introns that A4 lacks.** The list of run 004 is read as expected: 31 places, none with a note, 32 distinct introns, 46 links, 44 of them `annotated` and 2 `shifted`, which are the lines of `CG2637` and `CG1358`. The list of this run for `k11_w3` holds the same 31 places, and that of `k13_w5` holds them and one more. Two libraries were used. Against Dfam's curated *Drosophila* records, the library of the main job, 16 of the 32 introns have `yes` in `covered_90_by_one_target`. Against the set that FlyBase distributes, 31 have. 20 have `yes` against one other intron of the list. `spanned_90_by_one_target` gives the same numbers in all three cases. Every one of the 32 introns has `yes` against one record of at least one of the two libraries. The check of the aligner printed what the specification expects. **[ran]** (sections 16 and 16.1) Why the two libraries differ: Dfam holds the internal part and the terminal repeat of an LTR retrotransposon as two records, and the FlyBase set holds such an element as one. All 16 introns with `no` against Dfam have an LTR element as their best record there, and all 16 have `yes` against the FlyBase set, with 98.7% to 100% of their bases opposite one record. The one intron with `no` against the FlyBase set has `yes` against Dfam. **[ran]** (section 16.1)

## 3. The checks that can end a job script

| Step | What the specification expects | What was printed | Where |
|---|---|---|---|
| 0 | 412 passed and 3 xfailed, none skipped | `412 passed, 3 xfailed in 231.11s (0:03:51)` | `provenance/run-logs/step0.pytest.txt` |
| 0 | `same` for six tables | `same` six times | `step0/table_comparison.txt` |
| A | `same` for thirteen files | `same` thirteen times | `stepA/inputs.check.txt` |
| B | `OK` for the GTF, both `same` lines, a header that ends with the two exon lengths | all four | section 9 |
| B | 35,357 transcripts, 29,234 with more than one exon, 154,743 junctions, 60,237 distinct introns | the same four numbers | `provenance/ann/fly.summary.json` |
| C | `same rows as run 004` eight times, `unknown` 0, 664 junctions set aside in all eight | all of it | section 10 |
| D | `any_no_intron_at_gene_by_outcome` for `exact` equals `also_without_intron_at_gene` | 13 and 13, 6 and 6 | section 11 |
| G | no error of `flank_diagnosis.py` | none | `provenance/slurm/rd005_main-41648399.err` |
| H | no `row_between_the_flanks` | 0 in all eight `original.json` files | section 15 |
| I | 31 places of run 004, none with a note | `"places": 31`, `"places_by_note": {".": 31}` | section 16 |
| I | the aligner check: 0.8000, 1.0000, `no`, `yes` | the same | section 16 |

Exit code of the jobs of step 0 and of steps A to I: 0. One later job of mine, for the FlyBase library, ended with an error in a helper script that I wrote, before any alignment, and ran through after I corrected the helper (section 6.1). **[ran]** (`sacct`, section 6)

## 4. Code revision, tools, and environment

The clone is new, under `/scratch/rranallo-benavidez/retrodetector-work/run005/RetroDetector`, made with `git clone https://github.com/tbenavi1/RetroDetector` and `git checkout --detach 1c9721320b5155e1c7ab549049867d6f1c78c6d5`. `git status --porcelain` printed nothing after step 0 and after step I (`provenance/run-logs/step0.checkout-status.txt` and `provenance/run-logs/main.checkout-status.txt`, both empty), so no tracked file was changed. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit: 1c9721320b5155e1c7ab549049867d6f1c78c6d5
tracked changes: []
python: Python 3.12.16
pip: pip 26.3 from /scratch/rranallo-benavidez/retrodetector-work/run005/env/lib/python3.12/site-packages/pip (python 3.12)
retrodetector: retrodetector 0.2.0.dev0
mappy: 2.31
minimap2: 2.31-r1302
samtools: samtools 1.16.1 Using htslib 1.21 
bwa: Version: 0.7.17-r1188
pytest: pytest 9.2.0
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


The environment is new for this run, under `/scratch/rranallo-benavidez/retrodetector-work/run005/env` (Python, the package with `pip install -e ".[dev]"`, `mappy==2.31`, and minimap2 2.31 from bioconda) and `/scratch/rranallo-benavidez/retrodetector-work/run005/tools` (samtools 1.16.1 and bwa 0.7.17). The full package lists are in `provenance/environment/`. **[ran]**

## 5. Inputs and their checksums

Thirteen files of run 004 that step A checks, the two annotation files of run 004 that step B compares with, and the GTF of run 002, as the checksum job read them after the run (`provenance/run-logs/inputs.sha256.tsv`): **[ran]**

| Input | Bytes | SHA-256 |
|---|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa` | 145,657,746 | `4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.ref.bam` | 13,786,528 | `7d4f852ca201b51a97e677b11f6d46bb97a9c94a8b03dbfda57c6a5dfedcb3a6` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.ref.bam` | 6,765,444 | `d6a1def9a2606411937decb1df7d44d4f82847b663b179e8838bd72cd532cf20` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/iso1.fa` | 170,685,809 | `082d0fd6b2b8304c38a1e9d13b0edde2b637a4c97c2baf78d1da95252fc0e8c1` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.iso1.bam` | 16,771,278 | `501c69bdbf91016a8f06259502cd2ca8330c06a6bbc95856f48aac5784a6bf07` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.iso1.bam` | 9,822,278 | `426ec502ff650cdae6273c54122b5d66f611972b7e160ef514855367a5d73af3` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/a4.fa` | 172,393,178 | `e2eda9c91c02b765190d066ba24fd68e761003df2991324cff6e936f97c27a38` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.a4.bam` | 17,797,298 | `eb06c42c2297ed8d03a882a421ff66d528ffc8f4cde41c2172dd65d68f622298` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.a4.bam` | 10,806,383 | `9db96c913398a3b20381d068b7cb0684fc2ec367d68f2c2ad5a2175b6c362c75` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/a4old.fa` | 145,940,863 | `34e801a5d6e7eb8f111f38d755350f832fed56fbe4d0275d3615e53c564d417a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.a4old.bam` | 14,621,394 | `2682144fcc9b1d28c62c992240675d0c942b626d2922da100a6790f87cbf1601` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.a4old.bam` | 9,736,109 | `f6149017defba02bb4b21defe4e8d056f78ac62c4fb603615761ec81b9e3c69c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/rows/k11_w3.ref.junctions.tsv` | 33,486,864 | `32b2b16842e3b7b5bef5dc369363d11b4268d148797b3ffcbf66ad3edf1a729e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/ann/fly/fly.multiexon.fa` | 90,610,944 | `a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/ann/fly/fly.junctions.tsv` | 10,500,253 | `0a5100c8c0de966d2235444974fe0d15745cdd3ab29b7e8f0056b55afbb14da0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run002/work/inputs/ncbi_fly/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` | 7,472,346 | `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` |


The thirteen checksums of step A are those of `docs/dev/run-reports/004/left-on-cluster.tsv`, whose paths are written as `$R4/...`, so the comparison of the specification worked as written. The checksum of the GTF is the one the specification gives. Nothing under the directories of run 004 and run 002 was written, moved, or deleted. **[ran]**

Two tables of run 004 are read from the checkout: `docs/dev/run-reports/004/alleles/a4.at_ref.alleles.tsv` and `docs/dev/run-reports/004/places/k11_w3.a4.places.tsv`. **[ran]**

The library of transposable elements of the main job, as `introns/library.txt` records it: **[ran]**

```
Library of transposable-element sequences for step I of run 005

Source: Dfam, the curated families (DF records), file Dfam-curated_only-1.embl.gz
Release: Dfam_4.0, dated 2026-05-22 in the header of the file
Address: https://www.dfam.org/releases/current/families/Dfam-curated_only-1.embl.gz
    ("current" and "Dfam_4.0" carry the same date in the listing of https://www.dfam.org/releases/)
Date of download: 2026-12-09T16:57:22-07:00
Downloaded file: 30,902,108 bytes, 30,646 records
    MD5 bdb4c9d69c9f287c32c1a219d75c5c12, the same as in Dfam-curated_only-1.embl.gz.md5 of the same directory
    SHA-256 d368710320429ffcb8196ac0880fd428763221e278984e4fd1832ae129589a54
License of the file, from its header: CC0 1.0

The library used (TE): introns/library.dfam_drosophila.fa
    Made by hpc/scripts/dfam_drosophila.py from the downloaded file: every record that names the genus
    Drosophila in its OS lines (the taxon of the family) or its OC lines (the lineage above it).
    Sequences: 387
    Bases: 1,152,773 (longest record 15,681)
    SHA-256 7998fca73e83234a195bb32735efe05309b08e7d14d8097e4cf25242c1036bd5
    Taxa of the 387 records: melanogaster subgroup 367, Drosophila melanogaster 7, Drosophila 7,
    Drosophila yakuba 3, Drosophila ananassae 1, two records with several species that include
    Drosophila melanogaster 2.
    introns/library.records.tsv lists each record: name, accession, version, length, taxa, keywords, description.

What a reader of the tables of step I needs to know about this library:
    - Dfam holds an LTR retrotransposon as two records, the internal part (NAME_I) and the long terminal
      repeat (NAME_LTR). Examples: Copia_I 4,593 bases and Copia_LTR 276; DM412_I 6,541 and DM412B_LTR 481.
      A whole copy of such an element in the genome is therefore not covered by one record.
    - The Drosophila records include satellites, an rRNA gene, and records of unknown kind. None was left out.
    - 7 curated records of Dfam are assigned to a clade above the genus (Metazoa 5, Protostomia 2) and are
      not in the library.

Why not FlyBase, which the specification names first: on 2026-12-09 the FlyBase download server did not
serve scripted requests from the cluster. https://s3ftp.flybase.org/releases/current/precomputed_files/transposons/
answered HTTP 202 with an empty body (a challenge for browsers), ftp://ftp.flybase.net timed out,
http://ftp.flybase.net answered 403, and https://ftp.flybase.net failed in the TLS handshake. I did not try to get
around the challenge.

Added after the main job, 2026-12-09 evening: Rhyker downloaded the FlyBase set with a browser, and the
two library commands of step I were run again with it. See introns/flybase/library.txt. The tables made
with the Dfam library above are unchanged.
```


The second library, as `introns/flybase/library.txt` records it: **[ran]**

```
Second library of transposable-element sequences for step I of run 005: the set that FlyBase distributes

Source: FlyBase, the canonical set of transposon sequences, file transposon_sequence_set.fa.gz
How it came here: the FlyBase download server does not serve scripted requests from the cluster
    (introns/library.txt). Rhyker downloaded the file with a browser on 2026-12-09 and put it on scratch
    at 19:41 local time. I moved it, unchanged, to introns/flybase-source/. I did not see the address
    or the name of the FlyBase release it was taken from, so neither is recorded here.
Downloaded file: 244,407 bytes
    SHA-256 eaef0f2f782108a78395c5eff12381d0b11373c60a9b8a294cad6e2f5e56c6fd
    MD5 c448fcf0cb5f43d10c7b6b63e4627aeb
    The gzip header names transposon_sequence_set.fa, last modified 2026-08-31.

The library used (TE): introns/library.flybase.fa, the downloaded file uncompressed and nothing else
    Sequences: 180
    Bases: 798,364 (longest record 13,424, shortest 227)
    SHA-256 8dff7f6c25b357d64184f232eff7e533058492ca7b118a06dac7d54bce13a922
    Letters: A, C, G, T, N, and eight other IUPAC codes.

Which version it is: the file is byte for byte current/transposon_sequence_set.fa of
    https://github.com/bergmanlab/drosophila-transposons at commit
    9b28cdbe9d2b3ef895df37f8495b33104677e516 (2022-07-11), fetched on 2026-12-09 into
    introns/bergman-source/. The readme of that repository calls it version 10.2 of 8 August 2021,
    under CC0 1.0. That readme also says FlyBase stopped at version 9.42 of 2009. The file
    downloaded from FlyBase on 2026-12-09 is version 10.2, so that sentence looks out of date.
    The repository's D_mel_transposon_sequence_set.fa holds 127 of the 180 sequences, the same
    sequences under family names.

What a reader of the tables needs to know about this library:
    - Each record is named by its FlyBase identifier (FBte...). introns/flybase/library.records.tsv
      gives the name, type, subtype, and source of each record from the GFF file of the repository,
      and the header of the same sequence in the D. melanogaster file. 8 records have no line in the
      GFF file.
    - An LTR retrotransposon is one record, with its terminal repeats joined to the internal part.
      That is the difference to the Dfam library that matters for step I.
    - 53 of the 180 records are of 22 other Drosophila species. None was left out.

Run: job 41653727 (hpc/scripts/stepI_flybase.sbatch), the two library commands of step I for the three
    lists, with the introns that the main job wrote. Output: introns/flybase/NAME.a4.at_ref.elements.paf
    and .tsv. A first submission, 41653720, ended in my helper flybase_records.py, which had assumed
    that every record has a line in the GFF file. No alignment had been run by then.
```


## 6. Commands, Slurm jobs, and deviations

### 6.1 Jobs

| Job | Id | Cores | Memory asked | Start (2026-12-09, local time) | Elapsed | State, exit code | Maximum resident set size | Script |
|---|---|---:|---|---|---|---|---:|---|
| `rd005_setup` | 41647575 | 4 | 16G | 16:40:05 | 00:18:10 | COMPLETED, 0:0 | not recorded here | `provenance/scripts/setup.sbatch` |
| `rd005_step0` | 41647576 | 4 | 16G | 16:58:38 | 00:26:50 | COMPLETED, 0:0 | 873,356 kB | `provenance/scripts/step0.sbatch` |
| `rd005_main` | 41648399 | 16 | 64G | 17:28:18 | 00:13:17 | COMPLETED, 0:0 | 3,709,840 kB | `provenance/scripts/main.sbatch` |
| `rd005_sha` | 41650039 | 4 | 8G | 17:46:29 | 00:00:07 | COMPLETED, 0:0 | not recorded here | `provenance/scripts/checksums.sbatch` |
| `rd005_stepI_fb` | 41653720 | 4 | 8G | 19:45:34 | 00:00:00 | FAILED, 1:0 | not recorded here | `provenance/scripts/stepI_flybase.sbatch` |
| `rd005_stepI_fb` | 41653727 | 4 | 8G | 19:46:02 | 00:00:02 | COMPLETED, 0:0 | not recorded here | `provenance/scripts/stepI_flybase.sbatch` |
| `rd005_sha` | 41653764 | 4 | 8G | 19:47:21 | 00:00:08 | COMPLETED, 0:0 | not recorded here | `provenance/scripts/checksums.sbatch` |

The main job was submitted with `sbatch --parsable --dependency=afterok:41647576 --kill-on-invalid-dep=yes --export=ALL,TE=/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/library.dfam_drosophila.fa hpc/scripts/main.sbatch`, so it could start only after step 0 had ended with exit code 0. `THREADS` was 16 in the main job and 4 in step 0. The standard output and standard error of each job are in `provenance/slurm/`. **[ran]**

Job 41653720 is the first submission for the FlyBase library. It stopped in `flybase_records.py`, a helper of mine that writes the table of record names: the helper took for granted that every record of the set has a line in the GFF file of the repository, and 8 have none. Its message was `FBte0000400 has no line in the GFF file`. No alignment had been run. I changed the helper to write a dot for such records and submitted the same job again as 41653727. The second `rd005_sha` job wrote the table of files left on the cluster again, with the new files in it. **[ran]**

### 6.2 The commands

The commands are those of the specification, copied into two job scripts. `provenance/scripts/step0.sbatch` holds step 0. `provenance/scripts/main.sbatch` holds steps A to I, each as a shell function with the commands of its step, and a loop at the end that calls the functions in the order A to I. Both scripts start with the seven lines the specification asks for and then read `provenance/scripts/common.sh`, which sets `C`, `T`, `S4`, `S`, `B`, `R4`, `REP4`, `L`, `GTF`, `PATH`, and `THREADS`. Each function is called as a plain command under `set -euo pipefail`, so a command that fails, and each `exit 1` of the specification, ends the script and no later step runs. No `exit` line was taken out and no command was wrapped. **[ran]**

### 6.3 Deviations from the specification

1. **Two conda environments in place of one.** samtools 1.16.1 and minimap2 2.31 cannot be solved into one bioconda environment, as in run 004, so samtools and bwa are in a second one. Both are on the `PATH`. **[ran]**
2. **Step 0 is its own job, and steps A to I are one job.** The specification leaves the split open. **[ran]**
3. **Lines added to the job scripts that measure and change nothing:** a line that says which step starts and ends with its seconds (`provenance/run-logs/steps.seconds.41648399.txt`), the number of threads, `/usr/bin/time -v` around `retrodetector prepare-annotation` in step B, the seconds of the 16 flank alignments per setting in step E, the seconds of the six tables of step 0, `tee` behind the test run and behind the comparison of the six tables so that what they print is kept, and `git status --porcelain` at the end of each job. A variable `STEPS` names the steps to run and held all nine. **[ran]**
4. **The main job used Dfam's library, and FlyBase's set was added afterwards.** The specification names FlyBase first. Its download server did not serve scripted requests from the cluster on the day of the run, and I did not try to get around that (the records in section 5). So the main job ran with the second choice of the specification. Dfam distributes EMBL and not FASTA, so I wrote `provenance/scripts/dfam_drosophila.py`, which takes every curated record that names the genus *Drosophila* in its taxon or lineage and writes it as FASTA. That is my reading of "the *Drosophila* part of Dfam's curated library". The download and the conversion ran in the login shell with the system Python 3.9.25 and `python -I`, before the main job. After the report was written, Rhyker downloaded the FlyBase file with a browser. Job 41653727 then ran the two library commands of step I again for the three lists, with that file as `TE` and the introns that the main job had written, into `introns/flybase/`. No file of the main job was written over, and both sets of tables are in this report. **[ran]**
5. **`TE` was passed to the job with `--export`,** and is the absolute path of the library. **[ran]**
6. **A fourth job, `rd005_sha`,** computed the sizes, line counts, and checksums of the files that stay on the cluster and of the inputs, after the run. **[ran]**
7. **Tables that the specification does not ask for** are marked "not asked for" where they stand: the places against run 004 place by place (section 12), the flanks by lowercase share and gene group (section 14), each junction in the two passes of `k13_w5` (section 15), and the best element of each intron with the count over the library's records taken together (section 16). The comparison of the library files record by record and the tables that set the two libraries side by side (section 16.1) are not asked for either. They describe files of the run and change none. **[ran]**

8. **Two folders have another name here than in the run directory.** The `.gitignore` of the repository leaves out every folder named `logs`. So `logs/inputs.check.txt` of step A is `stepA/inputs.check.txt` in this directory, and the other logs of the run are under `provenance/run-logs/`. The files themselves are unchanged. **[ran]**

Nothing in the specification could not be run as written. **[ran]**

## 7. Step 0: the code gives the published results on the cluster

The last line of the test run (`provenance/run-logs/step0.pytest.txt`): `412 passed, 3 xfailed in 231.11s (0:03:51)`. No test was skipped. **[ran]**

The lines of the comparison (`step0/table_comparison.txt`): **[ran]**

```
truth_alignment_settings.junctions same
truth_alignment_settings.later_seeds same
truth_alignment_settings.held_out_seeds same
locus_matching.places same
locus_matching.held_out_seeds same
short_exons.by_length same
```


The six tables took 1,376 seconds together in a job with 4 cores. The specification says about twelve minutes on two cores. I did not look for the reason. mappy is 2.31. **[ran]**

## 8. Step A: the inputs of run 004 are the files it reported

`stepA/inputs.check.txt`: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.ref.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.ref.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/iso1.fa same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.iso1.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.iso1.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/a4.fa same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.a4.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.a4.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/a4old.fa same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.a4old.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.a4old.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/rows/k11_w3.ref.junctions.tsv same
```


## 9. Step B: the annotation, with the exon lengths

What the step printed to standard output: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run002/work/inputs/ncbi_fly/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz: OK
transcripts same
junction table same in its first nine columns
gene_id	transcript_id	junction_index	junction_position	contig	strand	intron_start	intron_end	intron_length	left_exon_length	right_exon_length
```

What `retrodetector prepare-annotation` printed to standard error: **[ran]**

```
Wrote 29234 multi-exon transcripts and 154743 junctions from 17561 genes to ann/fly. Single-exon transcripts (no junction signal): 6123.
Left out 9: exons are on both strands
Transcripts left out: 9 of 35366 (0.0%).
Distinct introns: 60237. With GT-AG, GC-AG, or AT-AC ends: 99.8%. Introns of 10 bp or shorter: 0.
```

`provenance/ann/fly.summary.json` has `"transcripts": 35357`, `"multi_exon_transcripts": 29234`, `"junctions": 154743`, and `"distinct_introns": 60237`, the four numbers the specification expects. **[ran]**

## 10. Step C: junction rows from the kept alignments, with the current script

What the check at the end of the step printed: **[ran]**

```
k11_w3 ref same rows as run 004
   set aside: 664 junctions, 384 rows, unknown: 0
   rows not set aside: {'intron_like': 161769, 'no_intron': 2430, 'other_gap': 1889}
k11_w3 iso1 same rows as run 004
   set aside: 664 junctions, 383 rows, unknown: 0
   rows not set aside: {'intron_like': 169391, 'no_intron': 4167, 'other_gap': 3226}
k11_w3 a4 same rows as run 004
   set aside: 664 junctions, 392 rows, unknown: 0
   rows not set aside: {'intron_like': 172464, 'no_intron': 4257, 'other_gap': 5536}
k11_w3 a4old same rows as run 004
   set aside: 664 junctions, 393 rows, unknown: 0
   rows not set aside: {'intron_like': 161908, 'no_intron': 3972, 'other_gap': 4127}
k13_w5 ref same rows as run 004
   set aside: 664 junctions, 366 rows, unknown: 0
   rows not set aside: {'intron_like': 160990, 'no_intron': 1900, 'other_gap': 1390}
k13_w5 iso1 same rows as run 004
   set aside: 664 junctions, 364 rows, unknown: 0
   rows not set aside: {'intron_like': 164658, 'no_intron': 3680, 'other_gap': 2340}
k13_w5 a4 same rows as run 004
   set aside: 664 junctions, 376 rows, unknown: 0
   rows not set aside: {'intron_like': 161552, 'no_intron': 3807, 'other_gap': 3890}
k13_w5 a4old same rows as run 004
   set aside: 664 junctions, 376 rows, unknown: 0
   rows not set aside: {'intron_like': 161520, 'no_intron': 3410, 'other_gap': 3704}
```

#### Rows per setting and assembly (`rows/SETTING.NAME.summary.json`)

| Setting | Assembly | Records | Alignments | Rows | `intron_like` | `no_intron` | `other_gap` | Junctions set aside | Set aside `unknown` | Rows set aside | Not set aside: `intron_like` | Not set aside: `no_intron` | Not set aside: `other_gap` | Junctions with a `no_intron` row | Of them not set aside | Records, alignments, rows, and rows by state as in run 004 |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `k11_w3` | `ref` | 122,155 | 122,139 | 166,472 | 161,915 | 2,558 | 1,999 | 664 | 0 | 384 | 161,769 | 2,430 | 1,889 | 1,268 | 1,148 | yes |
| `k11_w3` | `iso1` | 161,276 | 161,259 | 177,167 | 169,538 | 4,294 | 3,335 | 664 | 0 | 383 | 169,391 | 4,167 | 3,226 | 1,285 | 1,165 | yes |
| `k11_w3` | `a4` | 160,612 | 160,598 | 182,649 | 172,609 | 4,388 | 5,652 | 664 | 0 | 392 | 172,464 | 4,257 | 5,536 | 1,351 | 1,226 | yes |
| `k11_w3` | `a4old` | 122,207 | 122,177 | 170,400 | 162,052 | 4,104 | 4,244 | 664 | 0 | 393 | 161,908 | 3,972 | 4,127 | 1,339 | 1,213 | yes |
| `k13_w5` | `ref` | 73,958 | 73,942 | 164,646 | 161,118 | 2,028 | 1,500 | 664 | 0 | 366 | 160,990 | 1,900 | 1,390 | 879 | 759 | yes |
| `k13_w5` | `iso1` | 105,847 | 105,830 | 171,042 | 164,786 | 3,807 | 2,449 | 664 | 0 | 364 | 164,658 | 3,680 | 2,340 | 907 | 787 | yes |
| `k13_w5` | `a4` | 109,000 | 108,986 | 169,625 | 161,679 | 3,939 | 4,007 | 664 | 0 | 376 | 161,552 | 3,807 | 3,890 | 987 | 861 | yes |
| `k13_w5` | `a4old` | 97,331 | 97,301 | 169,010 | 161,647 | 3,542 | 3,821 | 664 | 0 | 376 | 161,520 | 3,410 | 3,704 | 974 | 848 | yes |

#### Rows that are set aside, by state

| Setting | Assembly | Rows set aside | `intron_like` | `no_intron` | `other_gap` |
|---|---|---:|---:|---:|---:|
| `k11_w3` | `ref` | 384 | 146 | 128 | 110 |
| `k11_w3` | `iso1` | 383 | 147 | 127 | 109 |
| `k11_w3` | `a4` | 392 | 145 | 131 | 116 |
| `k11_w3` | `a4old` | 393 | 144 | 132 | 117 |
| `k13_w5` | `ref` | 366 | 128 | 128 | 110 |
| `k13_w5` | `iso1` | 364 | 128 | 127 | 109 |
| `k13_w5` | `a4` | 376 | 127 | 132 | 117 |
| `k13_w5` | `a4old` | 376 | 127 | 132 | 117 |

The last three columns are `rows_by_state` minus `rows_by_state_not_set_aside`. **[ran]**

#### The control at the annotated genes, Release 6 (`summary/SETTING.ref.summary.json`), every junction, set aside or not

| Outcome | `k11_w3`: junctions | `k11_w3`: distinct introns | `k13_w5`: junctions | `k13_w5`: distinct introns |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 59,840 | 154,020 | 59,848 |
| `exact_after_shift` | 95 | 47 | 66 | 40 |
| `intron_elsewhere_in_gene` | 32 | 21 | 32 | 21 |
| `uninformative` | 0 | 0 | 0 | 0 |
| `no_intron_at_gene` | 139 | 66 | 138 | 65 |
| `other_gap_at_gene` | 153 | 85 | 143 | 78 |
| `no_row_at_gene` | 327 | 178 | 344 | 185 |
| `also_without_intron_at_gene` | 13 |  | 6 |  |
| rows at the gene, `intron_like` | 154,469 |  | 154,414 |  |
| rows at the gene, `no_intron` | 213 |  | 216 |  |
| rows at the gene, `other_gap` | 246 |  | 218 |  |

- `k11_w3`: `control_at_annotated_genes` is the same as in the archived `summary/k11_w3.ref.summary.json` of run 004, and `summary/k11_w3.ref.control.tsv` is the same file as the archived one. **[ran]**
- `k13_w5`: `control_at_annotated_genes` is the same as in the archived `summary/k13_w5.ref.summary.json` of run 004, and `summary/k13_w5.ref.control.tsv` is the same file as the archived one. **[ran]**

#### Candidates (`summary/SETTING.NAME.summary.json`), counted with every row as in run 004

| Setting | Assembly | Candidate rows | Junctions | Transcripts | Genes | Stretches | `candidates` as in the archived summary of run 004 |
|---|---|---:|---:|---:|---:|---:|---|
| `k11_w3` | `ref` | 2,345 | 1,129 | 626 | 254 | 885 | yes |
| `k11_w3` | `iso1` | 4,294 | 1,285 | 792 | 329 | 1,693 | yes |
| `k11_w3` | `a4` | 4,388 | 1,351 | 851 | 360 | 1,680 | yes |
| `k11_w3` | `a4old` | 4,104 | 1,339 | 840 | 353 | 1,369 | yes |
| `k13_w5` | `ref` | 1,812 | 748 | 428 | 180 | 727 | yes |
| `k13_w5` | `iso1` | 3,807 | 907 | 584 | 250 | 1,573 | yes |
| `k13_w5` | `a4` | 3,939 | 987 | 649 | 288 | 1,571 | yes |
| `k13_w5` | `a4old` | 3,542 | 974 | 640 | 282 | 1,251 | yes |


The control table and the candidates above come from `docs/dev/run-specs/004/junction_table_summary.py`, which is unchanged and knows nothing of the rule. They count every junction and every row, also those that are set aside. That is why they are the tables of run 004 again (its sections 1, 10.1, 10.3, and 15). **[read]** for what the script does, **[ran]** for the comparison with the archived files

## 11. Step D: the control by exon length, continued

The four tables are in section 1. **[ran]**

#### Outcomes, and junctions with any row without the intron at their own gene

| Outcome | `k11_w3`: junctions (`outcomes`) | `k11_w3`: `any_no_intron_at_gene_by_outcome` | `k13_w5`: junctions (`outcomes`) | `k13_w5`: `any_no_intron_at_gene_by_outcome` |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 13 | 154,020 | 6 |
| `exact_after_shift` | 95 | 0 | 66 | 0 |
| `uninformative` | 0 | 0 | 0 | 0 |
| `intron_elsewhere_in_gene` | 32 | 0 | 32 | 0 |
| `no_intron_at_gene` | 139 | 139 | 138 | 138 |
| `other_gap_at_gene` | 153 | 0 | 143 | 0 |
| `no_row_at_gene` | 327 | 0 | 344 | 0 |
| all junctions | 154,743 | 152 | 154,743 | 144 |

- `k11_w3`: `any_no_intron_at_gene_by_outcome` for `exact` in `control/k11_w3.ref.json` is 13, and `also_without_intron_at_gene` in `summary/k11_w3.ref.summary.json` is 13: the same number. `set_aside_in_the_rows` of the same file: {".": 154079, "short_adjacent_exon": 664}. **[ran]**
- `k13_w5`: `any_no_intron_at_gene_by_outcome` for `exact` in `control/k13_w5.ref.json` is 6, and `also_without_intron_at_gene` in `summary/k13_w5.ref.summary.json` is 6: the same number. `set_aside_in_the_rows` of the same file: {".": 154079, "short_adjacent_exon": 664}. **[ran]**

#### Junctions that are not right, by range of the shorter exon, `k11_w3`

Up to 10 per range, in the order of `summary/k11_w3.ref.control.tsv`. The shorter exon and its kind are worked out here from the two lengths in `rows/k11_w3.ref.per_junction.tsv` by the rule of the docstring of `control_by_exon_length.py`, and the number of junctions that this gives for each kind and range is the same as `junctions` minus `right` in `control/k11_w3.ref.by_length.tsv`. **[ran]**

##### Shorter exon of 15-19 bases: 151 junctions that are not right, 10 shown

| Gene | Transcript | Junction | Left exon | Right exon | Kind of the shorter exon | Intron length | Outcome | Rows found at the gene |
|---|---|---:|---:|---:|---|---:|---|---|
| `Dmel_CG4944` (`cib`) | `NM_001297923.1` | 1 | 161 | 15 | internal | 3221 | `intron_elsewhere_in_gene` | `intron_like:4106273-4109674:gap=3400:shift=0` |
| `Dmel_CG4944` (`cib`) | `NM_001297923.1` | 2 | 15 | 136 | internal | 179 | `no_intron_at_gene` | `no_intron:4109688-4109689:gap=0:shift=0` |
| `Dmel_CG14445` (`CG14445`) | `NM_001298005.1` | 2 | 260 | 18 | internal | 460 | `no_intron_at_gene` | `no_intron:6238260-6238261:gap=0:shift=0` |
| `Dmel_CG14445` (`CG14445`) | `NM_001298005.1` | 3 | 18 | 289 | internal | 207 | `other_gap_at_gene` | `other_gap:6238274-6238946:gap=671:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_176718.4` | 6 | 77 | 18 | internal | 510 | `no_intron_at_gene` | `no_intron:9112239-9112240:gap=0:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_176718.4` | 7 | 18 | 257 | internal | 875 | `other_gap_at_gene` | `other_gap:9112252-9113643:gap=1390:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_176717.4` | 7 | 77 | 18 | internal | 510 | `no_intron_at_gene` | `no_intron:9112239-9112240:gap=0:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_176717.4` | 8 | 18 | 257 | internal | 875 | `other_gap_at_gene` | `other_gap:9112252-9113643:gap=1390:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_001258661.2` | 7 | 77 | 18 | internal | 510 | `no_intron_at_gene` | `no_intron:9112239-9112240:gap=0:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_001258661.2` | 8 | 18 | 257 | internal | 875 | `other_gap_at_gene` | `other_gap:9112252-9113643:gap=1390:shift=0` |

All 151 by outcome: `no_row_at_gene` 67, `no_intron_at_gene` 42, `other_gap_at_gene` 39, `intron_elsewhere_in_gene` 3. By the biotype of the gene in the GTF: protein_coding 150, lncRNA 1. **[ran]**

##### Shorter exon of 20-24 bases: 30 junctions that are not right, 10 shown

| Gene | Transcript | Junction | Left exon | Right exon | Kind of the shorter exon | Intron length | Outcome | Rows found at the gene |
|---|---|---:|---:|---:|---|---:|---|---|
| `Dmel_CR32665` (`lncRNA:roX2`) | `NR_047796.2` | 1 | 60 | 22 | internal | 90 | `no_row_at_gene` | `.` |
| `Dmel_CR32665` (`lncRNA:roX2`) | `NR_047796.2` | 2 | 22 | 180 | internal | 112 | `no_row_at_gene` | `.` |
| `Dmel_CG11111` (`rdgB`) | `NM_001014741.3` | 1 | 117 | 20 | internal | 200 | `no_intron_at_gene` | `no_intron:13762868-13762869:gap=0:shift=0` |
| `Dmel_CG11111` (`rdgB`) | `NM_001014741.3` | 2 | 20 | 371 | internal | 4698 | `intron_elsewhere_in_gene` | `intron_like:13762883-13767787:gap=4903:shift=0` |
| `Dmel_CG18000` (`sw`) | `NM_057729.4` | 4 | 128 | 21 | internal | 1331 | `other_gap_at_gene` | `other_gap:20234775-20230621:gap=4153:shift=4` |
| `Dmel_CG18000` (`sw`) | `NM_057729.4` | 5 | 21 | 156 | internal | 2826 | `no_intron_at_gene` | `no_intron:20230597-20230596:gap=0:shift=0` |
| `Dmel_CG9171` (`CG9171`) | `NM_001169420.3` | 2 | 160 | 20 | internal | 11133 | `no_intron_at_gene` | `no_intron:5799118-5799116:gap=1:shift=0` |
| `Dmel_CG9171` (`CG9171`) | `NM_001169420.3` | 3 | 20 | 259 | internal | 16755 | `other_gap_at_gene` | `other_gap:5799095-5771209:gap=27885:shift=0` |
| `Dmel_CG9171` (`CG9171`) | `NM_135114.5` | 2 | 155 | 20 | internal | 11133 | `no_intron_at_gene` | `no_intron:5799118-5799116:gap=1:shift=0` |
| `Dmel_CG9171` (`CG9171`) | `NM_135114.5` | 3 | 20 | 259 | internal | 16755 | `other_gap_at_gene` | `other_gap:5799095-5771209:gap=27885:shift=0` |

All 30 by outcome: `no_intron_at_gene` 12, `other_gap_at_gene` 11, `no_row_at_gene` 6, `intron_elsewhere_in_gene` 1. By the biotype of the gene in the GTF: protein_coding 28, lncRNA 2. **[ran]**

##### Shorter exon of 25-29 bases: 0 junctions that are not right, 0 shown

None. **[ran]**

##### Shorter exon of 30-39 bases: 22 junctions that are not right, 10 shown

| Gene | Transcript | Junction | Left exon | Right exon | Kind of the shorter exon | Intron length | Outcome | Rows found at the gene |
|---|---|---:|---:|---:|---|---:|---|---|
| `Dmel_CG5014` (`Vap33`) | `NM_206625.2` | 5 | 72 | 39 | internal | 102 | `intron_elsewhere_in_gene` | `intron_like:3951901-3952003:gap=101:shift=-7` |
| `Dmel_CG42249` (`CG42249`) | `NM_132455.3` | 1 | 33 | 178 | terminal | 7132 | `other_gap_at_gene` | `other_gap:11103084-11103438:gap=353:shift=0` |
| `Dmel_CG42249` (`CG42249`) | `NM_132456.3` | 1 | 33 | 178 | terminal | 7132 | `other_gap_at_gene` | `other_gap:11103084-11103438:gap=353:shift=0` |
| `Dmel_CR46473` (`asRNA:CR46473`) | `NR_167854.1` | 1 | 5983 | 36 | terminal | 438 | `no_intron_at_gene` | `no_intron:14253254-14253253:gap=0:shift=0;no_intron:14252816-14252815:gap=0:shift=0;no_intron:14253002-14253001:gap=0:shift=0` |
| `Dmel_CR32520` (`tRNA:Tyr-GTA-1-1`) | `unassigned_transcript_25` | 1 | 37 | 36 | terminal | 22 | `no_row_at_gene` | `.` |
| `Dmel_CR32525` (`tRNA:Tyr-GTA-2-1`) | `unassigned_transcript_26` | 1 | 37 | 36 | terminal | 35 | `no_row_at_gene` | `.` |
| `Dmel_CR46037` (`lncRNA:flam`) | `NR_167806.1` | 1 | 6932 | 34 | terminal | 69471 | `other_gap_at_gene` | `other_gap:21640360-21640459:gap=98:shift=0;other_gap:21655456-21681003:gap=25546:shift=0;other_gap:21709722-21709832:gap=109:shift=0` |
| `Dmel_CR31986` (`tRNA:Tyr-GTA-1-2`) | `unassigned_transcript_36` | 1 | 37 | 36 | terminal | 48 | `no_row_at_gene` | `.` |
| `Dmel_CR31987` (`tRNA:Tyr-GTA-1-3`) | `unassigned_transcript_37` | 1 | 37 | 36 | terminal | 21 | `no_row_at_gene` | `.` |
| `Dmel_CR31905` (`tRNA:Tyr-GTA-1-9`) | `unassigned_transcript_44` | 1 | 37 | 36 | terminal | 113 | `no_row_at_gene` | `.` |

All 22 by outcome: `no_row_at_gene` 16, `other_gap_at_gene` 3, `intron_elsewhere_in_gene` 2, `no_intron_at_gene` 1. By the biotype of the gene in the GTF: tRNA 16, protein_coding 4, antisense_RNA 1, lncRNA 1. **[ran]**


In the ranges from 15 to 24 bases the junctions that are not right come in pairs on the two sides of one short exon: the row at one junction has no intron, and the row at the next has a gap that spans both introns and the exon. The first 10 of each range show it (`cib`, `CG14445`, `AP-1gamma`, `rdgB`, `sw`, `CG9171`). I did not count how many of the 151 and of the 30 are such pairs. **[inferred]** from the examples above

In the range from 30 to 39 bases, 16 of the 22 are junctions of tRNA genes whose transcripts have two exons of 36 and 37 bases, and they have no row at all. **[ran]** for the count. A transcript of 73 bases may be too short for the aligner to place. **[inferred]**, not tested

## 12. Step E: places and what the other assemblies hold, for both seed settings

The counts of run 004 that these tables are set against: its table "Places, `k11_w3`" in section 11.1 and "Places, `k13_w5`" in section 15 for E1, its table G1 in section 12 for E2, G2 for E3, G4 in section 12.2 for E4, and "Places of two seed settings against each other" in section 15 for E6. Where the archived files of run 004 hold the same numbers, the tables below take them from those files, and say so. **[read]**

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


What the tables of this section show. **[ran]** for each point, from the table named

1. The lines that the `places` commands printed are in table E1. The places are those of run 004, one for one. The specification expected another number of places, since rows that are set aside no longer make a place together with rows that count. In these eight tables no row that is set aside overlaps a place of rows that count: every place that names a member that is set aside is itself set aside (the last two columns of the second table E1). **[ran]**
2. With the places unchanged, the states of every place of `k11_w3` are unchanged too (the third table of E1). What the rule changes in the counts is which places count: for `a4` in `ref`, the 64 places that are set aside were 49 `occupied`, 4 `unresolved`, and 11 `unknown`, and none of them `empty` or `with_introns` (E2, all places minus those not set aside). **[ran]**
3. E4, `k11_w3`: 243 places of `a4` are `occupied` in both ISO1 assemblies, 8 `empty` in both, and 28 `with_introns` in both. Three are `with_introns` in `ref` and `occupied` in `iso1`, and five `unresolved` in `ref` and `occupied` in `iso1`. The 8 places that are `empty` in `ref` are all places of `lncRNA:CR46482`, so the table again has 0 places that are `empty` in `ref` outside the five groups of genes, as in run 004. With `k13_w5` there are 7, all of the same gene. **[ran]**
4. E5: none of the three reasons occurs. **[ran]**
5. E6: for each assembly, the comparison of every place gives the numbers of run 004. The comparison of the places that are not set aside has 62 to 64 places fewer on each side and as many fewer shared, and the places that only one setting finds are the same places in both comparisons. So every place that is set aside was a shared place, and taking those places out left no place that counts without its partner in the other setting. **[ran]**

## 13. Step F: each place, by what makes it easy or hard to judge

All four assembly files have lowercase bases, so none of the lowercase tables says `assembly_not_soft_masked`. The lowercase is whatever NCBI or the submitter masked, and the four shares differ (table F1). Nothing was masked in this run. **[ran]** for the shares, **[read]** for what lowercase is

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


What the tables of this section show, for the places of `a4` with `k11_w3`. **[ran]** for each point, from the table named

1. By `places_of_gene`: 1,226 of the 1,616 places that are not set aside belong to a gene with more than 20 places, and 1,212 of them are `unknown` in `ref`. Of the 203 places of a gene with one place, 135 are `occupied`, 30 `with_introns`, 17 `unresolved`, and 21 `unknown`. **[ran]**
2. By `gene_types`: 589 places are `protein_coding` and 295 of them are `unknown` in `ref`. 683 are `lncRNA` and 665 of them are `unknown`. All 340 places of `rRNA_pseudogene` are `unknown`. **[ran]**
3. By `nearest_shared_junction`: 909 places have another place with a shared junction within 10,000 bases, and 895 of them are `unknown`. Of the 315 with none on the contig, 59 are. **[ran]**
4. By lowercase in the flanks, over all 1,680 places: 1,031 of the 1,037 places with half or more are `unknown`, 248 of the 516 between a tenth and a half, and 22 of the 115 under a tenth. **[ran]**
5. The columns made from every member differ from those made from the members that count only through the places that are set aside: no place that is not set aside has another `gene_types` than `gene_types_all_members`, in any of the eight tables. `places_of_gene` differs from `places_of_gene_all_members` for 3 to 6 places per table. **[ran]**

## 14. Step G: why flanks do not lie once in their own assembly

`flank_diagnosis.py` ended without an error in all eight runs, so its answer agrees with `locus_alleles.py` for every flank. **[ran]**

#### G1. Flanks by outcome, the eight files side by side

| Setting | Assembly | Places | Flanks written | `flanks_not_written` | `placed_once` | `several_full_placements` | `a_second_copy_of_part_of_the_flank` | `no_alignment` | `own_place_not_among_the_alignments` | `own_alignment_too_short` | `own_alignment_identity_low` | `own_alignment_clipped` | Places with `both_flanks_placed_once` |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `ref` | 953 | 1,854 | {"contig_end": 42, "gap": 10} | 972 | 711 | 105 | 66 | 0 | 0 | 0 | 0 | 365 |
| `k11_w3` | `iso1` | 1,693 | 3,375 | {"contig_end": 11} | 1,013 | 1,758 | 131 | 473 | 0 | 0 | 0 | 0 | 364 |
| `k11_w3` | `a4` | 1,680 | 3,348 | {"contig_end": 12} | 1,056 | 1,860 | 115 | 317 | 0 | 0 | 0 | 0 | 389 |
| `k11_w3` | `a4old` | 1,369 | 2,716 | {"contig_end": 19, "gap": 3} | 1,048 | 1,440 | 74 | 154 | 0 | 0 | 0 | 0 | 388 |
| `k13_w5` | `ref` | 793 | 1,537 | {"contig_end": 40, "gap": 9} | 738 | 641 | 87 | 71 | 0 | 0 | 0 | 0 | 259 |
| `k13_w5` | `iso1` | 1,573 | 3,135 | {"contig_end": 11} | 814 | 1,732 | 113 | 476 | 0 | 0 | 0 | 0 | 267 |
| `k13_w5` | `a4` | 1,571 | 3,130 | {"contig_end": 12} | 876 | 1,833 | 104 | 317 | 0 | 0 | 0 | 0 | 298 |
| `k13_w5` | `a4old` | 1,251 | 2,481 | {"contig_end": 18, "gap": 3} | 869 | 1,380 | 77 | 155 | 0 | 0 | 0 | 0 | 298 |

An outcome that a file does not name is shown as 0. **[ran]**

#### G2. The eight `diagnosis/*.flanks.json` files as they are

`diagnosis/k11_w3.ref.flanks.json`

```json
{
  "places": 953,
  "flanks_written": 1854,
  "flanks_not_written": {
    "contig_end": 42,
    "gap": 10
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 105,
    "no_alignment": 66,
    "placed_once": 972,
    "several_full_placements": 711
  },
  "flanks_by_full_placements": {
    "0": 66,
    "1": 1077,
    "101+": 2,
    "11-100": 449,
    "2": 67,
    "3-10": 193
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 10,
    "a_second_copy_of_part_of_the_flank and no_alignment": 1,
    "a_second_copy_of_part_of_the_flank and not_written_contig_end": 4,
    "a_second_copy_of_part_of_the_flank and not_written_gap": 1,
    "a_second_copy_of_part_of_the_flank and placed_once": 24,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 55,
    "both_flanks_placed_once": 365,
    "no_alignment and placed_once": 52,
    "no_alignment and several_full_placements": 13,
    "not_written_contig_end": 1,
    "not_written_contig_end and placed_once": 2,
    "not_written_contig_end and several_full_placements": 34,
    "not_written_gap and placed_once": 2,
    "not_written_gap and several_full_placements": 7,
    "placed_once and several_full_placements": 162,
    "several_full_placements": 220
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k11_w3.iso1.flanks.json`

```json
{
  "places": 1693,
  "flanks_written": 3375,
  "flanks_not_written": {
    "contig_end": 11
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 131,
    "no_alignment": 473,
    "placed_once": 1013,
    "several_full_placements": 1758
  },
  "flanks_by_full_placements": {
    "0": 473,
    "1": 1144,
    "101+": 1016,
    "11-100": 460,
    "2": 62,
    "3-10": 220
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 14,
    "a_second_copy_of_part_of_the_flank and placed_once": 23,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 80,
    "both_flanks_placed_once": 364,
    "no_alignment": 106,
    "no_alignment and not_written_contig_end": 8,
    "no_alignment and placed_once": 4,
    "no_alignment and several_full_placements": 249,
    "not_written_contig_end and several_full_placements": 3,
    "placed_once and several_full_placements": 258,
    "several_full_placements": 584
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k11_w3.a4.flanks.json`

```json
{
  "places": 1680,
  "flanks_written": 3348,
  "flanks_not_written": {
    "contig_end": 12
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 115,
    "no_alignment": 317,
    "placed_once": 1056,
    "several_full_placements": 1860
  },
  "flanks_by_full_placements": {
    "0": 317,
    "1": 1171,
    "101+": 926,
    "11-100": 652,
    "2": 81,
    "3-10": 201
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 14,
    "a_second_copy_of_part_of_the_flank and no_alignment": 1,
    "a_second_copy_of_part_of_the_flank and placed_once": 21,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 65,
    "both_flanks_placed_once": 389,
    "no_alignment": 35,
    "no_alignment and not_written_contig_end": 9,
    "no_alignment and placed_once": 4,
    "no_alignment and several_full_placements": 233,
    "not_written_contig_end and several_full_placements": 3,
    "placed_once and several_full_placements": 253,
    "several_full_placements": 653
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k11_w3.a4old.flanks.json`

```json
{
  "places": 1369,
  "flanks_written": 2716,
  "flanks_not_written": {
    "contig_end": 19,
    "gap": 3
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 74,
    "no_alignment": 154,
    "placed_once": 1048,
    "several_full_placements": 1440
  },
  "flanks_by_full_placements": {
    "0": 154,
    "1": 1122,
    "101+": 645,
    "11-100": 485,
    "2": 108,
    "3-10": 202
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 9,
    "a_second_copy_of_part_of_the_flank and placed_once": 18,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 38,
    "both_flanks_placed_once": 388,
    "no_alignment": 31,
    "no_alignment and not_written_contig_end": 7,
    "no_alignment and placed_once": 9,
    "no_alignment and several_full_placements": 76,
    "not_written_contig_end and placed_once": 2,
    "not_written_contig_end and several_full_placements": 10,
    "not_written_gap and several_full_placements": 3,
    "placed_once and several_full_placements": 243,
    "several_full_placements": 535
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k13_w5.ref.flanks.json`

```json
{
  "places": 793,
  "flanks_written": 1537,
  "flanks_not_written": {
    "contig_end": 40,
    "gap": 9
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 87,
    "no_alignment": 71,
    "placed_once": 738,
    "several_full_placements": 641
  },
  "flanks_by_full_placements": {
    "0": 71,
    "1": 825,
    "101+": 2,
    "11-100": 398,
    "2": 58,
    "3-10": 183
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 6,
    "a_second_copy_of_part_of_the_flank and no_alignment": 4,
    "a_second_copy_of_part_of_the_flank and not_written_contig_end": 3,
    "a_second_copy_of_part_of_the_flank and not_written_gap": 1,
    "a_second_copy_of_part_of_the_flank and placed_once": 16,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 51,
    "both_flanks_placed_once": 259,
    "no_alignment and placed_once": 53,
    "no_alignment and several_full_placements": 14,
    "not_written_contig_end": 1,
    "not_written_contig_end and placed_once": 2,
    "not_written_contig_end and several_full_placements": 33,
    "not_written_gap and placed_once": 1,
    "not_written_gap and several_full_placements": 7,
    "placed_once and several_full_placements": 148,
    "several_full_placements": 194
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k13_w5.iso1.flanks.json`

```json
{
  "places": 1573,
  "flanks_written": 3135,
  "flanks_not_written": {
    "contig_end": 11
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 113,
    "no_alignment": 476,
    "placed_once": 814,
    "several_full_placements": 1732
  },
  "flanks_by_full_placements": {
    "0": 476,
    "1": 927,
    "101+": 1021,
    "11-100": 461,
    "2": 60,
    "3-10": 190
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 11,
    "a_second_copy_of_part_of_the_flank and placed_once": 22,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 69,
    "both_flanks_placed_once": 267,
    "no_alignment": 107,
    "no_alignment and not_written_contig_end": 8,
    "no_alignment and placed_once": 5,
    "no_alignment and several_full_placements": 249,
    "not_written_contig_end and several_full_placements": 3,
    "placed_once and several_full_placements": 253,
    "several_full_placements": 579
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k13_w5.a4.flanks.json`

```json
{
  "places": 1571,
  "flanks_written": 3130,
  "flanks_not_written": {
    "contig_end": 12
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 104,
    "no_alignment": 317,
    "placed_once": 876,
    "several_full_placements": 1833
  },
  "flanks_by_full_placements": {
    "0": 317,
    "1": 980,
    "101+": 926,
    "11-100": 643,
    "2": 76,
    "3-10": 188
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 14,
    "a_second_copy_of_part_of_the_flank and no_alignment": 1,
    "a_second_copy_of_part_of_the_flank and placed_once": 23,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 52,
    "both_flanks_placed_once": 298,
    "no_alignment": 35,
    "no_alignment and not_written_contig_end": 9,
    "no_alignment and placed_once": 4,
    "no_alignment and several_full_placements": 233,
    "not_written_contig_end and several_full_placements": 3,
    "placed_once and several_full_placements": 253,
    "several_full_placements": 646
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k13_w5.a4old.flanks.json`

```json
{
  "places": 1251,
  "flanks_written": 2481,
  "flanks_not_written": {
    "contig_end": 18,
    "gap": 3
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 77,
    "no_alignment": 155,
    "placed_once": 869,
    "several_full_placements": 1380
  },
  "flanks_by_full_placements": {
    "0": 155,
    "1": 946,
    "101+": 627,
    "11-100": 459,
    "2": 100,
    "3-10": 194
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 9,
    "a_second_copy_of_part_of_the_flank and placed_once": 21,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 38,
    "both_flanks_placed_once": 298,
    "no_alignment": 31,
    "no_alignment and not_written_contig_end": 7,
    "no_alignment and placed_once": 9,
    "no_alignment and several_full_placements": 77,
    "not_written_contig_end and placed_once": 2,
    "not_written_contig_end and several_full_placements": 9,
    "not_written_gap and several_full_placements": 3,
    "placed_once and several_full_placements": 241,
    "several_full_placements": 506
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

#### G3. Outcomes of the flanks of `k11_w3.a4`, by whether the place is set aside

| Outcome | Flanks of places not set aside | Flanks of places set aside | All |
|---|---:|---:|---:|
| `several_full_placements` | 1,848 | 12 | 1,860 |
| `placed_once` | 940 | 116 | 1,056 |
| `no_alignment` | 317 | 0 | 317 |
| `a_second_copy_of_part_of_the_flank` | 115 | 0 | 115 |
| all flanks written | 3,220 | 128 | 3,348 |

Places of `k11_w3.a4` with a flank in this table: 1680. Both flanks written and `placed_once`: 332 of 1616 places that are not set aside, and 57 of 64 that are set aside. **[ran]**

#### G4. Ten flanks of each outcome other than `placed_once`, `diagnosis/k11_w3.a4.flanks.tsv`, in the order of the file

##### `several_full_placements`: 1,860 flanks, the first 10

| `place_id` | `side` | `set_aside` | `outcome` | `locus_outcome` | `at_home` | `alignments` | `full_placements` | `rivals` | `own_aligned` | `own_identity` | `own_clip_toward_place` | `best_other_place` | `best_other_aligned` | `best_other_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:11937-12632 | left | . | several_full_placements | not_unique | no | 2 | 2 | 0 | 500 | 1.0000 | 0 | CM090841.1:17136956-17137455:+ | 500 | 1.0000 |
| a4:CM090839.1:11937-12632 | right | . | several_full_placements | not_unique | no | 205 | 163 | 0 | 500 | 1.0000 | 0 | CM090842.1:4575782-4576281:- | 500 | 1.0000 |
| a4:CM090839.1:20510-21164 | left | . | several_full_placements | not_unique | no | 184 | 179 | 0 | 500 | 1.0000 | 0 | CM090840.1:22807531-22808030:- | 500 | 1.0000 |
| a4:CM090839.1:20510-21164 | right | . | several_full_placements | not_unique | no | 55 | 33 | 0 | 500 | 1.0000 | 0 | JBEUIN010000156.1:7885-8384:- | 500 | 1.0000 |
| a4:CM090839.1:365225-365683 | left | . | several_full_placements | not_unique | no | 3 | 2 | 0 | 500 | 1.0000 | 0 | CM090839.1:362167-362573:+ | 409 | 0.9707 |
| a4:CM090839.1:606785-607776 | left | . | several_full_placements | not_unique | no | 177 | 158 | 0 | 500 | 1.0000 | 0 | CM090841.1:12969158-12969657:+ | 500 | 1.0000 |
| a4:CM090839.1:3403762-3404441 | right | . | several_full_placements | not_unique | no | 205 | 171 | 0 | 500 | 1.0000 | 0 | CM090840.1:9895278-9895777:- | 500 | 1.0000 |
| a4:CM090839.1:3407666-3410451 | left | . | several_full_placements | not_unique | no | 193 | 185 | 0 | 500 | 1.0000 | 0 | CM090839.1:10262103-10262602:- | 500 | 1.0000 |
| a4:CM090839.1:3407666-3410451 | right | . | several_full_placements | not_unique | no | 187 | 167 | 0 | 500 | 1.0000 | 0 | CM090840.1:10714127-10714626:- | 500 | 1.0000 |
| a4:CM090839.1:3413978-3417009 | left | . | several_full_placements | not_unique | no | 369 | 169 | 0 | 500 | 1.0000 | 0 | CM090839.1:18249533-18249931:- | 398 | 0.9975 |

##### `no_alignment`: 317 flanks, the first 10

| `place_id` | `side` | `set_aside` | `outcome` | `locus_outcome` | `at_home` | `alignments` | `full_placements` | `rivals` | `own_aligned` | `own_identity` | `own_clip_toward_place` | `best_other_place` | `best_other_aligned` | `best_other_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:27324482-27325799 | left | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27339614-27343585 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27351268-27355235 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27369487-27372187 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27412627-27415332 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27438275-27442242 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27471942-27473629 | left | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27496400-27499075 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27506997-27510964 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27526458-27529158 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |

##### `a_second_copy_of_part_of_the_flank`: 115 flanks, the first 10

| `place_id` | `side` | `set_aside` | `outcome` | `locus_outcome` | `at_home` | `alignments` | `full_placements` | `rivals` | `own_aligned` | `own_identity` | `own_clip_toward_place` | `best_other_place` | `best_other_aligned` | `best_other_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:6251431-6252676 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 34 | 1 | 31 | 500 | 1.0000 | 0 | JBEUIN010000129.1:22191-22625:- | 435 | 1.0000 |
| a4:CM090839.1:20061387-20061713 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 239 | 1 | 227 | 500 | 1.0000 | 0 | CM090843.1:1895130-1895576:+ | 447 | 1.0000 |
| a4:CM090839.1:21312983-21313495 | left | . | a_second_copy_of_part_of_the_flank | not_unique | no | 26 | 1 | 25 | 500 | 1.0000 | 0 | CM090839.1:22280878-22281168:- | 295 | 0.9119 |
| a4:CM090839.1:22259060-22259362 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 63 | 1 | 49 | 500 | 1.0000 | 0 | CM090839.1:22495439-22495970:+ | 500 | 0.8058 |
| a4:CM090839.1:23574721-23576011 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 62 | 1 | 60 | 500 | 1.0000 | 0 | CM090839.1:23632498-23632840:- | 342 | 0.9621 |
| a4:CM090839.1:23633702-23634702 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 44 | 1 | 22 | 500 | 1.0000 | 0 | CM090844.1:325222-325494:- | 273 | 0.8986 |
| a4:CM090839.1:23637693-23638132 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 71 | 1 | 70 | 500 | 1.0000 | 0 | CM090841.1:6443864-6444282:- | 419 | 0.9976 |
| a4:CM090839.1:27187295-27187525 | left | . | a_second_copy_of_part_of_the_flank | not_unique | no | 8 | 1 | 7 | 500 | 1.0000 | 0 | CM090839.1:24271589-24272147:+ | 499 | 0.8855 |
| a4:CM090839.1:27386796-27389525 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 121 | 1 | 56 | 500 | 1.0000 | 0 | CM090842.1:28343624-28343981:- | 359 | 0.9972 |
| a4:CM090839.1:27576563-27579285 | left | . | a_second_copy_of_part_of_the_flank | not_unique | no | 126 | 1 | 123 | 500 | 1.0000 | 0 | CM090839.1:27589101-27589403:+ | 303 | 1.0000 |

#### G5. Not asked for: the flanks of `k11_w3.a4` by outcome and by the lowercase share of the flank itself (`lowercase_left_flank` or `lowercase_right_flank` of `strata/k11_w3.a4.strata.tsv`)

| Outcome | Lowercase under 0.1 | Lowercase 0.1 to under 0.5 | Lowercase 0.5 to under 0.9 | Lowercase 0.9 or more | All |
|---|---:|---:|---:|---:|---:|
| `several_full_placements` | 263 | 499 | 294 | 804 | 1,860 |
| `placed_once` | 434 | 593 | 14 | 15 | 1,056 |
| `no_alignment` | 3 | 252 | 0 | 62 | 317 |
| `a_second_copy_of_part_of_the_flank` | 22 | 49 | 23 | 21 | 115 |

#### G5. Not asked for: the same flanks by outcome and by the gene group of their place (the five groups of the report of run 004, by `gene_ids`)

| Outcome | `lncRNA:CR46482` | `lncRNA:flam` | 28S rRNA pseudogenes `CR40596`, `CR45851` | `His3.3A`, `His3.3B`, `His4r` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | all other genes | All |
|---|---:|---:|---:|---:|---:|---:|---:|
| `several_full_placements` | 449 | 519 | 331 | 442 | 18 | 101 | 1,860 |
| `placed_once` | 221 | 45 | 27 | 0 | 12 | 751 | 1,056 |
| `no_alignment` | 9 | 6 | 302 | 0 | 0 | 0 | 317 |
| `a_second_copy_of_part_of_the_flank` | 13 | 64 | 8 | 4 | 0 | 26 | 115 |


What the tables of this section show. **[ran]** for each point, from the table named

1. The four outcomes `own_place_not_among_the_alignments`, `own_alignment_too_short`, `own_alignment_identity_low`, and `own_alignment_clipped` do not occur in any of the eight tables (G1), so there are no examples of them to give. **[ran]**
2. `k11_w3.a4`: 1,860 of 3,348 flanks lie in full at several places. `flanks_by_full_placements` of the file says how many: 81 at two, 201 at three to ten, 652 at 11 to 100, and 926 at more than 100. **[ran]**
3. The flanks of places that are set aside are mostly usable: 116 of 128 are `placed_once`, against 940 of 3,220 for the places that are not set aside (G3). **[ran]**
4. 317 flanks have no alignment at all in the assembly they were cut from. 302 of them belong to places of the two 28S rRNA pseudogenes, and none to a place outside the three groups of non-coding genes (G5). 252 of the 317 have between a tenth and a half of their bases in lowercase, and 62 have nine tenths or more. **[ran]** I did not look for why the aligner writes nothing for them. **[proposed]**: look at what `minimap2` does with one of these flanks before a rule is built on `not_placed_in_source`

## 15. Step H: places whose sequence is in the other assembly without a junction row

The step ran to its end for all eight comparisons. No `original` command ended with an error, and every `original.json` has 0 in `row_between_the_flanks` and in `junctions_set_aside_with_a_row_between_the_flanks`, so there is no line of `original.records.tsv` with that answer to send. **[ran]**

`prepare` takes the places that are not set aside. In run 004, 28 places of `a4` had the reason in `ref`. They still do, 3 of them are set aside now, and 25 were looked at (the third table H1). **[ran]**

The two questions of this step are kept apart below: tables H1 and H2 are about what the alignment to the whole assembly held, and tables H3 and H4 are about another alignment, to the stretch alone. A place in these tables stays `unresolved` in the tables of step E, and nothing there was changed. **[read]** (the specification)

#### H1. `original`: junctions by what the alignment to the whole assembly held, the eight comparisons side by side

| Setting | Places of | In | Places | Junctions | `row_between_the_flanks` | `flank_identity` | `exon_not_aligned` | `flank_not_aligned` | `junction_not_covered` | `alignment_beside_the_place` | `junction_aligned_outside_the_flanks` | `alignment_on_the_other_strand_only` | `no_alignment_between_the_flanks` | `junctions_set_aside_with_a_row_between_the_flanks` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `a4` | `ref` | 25 | 49 | 0 | 2 | 0 | 3 | 6 | 1 | 14 | 0 | 23 | 0 |
| `k11_w3` | `a4` | `iso1` | 20 | 58 | 0 | 2 | 0 | 1 | 6 | 1 | 12 | 0 | 36 | 0 |
| `k11_w3` | `ref` | `a4` | 17 | 49 | 0 | 0 | 0 | 1 | 1 | 0 | 9 | 0 | 38 | 0 |
| `k11_w3` | `iso1` | `a4` | 18 | 41 | 0 | 2 | 0 | 2 | 2 | 0 | 4 | 0 | 31 | 0 |
| `k13_w5` | `a4` | `ref` | 16 | 48 | 0 | 3 | 0 | 2 | 0 | 7 | 5 | 1 | 30 | 0 |
| `k13_w5` | `a4` | `iso1` | 13 | 45 | 0 | 3 | 0 | 2 | 0 | 7 | 4 | 0 | 29 | 0 |
| `k13_w5` | `ref` | `a4` | 7 | 8 | 0 | 0 | 0 | 0 | 3 | 1 | 0 | 0 | 4 | 0 |
| `k13_w5` | `iso1` | `a4` | 6 | 9 | 0 | 0 | 0 | 0 | 3 | 1 | 0 | 0 | 5 | 0 |

#### H1. The same by place, by the junction that came furthest (`places_by_the_junction_that_came_furthest`)

| Setting | Places of | In | Places | `row_between_the_flanks` | `flank_identity` | `exon_not_aligned` | `flank_not_aligned` | `junction_not_covered` | `alignment_beside_the_place` | `junction_aligned_outside_the_flanks` | `alignment_on_the_other_strand_only` | `no_alignment_between_the_flanks` |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `a4` | `ref` | 25 | 0 | 2 | 0 | 1 | 2 | 1 | 7 | 0 | 12 |
| `k11_w3` | `a4` | `iso1` | 20 | 0 | 2 | 0 | 1 | 2 | 1 | 4 | 0 | 10 |
| `k11_w3` | `ref` | `a4` | 17 | 0 | 0 | 0 | 1 | 1 | 0 | 4 | 0 | 11 |
| `k11_w3` | `iso1` | `a4` | 18 | 0 | 1 | 0 | 1 | 2 | 0 | 3 | 0 | 11 |
| `k13_w5` | `a4` | `ref` | 16 | 0 | 2 | 0 | 1 | 0 | 2 | 4 | 1 | 6 |
| `k13_w5` | `a4` | `iso1` | 13 | 0 | 2 | 0 | 1 | 0 | 2 | 3 | 0 | 5 |
| `k13_w5` | `ref` | `a4` | 7 | 0 | 0 | 0 | 0 | 2 | 1 | 0 | 0 | 4 |
| `k13_w5` | `iso1` | `a4` | 6 | 0 | 0 | 0 | 0 | 2 | 1 | 0 | 0 | 3 |

#### H1. Places with the reason `sequence_in_other_without_junction_rows`, and the places that `prepare` took

| Setting | Places of | In | Places with the reason | Of them set aside | Places in `targets.tsv` | What `prepare` printed |
|---|---|---|---:|---:|---:|---|
| `k11_w3` | `a4` | `ref` | 28 | 3 | 25 | 25 places, 44 transcripts |
| `k11_w3` | `a4` | `iso1` | 23 | 3 | 20 | 20 places, 44 transcripts |
| `k11_w3` | `ref` | `a4` | 17 | 0 | 17 | 17 places, 33 transcripts |
| `k11_w3` | `iso1` | `a4` | 18 | 0 | 18 | 18 places, 27 transcripts |
| `k13_w5` | `a4` | `ref` | 19 | 3 | 16 | 16 places, 34 transcripts |
| `k13_w5` | `a4` | `iso1` | 16 | 3 | 13 | 13 places, 33 transcripts |
| `k13_w5` | `ref` | `a4` | 7 | 0 | 7 | 7 places, 8 transcripts |
| `k13_w5` | `iso1` | `a4` | 6 | 0 | 6 | 6 places, 9 transcripts |

#### H1. `recheck/k11_w3.a4.at_ref.original.tsv`, whole

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `set_aside` | `original` | `all_found` |
|---|---|---|---|---|---|---|
| stretch1 | a4:CM090839.1:5414770-5415198 | NM_001038743.1 | 4 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch3 | a4:CM090839.1:12773468-12773751 | NM_001014462.3 | 7 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_166756.3 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_205873.3 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_001298698.1 | 5 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_135082.3 | 5 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch6 | a4:CM090840.1:22754040-22754183 | NM_165415.2 | 1 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch7 | a4:CM090841.1:4994981-4995344 | NR_002020.1 | 1 | no | flank_identity | flank_identity |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169796.2 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169799.2 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch9 | a4:CM090841.1:10026334-10026488 | NM_169796.2 | 3 | no | junction_not_covered | junction_not_covered |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_080536.4 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_167334.2 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_167335.2 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch11 | a4:CM090841.1:19053440-19053776 | NM_143636.3 | 1 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_001274159.1 | 6 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_137571.2 | 6 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_079760.3 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_079760.3 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch14 | a4:CM090841.1:24094525-24094903 | NM_138043.5 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_001316628.1 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_130671.3 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_001298065.1 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_132196.3 | 2 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_001202185.1 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_140565.2 | 2 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031926.2 | 7 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031928.2 | 7 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031930.2 | 5 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001169850.1 | 5 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001169851.1 | 7 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch19 | a4:CM090843.1:15399501-15399739 | NM_142016.3 | 1 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch20 | a4:CM090843.1:22074795-22074851 | NM_079674.3 | 3 | no | alignment_beside_the_place | alignment_beside_the_place |
| stretch21 | a4:CM090843.1:26696304-26696578 | NM_001298086.1 | 7 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch22 | a4:CM090843.1:26924303-26924629 | NM_167335.2 | 3 | no | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch23 | a4:CM090843.1:29238723-29239001 | NM_135313.3 | 2 | no | flank_identity | flank_identity |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276135.1 | 4 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276136.1 | 4 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001300651.1 | 4 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_143432.3 | 4 | no | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_144361.2 | 4 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170405.2 | 5 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170406.2 | 4 | no | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042785.2 | 11 | no | flank_not_aligned | flank_not_aligned |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042786.2 | 11 | no | flank_not_aligned | flank_not_aligned |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_143674.2 | 10 | no | flank_not_aligned | flank_not_aligned |

#### H2. Lines of `recheck/k11_w3.a4.at_ref.original.records.tsv`, by the answer of the record (`original`), up to 10 each, in the order of the file

The table has 32 lines, one per record and junction: `junction_aligned_outside_the_flanks` 20, `flank_identity` 2, `junction_not_covered` 6, `alignment_beside_the_place` 1, `flank_not_aligned` 3. **[ran]**

##### `row_between_the_flanks`: 0 lines

No line. **[ran]**

##### `flank_identity`: 2 lines, the first 2

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch23 | a4:CM090843.1:29238723-29239001 | NM_135313.3 | 2 | no | 48540 | NT_033777.3 | + | yes | 27049984 | 27241273 | flank_identity | 27050034 | 27050035 | 0 | 0 | where_the_place_would_lie | flank_identity | 27 | 25 | 0.7419 | 0.5676 |
| stretch7 | a4:CM090841.1:4994981-4995344 | NR_002020.1 | 1 | no | 107915 | NT_033778.4 | + | yes | 2957441 | 5044509 | flank_identity | 5044218 | 5044219 | 0 | 0 | where_the_place_would_lie | flank_identity | 27 | 30 | 0.5263 | 0.9000 |

##### `exon_not_aligned`: 0 lines

No line. **[ran]**

##### `flank_not_aligned`: 3 lines, the first 3

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042785.2 | 11 | no | 119233 | NC_004353.4 | + | yes | 633636 | 1200192 | flank_not_aligned | 1135295 | 1135296 | 0 | 0 | where_the_place_would_lie | flank_not_aligned | 30 | 2 | . | . |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042786.2 | 11 | no | 119235 | NC_004353.4 | + | yes | 633636 | 1200192 | flank_not_aligned | 1135295 | 1135296 | 0 | 0 | where_the_place_would_lie | flank_not_aligned | 30 | 2 | . | . |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_143674.2 | 10 | no | 119237 | NC_004353.4 | + | yes | 633636 | 1200192 | flank_not_aligned | 1135295 | 1135296 | 0 | 0 | where_the_place_would_lie | flank_not_aligned | 30 | 2 | . | . |

##### `junction_not_covered`: 6 lines, the first 6

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch9 | a4:CM090841.1:10026334-10026488 | NM_169796.2 | 3 | no | 109986 | NT_033778.4 | + | yes | 10104718 | 10107576 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001300651.1 | 4 | no | 113885 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170406.2 | 4 | no | 113888 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276136.1 | 4 | no | 113891 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_144361.2 | 4 | no | 113894 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170405.2 | 5 | no | 113897 | NT_033777.3 | - | yes | 29236591 | 29239939 | not_covered | . | . | . | . | where_the_place_would_lie | junction_not_covered | . | . | . | . |

##### `alignment_beside_the_place`: 1 lines, the first 1

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch20 | a4:CM090843.1:22074795-22074851 | NM_079674.3 | 3 | no | 110165 | NT_033777.3 | - | yes | 19886743 | 19887911 | not_covered | . | . | . | . | beside_the_place | alignment_beside_the_place | . | . | . | . |

##### `junction_aligned_outside_the_flanks`: 20 lines, the first 10

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `junction_set_aside` | `record` | `contig` | `strand` | `strand_asked_for` | `alignment_start` | `alignment_end` | `found` | `left_position` | `right_position` | `gap` | `gap_shift` | `where` | `original` | `left_aligned` | `right_aligned` | `left_identity` | `right_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| stretch15 | a4:CM090842.1:296678-297276 | NM_001316628.1 | 2 | no | 2133 | NT_037436.4 | + | yes | 201444 | 386847 | flank_not_aligned | 213694 | 275924 | 62229 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 4 | 0 | . | . |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_132196.3 | 2 | no | 8600 | NT_037436.4 | - | yes | 6498147 | 6956565 | flank_not_aligned | 6954077 | 6830514 | 123562 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_001298065.1 | 2 | no | 8603 | NT_037436.4 | - | yes | 6698888 | 6956565 | flank_not_aligned | 6954077 | 6830514 | 123562 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch21 | a4:CM090843.1:26696304-26696578 | NM_001298086.1 | 7 | no | 8725 | NT_033777.3 | + | yes | 24406333 | 25086038 | flank_not_aligned | 24488814 | 24496898 | 8083 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2 | 2 | no | 13545 | NC_004354.4 | + | yes | 9116276 | 9764239 | flank_not_aligned | 9169125 | 9294164 | 125038 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2 | 2 | no | 13546 | NC_004354.4 | + | yes | 9404724 | 11022816 | flank_not_aligned | 9694831 | 9694832 | 0 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch6 | a4:CM090840.1:22754040-22754183 | NM_165415.2 | 1 | no | 60757 | NT_033779.5 | + | yes | 22311927 | 22368776 | row:intron_like | 22312038 | 22354812 | 42773 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 30 | 30 | 1.0000 | 1.0000 |
| stretch14 | a4:CM090841.1:24094525-24094903 | NM_138043.5 | 2 | no | 81317 | NT_033778.4 | + | yes | 24116792 | 24123263 | row:intron_like | 24119606 | 24119896 | 289 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 30 | 30 | 1.0000 | 1.0000 |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031926.2 | 7 | no | 82225 | NT_037436.4 | + | yes | 16787060 | 16964946 | flank_not_aligned | 16960431 | 16963901 | 3469 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031928.2 | 7 | no | 82229 | NT_037436.4 | + | yes | 16787060 | 16964946 | flank_not_aligned | 16960431 | 16963901 | 3469 | 0 | outside_the_flanks | junction_aligned_outside_the_flanks | 0 | 0 | . | . |

##### `alignment_on_the_other_strand_only`: 0 lines

No line. **[ran]**

#### H3. `report`: the close-up alignments, places and junctions by `close_up`, the twelve files side by side

| Table of | Places of | In | Pass | Places | places: `without_intron` | places: `with_intron` | places: `other_rows` | places: `rows_elsewhere_only` | places: `no_row` | Junctions | junctions: `without_intron` | junctions: `with_intron` | junctions: `other_rows` | junctions: `rows_elsewhere_only` | junctions: `no_row` |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | 25 | 5 | 0 | 0 | 3 | 17 | 49 | 14 | 0 | 0 | 5 | 30 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | 20 | 2 | 0 | 0 | 3 | 15 | 58 | 25 | 0 | 0 | 5 | 28 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | 17 | 6 | 0 | 0 | 0 | 11 | 49 | 8 | 0 | 0 | 0 | 41 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | 18 | 3 | 0 | 0 | 0 | 15 | 41 | 3 | 0 | 0 | 0 | 38 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | 16 | 4 | 0 | 0 | 2 | 10 | 48 | 5 | 0 | 0 | 3 | 40 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | 16 | 7 | 0 | 0 | 2 | 7 | 48 | 29 | 0 | 0 | 3 | 16 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | 13 | 1 | 0 | 0 | 2 | 10 | 45 | 2 | 0 | 0 | 3 | 40 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | 13 | 4 | 0 | 0 | 2 | 7 | 45 | 26 | 0 | 0 | 3 | 16 |
| `k13_w5` | `ref` | `a4` | `local_k13_w5` | 7 | 2 | 0 | 0 | 0 | 5 | 8 | 2 | 0 | 0 | 0 | 6 |
| `k13_w5` | `ref` | `a4` | `local_k11_w3` | 7 | 3 | 0 | 0 | 1 | 3 | 8 | 3 | 0 | 0 | 1 | 4 |
| `k13_w5` | `iso1` | `a4` | `local_k13_w5` | 6 | 1 | 0 | 0 | 0 | 5 | 9 | 1 | 0 | 0 | 0 | 8 |
| `k13_w5` | `iso1` | `a4` | `local_k11_w3` | 6 | 3 | 0 | 0 | 0 | 3 | 9 | 3 | 0 | 0 | 0 | 6 |

#### H3. The two answers junction by junction (`junctions_by_original_and_close_up`)

One row per comparison, pass, and answer of `original` that a junction has. Each number is a count of junctions: the same place, transcript, and junction in both answers. **[ran]**

| Table of | Places of | In | Pass | `original` | Junctions | `without_intron` | `with_intron` | `other_rows` | `rows_elsewhere_only` | `no_row` |
|---|---|---|---|---|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `flank_identity` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `flank_not_aligned` | 3 | 3 | 0 | 0 | 0 | 0 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `junction_not_covered` | 6 | 0 | 0 | 0 | 0 | 6 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `alignment_beside_the_place` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 14 | 8 | 0 | 0 | 1 | 5 |
| `k11_w3` | `a4` | `ref` | `local_k11_w3` | `no_alignment_between_the_flanks` | 23 | 3 | 0 | 0 | 4 | 16 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `flank_identity` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `flank_not_aligned` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `junction_not_covered` | 6 | 0 | 0 | 0 | 0 | 6 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `alignment_beside_the_place` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 12 | 5 | 0 | 0 | 1 | 6 |
| `k11_w3` | `a4` | `iso1` | `local_k11_w3` | `no_alignment_between_the_flanks` | 36 | 20 | 0 | 0 | 4 | 12 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | `flank_not_aligned` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | `junction_not_covered` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 9 | 0 | 0 | 0 | 0 | 9 |
| `k11_w3` | `ref` | `a4` | `local_k11_w3` | `no_alignment_between_the_flanks` | 38 | 8 | 0 | 0 | 0 | 30 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `flank_identity` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `junction_not_covered` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 4 | 0 | 0 | 0 | 0 | 4 |
| `k11_w3` | `iso1` | `a4` | `local_k11_w3` | `no_alignment_between_the_flanks` | 31 | 3 | 0 | 0 | 0 | 28 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `flank_identity` | 3 | 2 | 0 | 0 | 0 | 1 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `alignment_beside_the_place` | 7 | 0 | 0 | 0 | 0 | 7 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `junction_aligned_outside_the_flanks` | 5 | 1 | 0 | 0 | 1 | 3 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `alignment_on_the_other_strand_only` | 1 | 1 | 0 | 0 | 0 | 0 |
| `k13_w5` | `a4` | `ref` | `local_k13_w5` | `no_alignment_between_the_flanks` | 30 | 1 | 0 | 0 | 2 | 27 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `flank_identity` | 3 | 2 | 0 | 0 | 0 | 1 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `alignment_beside_the_place` | 7 | 0 | 0 | 0 | 0 | 7 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 5 | 3 | 0 | 0 | 1 | 1 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `alignment_on_the_other_strand_only` | 1 | 1 | 0 | 0 | 0 | 0 |
| `k13_w5` | `a4` | `ref` | `local_k11_w3` | `no_alignment_between_the_flanks` | 30 | 23 | 0 | 0 | 2 | 5 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `flank_identity` | 3 | 2 | 0 | 0 | 0 | 1 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `alignment_beside_the_place` | 7 | 0 | 0 | 0 | 0 | 7 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `junction_aligned_outside_the_flanks` | 4 | 0 | 0 | 0 | 1 | 3 |
| `k13_w5` | `a4` | `iso1` | `local_k13_w5` | `no_alignment_between_the_flanks` | 29 | 0 | 0 | 0 | 2 | 27 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `flank_identity` | 3 | 2 | 0 | 0 | 0 | 1 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `flank_not_aligned` | 2 | 0 | 0 | 0 | 0 | 2 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `alignment_beside_the_place` | 7 | 0 | 0 | 0 | 0 | 7 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `junction_aligned_outside_the_flanks` | 4 | 2 | 0 | 0 | 1 | 1 |
| `k13_w5` | `a4` | `iso1` | `local_k11_w3` | `no_alignment_between_the_flanks` | 29 | 22 | 0 | 0 | 2 | 5 |
| `k13_w5` | `ref` | `a4` | `local_k13_w5` | `junction_not_covered` | 3 | 0 | 0 | 0 | 0 | 3 |
| `k13_w5` | `ref` | `a4` | `local_k13_w5` | `alignment_beside_the_place` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k13_w5` | `ref` | `a4` | `local_k13_w5` | `no_alignment_between_the_flanks` | 4 | 2 | 0 | 0 | 0 | 2 |
| `k13_w5` | `ref` | `a4` | `local_k11_w3` | `junction_not_covered` | 3 | 0 | 0 | 0 | 0 | 3 |
| `k13_w5` | `ref` | `a4` | `local_k11_w3` | `alignment_beside_the_place` | 1 | 1 | 0 | 0 | 0 | 0 |
| `k13_w5` | `ref` | `a4` | `local_k11_w3` | `no_alignment_between_the_flanks` | 4 | 2 | 0 | 0 | 1 | 1 |
| `k13_w5` | `iso1` | `a4` | `local_k13_w5` | `junction_not_covered` | 3 | 0 | 0 | 0 | 0 | 3 |
| `k13_w5` | `iso1` | `a4` | `local_k13_w5` | `alignment_beside_the_place` | 1 | 0 | 0 | 0 | 0 | 1 |
| `k13_w5` | `iso1` | `a4` | `local_k13_w5` | `no_alignment_between_the_flanks` | 5 | 1 | 0 | 0 | 0 | 4 |
| `k13_w5` | `iso1` | `a4` | `local_k11_w3` | `junction_not_covered` | 3 | 0 | 0 | 0 | 0 | 3 |
| `k13_w5` | `iso1` | `a4` | `local_k11_w3` | `alignment_beside_the_place` | 1 | 1 | 0 | 0 | 0 | 0 |
| `k13_w5` | `iso1` | `a4` | `local_k11_w3` | `no_alignment_between_the_flanks` | 5 | 2 | 0 | 0 | 0 | 3 |

#### H3. `recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.tsv`, whole

| `stretch` | `place_id` | `junctions` | `close_up` | `rows_by_state` | `rows` | `original` |
|---|---|---|---|---|---|---|
| stretch1 | a4:CM090839.1:5414770-5415198 | NM_001038743.1:4 | no_row | . | . | no_alignment_between_the_flanks |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2:2 | no_row | . | . | junction_aligned_outside_the_flanks |
| stretch3 | a4:CM090839.1:12773468-12773751 | NM_001014462.3:7 | no_row | . | . | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_166756.3:3;NM_205873.3:3 | no_row | . | . | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_001298698.1:5;NM_135082.3:5 | without_intron | no_intron:2 | NM_001298698.1:5\|no_intron\|5466138\|5466139\|+\|where_the_place_would_lie;NM_135082.3:5\|no_intron\|5466138\|5466139\|+\|where_the_place_would_lie | no_alignment_between_the_flanks |
| stretch6 | a4:CM090840.1:22754040-22754183 | NM_165415.2:1 | no_row | . | . | junction_aligned_outside_the_flanks |
| stretch7 | a4:CM090841.1:4994981-4995344 | NR_002020.1:1 | no_row | . | . | flank_identity |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169796.2:2;NM_169799.2:2 | rows_elsewhere_only | . | NM_169796.2:2\|no_intron\|10106047\|10106048\|+\|outside_the_flanks;NM_169799.2:2\|no_intron\|10106047\|10106048\|+\|outside_the_flanks | no_alignment_between_the_flanks |
| stretch9 | a4:CM090841.1:10026334-10026488 | NM_169796.2:3 | no_row | . | . | junction_not_covered |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_080536.4:2;NM_167334.2:2;NM_167335.2:3 | no_row | . | . | no_alignment_between_the_flanks |
| stretch11 | a4:CM090841.1:19053440-19053776 | NM_143636.3:1 | no_row | . | . | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_001274159.1:6;NM_137571.2:6 | no_row | . | . | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1:2,3;NM_079760.3:2,3 | no_row | . | . | no_alignment_between_the_flanks |
| stretch14 | a4:CM090841.1:24094525-24094903 | NM_138043.5:2 | rows_elsewhere_only | . | NM_138043.5:2\|intron_like\|24119606\|24119896\|+\|outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_001316628.1:2;NM_130671.3:2 | without_intron | no_intron:2 | NM_001316628.1:2\|no_intron\|275723\|275724\|+\|where_the_place_would_lie;NM_130671.3:2\|no_intron\|275723\|275724\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_001298065.1:2;NM_132196.3:2 | without_intron | no_intron:2 | NM_001298065.1:2\|no_intron\|6953933\|6953929\|-\|where_the_place_would_lie;NM_132196.3:2\|no_intron\|6953933\|6953929\|-\|where_the_place_would_lie | junction_aligned_outside_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_001202185.1:2;NM_140565.2:2 | rows_elsewhere_only | . | NM_001202185.1:2\|intron_like\|15979407\|15979468\|+\|outside_the_flanks;NM_140565.2:2\|intron_like\|15979407\|15979468\|+\|outside_the_flanks | no_alignment_between_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031926.2:7;NM_001031928.2:7;NM_001031930.2:5;NM_001169850.1:5;NM_001169851.1:7 | without_intron | no_intron:5 | NM_001031926.2:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie;NM_001031928.2:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie;NM_001031930.2:5\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie;NM_001169850.1:5\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie;NM_001169851.1:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks |
| stretch19 | a4:CM090843.1:15399501-15399739 | NM_142016.3:1 | no_row | . | . | no_alignment_between_the_flanks |
| stretch20 | a4:CM090843.1:22074795-22074851 | NM_079674.3:3 | no_row | . | . | alignment_beside_the_place |
| stretch21 | a4:CM090843.1:26696304-26696578 | NM_001298086.1:7 | no_row | . | . | junction_aligned_outside_the_flanks |
| stretch22 | a4:CM090843.1:26924303-26924629 | NM_167335.2:3 | no_row | . | . | no_alignment_between_the_flanks |
| stretch23 | a4:CM090843.1:29238723-29239001 | NM_135313.3:2 | no_row | . | . | flank_identity |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276135.1:4;NM_001276136.1:4;NM_001300651.1:4;NM_143432.3:4;NM_144361.2:4;NM_170405.2:5;NM_170406.2:4 | no_row | . | . | junction_not_covered |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042785.2:11;NM_001042786.2:11;NM_143674.2:10 | without_intron | no_intron:3 | NM_001042785.2:11\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie;NM_001042786.2:11\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie;NM_143674.2:10\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie | flank_not_aligned |

#### H3. `recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.junctions.tsv`, whole

| `stretch` | `place_id` | `transcript_id` | `junction_index` | `close_up` | `rows_by_state` | `rows` | `original` | `all_found` |
|---|---|---|---|---|---|---|---|---|
| stretch1 | a4:CM090839.1:5414770-5415198 | NM_001038743.1 | 4 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch2 | a4:CM090839.1:9282753-9282966 | NM_167334.2 | 2 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch3 | a4:CM090839.1:12773468-12773751 | NM_001014462.3 | 7 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_166756.3 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch4 | a4:CM090839.1:21622612-21622717 | NM_205873.3 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_001298698.1 | 5 | without_intron | no_intron:1 | NM_001298698.1:5\|no_intron\|5466138\|5466139\|+\|where_the_place_would_lie | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch5 | a4:CM090840.1:5489565-5490298 | NM_135082.3 | 5 | without_intron | no_intron:1 | NM_135082.3:5\|no_intron\|5466138\|5466139\|+\|where_the_place_would_lie | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch6 | a4:CM090840.1:22754040-22754183 | NM_165415.2 | 1 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch7 | a4:CM090841.1:4994981-4995344 | NR_002020.1 | 1 | no_row | . | . | flank_identity | flank_identity |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169796.2 | 2 | rows_elsewhere_only | . | NM_169796.2:2\|no_intron\|10106047\|10106048\|+\|outside_the_flanks | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch8 | a4:CM090841.1:10025227-10025325 | NM_169799.2 | 2 | rows_elsewhere_only | . | NM_169799.2:2\|no_intron\|10106047\|10106048\|+\|outside_the_flanks | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch9 | a4:CM090841.1:10026334-10026488 | NM_169796.2 | 3 | no_row | . | . | junction_not_covered | junction_not_covered |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_080536.4 | 2 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_167334.2 | 2 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch10 | a4:CM090841.1:13318098-13318265 | NM_167335.2 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch11 | a4:CM090841.1:19053440-19053776 | NM_143636.3 | 1 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_001274159.1 | 6 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch12 | a4:CM090841.1:19308282-19308686 | NM_137571.2 | 6 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1 | 2 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_001275990.1 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_079760.3 | 2 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch13 | a4:CM090841.1:22008757-22009475 | NM_079760.3 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch14 | a4:CM090841.1:24094525-24094903 | NM_138043.5 | 2 | rows_elsewhere_only | . | NM_138043.5:2\|intron_like\|24119606\|24119896\|+\|outside_the_flanks | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_001316628.1 | 2 | without_intron | no_intron:1 | NM_001316628.1:2\|no_intron\|275723\|275724\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch15 | a4:CM090842.1:296678-297276 | NM_130671.3 | 2 | without_intron | no_intron:1 | NM_130671.3:2\|no_intron\|275723\|275724\|+\|where_the_place_would_lie | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_001298065.1 | 2 | without_intron | no_intron:1 | NM_001298065.1:2\|no_intron\|6953933\|6953929\|-\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch16 | a4:CM090842.1:6864631-6865469 | NM_132196.3 | 2 | without_intron | no_intron:1 | NM_132196.3:2\|no_intron\|6953933\|6953929\|-\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_001202185.1 | 2 | rows_elsewhere_only | . | NM_001202185.1:2\|intron_like\|15979407\|15979468\|+\|outside_the_flanks | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch17 | a4:CM090842.1:15971058-15971351 | NM_140565.2 | 2 | rows_elsewhere_only | . | NM_140565.2:2\|intron_like\|15979407\|15979468\|+\|outside_the_flanks | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031926.2 | 7 | without_intron | no_intron:1 | NM_001031926.2:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031928.2 | 7 | without_intron | no_intron:1 | NM_001031928.2:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001031930.2 | 5 | without_intron | no_intron:1 | NM_001031930.2:5\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001169850.1 | 5 | without_intron | no_intron:1 | NM_001169850.1:5\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch18 | a4:CM090842.1:16954578-16955317 | NM_001169851.1 | 7 | without_intron | no_intron:1 | NM_001169851.1:7\|no_intron\|16963662\|16963663\|+\|where_the_place_would_lie | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch19 | a4:CM090843.1:15399501-15399739 | NM_142016.3 | 1 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch20 | a4:CM090843.1:22074795-22074851 | NM_079674.3 | 3 | no_row | . | . | alignment_beside_the_place | alignment_beside_the_place |
| stretch21 | a4:CM090843.1:26696304-26696578 | NM_001298086.1 | 7 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch22 | a4:CM090843.1:26924303-26924629 | NM_167335.2 | 3 | no_row | . | . | no_alignment_between_the_flanks | no_alignment_between_the_flanks |
| stretch23 | a4:CM090843.1:29238723-29239001 | NM_135313.3 | 2 | no_row | . | . | flank_identity | flank_identity |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276135.1 | 4 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001276136.1 | 4 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_001300651.1 | 4 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_143432.3 | 4 | no_row | . | . | junction_aligned_outside_the_flanks | junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_144361.2 | 4 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170405.2 | 5 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch24 | a4:CM090843.1:31391687-31393091 | NM_170406.2 | 4 | no_row | . | . | junction_not_covered | junction_not_covered,junction_aligned_outside_the_flanks |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042785.2 | 11 | without_intron | no_intron:1 | NM_001042785.2:11\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie | flank_not_aligned | flank_not_aligned |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_001042786.2 | 11 | without_intron | no_intron:1 | NM_001042786.2:11\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie | flank_not_aligned | flank_not_aligned |
| stretch25 | a4:CM090844.1:1145562-1145894 | NM_143674.2 | 10 | without_intron | no_intron:1 | NM_143674.2:10\|no_intron\|1135295\|1135296\|+\|where_the_place_would_lie | flank_not_aligned | flank_not_aligned |

#### H4. `k13_w5`: the two passes side by side, per comparison

| Places of | In | Counted | `close_up` | Pass `local_k13_w5` | Pass `local_k11_w3` |
|---|---|---|---|---:|---:|
| `a4` | `ref` | places | `without_intron` | 4 | 7 |
| `a4` | `ref` | places | `with_intron` | 0 | 0 |
| `a4` | `ref` | places | `other_rows` | 0 | 0 |
| `a4` | `ref` | places | `rows_elsewhere_only` | 2 | 2 |
| `a4` | `ref` | places | `no_row` | 10 | 7 |
| `a4` | `ref` | junctions | `without_intron` | 5 | 29 |
| `a4` | `ref` | junctions | `with_intron` | 0 | 0 |
| `a4` | `ref` | junctions | `other_rows` | 0 | 0 |
| `a4` | `ref` | junctions | `rows_elsewhere_only` | 3 | 3 |
| `a4` | `ref` | junctions | `no_row` | 40 | 16 |
| `a4` | `iso1` | places | `without_intron` | 1 | 4 |
| `a4` | `iso1` | places | `with_intron` | 0 | 0 |
| `a4` | `iso1` | places | `other_rows` | 0 | 0 |
| `a4` | `iso1` | places | `rows_elsewhere_only` | 2 | 2 |
| `a4` | `iso1` | places | `no_row` | 10 | 7 |
| `a4` | `iso1` | junctions | `without_intron` | 2 | 26 |
| `a4` | `iso1` | junctions | `with_intron` | 0 | 0 |
| `a4` | `iso1` | junctions | `other_rows` | 0 | 0 |
| `a4` | `iso1` | junctions | `rows_elsewhere_only` | 3 | 3 |
| `a4` | `iso1` | junctions | `no_row` | 40 | 16 |
| `ref` | `a4` | places | `without_intron` | 2 | 3 |
| `ref` | `a4` | places | `with_intron` | 0 | 0 |
| `ref` | `a4` | places | `other_rows` | 0 | 0 |
| `ref` | `a4` | places | `rows_elsewhere_only` | 0 | 1 |
| `ref` | `a4` | places | `no_row` | 5 | 3 |
| `ref` | `a4` | junctions | `without_intron` | 2 | 3 |
| `ref` | `a4` | junctions | `with_intron` | 0 | 0 |
| `ref` | `a4` | junctions | `other_rows` | 0 | 0 |
| `ref` | `a4` | junctions | `rows_elsewhere_only` | 0 | 1 |
| `ref` | `a4` | junctions | `no_row` | 6 | 4 |
| `iso1` | `a4` | places | `without_intron` | 1 | 3 |
| `iso1` | `a4` | places | `with_intron` | 0 | 0 |
| `iso1` | `a4` | places | `other_rows` | 0 | 0 |
| `iso1` | `a4` | places | `rows_elsewhere_only` | 0 | 0 |
| `iso1` | `a4` | places | `no_row` | 5 | 3 |
| `iso1` | `a4` | junctions | `without_intron` | 1 | 3 |
| `iso1` | `a4` | junctions | `with_intron` | 0 | 0 |
| `iso1` | `a4` | junctions | `other_rows` | 0 | 0 |
| `iso1` | `a4` | junctions | `rows_elsewhere_only` | 0 | 0 |
| `iso1` | `a4` | junctions | `no_row` | 8 | 6 |

#### H4. `k13_w5`: each junction in the two passes (rows `local_k13_w5`, columns `local_k11_w3`), from the two `recheck.junctions.tsv` tables

##### Places of `a4` in `ref`: 48 junctions

| `local_k13_w5` / `local_k11_w3` | `without_intron` | `rows_elsewhere_only` | `no_row` |
|---|---:|---:|---:|
| `without_intron` | 5 | 0 | 0 |
| `rows_elsewhere_only` | 0 | 3 | 0 |
| `no_row` | 24 | 0 | 16 |

##### Places of `a4` in `iso1`: 45 junctions

| `local_k13_w5` / `local_k11_w3` | `without_intron` | `rows_elsewhere_only` | `no_row` |
|---|---:|---:|---:|
| `without_intron` | 2 | 0 | 0 |
| `rows_elsewhere_only` | 0 | 3 | 0 |
| `no_row` | 24 | 0 | 16 |

##### Places of `ref` in `a4`: 8 junctions

| `local_k13_w5` / `local_k11_w3` | `without_intron` | `rows_elsewhere_only` | `no_row` |
|---|---:|---:|---:|
| `without_intron` | 1 | 1 | 0 |
| `rows_elsewhere_only` | 0 | 0 | 0 |
| `no_row` | 2 | 0 | 4 |

##### Places of `iso1` in `a4`: 9 junctions

| `local_k13_w5` / `local_k11_w3` | `without_intron` | `no_row` |
|---|---:|---:|
| `without_intron` | 1 | 0 |
| `no_row` | 2 | 6 |

#### H. The files as they are

`recheck/k11_w3.a4.at_ref.original.json`

```json
{
  "records": 122155,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 25,
  "junctions": 49,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 3,
    "junction_not_covered": 6,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 14,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 23
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 7,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 12
  }
}
```

`recheck/k11_w3.a4.at_iso1.original.json`

```json
{
  "records": 161276,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 20,
  "junctions": 58,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 6,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 12,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 36
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 10
  }
}
```

`recheck/k11_w3.ref.at_a4.original.json`

```json
{
  "records": 160612,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 17,
  "junctions": 49,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 1,
    "alignment_beside_the_place": 0,
    "junction_aligned_outside_the_flanks": 9,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 38
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 1,
    "alignment_beside_the_place": 0,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 11
  }
}
```

`recheck/k11_w3.iso1.at_a4.original.json`

```json
{
  "records": 160612,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 18,
  "junctions": 41,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 2,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 0,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 31
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 1,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 0,
    "junction_aligned_outside_the_flanks": 3,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 11
  }
}
```

`recheck/k13_w5.a4.at_ref.original.json`

```json
{
  "records": 73958,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 16,
  "junctions": 48,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 3,
    "exon_not_aligned": 0,
    "flank_not_aligned": 2,
    "junction_not_covered": 0,
    "alignment_beside_the_place": 7,
    "junction_aligned_outside_the_flanks": 5,
    "alignment_on_the_other_strand_only": 1,
    "no_alignment_between_the_flanks": 30
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 0,
    "alignment_beside_the_place": 2,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 1,
    "no_alignment_between_the_flanks": 6
  }
}
```

`recheck/k13_w5.a4.at_iso1.original.json`

```json
{
  "records": 105847,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 13,
  "junctions": 45,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 3,
    "exon_not_aligned": 0,
    "flank_not_aligned": 2,
    "junction_not_covered": 0,
    "alignment_beside_the_place": 7,
    "junction_aligned_outside_the_flanks": 4,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 29
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 2,
    "exon_not_aligned": 0,
    "flank_not_aligned": 1,
    "junction_not_covered": 0,
    "alignment_beside_the_place": 2,
    "junction_aligned_outside_the_flanks": 3,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 5
  }
}
```

`recheck/k13_w5.ref.at_a4.original.json`

```json
{
  "records": 109000,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 7,
  "junctions": 8,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 0,
    "junction_not_covered": 3,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 0,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 4
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 0,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 0,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 4
  }
}
```

`recheck/k13_w5.iso1.at_a4.original.json`

```json
{
  "records": 109000,
  "settings": {
    "flank": 30,
    "min_aligned": 20,
    "max_gap": 10,
    "max_shift": 10,
    "min_flank_identity": 0.6,
    "short_exon": 20
  },
  "places": 6,
  "junctions": 9,
  "junctions_by_original": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 0,
    "junction_not_covered": 3,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 0,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 5
  },
  "junctions_set_aside_with_a_row_between_the_flanks": 0,
  "places_by_the_junction_that_came_furthest": {
    "row_between_the_flanks": 0,
    "flank_identity": 0,
    "exon_not_aligned": 0,
    "flank_not_aligned": 0,
    "junction_not_covered": 2,
    "alignment_beside_the_place": 1,
    "junction_aligned_outside_the_flanks": 0,
    "alignment_on_the_other_strand_only": 0,
    "no_alignment_between_the_flanks": 3
  }
}
```

`recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.json`

```json
{
  "places": 25,
  "close_up": {
    "without_intron": 5,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 17
  },
  "junctions": 49,
  "junctions_by_close_up": {
    "without_intron": 14,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 5,
    "no_row": 30
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 6
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 8,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 5
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 4,
      "no_row": 16
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 3
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 9
    }
  }
}
```

`recheck/k11_w3.a4.at_iso1.local_k11_w3.recheck.json`

```json
{
  "places": 20,
  "close_up": {
    "without_intron": 2,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 15
  },
  "junctions": 58,
  "junctions_by_close_up": {
    "without_intron": 25,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 5,
    "no_row": 28
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 6
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 5,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 6
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 20,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 4,
      "no_row": 12
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 7
    }
  }
}
```

`recheck/k11_w3.ref.at_a4.local_k11_w3.recheck.json`

```json
{
  "places": 17,
  "close_up": {
    "without_intron": 6,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 11
  },
  "junctions": 49,
  "junctions_by_close_up": {
    "without_intron": 8,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 41
  },
  "junctions_by_original_and_close_up": {
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 9
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 8,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 30
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_not_aligned": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 4,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    }
  }
}
```

`recheck/k11_w3.iso1.at_a4.local_k11_w3.recheck.json`

```json
{
  "places": 18,
  "close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 15
  },
  "junctions": 41,
  "junctions_by_close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 38
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 4
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 28
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 9
    }
  }
}
```

`recheck/k13_w5.a4.at_ref.local_k13_w5.recheck.json`

```json
{
  "places": 16,
  "close_up": {
    "without_intron": 4,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 2,
    "no_row": 10
  },
  "junctions": 48,
  "junctions_by_close_up": {
    "without_intron": 5,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 40
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 3
    },
    "alignment_on_the_other_strand_only": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 27
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    },
    "alignment_on_the_other_strand_only": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 4
    }
  }
}
```

`recheck/k13_w5.a4.at_ref.local_k11_w3.recheck.json`

```json
{
  "places": 16,
  "close_up": {
    "without_intron": 7,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 2,
    "no_row": 7
  },
  "junctions": 48,
  "junctions_by_close_up": {
    "without_intron": 29,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 16
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    },
    "alignment_on_the_other_strand_only": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 23,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 5
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    },
    "alignment_on_the_other_strand_only": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 3,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    }
  }
}
```

`recheck/k13_w5.a4.at_iso1.local_k13_w5.recheck.json`

```json
{
  "places": 13,
  "close_up": {
    "without_intron": 1,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 2,
    "no_row": 10
  },
  "junctions": 45,
  "junctions_by_close_up": {
    "without_intron": 2,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 40
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 3
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 27
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 4
    }
  }
}
```

`recheck/k13_w5.a4.at_iso1.local_k11_w3.recheck.json`

```json
{
  "places": 13,
  "close_up": {
    "without_intron": 4,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 2,
    "no_row": 7
  },
  "junctions": 45,
  "junctions_by_close_up": {
    "without_intron": 26,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 3,
    "no_row": 16
  },
  "junctions_by_original_and_close_up": {
    "flank_identity": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 7
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 22,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 2,
      "no_row": 5
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "flank_identity": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "flank_not_aligned": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "junction_aligned_outside_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 2
    }
  }
}
```

`recheck/k13_w5.ref.at_a4.local_k13_w5.recheck.json`

```json
{
  "places": 7,
  "close_up": {
    "without_intron": 2,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 5
  },
  "junctions": 8,
  "junctions_by_close_up": {
    "without_intron": 2,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 6
  },
  "junctions_by_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    }
  }
}
```

`recheck/k13_w5.ref.at_a4.local_k11_w3.recheck.json`

```json
{
  "places": 7,
  "close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 1,
    "no_row": 3
  },
  "junctions": 8,
  "junctions_by_close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 1,
    "no_row": 4
  },
  "junctions_by_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "alignment_beside_the_place": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 1,
      "no_row": 1
    }
  }
}
```

`recheck/k13_w5.iso1.at_a4.local_k13_w5.recheck.json`

```json
{
  "places": 6,
  "close_up": {
    "without_intron": 1,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 5
  },
  "junctions": 9,
  "junctions_by_close_up": {
    "without_intron": 1,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 8
  },
  "junctions_by_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 4
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    }
  }
}
```

`recheck/k13_w5.iso1.at_a4.local_k11_w3.recheck.json`

```json
{
  "places": 6,
  "close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 3
  },
  "junctions": 9,
  "junctions_by_close_up": {
    "without_intron": 3,
    "with_intron": 0,
    "other_rows": 0,
    "rows_elsewhere_only": 0,
    "no_row": 6
  },
  "junctions_by_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    },
    "alignment_beside_the_place": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 3
    }
  },
  "places_by_the_furthest_original_and_close_up": {
    "junction_not_covered": {
      "without_intron": 0,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 2
    },
    "alignment_beside_the_place": {
      "without_intron": 1,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 0
    },
    "no_alignment_between_the_flanks": {
      "without_intron": 2,
      "with_intron": 0,
      "other_rows": 0,
      "rows_elsewhere_only": 0,
      "no_row": 1
    }
  }
}
```


What the tables of this section show. **[ran]** for each point, from the table named

1. `original`, places of `a4` in `ref`, `k11_w3` (H1): of 49 junctions, 23 have no record with an aligned base between the flanks, and 14 have a record that holds the junction outside the flanks. For these 37 the records do not say which requirement of the junction script kept a row out, because no record held the junction where the place would lie. For 11 junctions a record on the strand asked for reached the place: for 6 it has aligned bases there and none on one side of the junction, for 3 a flank has fewer than 20 aligned bases, and for 2 the identity of a flank is under 0.6. One junction has a record beside the place. **[ran]**
2. Table H2 has every line of the records table for the five answers that occur: 2, 3, 6, 1, and 20 lines. The 20 lines of `junction_aligned_outside_the_flanks` are 13 records that failed `flank_not_aligned` there and 7 that gave an `intron_like` row there. `exon_not_aligned`, `alignment_on_the_other_strand_only`, and `row_between_the_flanks` have no line. **[ran]**
3. The close-up, places of `a4` in `ref`, `k11_w3` (H3): the close-up alignment shows the junction without its intron where the place would lie for 14 junctions in 5 places. It shows rows elsewhere on the stretch only for 5 junctions in 3 places, and no row for 30 junctions in 17 places. In none of the twelve close-up tables is there a junction with its intron where the place would lie, or a row in another state there. **[ran]**
4. The two answers junction by junction, same comparison (the second table H3): the 14 junctions that the close-up shows without the intron are 3 whose record had too few aligned bases in a flank, 8 whose record held the junction outside the flanks, and 3 with no alignment between the flanks. The 2 junctions with `flank_identity` and the 6 with `junction_not_covered` have no row in the close-up. So for this comparison there is no junction of which one can say "the identity of a flank kept the row out, and the close-up shows the junction". For the table of `k13_w5` there are 2 such junctions, in `a4` at `ref` and again in `a4` at `iso1`, in both passes. **[ran]**
5. `k13_w5`, the two passes (H4): with the seeds of the table, `-k 13 -w 5`, the close-up shows 5 of 48 junctions of `a4` in `ref` without the intron where the place would lie, in 4 of 16 places. With `-k 11 -w 3` it shows 29, in 7 places: the same 5 and 24 that had no row in the first pass. For `a4` in `iso1` it is 2 and 26 of 45. For `ref` in `a4`, one junction that the first pass shows without its intron where the place would lie has rows elsewhere only in the second pass. The two passes are two alignments and are not added up anywhere. **[ran]**

## 16. Step I: the introns that A4 lacks

The two libraries are described in section 5. This section holds the step as the main job ran it, with Dfam's curated *Drosophila* records as `TE`, so every "element" in its tables is a record of Dfam. Section 16.1 holds the tables of the elements again with the set that FlyBase distributes. `TE` was set, so every table of this step was made, for the three lists. The lists are kept apart below: first the 31 places as run 004 listed them (`run004`), then the places of this run for `k11_w3` and for `k13_w5`. **[ran]**

What the check of the aligner printed, with `minimap2` 2.31-r1302: **[ran]**

```
query	length	covered_bases	covered	targets	best_target	best_target_covered_bases	best_target_covered	covered_90_by_one_target	best_target_spanned_bases	best_target_spanned	best_target_identity	best_target_identity_with_gaps	widest_target	widest_target_spanned_bases	widest_target_spanned	spanned_90_by_one_target	other_targets
with_300_more	1500	1200	0.8000	1	element	1200	0.8000	no	1500	1.0000	1.0000	0.8000	element	1500	1.0000	yes	.
```


That is `best_target_covered` 0.8000 and `best_target_spanned` 1.0000, with `no` in `covered_90_by_one_target` and `yes` in `spanned_90_by_one_target`, as the specification expects: this `minimap2` writes the whole alignment across the gap with `--no-end-flt`. **[ran]**

### List `run004`: the 31 places as run 004 listed them

#### I1. `introns/run004.a4.at_ref.introns.json`, as it is

```json
{
  "alleles": "/scratch/rranallo-benavidez/retrodetector-work/run005/RetroDetector/docs/dev/run-reports/004/alleles/a4.at_ref.alleles.tsv",
  "legacy": true,
  "places": 31,
  "introns": 32,
  "links": 46,
  "links_by_match": {
    "annotated": 44,
    "shifted": 2,
    "elsewhere": 0
  },
  "introns_by_match": {
    "annotated": 30,
    "shifted": 2
  },
  "places_by_note": {
    ".": 31
  }
}
```

#### I1. `introns/run004.a4.at_ref.places.tsv`, whole

| `place_id` | `at_annotated_gene` | `members` | `introns` | `links` | `annotated` | `shifted` | `elsewhere` | `names` | `note` |
|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:916271-918794 | yes | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057408.6:1;NM_206600.3:1;NM_206601.3:1 | 2 | 6 | 2 | 0 | 0 | NC_004354.4:1033402-1040981,NC_004354.4:1033408-1040986 | . |
| a4:CM090839.1:1602826-1604348 | yes | NM_001169168.2:6;NM_001169169.2:6 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:1737164-1746273 | . |
| a4:CM090839.1:10110537-10112346 | yes | NM_078550.4:6;NM_167223.3:7 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:10267358-10276454 | . |
| a4:CM090839.1:10185271-10186351 | yes | NM_001316627.1:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:10348855-10356366 | . |
| a4:CM090839.1:15066577-15067564 | yes | NM_132762.4:6;NM_167424.2:6 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:15034141-15041615 | . |
| a4:CM090839.1:17281263-17283059 | yes | NM_001347807.1:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:17195254-17200286 | . |
| a4:CM090839.1:19255525-19256320 | yes | NM_133124.4:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:19136606-19143472 | . |
| a4:CM090840.1:387928-390832 | yes | NM_205884.3:17 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:347937-355383 | . |
| a4:CM090840.1:6480178-6480476 | yes | NM_001298742.1:9 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:6426912-6445118 | . |
| a4:CM090840.1:10909572-10909903 | yes | NR_073756.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:10862902-10864461 | . |
| a4:CM090840.1:20684756-20687131 | no | NM_001259179.2:7 | 1 | 1 | 0 | 1 | 0 | NT_033779.5:20740301-20748119 | . |
| a4:CM090841.1:7527852-7527972 | no | NM_136457.6:1 | 1 | 1 | 0 | 1 | 0 | NT_033778.4:7608458-7613608 | . |
| a4:CM090841.1:12689644-12691436 | yes | NR_124529.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:12789350-12797654 | . |
| a4:CM090841.1:14420709-14423548 | yes | NM_206111.3:4 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:14497445-14498557 | . |
| a4:CM090841.1:23505360-23505952 | yes | NM_001299840.1:3;NM_079100.3:3 | 1 | 2 | 1 | 0 | 0 | NT_033778.4:23529627-23537148 | . |
| a4:CM090841.1:24144034-24146054 | yes | NM_001014547.4:6;NM_001169815.3:6;NM_001169818.3:6 | 1 | 3 | 1 | 0 | 0 | NT_033778.4:24177292-24184722 | . |
| a4:CM090841.1:24704860-24705494 | yes | NM_138119.7:1 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:24763666-24765588 | . |
| a4:CM090842.1:7876088-7877159 | yes | NM_001300046.1:13 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:7916885-7926002 | . |
| a4:CM090842.1:9022586-9023140 | yes | NM_001169922.3:6;NM_140031.3:6 | 1 | 2 | 1 | 0 | 0 | NT_037436.4:9076979-9084485 | . |
| a4:CM090842.1:9077364-9078162 | yes | NM_168320.2:1 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:9130609-9134316 | . |
| a4:CM090842.1:11519850-11520591 | yes | NM_206324.4:1 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:11564833-11572404 | . |
| a4:CM090842.1:13530541-13538881 | yes | NM_001202166.4:12 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:13525211-13532953 | . |
| a4:CM090842.1:16946103-16946390 | yes | NM_001347747.1:3 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:16945780-16954879 | . |
| a4:CM090842.1:21258024-21260262 | yes | NM_079475.3:2 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:21306199-21315305 | . |
| a4:CM090842.1:22794779-22795356 | yes | NM_176391.4:3 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:22866035-22867115 | . |
| a4:CM090843.1:10162231-10162765 | yes | NM_001104237.2:4 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:8101814-8104845 | . |
| a4:CM090843.1:12264529-12265642 | yes | NM_141733.3:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:10255427-10260813 | . |
| a4:CM090843.1:23938387-23939505 | yes | NM_169967.3:5 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:21761178-21768516 | . |
| a4:CM090843.1:26042045-26044412 | yes | NM_001104419.6:13;NM_001260340.3:14;NM_001300559.2:14;NM_001316615.1:13 | 1 | 4 | 1 | 0 | 0 | NT_033777.3:23851113-23858726 | . |
| a4:CM090843.1:28070532-28072051 | yes | NM_143177.4:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:25832743-25841871 | . |
| a4:CM090843.1:31894542-31894832 | yes | NM_001276150.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:29738315-29739728 | . |

#### I1. Lines of `introns/run004.a4.at_ref.links.tsv` whose `match` is not `annotated`: 2 of 46

| `place_id` | `transcript_id` | `junction_index` | `gene_id` | `intron` | `contig` | `first` | `last` | `strand` | `match` | `annotated_contig` | `annotated_start` | `annotated_end` | `annotated_strand` | `start_difference` | `end_difference` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090840.1:20684756-20687131 | NM_001259179.2 | 7 | Dmel_CG2637 | NT_033779.5:20740301-20748119 | NT_033779.5 | 20740301 | 20748119 | + | shifted | NT_033779.5 | 20740299 | 20748119 | + | 2 | 0 |
| a4:CM090841.1:7527852-7527972 | NM_136457.6 | 1 | Dmel_CG1358 | NT_033778.4:7608458-7613608 | NT_033778.4 | 7608458 | 7613608 | - | shifted | NT_033778.4 | 7608459 | 7613608 | - | -1 | 0 |

#### I1. Lines of `introns/run004.a4.at_ref.links.tsv` of `CG2637` and `CG1358`: 2

| `place_id` | `transcript_id` | `junction_index` | `gene_id` | `intron` | `contig` | `first` | `last` | `strand` | `match` | `annotated_contig` | `annotated_start` | `annotated_end` | `annotated_strand` | `start_difference` | `end_difference` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090840.1:20684756-20687131 | NM_001259179.2 | 7 | Dmel_CG2637 | NT_033779.5:20740301-20748119 | NT_033779.5 | 20740301 | 20748119 | + | shifted | NT_033779.5 | 20740299 | 20748119 | + | 2 | 0 |
| a4:CM090841.1:7527852-7527972 | NM_136457.6 | 1 | Dmel_CG1358 | NT_033778.4:7608458-7613608 | NT_033778.4 | 7608458 | 7613608 | - | shifted | NT_033778.4 | 7608459 | 7613608 | - | -1 | 0 |

| Place | `at_annotated_gene` | `members` | `introns` | `links` | `annotated` | `shifted` | `elsewhere` | `note` |
|---|---|---|---|---|---|---|---|---|
| `a4:CM090840.1:20684756-20687131` | no | NM_001259179.2:7 | 1 | 1 | 0 | 1 | 0 | . |
| `a4:CM090841.1:7527852-7527972` | no | NM_136457.6:1 | 1 | 1 | 0 | 1 | 0 | . |

#### I2. One row per intron, list `run004`: 32 introns

| Intron | Genes | Strands | Length | `match` | `ends` | `repeat_before` | `repeat_after` | `lowercase` | Other introns: `covered` | Best other intron | Its `best_target_covered` | `covered_90_by_one_target` (introns) | Elements: `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` (elements) | `spanned_90_by_one_target` (elements) | `other_targets` (elements) |
|---|---|---|---:|---|---|---:|---:|---:|---:|---|---:|---|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | + | 7580 | annotated | `AT..AC` | 0 | 5 | 0.781 | 0.9996 | `NC_004354.4:1033408-1040986` | 0.9993 | yes | 0.9894 | `DM412_I` | 6539 | 0.8627 | 0.8631 | 0.9988 | 0.9982 | `DM412_I` | 0.8631 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NC_004354.4:1033408-1040986` | su(w[a]) | + | 7579 | annotated | `GT..AG` | 0 | 0 | 0.782 | 0.9997 | `NC_004354.4:1033402-1040981` | 0.9997 | yes | 0.9896 | `DM412_I` | 6539 | 0.8628 | 0.8632 | 0.9988 | 0.9982 | `DM412_I` | 0.8632 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NC_004354.4:1737164-1746273` | Scgdelta | - | 9110 | annotated | `GT..AG` | 0 | 0 | 1.000 | 0.9999 | `NT_033777.3:25832743-25841871` | 0.9998 | yes | 0.9996 | `Roo_I` | 8250 | 0.9056 | 0.9057 | 0.9863 | 0.9876 | `Roo_I` | 0.9057 | yes | yes | `.` |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | - | 9097 | annotated | `CT..CA` | 6 | 0 | 1.000 | 0.9996 | `NT_037436.4:16945780-16954879` | 0.9993 | yes | 0.9993 | `Roo_I` | 8235 | 0.9052 | 0.9054 | 0.9863 | 0.9858 | `Roo_I` | 0.9054 | yes | yes | `.` |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | - | 7512 | annotated | `AT..AC` | 0 | 0 | 0.085 | 0.0000 | `.` | 0.0000 | no | 0.9993 | `Springer_I` | 6700 | 0.8919 | 0.8919 | 0.9979 | 0.9932 | `Springer_I` | 0.8919 | no | no | `Gypsy3_I:0.80,Springer_LTR:0.11` |
| `NC_004354.4:15034141-15041615` | be | + | 7475 | annotated | `GT..AG` | 2 | 0 | 0.323 | 0.0000 | `.` | 0.0000 | no | 0.9992 | `Rover_DM_I` | 6736 | 0.9011 | 0.9011 | 0.9991 | 0.9754 | `Rover_DM_I` | 0.9011 | yes | yes | `Rover2_DM-I:0.39` |
| `NC_004354.4:17195254-17200286` | baz | + | 5033 | annotated | `AT..AC` | 1 | 6 | 0.148 | 0.0000 | `.` | 0.0000 | no | 0.9990 | `Blastopia_I` | 4477 | 0.8895 | 0.8895 | 0.9652 | 0.9761 | `Blastopia_I` | 0.8895 | no | no | `Blastopia_LTR:0.11` |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | - | 6867 | annotated | `GT..AG` | 0 | 0 | 0.762 | 0.9994 | `NT_033778.4:23529627-23537148` | 0.9987 | yes | 0.9987 | `DM412_I` | 5896 | 0.8586 | 0.8592 | 0.9990 | 0.9001 | `DM412_I` | 0.8592 | no | no | `Tabor2_I:0.15,DM412B_LTR:0.14` |
| `NT_033779.5:347937-355383` | Plc21C | + | 7447 | annotated | `AT..CA` | 0 | 4 | 0.523 | 0.0000 | `.` | 0.0000 | no | 0.9950 | `Blood_I` | 6612 | 0.8879 | 0.8880 | 0.9997 | 0.9995 | `Blood_I` | 0.8880 | no | no | `Blood_LTR:0.11` |
| `NT_033779.5:6426912-6445118` | Acox3 | - | 18207 | annotated | `AC..AC` | 6 | 0 | 1.000 | 0.9997 | `NC_004354.4:1737164-1746273` | 0.9996 | yes | 0.9996 | `Roo_I` | 16491 | 0.9058 | 0.9058 | 0.9862 | 0.9867 | `Roo_I` | 0.9058 | yes | yes | `.` |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | - | 1560 | annotated | `GC..AG` | 1 | 1 | 0.966 | 0.0000 | `.` | 0.0000 | no | 0.9788 | `DMRT1B` | 1527 | 0.9788 | 0.9788 | 0.9941 | 0.9948 | `DMRT1B` | 0.9788 | yes | yes | `.` |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | + | 7819 | shifted | `GG..CT` | 0 | 0 | 0.326 | 0.0000 | `.` | 0.0000 | no | 0.9996 | `Tirant_I` | 6978 | 0.8924 | 0.8926 | 0.9976 | 0.9135 | `Tirant_I` | 0.8926 | no | no | `Tirant_b-I:0.53,Tirant_LTR:0.11` |
| `NT_033778.4:7608458-7613608` | HisT | - | 5151 | shifted | `GC..AG` | 0 | 0 | 0.285 | 0.9953 | `NT_033777.3:10255427-10260813` | 0.9953 | yes | 0.9977 | `I_DM` | 5139 | 0.9977 | 0.9977 | 0.9988 | 0.9996 | `I_DM` | 0.9977 | yes | yes | `I_a_DM:0.99` |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | - | 8305 | annotated | `TG..CA` | 2 | 0 | 1.000 | 1.0000 | `NC_004354.4:1737164-1746273` | 1.0000 | yes | 0.9999 | `Roo_I` | 7448 | 0.8968 | 0.8969 | 0.9863 | 0.8916 | `Roo_I` | 0.8969 | no | no | `Roo_LTR:0.10` |
| `NT_033778.4:14497445-14498557` | Cpsf160 | - | 1113 | annotated | `GG..TT` | 9 | 0 | 0.992 | 0.0000 | `.` | 0.0000 | no | 0.9919 | `ProtoP_A` | 1104 | 0.9919 | 0.9928 | 0.9737 | 0.9764 | `ProtoP_A` | 0.9928 | yes | yes | `ProtoP:0.92,ProtoP_B:0.91` |
| `NT_033778.4:23529627-23537148` | bw | - | 7522 | annotated | `GT..AG` | 1 | 1 | 0.781 | 0.9999 | `NC_004354.4:1033402-1040981` | 0.9977 | yes | 0.9972 | `DM412_I` | 6539 | 0.8693 | 0.8717 | 0.9989 | 0.9960 | `DM412_I` | 0.8717 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_033778.4:24177292-24184722` | Nop60B | + | 7431 | annotated | `GT..AT` | 1 | 0 | 0.778 | 0.9997 | `NC_004354.4:1033402-1040981` | 0.9993 | yes | 0.9991 | `DM412_I` | 6463 | 0.8697 | 0.8700 | 0.9988 | 0.9867 | `DM412_I` | 0.8700 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_033778.4:24763666-24765588` | CG3894 | + | 1923 | annotated | `GG..AG` | 6 | 3 | 0.166 | 0.9948 | `NT_033777.3:8101814-8104845` | 0.9948 | yes | 0.9932 | `G2_DM` | 1910 | 0.9932 | 0.9932 | 0.9921 | 0.9937 | `G2_DM` | 0.9932 | yes | yes | `.` |
| `NT_037436.4:7916885-7926002` | syd | - | 9118 | annotated | `AT..AC` | 6 | 2 | 0.999 | 0.9996 | `NC_004354.4:1737164-1746273` | 0.9979 | yes | 0.9976 | `Roo_I` | 8241 | 0.9038 | 0.9056 | 0.9863 | 0.9847 | `Roo_I` | 0.9056 | yes | yes | `.` |
| `NT_037436.4:9076979-9084485` | teq | + | 7507 | annotated | `TT..AG` | 2 | 4 | 0.780 | 0.9999 | `NT_037436.4:11564833-11572404` | 0.9999 | yes | 0.9907 | `DM412_I` | 6475 | 0.8625 | 0.8625 | 0.9988 | 0.9888 | `DM412_I` | 0.8625 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_037436.4:9130609-9134316` | bol | - | 3708 | annotated | `AT..AC` | 1 | 1 | 0.965 | 1.0000 | `NC_004354.4:1033402-1040981` | 1.0000 | yes | 0.9911 | `DM412_I` | 3201 | 0.8633 | 0.8633 | 0.9984 | 0.9988 | `DM412_I` | 0.8633 | no | no | `Gypsy11_I:0.68,Tabor2_I:0.60,DM412B_LTR:0.13` |
| `NT_037436.4:11564833-11572404` | CG33267 | + | 7572 | annotated | `AT..AG` | 5 | 3 | 0.784 | 0.9999 | `NC_004354.4:1033402-1040981` | 0.9993 | yes | 0.9905 | `DM412_I` | 6538 | 0.8634 | 0.8634 | 0.9989 | 0.9986 | `DM412_I` | 0.8634 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NT_037436.4:13525211-13532953` | bru3 | - | 7743 | annotated | `GT..AG` | 4 | 2 | 1.000 | 0.9995 | `NT_033777.3:25832743-25841871` | 0.9994 | yes | 0.9994 | `Roo_I` | 6882 | 0.8888 | 0.8888 | 0.9843 | 0.8223 | `Roo_I` | 0.8888 | no | no | `Roo_LTR:0.11` |
| `NT_037436.4:16945780-16954879` | Obp73a | + | 9100 | annotated | `GT..AT` | 2 | 4 | 1.000 | 0.9997 | `NC_004354.4:1737164-1746273` | 0.9992 | yes | 0.9992 | `Roo_I` | 8237 | 0.9052 | 0.9052 | 0.9857 | 0.9856 | `Roo_I` | 0.9052 | yes | yes | `.` |
| `NT_037436.4:21306199-21315305` | Pc | - | 9107 | annotated | `GT..AG` | 0 | 0 | 0.996 | 0.9996 | `NT_037436.4:7916885-7926002` | 0.9984 | yes | 0.9978 | `Roo_I` | 8231 | 0.9038 | 0.9053 | 0.9859 | 0.9834 | `Roo_I` | 0.9053 | yes | yes | `.` |
| `NT_037436.4:22866035-22867115` | CG33170 | + | 1081 | annotated | `GT..TG` | 0 | 0 | 1.000 | 0.0000 | `.` | 0.0000 | no | 0.9898 | `DOC` | 1070 | 0.9898 | 0.9935 | 0.9981 | 0.9944 | `DOC` | 0.9935 | yes | yes | `.` |
| `NT_033777.3:8101814-8104845` | CG7900 | + | 3032 | annotated | `GT..AG` | 0 | 0 | 0.098 | 0.6309 | `NT_033778.4:24763666-24765588` | 0.6309 | no | 0.9987 | `G2_DM` | 3028 | 0.9987 | 0.9987 | 0.9957 | 0.9974 | `G2_DM` | 0.9987 | yes | yes | `.` |
| `NT_033777.3:10255427-10260813` | Sirt6 | - | 5387 | annotated | `GT..AT` | 2 | 9 | 0.294 | 0.9523 | `NT_033778.4:7608458-7613608` | 0.9523 | yes | 0.9963 | `I_DM` | 5362 | 0.9954 | 0.9955 | 0.9991 | 0.9989 | `I_DM` | 0.9955 | yes | yes | `I_a_DM:0.99` |
| `NT_033777.3:21761178-21768516` | CG42335 | + | 7339 | annotated | `GT..CG` | 0 | 0 | 0.855 | 0.0000 | `.` | 0.0000 | no | 0.9993 | `MDG1_I` | 6449 | 0.8787 | 0.8790 | 0.9995 | 0.9776 | `MDG1_I` | 0.8790 | no | no | `MDG1-A_I:0.86,MDG1_LTR:0.12` |
| `NT_033777.3:23851113-23858726` | CG34355 | + | 7614 | annotated | `AG..CA` | 4 | 0 | 0.358 | 0.0000 | `.` | 0.0000 | no | 0.9992 | `Nomad_I` | 6574 | 0.8634 | 0.8637 | 0.9995 | 0.9992 | `Nomad_I` | 0.8637 | no | no | `Nomad_LTR:0.14` |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | + | 9129 | annotated | `GG..AG` | 2 | 4 | 1.000 | 0.9998 | `NC_004354.4:1737164-1746273` | 0.9977 | yes | 0.9974 | `Roo_I` | 8249 | 0.9036 | 0.9057 | 0.9868 | 0.9858 | `Roo_I` | 0.9057 | yes | yes | `.` |
| `NT_033777.3:29738315-29739728` | Gnpnat | + | 1414 | annotated | `GT..TG` | 0 | 8 | 0.273 | 0.0000 | `.` | 0.0000 | no | 0.9943 | `hobo` | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `hobo` | 0.9943 | yes | yes | `.` |

#### I3. Counts by the two columns that say `yes` or `no`, list `run004`

##### `covered_90_by_one_target`: one element (rows) against one other intron (columns), list `run004`

| One element / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 10 | 6 | 16 |
| `no` | 10 | 6 | 16 |
| total | 20 | 12 | 32 |

##### `spanned_90_by_one_target`: one element (rows) against one other intron (columns), list `run004`

| One element / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 10 | 6 | 16 |
| `no` | 10 | 6 | 16 |
| total | 20 | 12 | 32 |

##### Best element of each intron, list `run004`

| Best element | Introns | `covered_90_by_one_target` `yes` (elements) | `no` (elements) | `covered_90_by_one_target` `yes` (one other intron) | `other_targets` of the introns with `no` (elements) |
|---|---:|---:|---:|---:|---|
| `Roo_I` | 9 | 7 | 2 | 9 | `Roo_LTR:0.10`; `Roo_LTR:0.11` |
| `DM412_I` | 8 | 0 | 8 | 8 | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13`; `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13`; `Gypsy11_I:0.68,Tabor2_I:0.60,DM412B_LTR:0.13`; `Tabor2_I:0.15,DM412B_LTR:0.14` |
| `G2_DM` | 2 | 2 | 0 | 1 | . |
| `I_DM` | 2 | 2 | 0 | 2 | . |
| `Blastopia_I` | 1 | 0 | 1 | 0 | `Blastopia_LTR:0.11` |
| `Blood_I` | 1 | 0 | 1 | 0 | `Blood_LTR:0.11` |
| `DMRT1B` | 1 | 1 | 0 | 0 | . |
| `DOC` | 1 | 1 | 0 | 0 | . |
| `MDG1_I` | 1 | 0 | 1 | 0 | `MDG1-A_I:0.86,MDG1_LTR:0.12` |
| `Nomad_I` | 1 | 0 | 1 | 0 | `Nomad_LTR:0.14` |
| `ProtoP_A` | 1 | 1 | 0 | 0 | . |
| `Rover_DM_I` | 1 | 1 | 0 | 0 | . |
| `Springer_I` | 1 | 0 | 1 | 0 | `Gypsy3_I:0.80,Springer_LTR:0.11` |
| `Tirant_I` | 1 | 0 | 1 | 0 | `Tirant_b-I:0.53,Tirant_LTR:0.11` |
| `hobo` | 1 | 1 | 0 | 0 | . |

##### The 6 introns with `no` in `covered_90_by_one_target` for the elements and for the other introns, list `run004`

| Intron | Genes | Length | Elements: `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `other_targets` | Other introns: `covered` |
|---|---|---:|---:|---|---:|---:|---|---:|
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9993 | `Springer_I` | 6700 | 0.8919 | `Gypsy3_I:0.80,Springer_LTR:0.11` | 0.0000 |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9990 | `Blastopia_I` | 4477 | 0.8895 | `Blastopia_LTR:0.11` | 0.0000 |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `Blood_I` | 6612 | 0.8879 | `Blood_LTR:0.11` | 0.0000 |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `Tirant_I` | 6978 | 0.8924 | `Tirant_b-I:0.53,Tirant_LTR:0.11` | 0.0000 |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9993 | `MDG1_I` | 6449 | 0.8787 | `MDG1-A_I:0.86,MDG1_LTR:0.12` | 0.0000 |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9992 | `Nomad_I` | 6574 | 0.8634 | `Nomad_LTR:0.14` | 0.0000 |

Not asked for by the specification: of the 32 introns of list `run004`, 32 have ten times `covered_bases` at least nine times `length` in `elements.tsv`, which is 90% of their bases opposite bases of the elements of the library taken together. Of the 16 introns with `no` in `covered_90_by_one_target`, 16 name a record that ends in `_LTR` among their `other_targets`. **[ran]**

### List `k11_w3`: the places of this run, `k11_w3`

#### I1. `introns/k11_w3.a4.at_ref.introns.json`, as it is

```json
{
  "alleles": "alleles/k11_w3/a4.at_ref.alleles.tsv",
  "legacy": false,
  "places": 31,
  "introns": 32,
  "links": 46,
  "links_by_match": {
    "annotated": 44,
    "shifted": 2,
    "elsewhere": 0
  },
  "introns_by_match": {
    "annotated": 30,
    "shifted": 2
  },
  "places_by_note": {
    ".": 31
  }
}
```

#### I1. `introns/k11_w3.a4.at_ref.places.tsv`, whole

| `place_id` | `at_annotated_gene` | `members` | `introns` | `links` | `annotated` | `shifted` | `elsewhere` | `names` | `note` |
|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:916271-918794 | yes | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057408.6:1;NM_206600.3:1;NM_206601.3:1 | 2 | 6 | 2 | 0 | 0 | NC_004354.4:1033402-1040981,NC_004354.4:1033408-1040986 | . |
| a4:CM090839.1:1602826-1604348 | yes | NM_001169168.2:6;NM_001169169.2:6 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:1737164-1746273 | . |
| a4:CM090839.1:10110537-10112346 | yes | NM_078550.4:6;NM_167223.3:7 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:10267358-10276454 | . |
| a4:CM090839.1:10185271-10186351 | yes | NM_001316627.1:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:10348855-10356366 | . |
| a4:CM090839.1:15066577-15067564 | yes | NM_132762.4:6;NM_167424.2:6 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:15034141-15041615 | . |
| a4:CM090839.1:17281263-17283059 | yes | NM_001347807.1:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:17195254-17200286 | . |
| a4:CM090839.1:19255525-19256320 | yes | NM_133124.4:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:19136606-19143472 | . |
| a4:CM090840.1:387928-390832 | yes | NM_205884.3:17 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:347937-355383 | . |
| a4:CM090840.1:6480178-6480476 | yes | NM_001298742.1:9 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:6426912-6445118 | . |
| a4:CM090840.1:10909572-10909903 | yes | NR_073756.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:10862902-10864461 | . |
| a4:CM090840.1:20684756-20687131 | no | NM_001259179.2:7 | 1 | 1 | 0 | 1 | 0 | NT_033779.5:20740301-20748119 | . |
| a4:CM090841.1:7527852-7527972 | no | NM_136457.6:1 | 1 | 1 | 0 | 1 | 0 | NT_033778.4:7608458-7613608 | . |
| a4:CM090841.1:12689644-12691436 | yes | NR_124529.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:12789350-12797654 | . |
| a4:CM090841.1:14420709-14423548 | yes | NM_206111.3:4 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:14497445-14498557 | . |
| a4:CM090841.1:23505360-23505952 | yes | NM_001299840.1:3;NM_079100.3:3 | 1 | 2 | 1 | 0 | 0 | NT_033778.4:23529627-23537148 | . |
| a4:CM090841.1:24144034-24146054 | yes | NM_001014547.4:6;NM_001169815.3:6;NM_001169818.3:6 | 1 | 3 | 1 | 0 | 0 | NT_033778.4:24177292-24184722 | . |
| a4:CM090841.1:24704860-24705494 | yes | NM_138119.7:1 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:24763666-24765588 | . |
| a4:CM090842.1:7876088-7877159 | yes | NM_001300046.1:13 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:7916885-7926002 | . |
| a4:CM090842.1:9022586-9023140 | yes | NM_001169922.3:6;NM_140031.3:6 | 1 | 2 | 1 | 0 | 0 | NT_037436.4:9076979-9084485 | . |
| a4:CM090842.1:9077364-9078162 | yes | NM_168320.2:1 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:9130609-9134316 | . |
| a4:CM090842.1:11519850-11520591 | yes | NM_206324.4:1 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:11564833-11572404 | . |
| a4:CM090842.1:13530541-13538881 | yes | NM_001202166.4:12 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:13525211-13532953 | . |
| a4:CM090842.1:16946103-16946390 | yes | NM_001347747.1:3 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:16945780-16954879 | . |
| a4:CM090842.1:21258024-21260262 | yes | NM_079475.3:2 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:21306199-21315305 | . |
| a4:CM090842.1:22794779-22795356 | yes | NM_176391.4:3 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:22866035-22867115 | . |
| a4:CM090843.1:10162231-10162765 | yes | NM_001104237.2:4 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:8101814-8104845 | . |
| a4:CM090843.1:12264529-12265642 | yes | NM_141733.3:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:10255427-10260813 | . |
| a4:CM090843.1:23938387-23939505 | yes | NM_169967.3:5 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:21761178-21768516 | . |
| a4:CM090843.1:26042045-26044412 | yes | NM_001104419.6:13;NM_001260340.3:14;NM_001300559.2:14;NM_001316615.1:13 | 1 | 4 | 1 | 0 | 0 | NT_033777.3:23851113-23858726 | . |
| a4:CM090843.1:28070532-28072051 | yes | NM_143177.4:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:25832743-25841871 | . |
| a4:CM090843.1:31894542-31894832 | yes | NM_001276150.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:29738315-29739728 | . |

#### I1. Lines of `introns/k11_w3.a4.at_ref.links.tsv` whose `match` is not `annotated`: 2 of 46

| `place_id` | `transcript_id` | `junction_index` | `gene_id` | `intron` | `contig` | `first` | `last` | `strand` | `match` | `annotated_contig` | `annotated_start` | `annotated_end` | `annotated_strand` | `start_difference` | `end_difference` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090840.1:20684756-20687131 | NM_001259179.2 | 7 | Dmel_CG2637 | NT_033779.5:20740301-20748119 | NT_033779.5 | 20740301 | 20748119 | + | shifted | NT_033779.5 | 20740299 | 20748119 | + | 2 | 0 |
| a4:CM090841.1:7527852-7527972 | NM_136457.6 | 1 | Dmel_CG1358 | NT_033778.4:7608458-7613608 | NT_033778.4 | 7608458 | 7613608 | - | shifted | NT_033778.4 | 7608459 | 7613608 | - | -1 | 0 |

#### I1. Lines of `introns/k11_w3.a4.at_ref.links.tsv` of `CG2637` and `CG1358`: 2

| `place_id` | `transcript_id` | `junction_index` | `gene_id` | `intron` | `contig` | `first` | `last` | `strand` | `match` | `annotated_contig` | `annotated_start` | `annotated_end` | `annotated_strand` | `start_difference` | `end_difference` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090840.1:20684756-20687131 | NM_001259179.2 | 7 | Dmel_CG2637 | NT_033779.5:20740301-20748119 | NT_033779.5 | 20740301 | 20748119 | + | shifted | NT_033779.5 | 20740299 | 20748119 | + | 2 | 0 |
| a4:CM090841.1:7527852-7527972 | NM_136457.6 | 1 | Dmel_CG1358 | NT_033778.4:7608458-7613608 | NT_033778.4 | 7608458 | 7613608 | - | shifted | NT_033778.4 | 7608459 | 7613608 | - | -1 | 0 |

| Place | `at_annotated_gene` | `members` | `introns` | `links` | `annotated` | `shifted` | `elsewhere` | `note` |
|---|---|---|---|---|---|---|---|---|
| `a4:CM090840.1:20684756-20687131` | no | NM_001259179.2:7 | 1 | 1 | 0 | 1 | 0 | . |
| `a4:CM090841.1:7527852-7527972` | no | NM_136457.6:1 | 1 | 1 | 0 | 1 | 0 | . |

#### I2. One row per intron, list `k11_w3`: 32 introns

| Intron | Genes | Strands | Length | `match` | `ends` | `repeat_before` | `repeat_after` | `lowercase` | Other introns: `covered` | Best other intron | Its `best_target_covered` | `covered_90_by_one_target` (introns) | Elements: `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` (elements) | `spanned_90_by_one_target` (elements) | `other_targets` (elements) |
|---|---|---|---:|---|---|---:|---:|---:|---:|---|---:|---|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | + | 7580 | annotated | `AT..AC` | 0 | 5 | 0.781 | 0.9996 | `NC_004354.4:1033408-1040986` | 0.9993 | yes | 0.9894 | `DM412_I` | 6539 | 0.8627 | 0.8631 | 0.9988 | 0.9982 | `DM412_I` | 0.8631 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NC_004354.4:1033408-1040986` | su(w[a]) | + | 7579 | annotated | `GT..AG` | 0 | 0 | 0.782 | 0.9997 | `NC_004354.4:1033402-1040981` | 0.9997 | yes | 0.9896 | `DM412_I` | 6539 | 0.8628 | 0.8632 | 0.9988 | 0.9982 | `DM412_I` | 0.8632 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NC_004354.4:1737164-1746273` | Scgdelta | - | 9110 | annotated | `GT..AG` | 0 | 0 | 1.000 | 0.9999 | `NT_033777.3:25832743-25841871` | 0.9998 | yes | 0.9996 | `Roo_I` | 8250 | 0.9056 | 0.9057 | 0.9863 | 0.9876 | `Roo_I` | 0.9057 | yes | yes | `.` |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | - | 9097 | annotated | `CT..CA` | 6 | 0 | 1.000 | 0.9996 | `NT_037436.4:16945780-16954879` | 0.9993 | yes | 0.9993 | `Roo_I` | 8235 | 0.9052 | 0.9054 | 0.9863 | 0.9858 | `Roo_I` | 0.9054 | yes | yes | `.` |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | - | 7512 | annotated | `AT..AC` | 0 | 0 | 0.085 | 0.0000 | `.` | 0.0000 | no | 0.9993 | `Springer_I` | 6700 | 0.8919 | 0.8919 | 0.9979 | 0.9932 | `Springer_I` | 0.8919 | no | no | `Gypsy3_I:0.80,Springer_LTR:0.11` |
| `NC_004354.4:15034141-15041615` | be | + | 7475 | annotated | `GT..AG` | 2 | 0 | 0.323 | 0.0000 | `.` | 0.0000 | no | 0.9992 | `Rover_DM_I` | 6736 | 0.9011 | 0.9011 | 0.9991 | 0.9754 | `Rover_DM_I` | 0.9011 | yes | yes | `Rover2_DM-I:0.39` |
| `NC_004354.4:17195254-17200286` | baz | + | 5033 | annotated | `AT..AC` | 1 | 6 | 0.148 | 0.0000 | `.` | 0.0000 | no | 0.9990 | `Blastopia_I` | 4477 | 0.8895 | 0.8895 | 0.9652 | 0.9761 | `Blastopia_I` | 0.8895 | no | no | `Blastopia_LTR:0.11` |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | - | 6867 | annotated | `GT..AG` | 0 | 0 | 0.762 | 0.9994 | `NT_033778.4:23529627-23537148` | 0.9987 | yes | 0.9987 | `DM412_I` | 5896 | 0.8586 | 0.8592 | 0.9990 | 0.9001 | `DM412_I` | 0.8592 | no | no | `Tabor2_I:0.15,DM412B_LTR:0.14` |
| `NT_033779.5:347937-355383` | Plc21C | + | 7447 | annotated | `AT..CA` | 0 | 4 | 0.523 | 0.0000 | `.` | 0.0000 | no | 0.9950 | `Blood_I` | 6612 | 0.8879 | 0.8880 | 0.9997 | 0.9995 | `Blood_I` | 0.8880 | no | no | `Blood_LTR:0.11` |
| `NT_033779.5:6426912-6445118` | Acox3 | - | 18207 | annotated | `AC..AC` | 6 | 0 | 1.000 | 0.9997 | `NC_004354.4:1737164-1746273` | 0.9996 | yes | 0.9996 | `Roo_I` | 16491 | 0.9058 | 0.9058 | 0.9862 | 0.9867 | `Roo_I` | 0.9058 | yes | yes | `.` |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | - | 1560 | annotated | `GC..AG` | 1 | 1 | 0.966 | 0.0000 | `.` | 0.0000 | no | 0.9788 | `DMRT1B` | 1527 | 0.9788 | 0.9788 | 0.9941 | 0.9948 | `DMRT1B` | 0.9788 | yes | yes | `.` |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | + | 7819 | shifted | `GG..CT` | 0 | 0 | 0.326 | 0.0000 | `.` | 0.0000 | no | 0.9996 | `Tirant_I` | 6978 | 0.8924 | 0.8926 | 0.9976 | 0.9135 | `Tirant_I` | 0.8926 | no | no | `Tirant_b-I:0.53,Tirant_LTR:0.11` |
| `NT_033778.4:7608458-7613608` | HisT | - | 5151 | shifted | `GC..AG` | 0 | 0 | 0.285 | 0.9953 | `NT_033777.3:10255427-10260813` | 0.9953 | yes | 0.9977 | `I_DM` | 5139 | 0.9977 | 0.9977 | 0.9988 | 0.9996 | `I_DM` | 0.9977 | yes | yes | `I_a_DM:0.99` |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | - | 8305 | annotated | `TG..CA` | 2 | 0 | 1.000 | 1.0000 | `NC_004354.4:1737164-1746273` | 1.0000 | yes | 0.9999 | `Roo_I` | 7448 | 0.8968 | 0.8969 | 0.9863 | 0.8916 | `Roo_I` | 0.8969 | no | no | `Roo_LTR:0.10` |
| `NT_033778.4:14497445-14498557` | Cpsf160 | - | 1113 | annotated | `GG..TT` | 9 | 0 | 0.992 | 0.0000 | `.` | 0.0000 | no | 0.9919 | `ProtoP_A` | 1104 | 0.9919 | 0.9928 | 0.9737 | 0.9764 | `ProtoP_A` | 0.9928 | yes | yes | `ProtoP:0.92,ProtoP_B:0.91` |
| `NT_033778.4:23529627-23537148` | bw | - | 7522 | annotated | `GT..AG` | 1 | 1 | 0.781 | 0.9999 | `NC_004354.4:1033402-1040981` | 0.9977 | yes | 0.9972 | `DM412_I` | 6539 | 0.8693 | 0.8717 | 0.9989 | 0.9960 | `DM412_I` | 0.8717 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_033778.4:24177292-24184722` | Nop60B | + | 7431 | annotated | `GT..AT` | 1 | 0 | 0.778 | 0.9997 | `NC_004354.4:1033402-1040981` | 0.9993 | yes | 0.9991 | `DM412_I` | 6463 | 0.8697 | 0.8700 | 0.9988 | 0.9867 | `DM412_I` | 0.8700 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_033778.4:24763666-24765588` | CG3894 | + | 1923 | annotated | `GG..AG` | 6 | 3 | 0.166 | 0.9948 | `NT_033777.3:8101814-8104845` | 0.9948 | yes | 0.9932 | `G2_DM` | 1910 | 0.9932 | 0.9932 | 0.9921 | 0.9937 | `G2_DM` | 0.9932 | yes | yes | `.` |
| `NT_037436.4:7916885-7926002` | syd | - | 9118 | annotated | `AT..AC` | 6 | 2 | 0.999 | 0.9996 | `NC_004354.4:1737164-1746273` | 0.9979 | yes | 0.9976 | `Roo_I` | 8241 | 0.9038 | 0.9056 | 0.9863 | 0.9847 | `Roo_I` | 0.9056 | yes | yes | `.` |
| `NT_037436.4:9076979-9084485` | teq | + | 7507 | annotated | `TT..AG` | 2 | 4 | 0.780 | 0.9999 | `NT_037436.4:11564833-11572404` | 0.9999 | yes | 0.9907 | `DM412_I` | 6475 | 0.8625 | 0.8625 | 0.9988 | 0.9888 | `DM412_I` | 0.8625 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_037436.4:9130609-9134316` | bol | - | 3708 | annotated | `AT..AC` | 1 | 1 | 0.965 | 1.0000 | `NC_004354.4:1033402-1040981` | 1.0000 | yes | 0.9911 | `DM412_I` | 3201 | 0.8633 | 0.8633 | 0.9984 | 0.9988 | `DM412_I` | 0.8633 | no | no | `Gypsy11_I:0.68,Tabor2_I:0.60,DM412B_LTR:0.13` |
| `NT_037436.4:11564833-11572404` | CG33267 | + | 7572 | annotated | `AT..AG` | 5 | 3 | 0.784 | 0.9999 | `NC_004354.4:1033402-1040981` | 0.9993 | yes | 0.9905 | `DM412_I` | 6538 | 0.8634 | 0.8634 | 0.9989 | 0.9986 | `DM412_I` | 0.8634 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NT_037436.4:13525211-13532953` | bru3 | - | 7743 | annotated | `GT..AG` | 4 | 2 | 1.000 | 0.9995 | `NT_033777.3:25832743-25841871` | 0.9994 | yes | 0.9994 | `Roo_I` | 6882 | 0.8888 | 0.8888 | 0.9843 | 0.8223 | `Roo_I` | 0.8888 | no | no | `Roo_LTR:0.11` |
| `NT_037436.4:16945780-16954879` | Obp73a | + | 9100 | annotated | `GT..AT` | 2 | 4 | 1.000 | 0.9997 | `NC_004354.4:1737164-1746273` | 0.9992 | yes | 0.9992 | `Roo_I` | 8237 | 0.9052 | 0.9052 | 0.9857 | 0.9856 | `Roo_I` | 0.9052 | yes | yes | `.` |
| `NT_037436.4:21306199-21315305` | Pc | - | 9107 | annotated | `GT..AG` | 0 | 0 | 0.996 | 0.9996 | `NT_037436.4:7916885-7926002` | 0.9984 | yes | 0.9978 | `Roo_I` | 8231 | 0.9038 | 0.9053 | 0.9859 | 0.9834 | `Roo_I` | 0.9053 | yes | yes | `.` |
| `NT_037436.4:22866035-22867115` | CG33170 | + | 1081 | annotated | `GT..TG` | 0 | 0 | 1.000 | 0.0000 | `.` | 0.0000 | no | 0.9898 | `DOC` | 1070 | 0.9898 | 0.9935 | 0.9981 | 0.9944 | `DOC` | 0.9935 | yes | yes | `.` |
| `NT_033777.3:8101814-8104845` | CG7900 | + | 3032 | annotated | `GT..AG` | 0 | 0 | 0.098 | 0.6309 | `NT_033778.4:24763666-24765588` | 0.6309 | no | 0.9987 | `G2_DM` | 3028 | 0.9987 | 0.9987 | 0.9957 | 0.9974 | `G2_DM` | 0.9987 | yes | yes | `.` |
| `NT_033777.3:10255427-10260813` | Sirt6 | - | 5387 | annotated | `GT..AT` | 2 | 9 | 0.294 | 0.9523 | `NT_033778.4:7608458-7613608` | 0.9523 | yes | 0.9963 | `I_DM` | 5362 | 0.9954 | 0.9955 | 0.9991 | 0.9989 | `I_DM` | 0.9955 | yes | yes | `I_a_DM:0.99` |
| `NT_033777.3:21761178-21768516` | CG42335 | + | 7339 | annotated | `GT..CG` | 0 | 0 | 0.855 | 0.0000 | `.` | 0.0000 | no | 0.9993 | `MDG1_I` | 6449 | 0.8787 | 0.8790 | 0.9995 | 0.9776 | `MDG1_I` | 0.8790 | no | no | `MDG1-A_I:0.86,MDG1_LTR:0.12` |
| `NT_033777.3:23851113-23858726` | CG34355 | + | 7614 | annotated | `AG..CA` | 4 | 0 | 0.358 | 0.0000 | `.` | 0.0000 | no | 0.9992 | `Nomad_I` | 6574 | 0.8634 | 0.8637 | 0.9995 | 0.9992 | `Nomad_I` | 0.8637 | no | no | `Nomad_LTR:0.14` |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | + | 9129 | annotated | `GG..AG` | 2 | 4 | 1.000 | 0.9998 | `NC_004354.4:1737164-1746273` | 0.9977 | yes | 0.9974 | `Roo_I` | 8249 | 0.9036 | 0.9057 | 0.9868 | 0.9858 | `Roo_I` | 0.9057 | yes | yes | `.` |
| `NT_033777.3:29738315-29739728` | Gnpnat | + | 1414 | annotated | `GT..TG` | 0 | 8 | 0.273 | 0.0000 | `.` | 0.0000 | no | 0.9943 | `hobo` | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `hobo` | 0.9943 | yes | yes | `.` |

#### I3. Counts by the two columns that say `yes` or `no`, list `k11_w3`

##### `covered_90_by_one_target`: one element (rows) against one other intron (columns), list `k11_w3`

| One element / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 10 | 6 | 16 |
| `no` | 10 | 6 | 16 |
| total | 20 | 12 | 32 |

##### `spanned_90_by_one_target`: one element (rows) against one other intron (columns), list `k11_w3`

| One element / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 10 | 6 | 16 |
| `no` | 10 | 6 | 16 |
| total | 20 | 12 | 32 |

##### Best element of each intron, list `k11_w3`

| Best element | Introns | `covered_90_by_one_target` `yes` (elements) | `no` (elements) | `covered_90_by_one_target` `yes` (one other intron) | `other_targets` of the introns with `no` (elements) |
|---|---:|---:|---:|---:|---|
| `Roo_I` | 9 | 7 | 2 | 9 | `Roo_LTR:0.10`; `Roo_LTR:0.11` |
| `DM412_I` | 8 | 0 | 8 | 8 | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13`; `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13`; `Gypsy11_I:0.68,Tabor2_I:0.60,DM412B_LTR:0.13`; `Tabor2_I:0.15,DM412B_LTR:0.14` |
| `G2_DM` | 2 | 2 | 0 | 1 | . |
| `I_DM` | 2 | 2 | 0 | 2 | . |
| `Blastopia_I` | 1 | 0 | 1 | 0 | `Blastopia_LTR:0.11` |
| `Blood_I` | 1 | 0 | 1 | 0 | `Blood_LTR:0.11` |
| `DMRT1B` | 1 | 1 | 0 | 0 | . |
| `DOC` | 1 | 1 | 0 | 0 | . |
| `MDG1_I` | 1 | 0 | 1 | 0 | `MDG1-A_I:0.86,MDG1_LTR:0.12` |
| `Nomad_I` | 1 | 0 | 1 | 0 | `Nomad_LTR:0.14` |
| `ProtoP_A` | 1 | 1 | 0 | 0 | . |
| `Rover_DM_I` | 1 | 1 | 0 | 0 | . |
| `Springer_I` | 1 | 0 | 1 | 0 | `Gypsy3_I:0.80,Springer_LTR:0.11` |
| `Tirant_I` | 1 | 0 | 1 | 0 | `Tirant_b-I:0.53,Tirant_LTR:0.11` |
| `hobo` | 1 | 1 | 0 | 0 | . |

##### The 6 introns with `no` in `covered_90_by_one_target` for the elements and for the other introns, list `k11_w3`

| Intron | Genes | Length | Elements: `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `other_targets` | Other introns: `covered` |
|---|---|---:|---:|---|---:|---:|---|---:|
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9993 | `Springer_I` | 6700 | 0.8919 | `Gypsy3_I:0.80,Springer_LTR:0.11` | 0.0000 |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9990 | `Blastopia_I` | 4477 | 0.8895 | `Blastopia_LTR:0.11` | 0.0000 |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `Blood_I` | 6612 | 0.8879 | `Blood_LTR:0.11` | 0.0000 |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `Tirant_I` | 6978 | 0.8924 | `Tirant_b-I:0.53,Tirant_LTR:0.11` | 0.0000 |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9993 | `MDG1_I` | 6449 | 0.8787 | `MDG1-A_I:0.86,MDG1_LTR:0.12` | 0.0000 |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9992 | `Nomad_I` | 6574 | 0.8634 | `Nomad_LTR:0.14` | 0.0000 |

Not asked for by the specification: of the 32 introns of list `k11_w3`, 32 have ten times `covered_bases` at least nine times `length` in `elements.tsv`, which is 90% of their bases opposite bases of the elements of the library taken together. Of the 16 introns with `no` in `covered_90_by_one_target`, 16 name a record that ends in `_LTR` among their `other_targets`. **[ran]**

### List `k13_w5`: the places of this run, `k13_w5`

#### I1. `introns/k13_w5.a4.at_ref.introns.json`, as it is

```json
{
  "alleles": "alleles/k13_w5/a4.at_ref.alleles.tsv",
  "legacy": false,
  "places": 32,
  "introns": 33,
  "links": 47,
  "links_by_match": {
    "annotated": 45,
    "shifted": 2,
    "elsewhere": 0
  },
  "introns_by_match": {
    "annotated": 31,
    "shifted": 2
  },
  "places_by_note": {
    ".": 32
  }
}
```

#### I1. `introns/k13_w5.a4.at_ref.places.tsv`, whole

| `place_id` | `at_annotated_gene` | `members` | `introns` | `links` | `annotated` | `shifted` | `elsewhere` | `names` | `note` |
|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:916271-918794 | yes | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057408.6:1;NM_206600.3:1;NM_206601.3:1 | 2 | 6 | 2 | 0 | 0 | NC_004354.4:1033402-1040981,NC_004354.4:1033408-1040986 | . |
| a4:CM090839.1:1602826-1604348 | yes | NM_001169168.2:6;NM_001169169.2:6 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:1737164-1746273 | . |
| a4:CM090839.1:10110537-10112346 | yes | NM_078550.4:6;NM_167223.3:7 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:10267358-10276454 | . |
| a4:CM090839.1:10185271-10186351 | yes | NM_001316627.1:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:10348855-10356366 | . |
| a4:CM090839.1:15066577-15067564 | yes | NM_132762.4:6;NM_167424.2:6 | 1 | 2 | 1 | 0 | 0 | NC_004354.4:15034141-15041615 | . |
| a4:CM090839.1:17281263-17283059 | yes | NM_001347807.1:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:17195254-17200286 | . |
| a4:CM090839.1:19255525-19256320 | yes | NM_133124.4:7 | 1 | 1 | 1 | 0 | 0 | NC_004354.4:19136606-19143472 | . |
| a4:CM090840.1:387928-390832 | yes | NM_205884.3:17 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:347937-355383 | . |
| a4:CM090840.1:6480178-6480476 | yes | NM_001298742.1:9 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:6426912-6445118 | . |
| a4:CM090840.1:10909572-10909903 | yes | NR_073756.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:10862902-10864461 | . |
| a4:CM090840.1:20684756-20687131 | no | NM_001259179.2:7 | 1 | 1 | 0 | 1 | 0 | NT_033779.5:20740301-20748119 | . |
| a4:CM090840.1:22381078-22383417 | yes | NM_136285.3:1 | 1 | 1 | 1 | 0 | 0 | NT_033779.5:21981737-21990848 | . |
| a4:CM090841.1:7527852-7527972 | no | NM_136457.6:1 | 1 | 1 | 0 | 1 | 0 | NT_033778.4:7608458-7613608 | . |
| a4:CM090841.1:12689644-12691436 | yes | NR_124529.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:12789350-12797654 | . |
| a4:CM090841.1:14420709-14423548 | yes | NM_206111.3:4 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:14497445-14498557 | . |
| a4:CM090841.1:23505360-23505952 | yes | NM_001299840.1:3;NM_079100.3:3 | 1 | 2 | 1 | 0 | 0 | NT_033778.4:23529627-23537148 | . |
| a4:CM090841.1:24144034-24146054 | yes | NM_001014547.4:6;NM_001169815.3:6;NM_001169818.3:6 | 1 | 3 | 1 | 0 | 0 | NT_033778.4:24177292-24184722 | . |
| a4:CM090841.1:24704860-24705494 | yes | NM_138119.7:1 | 1 | 1 | 1 | 0 | 0 | NT_033778.4:24763666-24765588 | . |
| a4:CM090842.1:7876088-7877159 | yes | NM_001300046.1:13 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:7916885-7926002 | . |
| a4:CM090842.1:9022586-9023140 | yes | NM_001169922.3:6;NM_140031.3:6 | 1 | 2 | 1 | 0 | 0 | NT_037436.4:9076979-9084485 | . |
| a4:CM090842.1:9077364-9078162 | yes | NM_168320.2:1 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:9130609-9134316 | . |
| a4:CM090842.1:11519850-11520591 | yes | NM_206324.4:1 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:11564833-11572404 | . |
| a4:CM090842.1:13530541-13538881 | yes | NM_001202166.4:12 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:13525211-13532953 | . |
| a4:CM090842.1:16946103-16946390 | yes | NM_001347747.1:3 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:16945780-16954879 | . |
| a4:CM090842.1:21258024-21260262 | yes | NM_079475.3:2 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:21306199-21315305 | . |
| a4:CM090842.1:22794779-22795356 | yes | NM_176391.4:3 | 1 | 1 | 1 | 0 | 0 | NT_037436.4:22866035-22867115 | . |
| a4:CM090843.1:10162231-10162765 | yes | NM_001104237.2:4 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:8101814-8104845 | . |
| a4:CM090843.1:12264529-12265642 | yes | NM_141733.3:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:10255427-10260813 | . |
| a4:CM090843.1:23938387-23939505 | yes | NM_169967.3:5 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:21761178-21768516 | . |
| a4:CM090843.1:26042045-26044412 | yes | NM_001104419.6:13;NM_001260340.3:14;NM_001300559.2:14;NM_001316615.1:13 | 1 | 4 | 1 | 0 | 0 | NT_033777.3:23851113-23858726 | . |
| a4:CM090843.1:28070532-28072051 | yes | NM_143177.4:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:25832743-25841871 | . |
| a4:CM090843.1:31894542-31894832 | yes | NM_001276150.1:1 | 1 | 1 | 1 | 0 | 0 | NT_033777.3:29738315-29739728 | . |

#### I1. Lines of `introns/k13_w5.a4.at_ref.links.tsv` whose `match` is not `annotated`: 2 of 47

| `place_id` | `transcript_id` | `junction_index` | `gene_id` | `intron` | `contig` | `first` | `last` | `strand` | `match` | `annotated_contig` | `annotated_start` | `annotated_end` | `annotated_strand` | `start_difference` | `end_difference` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090840.1:20684756-20687131 | NM_001259179.2 | 7 | Dmel_CG2637 | NT_033779.5:20740301-20748119 | NT_033779.5 | 20740301 | 20748119 | + | shifted | NT_033779.5 | 20740299 | 20748119 | + | 2 | 0 |
| a4:CM090841.1:7527852-7527972 | NM_136457.6 | 1 | Dmel_CG1358 | NT_033778.4:7608458-7613608 | NT_033778.4 | 7608458 | 7613608 | - | shifted | NT_033778.4 | 7608459 | 7613608 | - | -1 | 0 |

#### I1. Lines of `introns/k13_w5.a4.at_ref.links.tsv` of `CG2637` and `CG1358`: 2

| `place_id` | `transcript_id` | `junction_index` | `gene_id` | `intron` | `contig` | `first` | `last` | `strand` | `match` | `annotated_contig` | `annotated_start` | `annotated_end` | `annotated_strand` | `start_difference` | `end_difference` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090840.1:20684756-20687131 | NM_001259179.2 | 7 | Dmel_CG2637 | NT_033779.5:20740301-20748119 | NT_033779.5 | 20740301 | 20748119 | + | shifted | NT_033779.5 | 20740299 | 20748119 | + | 2 | 0 |
| a4:CM090841.1:7527852-7527972 | NM_136457.6 | 1 | Dmel_CG1358 | NT_033778.4:7608458-7613608 | NT_033778.4 | 7608458 | 7613608 | - | shifted | NT_033778.4 | 7608459 | 7613608 | - | -1 | 0 |

| Place | `at_annotated_gene` | `members` | `introns` | `links` | `annotated` | `shifted` | `elsewhere` | `note` |
|---|---|---|---|---|---|---|---|---|
| `a4:CM090840.1:20684756-20687131` | no | NM_001259179.2:7 | 1 | 1 | 0 | 1 | 0 | . |
| `a4:CM090841.1:7527852-7527972` | no | NM_136457.6:1 | 1 | 1 | 0 | 1 | 0 | . |

#### I2. One row per intron, list `k13_w5`: 33 introns

| Intron | Genes | Strands | Length | `match` | `ends` | `repeat_before` | `repeat_after` | `lowercase` | Other introns: `covered` | Best other intron | Its `best_target_covered` | `covered_90_by_one_target` (introns) | Elements: `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` (elements) | `spanned_90_by_one_target` (elements) | `other_targets` (elements) |
|---|---|---|---:|---|---|---:|---:|---:|---:|---|---:|---|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | + | 7580 | annotated | `AT..AC` | 0 | 5 | 0.781 | 0.9996 | `NC_004354.4:1033408-1040986` | 0.9993 | yes | 0.9894 | `DM412_I` | 6539 | 0.8627 | 0.8631 | 0.9988 | 0.9982 | `DM412_I` | 0.8631 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NC_004354.4:1033408-1040986` | su(w[a]) | + | 7579 | annotated | `GT..AG` | 0 | 0 | 0.782 | 0.9997 | `NC_004354.4:1033402-1040981` | 0.9997 | yes | 0.9896 | `DM412_I` | 6539 | 0.8628 | 0.8632 | 0.9988 | 0.9982 | `DM412_I` | 0.8632 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NC_004354.4:1737164-1746273` | Scgdelta | - | 9110 | annotated | `GT..AG` | 0 | 0 | 1.000 | 0.9999 | `NT_033777.3:25832743-25841871` | 0.9998 | yes | 0.9996 | `Roo_I` | 8250 | 0.9056 | 0.9057 | 0.9863 | 0.9876 | `Roo_I` | 0.9057 | yes | yes | `.` |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | - | 9097 | annotated | `CT..CA` | 6 | 0 | 1.000 | 0.9996 | `NT_037436.4:16945780-16954879` | 0.9993 | yes | 0.9993 | `Roo_I` | 8235 | 0.9052 | 0.9054 | 0.9863 | 0.9858 | `Roo_I` | 0.9054 | yes | yes | `.` |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | - | 7512 | annotated | `AT..AC` | 0 | 0 | 0.085 | 0.0000 | `.` | 0.0000 | no | 0.9993 | `Springer_I` | 6700 | 0.8919 | 0.8919 | 0.9979 | 0.9932 | `Springer_I` | 0.8919 | no | no | `Gypsy3_I:0.80,Springer_LTR:0.11` |
| `NC_004354.4:15034141-15041615` | be | + | 7475 | annotated | `GT..AG` | 2 | 0 | 0.323 | 0.0000 | `.` | 0.0000 | no | 0.9992 | `Rover_DM_I` | 6736 | 0.9011 | 0.9011 | 0.9991 | 0.9754 | `Rover_DM_I` | 0.9011 | yes | yes | `Rover2_DM-I:0.39` |
| `NC_004354.4:17195254-17200286` | baz | + | 5033 | annotated | `AT..AC` | 1 | 6 | 0.148 | 0.0000 | `.` | 0.0000 | no | 0.9990 | `Blastopia_I` | 4477 | 0.8895 | 0.8895 | 0.9652 | 0.9761 | `Blastopia_I` | 0.8895 | no | no | `Blastopia_LTR:0.11` |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | - | 6867 | annotated | `GT..AG` | 0 | 0 | 0.762 | 0.9994 | `NT_033778.4:23529627-23537148` | 0.9987 | yes | 0.9987 | `DM412_I` | 5896 | 0.8586 | 0.8592 | 0.9990 | 0.9001 | `DM412_I` | 0.8592 | no | no | `Tabor2_I:0.15,DM412B_LTR:0.14` |
| `NT_033779.5:347937-355383` | Plc21C | + | 7447 | annotated | `AT..CA` | 0 | 4 | 0.523 | 0.0000 | `.` | 0.0000 | no | 0.9950 | `Blood_I` | 6612 | 0.8879 | 0.8880 | 0.9997 | 0.9995 | `Blood_I` | 0.8880 | no | no | `Blood_LTR:0.11` |
| `NT_033779.5:6426912-6445118` | Acox3 | - | 18207 | annotated | `AC..AC` | 6 | 0 | 1.000 | 0.9997 | `NT_033779.5:21981737-21990848` | 0.9997 | yes | 0.9996 | `Roo_I` | 16491 | 0.9058 | 0.9058 | 0.9862 | 0.9867 | `Roo_I` | 0.9058 | yes | yes | `.` |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | - | 1560 | annotated | `GC..AG` | 1 | 1 | 0.966 | 0.0000 | `.` | 0.0000 | no | 0.9788 | `DMRT1B` | 1527 | 0.9788 | 0.9788 | 0.9941 | 0.9948 | `DMRT1B` | 0.9788 | yes | yes | `.` |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | + | 7819 | shifted | `GG..CT` | 0 | 0 | 0.326 | 0.0000 | `.` | 0.0000 | no | 0.9996 | `Tirant_I` | 6978 | 0.8924 | 0.8926 | 0.9976 | 0.9135 | `Tirant_I` | 0.8926 | no | no | `Tirant_b-I:0.53,Tirant_LTR:0.11` |
| `NT_033779.5:21981737-21990848` | CG2528 | - | 9112 | annotated | `GA..AG` | 5 | 3 | 1.000 | 0.9997 | `NT_033777.3:25832743-25841871` | 0.9996 | yes | 0.9992 | `Roo_I` | 8249 | 0.9053 | 0.9054 | 0.9864 | 0.9876 | `Roo_I` | 0.9054 | yes | yes | `.` |
| `NT_033778.4:7608458-7613608` | HisT | - | 5151 | shifted | `GC..AG` | 0 | 0 | 0.285 | 0.9953 | `NT_033777.3:10255427-10260813` | 0.9953 | yes | 0.9977 | `I_DM` | 5139 | 0.9977 | 0.9977 | 0.9988 | 0.9996 | `I_DM` | 0.9977 | yes | yes | `I_a_DM:0.99` |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | - | 8305 | annotated | `TG..CA` | 2 | 0 | 1.000 | 1.0000 | `NC_004354.4:1737164-1746273` | 1.0000 | yes | 0.9999 | `Roo_I` | 7448 | 0.8968 | 0.8969 | 0.9863 | 0.8916 | `Roo_I` | 0.8969 | no | no | `Roo_LTR:0.10` |
| `NT_033778.4:14497445-14498557` | Cpsf160 | - | 1113 | annotated | `GG..TT` | 9 | 0 | 0.992 | 0.0000 | `.` | 0.0000 | no | 0.9919 | `ProtoP_A` | 1104 | 0.9919 | 0.9928 | 0.9737 | 0.9764 | `ProtoP_A` | 0.9928 | yes | yes | `ProtoP:0.92,ProtoP_B:0.91` |
| `NT_033778.4:23529627-23537148` | bw | - | 7522 | annotated | `GT..AG` | 1 | 1 | 0.781 | 0.9999 | `NC_004354.4:1033402-1040981` | 0.9977 | yes | 0.9972 | `DM412_I` | 6539 | 0.8693 | 0.8717 | 0.9989 | 0.9960 | `DM412_I` | 0.8717 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_033778.4:24177292-24184722` | Nop60B | + | 7431 | annotated | `GT..AT` | 1 | 0 | 0.778 | 0.9997 | `NC_004354.4:1033402-1040981` | 0.9993 | yes | 0.9991 | `DM412_I` | 6463 | 0.8697 | 0.8700 | 0.9988 | 0.9867 | `DM412_I` | 0.8700 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_033778.4:24763666-24765588` | CG3894 | + | 1923 | annotated | `GG..AG` | 6 | 3 | 0.166 | 0.9948 | `NT_033777.3:8101814-8104845` | 0.9948 | yes | 0.9932 | `G2_DM` | 1910 | 0.9932 | 0.9932 | 0.9921 | 0.9937 | `G2_DM` | 0.9932 | yes | yes | `.` |
| `NT_037436.4:7916885-7926002` | syd | - | 9118 | annotated | `AT..AC` | 6 | 2 | 0.999 | 0.9996 | `NC_004354.4:1737164-1746273` | 0.9979 | yes | 0.9976 | `Roo_I` | 8241 | 0.9038 | 0.9056 | 0.9863 | 0.9847 | `Roo_I` | 0.9056 | yes | yes | `.` |
| `NT_037436.4:9076979-9084485` | teq | + | 7507 | annotated | `TT..AG` | 2 | 4 | 0.780 | 0.9999 | `NT_037436.4:11564833-11572404` | 0.9999 | yes | 0.9907 | `DM412_I` | 6475 | 0.8625 | 0.8625 | 0.9988 | 0.9888 | `DM412_I` | 0.8625 | no | no | `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13` |
| `NT_037436.4:9130609-9134316` | bol | - | 3708 | annotated | `AT..AC` | 1 | 1 | 0.965 | 1.0000 | `NC_004354.4:1033402-1040981` | 1.0000 | yes | 0.9911 | `DM412_I` | 3201 | 0.8633 | 0.8633 | 0.9984 | 0.9988 | `DM412_I` | 0.8633 | no | no | `Gypsy11_I:0.68,Tabor2_I:0.60,DM412B_LTR:0.13` |
| `NT_037436.4:11564833-11572404` | CG33267 | + | 7572 | annotated | `AT..AG` | 5 | 3 | 0.784 | 0.9999 | `NC_004354.4:1033402-1040981` | 0.9993 | yes | 0.9905 | `DM412_I` | 6538 | 0.8634 | 0.8634 | 0.9989 | 0.9986 | `DM412_I` | 0.8634 | no | no | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13` |
| `NT_037436.4:13525211-13532953` | bru3 | - | 7743 | annotated | `GT..AG` | 4 | 2 | 1.000 | 0.9995 | `NT_033777.3:25832743-25841871` | 0.9994 | yes | 0.9994 | `Roo_I` | 6882 | 0.8888 | 0.8888 | 0.9843 | 0.8223 | `Roo_I` | 0.8888 | no | no | `Roo_LTR:0.11` |
| `NT_037436.4:16945780-16954879` | Obp73a | + | 9100 | annotated | `GT..AT` | 2 | 4 | 1.000 | 0.9997 | `NC_004354.4:1737164-1746273` | 0.9992 | yes | 0.9992 | `Roo_I` | 8237 | 0.9052 | 0.9052 | 0.9857 | 0.9856 | `Roo_I` | 0.9052 | yes | yes | `.` |
| `NT_037436.4:21306199-21315305` | Pc | - | 9107 | annotated | `GT..AG` | 0 | 0 | 0.996 | 0.9996 | `NT_037436.4:7916885-7926002` | 0.9984 | yes | 0.9978 | `Roo_I` | 8231 | 0.9038 | 0.9053 | 0.9859 | 0.9834 | `Roo_I` | 0.9053 | yes | yes | `.` |
| `NT_037436.4:22866035-22867115` | CG33170 | + | 1081 | annotated | `GT..TG` | 0 | 0 | 1.000 | 0.0000 | `.` | 0.0000 | no | 0.9898 | `DOC` | 1070 | 0.9898 | 0.9935 | 0.9981 | 0.9944 | `DOC` | 0.9935 | yes | yes | `.` |
| `NT_033777.3:8101814-8104845` | CG7900 | + | 3032 | annotated | `GT..AG` | 0 | 0 | 0.098 | 0.6309 | `NT_033778.4:24763666-24765588` | 0.6309 | no | 0.9987 | `G2_DM` | 3028 | 0.9987 | 0.9987 | 0.9957 | 0.9974 | `G2_DM` | 0.9987 | yes | yes | `.` |
| `NT_033777.3:10255427-10260813` | Sirt6 | - | 5387 | annotated | `GT..AT` | 2 | 9 | 0.294 | 0.9523 | `NT_033778.4:7608458-7613608` | 0.9523 | yes | 0.9963 | `I_DM` | 5362 | 0.9954 | 0.9955 | 0.9991 | 0.9989 | `I_DM` | 0.9955 | yes | yes | `I_a_DM:0.99` |
| `NT_033777.3:21761178-21768516` | CG42335 | + | 7339 | annotated | `GT..CG` | 0 | 0 | 0.855 | 0.0000 | `.` | 0.0000 | no | 0.9993 | `MDG1_I` | 6449 | 0.8787 | 0.8790 | 0.9995 | 0.9776 | `MDG1_I` | 0.8790 | no | no | `MDG1-A_I:0.86,MDG1_LTR:0.12` |
| `NT_033777.3:23851113-23858726` | CG34355 | + | 7614 | annotated | `AG..CA` | 4 | 0 | 0.358 | 0.0000 | `.` | 0.0000 | no | 0.9992 | `Nomad_I` | 6574 | 0.8634 | 0.8637 | 0.9995 | 0.9992 | `Nomad_I` | 0.8637 | no | no | `Nomad_LTR:0.14` |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | + | 9129 | annotated | `GG..AG` | 2 | 4 | 1.000 | 0.9999 | `NC_004354.4:1737164-1746273` | 0.9977 | yes | 0.9974 | `Roo_I` | 8249 | 0.9036 | 0.9057 | 0.9868 | 0.9858 | `Roo_I` | 0.9057 | yes | yes | `.` |
| `NT_033777.3:29738315-29739728` | Gnpnat | + | 1414 | annotated | `GT..TG` | 0 | 8 | 0.273 | 0.0000 | `.` | 0.0000 | no | 0.9943 | `hobo` | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `hobo` | 0.9943 | yes | yes | `.` |

#### I3. Counts by the two columns that say `yes` or `no`, list `k13_w5`

##### `covered_90_by_one_target`: one element (rows) against one other intron (columns), list `k13_w5`

| One element / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 11 | 6 | 17 |
| `no` | 10 | 6 | 16 |
| total | 21 | 12 | 33 |

##### `spanned_90_by_one_target`: one element (rows) against one other intron (columns), list `k13_w5`

| One element / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 11 | 6 | 17 |
| `no` | 10 | 6 | 16 |
| total | 21 | 12 | 33 |

##### Best element of each intron, list `k13_w5`

| Best element | Introns | `covered_90_by_one_target` `yes` (elements) | `no` (elements) | `covered_90_by_one_target` `yes` (one other intron) | `other_targets` of the introns with `no` (elements) |
|---|---:|---:|---:|---:|---|
| `Roo_I` | 10 | 8 | 2 | 10 | `Roo_LTR:0.10`; `Roo_LTR:0.11` |
| `DM412_I` | 8 | 0 | 8 | 8 | `Gypsy11_I:0.33,Tabor2_I:0.29,DM412B_LTR:0.13`; `Gypsy11_I:0.34,Tabor2_I:0.30,DM412B_LTR:0.13`; `Gypsy11_I:0.68,Tabor2_I:0.60,DM412B_LTR:0.13`; `Tabor2_I:0.15,DM412B_LTR:0.14` |
| `G2_DM` | 2 | 2 | 0 | 1 | . |
| `I_DM` | 2 | 2 | 0 | 2 | . |
| `Blastopia_I` | 1 | 0 | 1 | 0 | `Blastopia_LTR:0.11` |
| `Blood_I` | 1 | 0 | 1 | 0 | `Blood_LTR:0.11` |
| `DMRT1B` | 1 | 1 | 0 | 0 | . |
| `DOC` | 1 | 1 | 0 | 0 | . |
| `MDG1_I` | 1 | 0 | 1 | 0 | `MDG1-A_I:0.86,MDG1_LTR:0.12` |
| `Nomad_I` | 1 | 0 | 1 | 0 | `Nomad_LTR:0.14` |
| `ProtoP_A` | 1 | 1 | 0 | 0 | . |
| `Rover_DM_I` | 1 | 1 | 0 | 0 | . |
| `Springer_I` | 1 | 0 | 1 | 0 | `Gypsy3_I:0.80,Springer_LTR:0.11` |
| `Tirant_I` | 1 | 0 | 1 | 0 | `Tirant_b-I:0.53,Tirant_LTR:0.11` |
| `hobo` | 1 | 1 | 0 | 0 | . |

##### The 6 introns with `no` in `covered_90_by_one_target` for the elements and for the other introns, list `k13_w5`

| Intron | Genes | Length | Elements: `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `other_targets` | Other introns: `covered` |
|---|---|---:|---:|---|---:|---:|---|---:|
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9993 | `Springer_I` | 6700 | 0.8919 | `Gypsy3_I:0.80,Springer_LTR:0.11` | 0.0000 |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9990 | `Blastopia_I` | 4477 | 0.8895 | `Blastopia_LTR:0.11` | 0.0000 |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `Blood_I` | 6612 | 0.8879 | `Blood_LTR:0.11` | 0.0000 |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `Tirant_I` | 6978 | 0.8924 | `Tirant_b-I:0.53,Tirant_LTR:0.11` | 0.0000 |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9993 | `MDG1_I` | 6449 | 0.8787 | `MDG1-A_I:0.86,MDG1_LTR:0.12` | 0.0000 |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9992 | `Nomad_I` | 6574 | 0.8634 | `Nomad_LTR:0.14` | 0.0000 |

Not asked for by the specification: of the 33 introns of list `k13_w5`, 33 have ten times `covered_bases` at least nine times `length` in `elements.tsv`, which is 90% of their bases opposite bases of the elements of the library taken together. Of the 16 introns with `no` in `covered_90_by_one_target`, 16 name a record that ends in `_LTR` among their `other_targets`. **[ran]**

#### I3. The counts of the three lists side by side

| List | Column | Introns | `yes` for one element | `yes` for one other intron | `no` for both |
|---|---|---:|---:|---:|---:|
| `run004` | `covered_90_by_one_target` | 32 | 16 | 20 | 6 |
| `run004` | `spanned_90_by_one_target` | 32 | 16 | 20 | 6 |
| `k11_w3` | `covered_90_by_one_target` | 32 | 16 | 20 | 6 |
| `k11_w3` | `spanned_90_by_one_target` | 32 | 16 | 20 | 6 |
| `k13_w5` | `covered_90_by_one_target` | 33 | 17 | 21 | 6 |
| `k13_w5` | `spanned_90_by_one_target` | 33 | 17 | 21 | 6 |


### The crosswalks from the 31 places of run 004 to the places of this run

#### `introns/run004_and_k11_w3.a4.at_ref.crosswalk.json`, as it is

```json
{
  "old": "/scratch/rranallo-benavidez/retrodetector-work/run005/RetroDetector/docs/dev/run-reports/004/alleles/a4.at_ref.alleles.tsv",
  "new": "alleles/k11_w3/a4.at_ref.alleles.tsv",
  "state": "with_introns",
  "old_places_in_the_state": 31,
  "new_places_in_the_state_not_set_aside": 31,
  "lines_by_category": {
    "retained": 31,
    "regrouped": 0,
    "lost": 0,
    "new": 0
  },
  "old_places_by_category_and_in_the_state_now": {
    "retained": {
      "yes": 31,
      "no": 0
    },
    "regrouped": {
      "yes": 0,
      "no": 0
    },
    "lost": {
      "yes": 0,
      "no": 0
    }
  }
}
```

#### `introns/run004_and_k11_w3.a4.at_ref.crosswalk.tsv`, whole

| `category` | `old_places` | `old_states` | `old_members` | `new_places` | `new_states` | `new_set_aside` | `new_members` | `in_the_state_now` | `same_junctions` | `junctions_now_set_aside` |
|---|---|---|---|---|---|---|---|---|---|---|
| retained | a4:CM090839.1:916271-918794 | with_introns | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057408.6:1;NM_206600.3:1;NM_206601.3:1 | a4:CM090839.1:916271-918794 | with_introns | . | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057408.6:1;NM_206600.3:1;NM_206601.3:1 | yes | yes | . |
| retained | a4:CM090839.1:1602826-1604348 | with_introns | NM_001169168.2:6;NM_001169169.2:6 | a4:CM090839.1:1602826-1604348 | with_introns | . | NM_001169168.2:6;NM_001169169.2:6 | yes | yes | . |
| retained | a4:CM090839.1:10110537-10112346 | with_introns | NM_078550.4:6;NM_167223.3:7 | a4:CM090839.1:10110537-10112346 | with_introns | . | NM_078550.4:6;NM_167223.3:7 | yes | yes | . |
| retained | a4:CM090839.1:10185271-10186351 | with_introns | NM_001316627.1:7 | a4:CM090839.1:10185271-10186351 | with_introns | . | NM_001316627.1:7 | yes | yes | . |
| retained | a4:CM090839.1:15066577-15067564 | with_introns | NM_132762.4:6;NM_167424.2:6 | a4:CM090839.1:15066577-15067564 | with_introns | . | NM_132762.4:6;NM_167424.2:6 | yes | yes | . |
| retained | a4:CM090839.1:17281263-17283059 | with_introns | NM_001347807.1:7 | a4:CM090839.1:17281263-17283059 | with_introns | . | NM_001347807.1:7 | yes | yes | . |
| retained | a4:CM090839.1:19255525-19256320 | with_introns | NM_133124.4:7 | a4:CM090839.1:19255525-19256320 | with_introns | . | NM_133124.4:7 | yes | yes | . |
| retained | a4:CM090840.1:387928-390832 | with_introns | NM_205884.3:17 | a4:CM090840.1:387928-390832 | with_introns | . | NM_205884.3:17 | yes | yes | . |
| retained | a4:CM090840.1:6480178-6480476 | with_introns | NM_001298742.1:9 | a4:CM090840.1:6480178-6480476 | with_introns | . | NM_001298742.1:9 | yes | yes | . |
| retained | a4:CM090840.1:10909572-10909903 | with_introns | NR_073756.1:1 | a4:CM090840.1:10909572-10909903 | with_introns | . | NR_073756.1:1 | yes | yes | . |
| retained | a4:CM090840.1:20684756-20687131 | with_introns | NM_001259179.2:7 | a4:CM090840.1:20684756-20687131 | with_introns | . | NM_001259179.2:7 | yes | yes | . |
| retained | a4:CM090841.1:7527852-7527972 | with_introns | NM_136457.6:1 | a4:CM090841.1:7527852-7527972 | with_introns | . | NM_136457.6:1 | yes | yes | . |
| retained | a4:CM090841.1:12689644-12691436 | with_introns | NR_124529.1:1 | a4:CM090841.1:12689644-12691436 | with_introns | . | NR_124529.1:1 | yes | yes | . |
| retained | a4:CM090841.1:14420709-14423548 | with_introns | NM_206111.3:4 | a4:CM090841.1:14420709-14423548 | with_introns | . | NM_206111.3:4 | yes | yes | . |
| retained | a4:CM090841.1:23505360-23505952 | with_introns | NM_001299840.1:3;NM_079100.3:3 | a4:CM090841.1:23505360-23505952 | with_introns | . | NM_001299840.1:3;NM_079100.3:3 | yes | yes | . |
| retained | a4:CM090841.1:24144034-24146054 | with_introns | NM_001014547.4:6;NM_001169815.3:6;NM_001169818.3:6 | a4:CM090841.1:24144034-24146054 | with_introns | . | NM_001014547.4:6;NM_001169815.3:6;NM_001169818.3:6 | yes | yes | . |
| retained | a4:CM090841.1:24704860-24705494 | with_introns | NM_138119.7:1 | a4:CM090841.1:24704860-24705494 | with_introns | . | NM_138119.7:1 | yes | yes | . |
| retained | a4:CM090842.1:7876088-7877159 | with_introns | NM_001300046.1:13 | a4:CM090842.1:7876088-7877159 | with_introns | . | NM_001300046.1:13 | yes | yes | . |
| retained | a4:CM090842.1:9022586-9023140 | with_introns | NM_001169922.3:6;NM_140031.3:6 | a4:CM090842.1:9022586-9023140 | with_introns | . | NM_001169922.3:6;NM_140031.3:6 | yes | yes | . |
| retained | a4:CM090842.1:9077364-9078162 | with_introns | NM_168320.2:1 | a4:CM090842.1:9077364-9078162 | with_introns | . | NM_168320.2:1 | yes | yes | . |
| retained | a4:CM090842.1:11519850-11520591 | with_introns | NM_206324.4:1 | a4:CM090842.1:11519850-11520591 | with_introns | . | NM_206324.4:1 | yes | yes | . |
| retained | a4:CM090842.1:13530541-13538881 | with_introns | NM_001202166.4:12 | a4:CM090842.1:13530541-13538881 | with_introns | . | NM_001202166.4:12 | yes | yes | . |
| retained | a4:CM090842.1:16946103-16946390 | with_introns | NM_001347747.1:3 | a4:CM090842.1:16946103-16946390 | with_introns | . | NM_001347747.1:3 | yes | yes | . |
| retained | a4:CM090842.1:21258024-21260262 | with_introns | NM_079475.3:2 | a4:CM090842.1:21258024-21260262 | with_introns | . | NM_079475.3:2 | yes | yes | . |
| retained | a4:CM090842.1:22794779-22795356 | with_introns | NM_176391.4:3 | a4:CM090842.1:22794779-22795356 | with_introns | . | NM_176391.4:3 | yes | yes | . |
| retained | a4:CM090843.1:10162231-10162765 | with_introns | NM_001104237.2:4 | a4:CM090843.1:10162231-10162765 | with_introns | . | NM_001104237.2:4 | yes | yes | . |
| retained | a4:CM090843.1:12264529-12265642 | with_introns | NM_141733.3:1 | a4:CM090843.1:12264529-12265642 | with_introns | . | NM_141733.3:1 | yes | yes | . |
| retained | a4:CM090843.1:23938387-23939505 | with_introns | NM_169967.3:5 | a4:CM090843.1:23938387-23939505 | with_introns | . | NM_169967.3:5 | yes | yes | . |
| retained | a4:CM090843.1:26042045-26044412 | with_introns | NM_001104419.6:13;NM_001260340.3:14;NM_001300559.2:14;NM_001316615.1:13 | a4:CM090843.1:26042045-26044412 | with_introns | . | NM_001104419.6:13;NM_001260340.3:14;NM_001300559.2:14;NM_001316615.1:13 | yes | yes | . |
| retained | a4:CM090843.1:28070532-28072051 | with_introns | NM_143177.4:1 | a4:CM090843.1:28070532-28072051 | with_introns | . | NM_143177.4:1 | yes | yes | . |
| retained | a4:CM090843.1:31894542-31894832 | with_introns | NM_001276150.1:1 | a4:CM090843.1:31894542-31894832 | with_introns | . | NM_001276150.1:1 | yes | yes | . |

#### `introns/run004_and_k13_w5.a4.at_ref.crosswalk.json`, as it is

```json
{
  "old": "/scratch/rranallo-benavidez/retrodetector-work/run005/RetroDetector/docs/dev/run-reports/004/alleles/a4.at_ref.alleles.tsv",
  "new": "alleles/k13_w5/a4.at_ref.alleles.tsv",
  "state": "with_introns",
  "old_places_in_the_state": 31,
  "new_places_in_the_state_not_set_aside": 32,
  "lines_by_category": {
    "retained": 31,
    "regrouped": 0,
    "lost": 0,
    "new": 1
  },
  "old_places_by_category_and_in_the_state_now": {
    "retained": {
      "yes": 31,
      "no": 0
    },
    "regrouped": {
      "yes": 0,
      "no": 0
    },
    "lost": {
      "yes": 0,
      "no": 0
    }
  }
}
```

#### `introns/run004_and_k13_w5.a4.at_ref.crosswalk.tsv`, whole

| `category` | `old_places` | `old_states` | `old_members` | `new_places` | `new_states` | `new_set_aside` | `new_members` | `in_the_state_now` | `same_junctions` | `junctions_now_set_aside` |
|---|---|---|---|---|---|---|---|---|---|---|
| retained | a4:CM090839.1:916271-918794 | with_introns | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057408.6:1;NM_206600.3:1;NM_206601.3:1 | a4:CM090839.1:916271-918794 | with_introns | . | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057408.6:1;NM_206600.3:1;NM_206601.3:1 | yes | yes | . |
| retained | a4:CM090839.1:1602826-1604348 | with_introns | NM_001169168.2:6;NM_001169169.2:6 | a4:CM090839.1:1602826-1604348 | with_introns | . | NM_001169168.2:6;NM_001169169.2:6 | yes | yes | . |
| retained | a4:CM090839.1:10110537-10112346 | with_introns | NM_078550.4:6;NM_167223.3:7 | a4:CM090839.1:10110537-10112346 | with_introns | . | NM_078550.4:6;NM_167223.3:7 | yes | yes | . |
| retained | a4:CM090839.1:10185271-10186351 | with_introns | NM_001316627.1:7 | a4:CM090839.1:10185271-10186351 | with_introns | . | NM_001316627.1:7 | yes | yes | . |
| retained | a4:CM090839.1:15066577-15067564 | with_introns | NM_132762.4:6;NM_167424.2:6 | a4:CM090839.1:15066577-15067564 | with_introns | . | NM_132762.4:6;NM_167424.2:6 | yes | yes | . |
| retained | a4:CM090839.1:17281263-17283059 | with_introns | NM_001347807.1:7 | a4:CM090839.1:17281263-17283059 | with_introns | . | NM_001347807.1:7 | yes | yes | . |
| retained | a4:CM090839.1:19255525-19256320 | with_introns | NM_133124.4:7 | a4:CM090839.1:19255525-19256320 | with_introns | . | NM_133124.4:7 | yes | yes | . |
| retained | a4:CM090840.1:387928-390832 | with_introns | NM_205884.3:17 | a4:CM090840.1:387928-390832 | with_introns | . | NM_205884.3:17 | yes | yes | . |
| retained | a4:CM090840.1:6480178-6480476 | with_introns | NM_001298742.1:9 | a4:CM090840.1:6480178-6480476 | with_introns | . | NM_001298742.1:9 | yes | yes | . |
| retained | a4:CM090840.1:10909572-10909903 | with_introns | NR_073756.1:1 | a4:CM090840.1:10909572-10909903 | with_introns | . | NR_073756.1:1 | yes | yes | . |
| retained | a4:CM090840.1:20684756-20687131 | with_introns | NM_001259179.2:7 | a4:CM090840.1:20684756-20687131 | with_introns | . | NM_001259179.2:7 | yes | yes | . |
| retained | a4:CM090841.1:7527852-7527972 | with_introns | NM_136457.6:1 | a4:CM090841.1:7527852-7527972 | with_introns | . | NM_136457.6:1 | yes | yes | . |
| retained | a4:CM090841.1:12689644-12691436 | with_introns | NR_124529.1:1 | a4:CM090841.1:12689644-12691436 | with_introns | . | NR_124529.1:1 | yes | yes | . |
| retained | a4:CM090841.1:14420709-14423548 | with_introns | NM_206111.3:4 | a4:CM090841.1:14420709-14423548 | with_introns | . | NM_206111.3:4 | yes | yes | . |
| retained | a4:CM090841.1:23505360-23505952 | with_introns | NM_001299840.1:3;NM_079100.3:3 | a4:CM090841.1:23505360-23505952 | with_introns | . | NM_001299840.1:3;NM_079100.3:3 | yes | yes | . |
| retained | a4:CM090841.1:24144034-24146054 | with_introns | NM_001014547.4:6;NM_001169815.3:6;NM_001169818.3:6 | a4:CM090841.1:24144034-24146054 | with_introns | . | NM_001014547.4:6;NM_001169815.3:6;NM_001169818.3:6 | yes | yes | . |
| retained | a4:CM090841.1:24704860-24705494 | with_introns | NM_138119.7:1 | a4:CM090841.1:24704860-24705494 | with_introns | . | NM_138119.7:1 | yes | yes | . |
| retained | a4:CM090842.1:7876088-7877159 | with_introns | NM_001300046.1:13 | a4:CM090842.1:7876088-7877159 | with_introns | . | NM_001300046.1:13 | yes | yes | . |
| retained | a4:CM090842.1:9022586-9023140 | with_introns | NM_001169922.3:6;NM_140031.3:6 | a4:CM090842.1:9022586-9023140 | with_introns | . | NM_001169922.3:6;NM_140031.3:6 | yes | yes | . |
| retained | a4:CM090842.1:9077364-9078162 | with_introns | NM_168320.2:1 | a4:CM090842.1:9077364-9078162 | with_introns | . | NM_168320.2:1 | yes | yes | . |
| retained | a4:CM090842.1:11519850-11520591 | with_introns | NM_206324.4:1 | a4:CM090842.1:11519850-11520591 | with_introns | . | NM_206324.4:1 | yes | yes | . |
| retained | a4:CM090842.1:13530541-13538881 | with_introns | NM_001202166.4:12 | a4:CM090842.1:13530541-13538881 | with_introns | . | NM_001202166.4:12 | yes | yes | . |
| retained | a4:CM090842.1:16946103-16946390 | with_introns | NM_001347747.1:3 | a4:CM090842.1:16946103-16946390 | with_introns | . | NM_001347747.1:3 | yes | yes | . |
| retained | a4:CM090842.1:21258024-21260262 | with_introns | NM_079475.3:2 | a4:CM090842.1:21258024-21260262 | with_introns | . | NM_079475.3:2 | yes | yes | . |
| retained | a4:CM090842.1:22794779-22795356 | with_introns | NM_176391.4:3 | a4:CM090842.1:22794779-22795356 | with_introns | . | NM_176391.4:3 | yes | yes | . |
| retained | a4:CM090843.1:10162231-10162765 | with_introns | NM_001104237.2:4 | a4:CM090843.1:10162231-10162765 | with_introns | . | NM_001104237.2:4 | yes | yes | . |
| retained | a4:CM090843.1:12264529-12265642 | with_introns | NM_141733.3:1 | a4:CM090843.1:12264529-12265642 | with_introns | . | NM_141733.3:1 | yes | yes | . |
| retained | a4:CM090843.1:23938387-23939505 | with_introns | NM_169967.3:5 | a4:CM090843.1:23938387-23939505 | with_introns | . | NM_169967.3:5 | yes | yes | . |
| retained | a4:CM090843.1:26042045-26044412 | with_introns | NM_001104419.6:13;NM_001260340.3:14;NM_001300559.2:14;NM_001316615.1:13 | a4:CM090843.1:26042045-26044412 | with_introns | . | NM_001104419.6:13;NM_001260340.3:14;NM_001300559.2:14;NM_001316615.1:13 | yes | yes | . |
| retained | a4:CM090843.1:28070532-28072051 | with_introns | NM_143177.4:1 | a4:CM090843.1:28070532-28072051 | with_introns | . | NM_143177.4:1 | yes | yes | . |
| retained | a4:CM090843.1:31894542-31894832 | with_introns | NM_001276150.1:1 | a4:CM090843.1:31894542-31894832 | with_introns | . | NM_001276150.1:1 | yes | yes | . |
| new | a4:CM090840.1:22381078-22383417 | unresolved | NM_135553.4:2,3,4,5,7,8;NM_136285.3:1 | a4:CM090840.1:22381078-22383417 | with_introns | . | NM_136285.3:1 | yes | . | . |

### The check of the aligner

`introns/check.tsv`, as it is:

| `query` | `length` | `covered_bases` | `covered` | `targets` | `best_target` | `best_target_covered_bases` | `best_target_covered` | `covered_90_by_one_target` | `best_target_spanned_bases` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | `widest_target` | `widest_target_spanned_bases` | `widest_target_spanned` | `spanned_90_by_one_target` | `other_targets` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| with_300_more | 1500 | 1200 | 0.8000 | 1 | element | 1200 | 0.8000 | no | 1500 | 1.0000 | 1.0000 | 0.8000 | element | 1500 | 1.0000 | yes | . |


What the tables of this section show. **[ran]** for each point, from the table named

1. The list of run 004 (I1): 31 places, none with a note, 29 of them `yes` in `at_annotated_gene`. The 46 links are 44 `annotated` and 2 `shifted`, none `elsewhere`. **[ran]**
2. The two places that were not at the annotated gene in run 004 are those of the two `shifted` lines. The line of `CG2637` (`NM_001259179.2`, junction 7) holds a row whose stretch is `NT_033779.5:20740301-20748119` on the strand of the gene, where the annotated intron of that junction is `20740299-20748119`: the start differs by 2 bases and the end is the same. The line of `CG1358` (`NM_136457.6`, junction 1) holds `NT_033778.4:7608458-7613608`, where the annotated intron is `7608459-7613608`: the start differs by 1 base. So in both places the row shows the annotated intron of its own junction with one end moved by one or two bases, and not an intron somewhere else. Their `ends` in `introns.tsv` are `GG..CT` and `GC..AG`. **[ran]**
3. The three lists against each other (the crosswalks): all 31 old places are `retained` in both new lists, none is `regrouped` or `lost`. The list of `k13_w5` has one place that is new in the state, `a4:CM090840.1:22381078-22383417`. With `k11_w3` it has seven junctions of two transcripts as members and is `unresolved`. With `k13_w5` it has one, `NM_136285.3:1`, and is `with_introns`. **[ran]**
4. The counts by the columns that say `yes` or `no` (I3), with the Dfam library, for the list of run 004 and the same for `k11_w3`: 16 of 32 introns have `yes` in `covered_90_by_one_target` against the elements, 20 against one other intron, 10 in both, and 6 in neither. `spanned_90_by_one_target` gives the same numbers, so for these introns the widest element spans 90% exactly where the best one covers 90%. For `k13_w5` it is 17, 21, and 6 of 33. **[ran]**
5. What was measured for the introns with `yes`: for example, 90% or more of the bases of 7 introns of the list of run 004 lie opposite bases of the record `Roo_I`, at identities with gaps from 0.9834 to 0.9876, and of 2 opposite `I_DM`, of 2 opposite `G2_DM`, and of one each opposite `DMRT1B`, `DOC`, `ProtoP_A`, `Rover_DM_I`, and `hobo`. The identities of each are in table I2. The intron opposite `hobo` has an identity of 1.0000 over aligned bases and 0.4752 over alignment columns: it is 1,414 bases long, the record is 2,959, and the alignment leaves a long stretch of the record out. **[ran]**
6. The 16 introns with `no` all have an LTR retrotransposon as their best element: the internal record covers 86% to 90% of the intron, and a record that ends in `_LTR` is among the other elements with 10% to 14%. Dfam holds such an element as two records (section 5), so a whole copy cannot have 90% of its bases opposite one record when its two terminal repeats make up more than 10% of it. For `Roo_I` the line falls inside one family: 7 introns are just over 90% and 2 are under. All 32 introns have 90% or more of their bases opposite bases of the library's records taken together. **[ran]** for the counts. That the `no` comes from how Dfam cuts these elements was my reading when I wrote this point, and section 16.1 has since measured it: all 16 have `yes` against a library that holds each element whole. **[ran]**
7. The introns as copies of each other: the 20 with `yes` against one other intron are the 9 whose best element is `Roo_I`, the 8 of `DM412_I`, the 2 of `I_DM`, and one of the 2 of `G2_DM`. The 6 with `no` in both columns each have a best element that no other intron of the list has (`Springer_I`, `Blastopia_I`, `Blood_I`, `Tirant_I`, `MDG1_I`, `Nomad_I`), and each is covered to 99% or more by the library's records together. **[ran]**
8. Whether any of these sequences was inserted in the reference strain, and when, is not shown by this step. **[read]** (the specification)

### 16.1 The elements again, with the set that FlyBase distributes

This part was added after the main job, and it is the proposal with which the first version of this section ended, carried out. Rhyker downloaded `transposon_sequence_set.fa.gz` from FlyBase with a browser. Job 41653727 ran the two commands of the specification that use the library, `minimap2 -c --eqx -x asm20 -P --no-end-flt` against it and `paf_coverage.py`, for the same three FASTA files of introns that the main job wrote. The tables of the introns against each other do not depend on the library and were not made again. **[ran]**

#### The files of the libraries, record by record

What `provenance/scripts/library_compare.py` printed for the file from FlyBase, the two files of `bergmanlab/drosophila-transposons`, and the Dfam library of the main job. Sequences are compared with case ignored: **[ran]**

```
flybase	records 180	bases 798364	longest 13424	shortest 227	letters ACDGHKMNRSTWY
flybase	first headers: FBte0000104 | FBte0000109 | FBte0000003
repository_all	records 180	bases 798364	longest 13424	shortest 227	letters ACDGHKMNRSTWY
repository_all	first headers: FBte0000104 | FBte0000109 | FBte0000003
repository_dmel	records 127	bases 627652	longest 13424	shortest 372	letters ACDGHKMNRSTWY
repository_dmel	first headers: Tc3#DNA/Tc1-Mariner | 1731#LTR/Copia | mdg3#LTR/Gypsy
dfam	records 387	bases 1152773	longest 15681	shortest 52	letters ACGNT
dfam	first headers: ZAM_LTR DF000001525.3 | ZAM_I DF000001526.4 | XDMR_DM DF000001527.1
flybase and repository_all	same first word of the header 180	of them same sequence 180	sequences of flybase found in repository_all under any name 180	only in flybase 0	only in repository_all 0
flybase and repository_dmel	same first word of the header 0	of them same sequence 0	sequences of flybase found in repository_dmel under any name 127	only in flybase 53	only in repository_dmel 0
flybase and dfam	same first word of the header 0	of them same sequence 0	sequences of flybase found in dfam under any name 4	only in flybase 176	only in dfam 383
repository_all and repository_dmel	same first word of the header 0	of them same sequence 0	sequences of repository_all found in repository_dmel under any name 127	only in repository_all 53	only in repository_dmel 0
repository_all and dfam	same first word of the header 0	of them same sequence 0	sequences of repository_all found in dfam under any name 4	only in repository_all 176	only in dfam 383
repository_dmel and dfam	same first word of the header 6	of them same sequence 1	sequences of repository_dmel found in dfam under any name 4	only in repository_dmel 123	only in dfam 383
```

`introns/flybase/library.records.tsv` lists the 180 records with the name, type, and subtype that the GFF file of the repository gives them. 8 records have no line in the GFF file, and 127 have the same sequence as a record of the *D. melanogaster* file. By `type`: LTR 60, ? 53, LINE 36, DNA 22, . 8, RC 1. **[ran]**

#### One row per intron against the FlyBase set, list `run004`: 32 introns (`introns/flybase/run004.a4.at_ref.elements.tsv`)

| Intron | Genes | Length | `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` | `spanned_90_by_one_target` | `other_targets` | Dfam: best record | Dfam: `best_target_covered` | Dfam: `covered_90_by_one_target` | One other intron: `covered_90_by_one_target` |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | 7580 | 0.9980 | `FBte0000007` (Dmel\412) | 7565 | 0.9980 | 0.9993 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8627 | no | yes |
| `NC_004354.4:1033408-1040986` | su(w[a]) | 7579 | 0.9984 | `FBte0000007` (Dmel\412) | 7567 | 0.9984 | 0.9997 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9997 | yes | yes | . | `DM412_I` | 0.8628 | no | yes |
| `NC_004354.4:1737164-1746273` | Scgdelta | 9110 | 0.9978 | `FBte0000100` (Dmel\roo) | 9090 | 0.9978 | 0.9997 | 0.9976 | 0.9956 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9056 | yes | yes |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | 9097 | 0.9993 | `FBte0000100` (Dmel\roo) | 9091 | 0.9993 | 0.9995 | 0.9981 | 0.9978 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9996 | `FBte0000333` (Dmel\springer) | 7508 | 0.9995 | 0.9996 | 0.9971 | 0.9929 | `FBte0000333` (Dmel\springer) | 0.9996 | yes | yes | `FBte000XXXX` (gypsy1#LTR/Gypsy):0.91, `FBte0001030` (Dmel\gypsy3):0.72 | `Springer_I` | 0.8919 | no | no |
| `NC_004354.4:15034141-15041615` | be | 7475 | 0.9787 | `FBte0000692` (Dmel\rover) | 7316 | 0.9787 | 0.9992 | 0.9995 | 0.9807 | `FBte0000692` (Dmel\rover) | 0.9992 | yes | yes | . | `Rover_DM_I` | 0.9011 | yes | no |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9992 | `FBte0000660` (Dmel\flea) | 5029 | 0.9992 | 0.9992 | 0.9973 | 0.9944 | `FBte0000660` (Dmel\flea) | 0.9992 | yes | yes | . | `Blastopia_I` | 0.8895 | no | no |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | 6867 | 0.9984 | `FBte0000007` (Dmel\412) | 6856 | 0.9984 | 0.9993 | 0.9972 | 0.9064 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8586 | no | yes |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `FBte0000279` (Dmel\blood) | 7410 | 0.9950 | 0.9995 | 0.9984 | 0.9902 | `FBte0000279` (Dmel\blood) | 0.9995 | yes | yes | . | `Blood_I` | 0.8879 | no | no |
| `NT_033779.5:6426912-6445118` | Acox3 | 18207 | 0.9983 | `FBte0000100` (Dmel\roo) | 18176 | 0.9983 | 0.9997 | 0.9974 | 0.9955 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9058 | yes | yes |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | 1560 | 0.9821 | `FBte0000603` (Dmel\Rt1b) | 1532 | 0.9821 | 0.9821 | 0.9993 | 0.9993 | `FBte0000603` (Dmel\Rt1b) | 0.9821 | yes | yes | . | `DMRT1B` | 0.9788 | yes | no |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `FBte0000179` (Dmel\Tirant) | 7816 | 0.9996 | 0.9997 | 0.9995 | 0.9238 | `FBte0000179` (Dmel\Tirant) | 0.9997 | yes | yes | . | `Tirant_I` | 0.8924 | no | no |
| `NT_033778.4:7608458-7613608` | HisT | 5151 | 0.9965 | `FBte0000133` (Dmel\I-element) | 5132 | 0.9963 | 0.9965 | 0.9988 | 0.9984 | `FBte0000133` (Dmel\I-element) | 0.9965 | yes | yes | `FBte0000242` (Dtei\I-element):0.95 | `I_DM` | 0.9977 | yes | yes |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | 8305 | 0.9980 | `FBte0000100` (Dmel\roo) | 8288 | 0.9980 | 1.0000 | 0.9979 | 0.9156 | `FBte0000100` (Dmel\roo) | 1.0000 | yes | yes | . | `Roo_I` | 0.8968 | no | yes |
| `NT_033778.4:14497445-14498557` | Cpsf160 | 1113 | 0.8805 | `FBte0000559` (Dmel\1360) | 980 | 0.8805 | 0.8832 | 0.9582 | 0.9197 | `FBte0000559` (Dmel\1360) | 0.8832 | no | no | . | `ProtoP_A` | 0.9919 | yes | no |
| `NT_033778.4:23529627-23537148` | bw | 7522 | 0.9971 | `FBte0000007` (Dmel\412) | 7500 | 0.9971 | 0.9996 | 0.9979 | 0.9803 | `FBte0000007` (Dmel\412) | 0.9996 | yes | yes | . | `DM412_I` | 0.8693 | no | yes |
| `NT_033778.4:24177292-24184722` | Nop60B | 7431 | 0.9988 | `FBte0000007` (Dmel\412) | 7422 | 0.9988 | 0.9995 | 0.9977 | 0.9727 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8697 | no | yes |
| `NT_033778.4:24763666-24765588` | CG3894 | 1923 | 0.9958 | `FBte0000800` (Dmel\G2) | 1915 | 0.9958 | 0.9974 | 0.9937 | 0.9922 | `FBte0000800` (Dmel\G2) | 0.9974 | yes | yes | . | `G2_DM` | 0.9932 | yes | yes |
| `NT_037436.4:7916885-7926002` | syd | 9118 | 0.9961 | `FBte0000100` (Dmel\roo) | 9082 | 0.9961 | 0.9996 | 0.9979 | 0.9935 | `FBte0000100` (Dmel\roo) | 0.9996 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:9076979-9084485` | teq | 7507 | 0.9993 | `FBte0000007` (Dmel\412) | 7502 | 0.9993 | 0.9995 | 0.9985 | 0.9908 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8625 | no | yes |
| `NT_037436.4:9130609-9134316` | bol | 3708 | 1.0000 | `FBte0000007` (Dmel\412) | 3708 | 1.0000 | 1.0000 | 0.9979 | 0.9950 | `FBte0000007` (Dmel\412) | 1.0000 | yes | yes | . | `DM412_I` | 0.8633 | no | yes |
| `NT_037436.4:11564833-11572404` | CG33267 | 7572 | 0.9991 | `FBte0000007` (Dmel\412) | 7565 | 0.9991 | 0.9995 | 0.9970 | 0.9962 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8634 | no | yes |
| `NT_037436.4:13525211-13532953` | bru3 | 7743 | 0.9978 | `FBte0000100` (Dmel\roo) | 7726 | 0.9978 | 0.9994 | 0.9966 | 0.8586 | `FBte0000100` (Dmel\roo) | 0.9994 | yes | yes | . | `Roo_I` | 0.8888 | no | yes |
| `NT_037436.4:16945780-16954879` | Obp73a | 9100 | 0.9992 | `FBte0000100` (Dmel\roo) | 9093 | 0.9992 | 0.9995 | 0.9986 | 0.9982 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NT_037436.4:21306199-21315305` | Pc | 9107 | 0.9977 | `FBte0000100` (Dmel\roo) | 9086 | 0.9977 | 0.9993 | 0.9969 | 0.9947 | `FBte0000100` (Dmel\roo) | 0.9993 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:22866035-22867115` | CG33170 | 1081 | 0.9889 | `FBte0000341` (Dmel\Doc) | 1069 | 0.9889 | 0.9935 | 0.9991 | 0.9944 | `FBte0000341` (Dmel\Doc) | 0.9935 | yes | yes | . | `DOC` | 0.9898 | yes | no |
| `NT_033777.3:8101814-8104845` | CG7900 | 3032 | 0.9987 | `FBte0000800` (Dmel\G2) | 3028 | 0.9987 | 0.9997 | 0.9974 | 0.9964 | `FBte0000800` (Dmel\G2) | 0.9997 | yes | yes | . | `G2_DM` | 0.9987 | yes | no |
| `NT_033777.3:10255427-10260813` | Sirt6 | 5387 | 0.9955 | `FBte0000133` (Dmel\I-element) | 5361 | 0.9952 | 0.9955 | 0.9983 | 0.9978 | `FBte0000133` (Dmel\I-element) | 0.9955 | yes | yes | `FBte0000242` (Dtei\I-element):0.96 | `I_DM` | 0.9954 | yes | yes |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9984 | `FBte0000015` (Dmel\mdg1) | 7327 | 0.9984 | 0.9993 | 0.9901 | 0.9713 | `FBte0000015` (Dmel\mdg1) | 0.9993 | yes | yes | . | `MDG1_I` | 0.8787 | no | no |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9873 | `FBte0000918` (Dmel\opus) | 7517 | 0.9873 | 0.9995 | 0.9991 | 0.9876 | `FBte0000918` (Dmel\opus) | 0.9995 | yes | yes | . | `Nomad_I` | 0.8634 | no | no |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | 9129 | 0.9957 | `FBte0000100` (Dmel\roo) | 9090 | 0.9957 | 0.9995 | 0.9980 | 0.9943 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9036 | yes | yes |
| `NT_033777.3:29738315-29739728` | Gnpnat | 1414 | 0.9943 | `FBte0000154` (Dmel\hobo) | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `FBte0000154` (Dmel\hobo) | 0.9943 | yes | yes | . | `hobo` | 0.9943 | yes | no |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `run004`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 15 | 16 | 31 |
| `no` | 1 | 0 | 1 |
| total | 16 | 16 | 32 |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `run004`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 20 | 11 | 31 |
| `no` | 0 | 1 | 1 |
| total | 20 | 12 | 32 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `run004`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 15 | 16 | 31 |
| `no` | 1 | 0 | 1 |
| total | 16 | 16 | 32 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `run004`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 20 | 11 | 31 |
| `no` | 0 | 1 | 1 |
| total | 20 | 12 | 32 |

##### Best element of each intron in the FlyBase set, list `run004`

| Best element | Type and subtype (GFF file) | Length of the record | Introns | `covered_90_by_one_target` `yes` | Lowest and highest `best_target_identity_with_gaps` |
|---|---|---:|---:|---:|---|
| `FBte0000100` (Dmel\roo) | LTR Bel-Pao | 9092 | 9 | 9 | 0.8586 to 0.9982 |
| `FBte0000007` (Dmel\412) | LTR Gypsy | 7567 | 8 | 8 | 0.9064 to 0.9962 |
| `FBte0000133` (Dmel\I-element) | LINE I | 5371 | 2 | 2 | 0.9978 to 0.9984 |
| `FBte0000800` (Dmel\G2) | LINE Jockey | 3102 | 2 | 2 | 0.9922 to 0.9964 |
| `FBte0000015` (Dmel\mdg1) | LTR Gypsy | 7480 | 1 | 1 | 0.9713 to 0.9713 |
| `FBte0000154` (Dmel\hobo) | DNA hAT | 2959 | 1 | 1 | 0.4752 to 0.4752 |
| `FBte0000179` (Dmel\Tirant) | LTR Gypsy | 8526 | 1 | 1 | 0.9238 to 0.9238 |
| `FBte0000279` (Dmel\blood) | LTR Gypsy | 7410 | 1 | 1 | 0.9902 to 0.9902 |
| `FBte0000333` (Dmel\springer) | LTR Gypsy | 7546 | 1 | 1 | 0.9929 to 0.9929 |
| `FBte0000341` (Dmel\Doc) | LINE Jockey | 4725 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000559` (Dmel\1360) | DNA P | 3409 | 1 | 0 | 0.9197 to 0.9197 |
| `FBte0000603` (Dmel\Rt1b) | LINE R1 | 5171 | 1 | 1 | 0.9993 to 0.9993 |
| `FBte0000660` (Dmel\flea) | LTR Gypsy | 5034 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000692` (Dmel\rover) | LTR Gypsy | 7318 | 1 | 1 | 0.9807 to 0.9807 |
| `FBte0000918` (Dmel\opus) | LTR Gypsy | 7521 | 1 | 1 | 0.9876 to 0.9876 |

#### One row per intron against the FlyBase set, list `k11_w3`: 32 introns (`introns/flybase/k11_w3.a4.at_ref.elements.tsv`)

| Intron | Genes | Length | `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` | `spanned_90_by_one_target` | `other_targets` | Dfam: best record | Dfam: `best_target_covered` | Dfam: `covered_90_by_one_target` | One other intron: `covered_90_by_one_target` |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | 7580 | 0.9980 | `FBte0000007` (Dmel\412) | 7565 | 0.9980 | 0.9993 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8627 | no | yes |
| `NC_004354.4:1033408-1040986` | su(w[a]) | 7579 | 0.9984 | `FBte0000007` (Dmel\412) | 7567 | 0.9984 | 0.9997 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9997 | yes | yes | . | `DM412_I` | 0.8628 | no | yes |
| `NC_004354.4:1737164-1746273` | Scgdelta | 9110 | 0.9978 | `FBte0000100` (Dmel\roo) | 9090 | 0.9978 | 0.9997 | 0.9976 | 0.9956 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9056 | yes | yes |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | 9097 | 0.9993 | `FBte0000100` (Dmel\roo) | 9091 | 0.9993 | 0.9995 | 0.9981 | 0.9978 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9996 | `FBte0000333` (Dmel\springer) | 7508 | 0.9995 | 0.9996 | 0.9971 | 0.9929 | `FBte0000333` (Dmel\springer) | 0.9996 | yes | yes | `FBte000XXXX` (gypsy1#LTR/Gypsy):0.91, `FBte0001030` (Dmel\gypsy3):0.72 | `Springer_I` | 0.8919 | no | no |
| `NC_004354.4:15034141-15041615` | be | 7475 | 0.9787 | `FBte0000692` (Dmel\rover) | 7316 | 0.9787 | 0.9992 | 0.9995 | 0.9807 | `FBte0000692` (Dmel\rover) | 0.9992 | yes | yes | . | `Rover_DM_I` | 0.9011 | yes | no |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9992 | `FBte0000660` (Dmel\flea) | 5029 | 0.9992 | 0.9992 | 0.9973 | 0.9944 | `FBte0000660` (Dmel\flea) | 0.9992 | yes | yes | . | `Blastopia_I` | 0.8895 | no | no |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | 6867 | 0.9984 | `FBte0000007` (Dmel\412) | 6856 | 0.9984 | 0.9993 | 0.9972 | 0.9064 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8586 | no | yes |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `FBte0000279` (Dmel\blood) | 7410 | 0.9950 | 0.9995 | 0.9984 | 0.9902 | `FBte0000279` (Dmel\blood) | 0.9995 | yes | yes | . | `Blood_I` | 0.8879 | no | no |
| `NT_033779.5:6426912-6445118` | Acox3 | 18207 | 0.9983 | `FBte0000100` (Dmel\roo) | 18176 | 0.9983 | 0.9997 | 0.9974 | 0.9955 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9058 | yes | yes |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | 1560 | 0.9821 | `FBte0000603` (Dmel\Rt1b) | 1532 | 0.9821 | 0.9821 | 0.9993 | 0.9993 | `FBte0000603` (Dmel\Rt1b) | 0.9821 | yes | yes | . | `DMRT1B` | 0.9788 | yes | no |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `FBte0000179` (Dmel\Tirant) | 7816 | 0.9996 | 0.9997 | 0.9995 | 0.9238 | `FBte0000179` (Dmel\Tirant) | 0.9997 | yes | yes | . | `Tirant_I` | 0.8924 | no | no |
| `NT_033778.4:7608458-7613608` | HisT | 5151 | 0.9965 | `FBte0000133` (Dmel\I-element) | 5132 | 0.9963 | 0.9965 | 0.9988 | 0.9984 | `FBte0000133` (Dmel\I-element) | 0.9965 | yes | yes | `FBte0000242` (Dtei\I-element):0.95 | `I_DM` | 0.9977 | yes | yes |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | 8305 | 0.9980 | `FBte0000100` (Dmel\roo) | 8288 | 0.9980 | 1.0000 | 0.9979 | 0.9156 | `FBte0000100` (Dmel\roo) | 1.0000 | yes | yes | . | `Roo_I` | 0.8968 | no | yes |
| `NT_033778.4:14497445-14498557` | Cpsf160 | 1113 | 0.8805 | `FBte0000559` (Dmel\1360) | 980 | 0.8805 | 0.8832 | 0.9582 | 0.9197 | `FBte0000559` (Dmel\1360) | 0.8832 | no | no | . | `ProtoP_A` | 0.9919 | yes | no |
| `NT_033778.4:23529627-23537148` | bw | 7522 | 0.9971 | `FBte0000007` (Dmel\412) | 7500 | 0.9971 | 0.9996 | 0.9979 | 0.9803 | `FBte0000007` (Dmel\412) | 0.9996 | yes | yes | . | `DM412_I` | 0.8693 | no | yes |
| `NT_033778.4:24177292-24184722` | Nop60B | 7431 | 0.9988 | `FBte0000007` (Dmel\412) | 7422 | 0.9988 | 0.9995 | 0.9977 | 0.9727 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8697 | no | yes |
| `NT_033778.4:24763666-24765588` | CG3894 | 1923 | 0.9958 | `FBte0000800` (Dmel\G2) | 1915 | 0.9958 | 0.9974 | 0.9937 | 0.9922 | `FBte0000800` (Dmel\G2) | 0.9974 | yes | yes | . | `G2_DM` | 0.9932 | yes | yes |
| `NT_037436.4:7916885-7926002` | syd | 9118 | 0.9961 | `FBte0000100` (Dmel\roo) | 9082 | 0.9961 | 0.9996 | 0.9979 | 0.9935 | `FBte0000100` (Dmel\roo) | 0.9996 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:9076979-9084485` | teq | 7507 | 0.9993 | `FBte0000007` (Dmel\412) | 7502 | 0.9993 | 0.9995 | 0.9985 | 0.9908 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8625 | no | yes |
| `NT_037436.4:9130609-9134316` | bol | 3708 | 1.0000 | `FBte0000007` (Dmel\412) | 3708 | 1.0000 | 1.0000 | 0.9979 | 0.9950 | `FBte0000007` (Dmel\412) | 1.0000 | yes | yes | . | `DM412_I` | 0.8633 | no | yes |
| `NT_037436.4:11564833-11572404` | CG33267 | 7572 | 0.9991 | `FBte0000007` (Dmel\412) | 7565 | 0.9991 | 0.9995 | 0.9970 | 0.9962 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8634 | no | yes |
| `NT_037436.4:13525211-13532953` | bru3 | 7743 | 0.9978 | `FBte0000100` (Dmel\roo) | 7726 | 0.9978 | 0.9994 | 0.9966 | 0.8586 | `FBte0000100` (Dmel\roo) | 0.9994 | yes | yes | . | `Roo_I` | 0.8888 | no | yes |
| `NT_037436.4:16945780-16954879` | Obp73a | 9100 | 0.9992 | `FBte0000100` (Dmel\roo) | 9093 | 0.9992 | 0.9995 | 0.9986 | 0.9982 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NT_037436.4:21306199-21315305` | Pc | 9107 | 0.9977 | `FBte0000100` (Dmel\roo) | 9086 | 0.9977 | 0.9993 | 0.9969 | 0.9947 | `FBte0000100` (Dmel\roo) | 0.9993 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:22866035-22867115` | CG33170 | 1081 | 0.9889 | `FBte0000341` (Dmel\Doc) | 1069 | 0.9889 | 0.9935 | 0.9991 | 0.9944 | `FBte0000341` (Dmel\Doc) | 0.9935 | yes | yes | . | `DOC` | 0.9898 | yes | no |
| `NT_033777.3:8101814-8104845` | CG7900 | 3032 | 0.9987 | `FBte0000800` (Dmel\G2) | 3028 | 0.9987 | 0.9997 | 0.9974 | 0.9964 | `FBte0000800` (Dmel\G2) | 0.9997 | yes | yes | . | `G2_DM` | 0.9987 | yes | no |
| `NT_033777.3:10255427-10260813` | Sirt6 | 5387 | 0.9955 | `FBte0000133` (Dmel\I-element) | 5361 | 0.9952 | 0.9955 | 0.9983 | 0.9978 | `FBte0000133` (Dmel\I-element) | 0.9955 | yes | yes | `FBte0000242` (Dtei\I-element):0.96 | `I_DM` | 0.9954 | yes | yes |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9984 | `FBte0000015` (Dmel\mdg1) | 7327 | 0.9984 | 0.9993 | 0.9901 | 0.9713 | `FBte0000015` (Dmel\mdg1) | 0.9993 | yes | yes | . | `MDG1_I` | 0.8787 | no | no |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9873 | `FBte0000918` (Dmel\opus) | 7517 | 0.9873 | 0.9995 | 0.9991 | 0.9876 | `FBte0000918` (Dmel\opus) | 0.9995 | yes | yes | . | `Nomad_I` | 0.8634 | no | no |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | 9129 | 0.9957 | `FBte0000100` (Dmel\roo) | 9090 | 0.9957 | 0.9995 | 0.9980 | 0.9943 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9036 | yes | yes |
| `NT_033777.3:29738315-29739728` | Gnpnat | 1414 | 0.9943 | `FBte0000154` (Dmel\hobo) | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `FBte0000154` (Dmel\hobo) | 0.9943 | yes | yes | . | `hobo` | 0.9943 | yes | no |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `k11_w3`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 15 | 16 | 31 |
| `no` | 1 | 0 | 1 |
| total | 16 | 16 | 32 |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `k11_w3`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 20 | 11 | 31 |
| `no` | 0 | 1 | 1 |
| total | 20 | 12 | 32 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `k11_w3`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 15 | 16 | 31 |
| `no` | 1 | 0 | 1 |
| total | 16 | 16 | 32 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `k11_w3`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 20 | 11 | 31 |
| `no` | 0 | 1 | 1 |
| total | 20 | 12 | 32 |

##### Best element of each intron in the FlyBase set, list `k11_w3`

| Best element | Type and subtype (GFF file) | Length of the record | Introns | `covered_90_by_one_target` `yes` | Lowest and highest `best_target_identity_with_gaps` |
|---|---|---:|---:|---:|---|
| `FBte0000100` (Dmel\roo) | LTR Bel-Pao | 9092 | 9 | 9 | 0.8586 to 0.9982 |
| `FBte0000007` (Dmel\412) | LTR Gypsy | 7567 | 8 | 8 | 0.9064 to 0.9962 |
| `FBte0000133` (Dmel\I-element) | LINE I | 5371 | 2 | 2 | 0.9978 to 0.9984 |
| `FBte0000800` (Dmel\G2) | LINE Jockey | 3102 | 2 | 2 | 0.9922 to 0.9964 |
| `FBte0000015` (Dmel\mdg1) | LTR Gypsy | 7480 | 1 | 1 | 0.9713 to 0.9713 |
| `FBte0000154` (Dmel\hobo) | DNA hAT | 2959 | 1 | 1 | 0.4752 to 0.4752 |
| `FBte0000179` (Dmel\Tirant) | LTR Gypsy | 8526 | 1 | 1 | 0.9238 to 0.9238 |
| `FBte0000279` (Dmel\blood) | LTR Gypsy | 7410 | 1 | 1 | 0.9902 to 0.9902 |
| `FBte0000333` (Dmel\springer) | LTR Gypsy | 7546 | 1 | 1 | 0.9929 to 0.9929 |
| `FBte0000341` (Dmel\Doc) | LINE Jockey | 4725 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000559` (Dmel\1360) | DNA P | 3409 | 1 | 0 | 0.9197 to 0.9197 |
| `FBte0000603` (Dmel\Rt1b) | LINE R1 | 5171 | 1 | 1 | 0.9993 to 0.9993 |
| `FBte0000660` (Dmel\flea) | LTR Gypsy | 5034 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000692` (Dmel\rover) | LTR Gypsy | 7318 | 1 | 1 | 0.9807 to 0.9807 |
| `FBte0000918` (Dmel\opus) | LTR Gypsy | 7521 | 1 | 1 | 0.9876 to 0.9876 |

#### One row per intron against the FlyBase set, list `k13_w5`: 33 introns (`introns/flybase/k13_w5.a4.at_ref.elements.tsv`)

| Intron | Genes | Length | `covered` | Best element | `best_target_covered_bases` | `best_target_covered` | `best_target_spanned` | `best_target_identity` | `best_target_identity_with_gaps` | Widest element | `widest_target_spanned` | `covered_90_by_one_target` | `spanned_90_by_one_target` | `other_targets` | Dfam: best record | Dfam: `best_target_covered` | Dfam: `covered_90_by_one_target` | One other intron: `covered_90_by_one_target` |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---|---:|---|---|---|---|---:|---|---|
| `NC_004354.4:1033402-1040981` | su(w[a]) | 7580 | 0.9980 | `FBte0000007` (Dmel\412) | 7565 | 0.9980 | 0.9993 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8627 | no | yes |
| `NC_004354.4:1033408-1040986` | su(w[a]) | 7579 | 0.9984 | `FBte0000007` (Dmel\412) | 7567 | 0.9984 | 0.9997 | 0.9980 | 0.9961 | `FBte0000007` (Dmel\412) | 0.9997 | yes | yes | . | `DM412_I` | 0.8628 | no | yes |
| `NC_004354.4:1737164-1746273` | Scgdelta | 9110 | 0.9978 | `FBte0000100` (Dmel\roo) | 9090 | 0.9978 | 0.9997 | 0.9976 | 0.9956 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9056 | yes | yes |
| `NC_004354.4:10267358-10276454` | alpha-Man-Ia | 9097 | 0.9993 | `FBte0000100` (Dmel\roo) | 9091 | 0.9993 | 0.9995 | 0.9981 | 0.9978 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NC_004354.4:10348855-10356366` | l(1)G0289 | 7512 | 0.9996 | `FBte0000333` (Dmel\springer) | 7508 | 0.9995 | 0.9996 | 0.9971 | 0.9929 | `FBte0000333` (Dmel\springer) | 0.9996 | yes | yes | `FBte000XXXX` (gypsy1#LTR/Gypsy):0.91, `FBte0001030` (Dmel\gypsy3):0.72 | `Springer_I` | 0.8919 | no | no |
| `NC_004354.4:15034141-15041615` | be | 7475 | 0.9787 | `FBte0000692` (Dmel\rover) | 7316 | 0.9787 | 0.9992 | 0.9995 | 0.9807 | `FBte0000692` (Dmel\rover) | 0.9992 | yes | yes | . | `Rover_DM_I` | 0.9011 | yes | no |
| `NC_004354.4:17195254-17200286` | baz | 5033 | 0.9992 | `FBte0000660` (Dmel\flea) | 5029 | 0.9992 | 0.9992 | 0.9973 | 0.9944 | `FBte0000660` (Dmel\flea) | 0.9992 | yes | yes | . | `Blastopia_I` | 0.8895 | no | no |
| `NC_004354.4:19136606-19143472` | RhoGAP18B | 6867 | 0.9984 | `FBte0000007` (Dmel\412) | 6856 | 0.9984 | 0.9993 | 0.9972 | 0.9064 | `FBte0000007` (Dmel\412) | 0.9993 | yes | yes | . | `DM412_I` | 0.8586 | no | yes |
| `NT_033779.5:347937-355383` | Plc21C | 7447 | 0.9950 | `FBte0000279` (Dmel\blood) | 7410 | 0.9950 | 0.9995 | 0.9984 | 0.9902 | `FBte0000279` (Dmel\blood) | 0.9995 | yes | yes | . | `Blood_I` | 0.8879 | no | no |
| `NT_033779.5:6426912-6445118` | Acox3 | 18207 | 0.9983 | `FBte0000100` (Dmel\roo) | 18176 | 0.9983 | 0.9997 | 0.9974 | 0.9955 | `FBte0000100` (Dmel\roo) | 0.9997 | yes | yes | . | `Roo_I` | 0.9058 | yes | yes |
| `NT_033779.5:10862902-10864461` | lncRNA:CR43807 | 1560 | 0.9821 | `FBte0000603` (Dmel\Rt1b) | 1532 | 0.9821 | 0.9821 | 0.9993 | 0.9993 | `FBte0000603` (Dmel\Rt1b) | 0.9821 | yes | yes | . | `DMRT1B` | 0.9788 | yes | no |
| `NT_033779.5:20740301-20748119` | Fs(2)Ket | 7819 | 0.9996 | `FBte0000179` (Dmel\Tirant) | 7816 | 0.9996 | 0.9997 | 0.9995 | 0.9238 | `FBte0000179` (Dmel\Tirant) | 0.9997 | yes | yes | . | `Tirant_I` | 0.8924 | no | no |
| `NT_033779.5:21981737-21990848` | CG2528 | 9112 | 0.9976 | `FBte0000100` (Dmel\roo) | 9090 | 0.9976 | 0.9993 | 0.9977 | 0.9958 | `FBte0000100` (Dmel\roo) | 0.9993 | yes | yes | . | `Roo_I` | 0.9053 | yes | yes |
| `NT_033778.4:7608458-7613608` | HisT | 5151 | 0.9965 | `FBte0000133` (Dmel\I-element) | 5132 | 0.9963 | 0.9965 | 0.9988 | 0.9984 | `FBte0000133` (Dmel\I-element) | 0.9965 | yes | yes | `FBte0000242` (Dtei\I-element):0.95 | `I_DM` | 0.9977 | yes | yes |
| `NT_033778.4:12789350-12797654` | asRNA:CR45137 | 8305 | 0.9980 | `FBte0000100` (Dmel\roo) | 8288 | 0.9980 | 1.0000 | 0.9979 | 0.9156 | `FBte0000100` (Dmel\roo) | 1.0000 | yes | yes | . | `Roo_I` | 0.8968 | no | yes |
| `NT_033778.4:14497445-14498557` | Cpsf160 | 1113 | 0.8805 | `FBte0000559` (Dmel\1360) | 980 | 0.8805 | 0.8832 | 0.9582 | 0.9197 | `FBte0000559` (Dmel\1360) | 0.8832 | no | no | . | `ProtoP_A` | 0.9919 | yes | no |
| `NT_033778.4:23529627-23537148` | bw | 7522 | 0.9971 | `FBte0000007` (Dmel\412) | 7500 | 0.9971 | 0.9996 | 0.9979 | 0.9803 | `FBte0000007` (Dmel\412) | 0.9996 | yes | yes | . | `DM412_I` | 0.8693 | no | yes |
| `NT_033778.4:24177292-24184722` | Nop60B | 7431 | 0.9988 | `FBte0000007` (Dmel\412) | 7422 | 0.9988 | 0.9995 | 0.9977 | 0.9727 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8697 | no | yes |
| `NT_033778.4:24763666-24765588` | CG3894 | 1923 | 0.9958 | `FBte0000800` (Dmel\G2) | 1915 | 0.9958 | 0.9974 | 0.9937 | 0.9922 | `FBte0000800` (Dmel\G2) | 0.9974 | yes | yes | . | `G2_DM` | 0.9932 | yes | yes |
| `NT_037436.4:7916885-7926002` | syd | 9118 | 0.9961 | `FBte0000100` (Dmel\roo) | 9082 | 0.9961 | 0.9996 | 0.9979 | 0.9935 | `FBte0000100` (Dmel\roo) | 0.9996 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:9076979-9084485` | teq | 7507 | 0.9993 | `FBte0000007` (Dmel\412) | 7502 | 0.9993 | 0.9995 | 0.9985 | 0.9908 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8625 | no | yes |
| `NT_037436.4:9130609-9134316` | bol | 3708 | 1.0000 | `FBte0000007` (Dmel\412) | 3708 | 1.0000 | 1.0000 | 0.9979 | 0.9950 | `FBte0000007` (Dmel\412) | 1.0000 | yes | yes | . | `DM412_I` | 0.8633 | no | yes |
| `NT_037436.4:11564833-11572404` | CG33267 | 7572 | 0.9991 | `FBte0000007` (Dmel\412) | 7565 | 0.9991 | 0.9995 | 0.9970 | 0.9962 | `FBte0000007` (Dmel\412) | 0.9995 | yes | yes | . | `DM412_I` | 0.8634 | no | yes |
| `NT_037436.4:13525211-13532953` | bru3 | 7743 | 0.9978 | `FBte0000100` (Dmel\roo) | 7726 | 0.9978 | 0.9994 | 0.9966 | 0.8586 | `FBte0000100` (Dmel\roo) | 0.9994 | yes | yes | . | `Roo_I` | 0.8888 | no | yes |
| `NT_037436.4:16945780-16954879` | Obp73a | 9100 | 0.9992 | `FBte0000100` (Dmel\roo) | 9093 | 0.9992 | 0.9995 | 0.9986 | 0.9982 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9052 | yes | yes |
| `NT_037436.4:21306199-21315305` | Pc | 9107 | 0.9977 | `FBte0000100` (Dmel\roo) | 9086 | 0.9977 | 0.9993 | 0.9969 | 0.9947 | `FBte0000100` (Dmel\roo) | 0.9993 | yes | yes | . | `Roo_I` | 0.9038 | yes | yes |
| `NT_037436.4:22866035-22867115` | CG33170 | 1081 | 0.9889 | `FBte0000341` (Dmel\Doc) | 1069 | 0.9889 | 0.9935 | 0.9991 | 0.9944 | `FBte0000341` (Dmel\Doc) | 0.9935 | yes | yes | . | `DOC` | 0.9898 | yes | no |
| `NT_033777.3:8101814-8104845` | CG7900 | 3032 | 0.9987 | `FBte0000800` (Dmel\G2) | 3028 | 0.9987 | 0.9997 | 0.9974 | 0.9964 | `FBte0000800` (Dmel\G2) | 0.9997 | yes | yes | . | `G2_DM` | 0.9987 | yes | no |
| `NT_033777.3:10255427-10260813` | Sirt6 | 5387 | 0.9955 | `FBte0000133` (Dmel\I-element) | 5361 | 0.9952 | 0.9955 | 0.9983 | 0.9978 | `FBte0000133` (Dmel\I-element) | 0.9955 | yes | yes | `FBte0000242` (Dtei\I-element):0.96 | `I_DM` | 0.9954 | yes | yes |
| `NT_033777.3:21761178-21768516` | CG42335 | 7339 | 0.9984 | `FBte0000015` (Dmel\mdg1) | 7327 | 0.9984 | 0.9993 | 0.9901 | 0.9713 | `FBte0000015` (Dmel\mdg1) | 0.9993 | yes | yes | . | `MDG1_I` | 0.8787 | no | no |
| `NT_033777.3:23851113-23858726` | CG34355 | 7614 | 0.9873 | `FBte0000918` (Dmel\opus) | 7517 | 0.9873 | 0.9995 | 0.9991 | 0.9876 | `FBte0000918` (Dmel\opus) | 0.9995 | yes | yes | . | `Nomad_I` | 0.8634 | no | no |
| `NT_033777.3:25832743-25841871` | alpha4GT2 | 9129 | 0.9957 | `FBte0000100` (Dmel\roo) | 9090 | 0.9957 | 0.9995 | 0.9980 | 0.9943 | `FBte0000100` (Dmel\roo) | 0.9995 | yes | yes | . | `Roo_I` | 0.9036 | yes | yes |
| `NT_033777.3:29738315-29739728` | Gnpnat | 1414 | 0.9943 | `FBte0000154` (Dmel\hobo) | 1406 | 0.9943 | 0.9943 | 1.0000 | 0.4752 | `FBte0000154` (Dmel\hobo) | 0.9943 | yes | yes | . | `hobo` | 0.9943 | yes | no |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `k13_w5`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 16 | 16 | 32 |
| `no` | 1 | 0 | 1 |
| total | 17 | 16 | 33 |

##### `covered_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `k13_w5`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 21 | 11 | 32 |
| `no` | 0 | 1 | 1 |
| total | 21 | 12 | 33 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one record of the Dfam library (columns), list `k13_w5`

| FlyBase / Dfam | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 16 | 16 | 32 |
| `no` | 1 | 0 | 1 |
| total | 17 | 16 | 33 |

##### `spanned_90_by_one_target`: one record of the FlyBase set (rows) against one other intron (columns), list `k13_w5`

| FlyBase / one other intron | `yes` | `no` | total |
|---|---:|---:|---:|
| `yes` | 21 | 11 | 32 |
| `no` | 0 | 1 | 1 |
| total | 21 | 12 | 33 |

##### Best element of each intron in the FlyBase set, list `k13_w5`

| Best element | Type and subtype (GFF file) | Length of the record | Introns | `covered_90_by_one_target` `yes` | Lowest and highest `best_target_identity_with_gaps` |
|---|---|---:|---:|---:|---|
| `FBte0000100` (Dmel\roo) | LTR Bel-Pao | 9092 | 10 | 10 | 0.8586 to 0.9982 |
| `FBte0000007` (Dmel\412) | LTR Gypsy | 7567 | 8 | 8 | 0.9064 to 0.9962 |
| `FBte0000133` (Dmel\I-element) | LINE I | 5371 | 2 | 2 | 0.9978 to 0.9984 |
| `FBte0000800` (Dmel\G2) | LINE Jockey | 3102 | 2 | 2 | 0.9922 to 0.9964 |
| `FBte0000015` (Dmel\mdg1) | LTR Gypsy | 7480 | 1 | 1 | 0.9713 to 0.9713 |
| `FBte0000154` (Dmel\hobo) | DNA hAT | 2959 | 1 | 1 | 0.4752 to 0.4752 |
| `FBte0000179` (Dmel\Tirant) | LTR Gypsy | 8526 | 1 | 1 | 0.9238 to 0.9238 |
| `FBte0000279` (Dmel\blood) | LTR Gypsy | 7410 | 1 | 1 | 0.9902 to 0.9902 |
| `FBte0000333` (Dmel\springer) | LTR Gypsy | 7546 | 1 | 1 | 0.9929 to 0.9929 |
| `FBte0000341` (Dmel\Doc) | LINE Jockey | 4725 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000559` (Dmel\1360) | DNA P | 3409 | 1 | 0 | 0.9197 to 0.9197 |
| `FBte0000603` (Dmel\Rt1b) | LINE R1 | 5171 | 1 | 1 | 0.9993 to 0.9993 |
| `FBte0000660` (Dmel\flea) | LTR Gypsy | 5034 | 1 | 1 | 0.9944 to 0.9944 |
| `FBte0000692` (Dmel\rover) | LTR Gypsy | 7318 | 1 | 1 | 0.9807 to 0.9807 |
| `FBte0000918` (Dmel\opus) | LTR Gypsy | 7521 | 1 | 1 | 0.9876 to 0.9876 |

#### The counts of the three lists side by side, both libraries

| List | Column | Introns | `yes` for one record of the FlyBase set | `yes` for one record of the Dfam library | `yes` for either | `yes` for one other intron | `no` for all three |
|---|---|---:|---:|---:|---:|---:|---:|
| `run004` | `covered_90_by_one_target` | 32 | 31 | 16 | 32 | 20 | 0 |
| `run004` | `spanned_90_by_one_target` | 32 | 31 | 16 | 32 | 20 | 0 |
| `k11_w3` | `covered_90_by_one_target` | 32 | 31 | 16 | 32 | 20 | 0 |
| `k11_w3` | `spanned_90_by_one_target` | 32 | 31 | 16 | 32 | 20 | 0 |
| `k13_w5` | `covered_90_by_one_target` | 33 | 32 | 17 | 33 | 21 | 0 |
| `k13_w5` | `spanned_90_by_one_target` | 33 | 32 | 17 | 33 | 21 | 0 |


What the tables of this part show. **[ran]** for each point, from the table named

1. The file from FlyBase, uncompressed, is byte for byte `current/transposon_sequence_set.fa` of the public repository `bergmanlab/drosophila-transposons`, which its readme calls version 10.2 of August 2021. So there is one whole-element library to report, not two. The *D. melanogaster* file of the repository holds 127 of its 180 sequences under family names. Only 4 sequences of the set are also records of the Dfam library, letter for letter. **[ran]**
2. The list of run 004, and the same for `k11_w3`: 31 of 32 introns have `yes` in `covered_90_by_one_target` against the FlyBase set, and the same 31 in `spanned_90_by_one_target`. With Dfam it was 16. For `k13_w5` it is 32 of 33. **[ran]**
3. All 16 introns that have `no` against Dfam have `yes` against the FlyBase set. What was measured for them: 98.7% to 100% of their bases lie opposite bases of one record, which is `Dmel\412` for 8, `Dmel\roo` for 2, and `Dmel\springer`, `Dmel\flea`, `Dmel\blood`, `Dmel\Tirant`, `Dmel\mdg1`, and `Dmel\opus` for one each. Their identities are in the table per intron. **[ran]**
4. One intron has `no` against the FlyBase set: `NT_033778.4:14497445-14498557`, 1,113 bases, in `Cpsf160`. 980 of its bases (88.05%) lie opposite bases of `Dmel\1360`, at an identity of 0.9582 over aligned bases. Against Dfam, 99.19% of its bases lie opposite the record `ProtoP_A`. So each of the 32 introns has `yes` against one record of at least one of the two libraries, and none has `no` in all three columns. **[ran]**
5. The identity over alignment columns is well under the identity over aligned bases for a few introns, for example 0.8586 against 0.9966 for one intron opposite `Dmel\roo`, 0.9064 for one opposite `Dmel\412`, and 0.4752 against 1.0000 for the intron opposite `Dmel\hobo`. In those alignments one of the two sequences has a stretch that the other lacks. **[ran]** for the numbers, **[inferred]** for the last sentence
6. Whether any of these sequences was inserted in the reference strain, and when, is not shown by this part either. **[read]** (the specification)

## 17. Step J: resources

#### Resources of the `assembly_junctions.py` commands of step C (`provenance/run-logs/SETTING.NAME.junctions.time`)

| Setting | Assembly | Wall time, seconds | User and system time, seconds | Maximum resident set size, kB | The same in GiB |
|---|---|---:|---:|---:|---:|
| `k11_w3` | `ref` | 27.63 | 27.44 | 334,352 | 0.32 |
| `k11_w3` | `iso1` | 34.91 | 34.71 | 345,796 | 0.33 |
| `k11_w3` | `a4` | 38.02 | 37.83 | 348,880 | 0.33 |
| `k11_w3` | `a4old` | 31.02 | 30.82 | 335,824 | 0.32 |
| `k13_w5` | `ref` | 18.46 | 18.33 | 332,476 | 0.32 |
| `k13_w5` | `iso1` | 24.09 | 23.88 | 336,932 | 0.32 |
| `k13_w5` | `a4` | 26.30 | 26.11 | 335,604 | 0.32 |
| `k13_w5` | `a4old` | 24.51 | 24.33 | 334,612 | 0.32 |

#### Wall time of the flank alignments of step E, per setting (16 `minimap2` commands each)

| Setting | What the job printed |
|---|---|
| `k11_w3` | k11_w3 flank alignments: 73 seconds, 16 threads |
| `k13_w5` | k13_w5 flank alignments: 72 seconds, 16 threads |

`retrodetector prepare-annotation` of step B: 7.42 seconds of wall time, 0.25 GiB maximum resident set size (`provenance/run-logs/stepB.prepare-annotation.time`). **[ran]**

#### Wall time of each step of the main job

| Step | Seconds |
|---|---:|
| A | 2 |
| B | 7 |
| C | 240 |
| D | 11 |
| E | 306 |
| F | 48 |
| G | 15 |
| H | 36 |
| I | 6 |


## 18. Anything surprising

1. **The places did not change.** The specification says of step E: "So the number of places differs from run 004, and that is expected." In all eight tables the number, the identifiers, and every shared column of the places are those of run 004 (section 12). **[ran]** The rule can only change a place when a row that is set aside overlaps a place of rows that count, and in this data that never happens. **[inferred]** from the columns `members_set_aside` and `set_aside`
2. **The junctions that are not right between 30 and 39 bases are mostly tRNA genes** with no row at all (section 11): they are not right for another reason than a short exon next to a longer one. **[ran]** for the count, **[inferred]** for the reading
3. **Flanks that do not align to their own assembly at all:** 317 of 3,348 for `k11_w3.a4`, and 66 to 476 in the other tables (section 14). A flank is a copy of 300 to 500 bases of the assembly, so I expected every flank to have at least one alignment. **[ran]** for the counts, **[inferred]** for the expectation
4. **The count of introns covered to 90% by one element depends on how the library cuts LTR elements:** 16 of 32 with Dfam's records, 31 of 32 with the FlyBase set, where each such element is one record (section 16.1). **[ran]**
5. **Step 0 took 23 minutes for the six tables on four cores,** about twice what the specification says for two cores (section 7). The tables are the same. **[ran]**
6. **Smaller seeds in the close-up find 24 more junctions without their intron** in the places of `a4` for the table of `k13_w5`, and lose one in the places of `ref` (section 15). **[ran]**
7. **The file from FlyBase is version 10.2 of the canonical set.** The readme of the repository it comes from still says that FlyBase stopped at version 9.42 of 2009. The file that Rhyker downloaded on the day of the run is the repository's current file, byte for byte (section 16.1). **[ran]** for the comparison. That it was taken from FlyBase is what Rhyker told me, and I did not see the address. **[read]**

What I did not do: I opened no output of RetroDetector on any sample, compared nothing with run 001 or run 003, changed no threshold or setting, and added no filter. I opened nothing that belongs to the curation of the Bai et al. panel and did not look for it. From the directory of run 004 I read the input files of section 5 and, as models, my own scripts of that run, and I changed nothing there. **[ran]**

## 19. Files

### 19.1 In this directory

| Path | What |
|---|---|
| `005-report.md` | this report |
| `step0/table_comparison.txt` | step 0: the six comparison lines |
| `stepA/inputs.check.txt` | step A |
| `rows/*.summary.json`, `summary/*.summary.json`, `summary/*.ref.control.tsv` | step C |
| `control/` | step D: the six files |
| `places/*.places.tsv`, `places/k11_w3_vs_k13_w5.*`, `alleles/SETTING/*.alleles.tsv` and `*.summary.json` | step E |
| `strata/*.strata.json`, `strata/*.strata.tsv` | step F |
| `diagnosis/*.flanks.json`, `diagnosis/k11_w3.a4.flanks.tsv` | step G |
| `recheck/*.targets.tsv`, `*.original.tsv`, `*.original.records.tsv`, `*.original.json`, `*.recheck.tsv`, `*.recheck.junctions.tsv`, `*.recheck.json` | step H |
| `introns/*.introns.tsv`, `*.links.tsv`, `*.places.tsv`, `*.introns.json`, `*.each_other.tsv`, `*.elements.tsv`, `*.crosswalk.tsv`, `*.crosswalk.json`, `library.txt`, `check.tsv` | step I |
| `introns/library.records.tsv` | not asked for: the 387 records of the Dfam library, with name, accession, length, and taxon |
| `introns/flybase/*.elements.tsv`, `introns/flybase/library.txt`, `introns/flybase/library.records.tsv` | step I again with the set that FlyBase distributes (section 16.1): the three tables of the elements, the record of the library, and its 180 records with their names |
| `left-on-cluster.tsv` | path, bytes, lines, and SHA-256 of every file left on cluster storage |
| `files.sha256` | SHA-256 of every other file in this directory |
| `provenance/scripts/` | the job scripts, the conversion script of the library, and the scripts that made this report and this directory |
| `provenance/slurm/` | standard output and standard error of the four jobs |
| `provenance/run-logs/` | the logs of the run: test output, seconds, `/usr/bin/time` files, what the `places` commands printed, input checksums |
| `provenance/environment/` | versions and package lists |
| `provenance/ann/` | `fly.summary.json` and `fly.skipped.tsv` of step B |
| `provenance/recheck/` | what each `prepare` command of step H printed |
| `provenance/report/` | the template of this report and the generated tables |

No file of the list of deliverables is over 5 MB, so none was skipped. No FASTA, BAM, SAM, or PAF file and no table of junction rows is in this directory. **[ran]** (the script that assembled the directory checks both)

### 19.2 Left on cluster storage

154 files, 1,515,067,424 bytes stay under `/scratch/rranallo-benavidez/retrodetector-work/run005/work`: the annotation files of step B, the junction rows and the tables per junction of step C, the FASTA files of the flanks and the SAM files of step E, the FASTA files and the close-up junction rows of step H, the FASTA and PAF files of step I, the two libraries of elements with the files they were made from, the files fetched from the repository `bergmanlab/drosophila-transposons`, and the six tables of step 0. The same table is `left-on-cluster.tsv`. Scratch on this cluster is purged of files that have not been read for 30 days. **[ran]** for the table, **[read]** for the purge

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | 11,729,494 | 154,744 | `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa` | 90,610,944 | 1,132,475 | `a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.skipped.tsv` | 362 | 10 | `be596743aaf67e61445ed33bfd08bff675884875d574d8869e560e4f192eed90` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.summary.json` | 1,122 | 38 | `0cf1f35c13d9e56eb02c6317025f32dc126c3e395c19e1007e431d2075272aab` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.transcripts.tsv` | 6,938,040 | 35,358 | `d0e0308cb33fa28cef3c883c6659362462799c7e07c6ed8efbf848254d44f6dc` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k11_w3.a4.junctions.tsv` | 38,375,779 | 182,650 | `77be67f3a4b8835fba6c947a3ba689f9b04392e3b9082d445d6c569ba89f4890` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k11_w3.a4old.junctions.tsv` | 35,748,944 | 170,401 | `a89f4b45f6e8dfe6bde68b1106762fae22cc47ccc605d9dfa15f16ac0c1d1c22` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k11_w3.iso1.junctions.tsv` | 37,324,567 | 177,168 | `424a2d82e5065109b9dc25d132b60898c40029b5e305894843d31d44249598c6` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k11_w3.ref.junctions.tsv` | 35,493,847 | 166,473 | `c415f05c3b88f7d251cc05ccad16d3f4559b216d7f27373f5cccd7a780af3496` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k13_w5.a4.junctions.tsv` | 35,667,346 | 169,626 | `0ccb3758fbee290122ddc481d42cdca37e6ee51457c2bd9ba8c3326aa90f59fd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k13_w5.a4old.junctions.tsv` | 35,411,815 | 169,011 | `04f77d66573d5b7f67fa8828f574290e5c923ed0b4101ba9b46ac0c375649d47` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k13_w5.iso1.junctions.tsv` | 35,969,336 | 171,043 | `a7db597680f96fc4746fe453169fd76ae1ec690de9d479b4c536c21e56d1bf87` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k13_w5.ref.junctions.tsv` | 35,063,918 | 164,647 | `f56c98b1c2dd3218ae1a67f59c83c8674823ccec2dd2e9df194694b623a22e52` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k11_w3.a4.per_junction.tsv` | 9,317,259 | 154,744 | `f49b371db8948af2f0f11db54b32f478f3e35c24b50a3e012067b9b375030ad8` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k11_w3.a4old.per_junction.tsv` | 9,317,218 | 154,744 | `ea8682a5d980b2f5ec0b5d177d5e050f0083c97d1ccfcaa0a20cb4f6ea189bfa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k11_w3.iso1.per_junction.tsv` | 9,317,266 | 154,744 | `ee9db4b17a43142ffafebdf8f65501f78438ad0de11c712264c14e203c9b74c5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k11_w3.ref.per_junction.tsv` | 9,317,199 | 154,744 | `68c58643b0b9e811b3a672e57483b7063301ae794b082d94e7b41b6271c51777` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k13_w5.a4.per_junction.tsv` | 9,317,226 | 154,744 | `4dbe98ee48178dcccc0bde8d2a8d875266acaa99a35d245fb3db111919d42e28` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k13_w5.a4old.per_junction.tsv` | 9,317,210 | 154,744 | `bb82c0a7fccf9a7e60cc1e52d4d4febbefacf2e051d861a656489ca452ef237b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k13_w5.iso1.per_junction.tsv` | 9,317,257 | 154,744 | `7b6caa3b20d7e2fd1a2efaeea3b0c7cf35c227bcb74c6027a72a6aaa5f55776e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/rows/k13_w5.ref.per_junction.tsv` | 9,317,189 | 154,744 | `c8f0574e37247df750268d7407f96984622c36ceee1220b334e2398151444056` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/places/k11_w3.a4.flanks.fa` | 1,806,627 | 6,696 | `d91c82ba094eda21fa0a562bb9ac43c7669aa92786f484986853f34d1f336886` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/places/k11_w3.a4old.flanks.fa` | 1,469,364 | 5,432 | `d11d30c1a44617553f40de8201e3de06aa0be6c7bd56f1ba9828b5738e18fe6d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/places/k11_w3.iso1.flanks.fa` | 1,828,327 | 6,750 | `5af44a912f52cd491cfa589332d5ed3f28c170ff51278e46157c2948a6fdd37a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/places/k11_w3.ref.flanks.fa` | 999,955 | 3,708 | `ce59b1aba2558a29aac63c81c3992f80ed789079c6df1670dfc73bd368b2143f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/places/k13_w5.a4.flanks.fa` | 1,689,082 | 6,260 | `fdff6bfa67e99c13ec5072ede3335c51ceb34b66e62280915e2cfc69e0456a46` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/places/k13_w5.a4old.flanks.fa` | 1,342,021 | 4,962 | `9fa1abea9017eaa966aa337f5e939474c04c923fb067b4a02db76277b764e3dd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/places/k13_w5.iso1.flanks.fa` | 1,698,505 | 6,270 | `bebfe8b6d9db37792a51ee3a9d569c045c6f7dfdd08ded9030bb353ac363e179` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/places/k13_w5.ref.flanks.fa` | 828,843 | 3,074 | `7ee23cff7f20366f7915c2264c8adf980f479159922cf15de0a2cca234f520c9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/a4.on_a4.sam` | 43,145,619 | 231,243 | `d8cafe4daebff2fa466aa3726274adbca33e97deda1ca70d8965d335da09cb3f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/a4.on_a4old.sam` | 30,840,598 | 168,373 | `4ef7368adf9d9c52a9c4bb278b941ba682ff184426a78fa0e7cb30f8b23c38dd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/a4.on_iso1.sam` | 41,544,663 | 219,744 | `99c3e9162a4fbc08b55a61b7a1fedffb6ea9bcdf4a128f4ff0fa6c991dbec5ce` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/a4.on_ref.sam` | 21,462,134 | 108,436 | `cd174b42322a753353dbc04b831697e451e8307043cb2fd81d46e97274e59eb6` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/a4old.on_a4.sam` | 34,213,481 | 185,419 | `ce6dfe8cc5a1e1a53c106d3f897f22151f8f4cf3abef0c959e45ff8cb1c0c7ca` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/a4old.on_a4old.sam` | 26,095,658 | 143,810 | `cb74f1effaddf540739d0d420f38c18dec991914132f8e2291b018d06e780402` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/a4old.on_iso1.sam` | 33,007,698 | 176,244 | `fdad627bb308c92c5294b142d249a141da8158f15ac612e5f6d40c6c6029f3c4` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/a4old.on_ref.sam` | 14,113,216 | 71,656 | `34ba906ff65453586e2a09869c9a8ff9677090a96f141a1622fbbfa1ab8001a7` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/iso1.on_a4.sam` | 40,856,127 | 214,256 | `a788dfe232b2d7a78b66cb858f1bfdeda8af6555d6a584601e044b8343ab3b4d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/iso1.on_a4old.sam` | 31,888,817 | 171,646 | `6da6efd4607deb5707ce33c80cf8372b857d2c1fd1d657ba8a1981061e3ed273` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/iso1.on_iso1.sam` | 42,511,566 | 224,241 | `7ddb3216b59be171d291fe060c09ff1b4ea3f6a742cc6b7eac1c4595363119c4` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/iso1.on_ref.sam` | 22,668,059 | 112,898 | `e6a3e9a94ba8a3d8aa5d901307ed05a2210c50c1c6548aa38bafeaeabd498386` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/ref.on_a4.sam` | 20,358,983 | 103,333 | `c7d5c903b7233d28ba1792fc79d7bb3a6ff2c68a01ccdfd886f2b524fd7db2e3` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/ref.on_a4old.sam` | 14,820,557 | 77,964 | `e33dfbd255b5188677d080841784b636131416812ef29cd0ee4e994877cf6c5b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/ref.on_iso1.sam` | 20,563,388 | 104,381 | `389720ef350f472bca0a68177779759ec6c76dfb5fa256303f6e9f35834089d7` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k11_w3/ref.on_ref.sam` | 7,691,627 | 38,674 | `a56f956816a604e8cdb7458ec65cc2651f5ef4c852208ff7351c5e3d81c30d3b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/a4.on_a4.sam` | 42,636,269 | 228,832 | `10cf20ea8c7bf3aadf9d02faf93bc0a8bda99313400a185721803ec7509565ce` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/a4.on_a4old.sam` | 30,496,117 | 166,615 | `9000d70d4521c73f49abd8bd61a134906dabf19006332304c8d2a1c8a994266e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/a4.on_iso1.sam` | 41,026,198 | 217,191 | `02768416621084d344d1a6850294b4e06459ef095ff1bb7fe2df8bbf764d3cb9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/a4.on_ref.sam` | 21,310,094 | 107,547 | `55dd7dca2df522a63a05d4bc259e39a2397a68ecaa5d4d8586a7bb096425b345` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/a4old.on_a4.sam` | 33,255,321 | 180,494 | `f2248eee33955a60eddde9d38d3603c0bd0836b1a2d5879c305f4b048ddd63eb` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/a4old.on_a4old.sam` | 25,316,520 | 139,744 | `99f3b5edde7135dfa91d8c6f6babd04c8213fe99f829a9798ed83f9a03799b1c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/a4old.on_iso1.sam` | 32,047,688 | 171,302 | `e030fd150e29747886d9a4a90c3e0df79ed68bd96016e159655eab9da4ae7294` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/a4old.on_ref.sam` | 13,771,159 | 69,965 | `64d252753c933a4f27f5f919ba647c7832639bafd9edd510d9a511df6abb9a5a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/iso1.on_a4.sam` | 40,564,046 | 212,760 | `19dda8bd015c1efe4c128203c962b9db88aa080d79b9ade0bad9cc48eae4483d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/iso1.on_a4old.sam` | 31,644,031 | 170,149 | `9cba4d5873a86ec1baff3fc8263846f6f247f2122fcb6dbfb2ed63dd5e2c1b0f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/iso1.on_iso1.sam` | 42,368,903 | 223,464 | `8599e1d97b69b38dff8a9e05512fd2fd8868636936ab36ba87e4617e46bf5442` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/iso1.on_ref.sam` | 22,540,091 | 111,913 | `510c108e4cbc41ff9cdc2d37d05127e9ae1406005f0f838454c91d7c63516344` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/ref.on_a4.sam` | 18,693,402 | 95,734 | `cf279baa251c76414a9ddd1b11c1a89133807524ee2f83dcf92820c1c1e0d593` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/ref.on_a4old.sam` | 13,479,367 | 71,801 | `71d4b1ccb1b36345ab2830e9bee690eed48f8fa4e7de2ffb6b901aa7da13a047` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/ref.on_iso1.sam` | 18,858,772 | 96,743 | `6ebb5dc6ca7e80e2fd3454a91c7b6a02cc38437a2cc2d3fbe662a391c510fbc9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/flanks/k13_w5/ref.on_ref.sam` | 6,650,892 | 33,658 | `e250b4e5d7fff0eb48a4c66302475257bcf5770e26dada3b1dd2c5800969931a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_iso1.targets.fa` | 93,436 | 40 | `730ea478bf08a3941016f9719b67b8e0846ee5db2aa382fefab697bc40c0d12d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_ref.targets.fa` | 118,307 | 50 | `54d6a42e9c6c77bc15f860bb78c3cc015d5af0fb7ca0e7b151e1830382e3be7c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.iso1.at_a4.targets.fa` | 83,492 | 36 | `24de6b36fb61689fb2d6003c54a5b8f81655a66c1c8d80907a5580b257372a3a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.ref.at_a4.targets.fa` | 80,095 | 34 | `2388b90687298d4d1612e313694ccac2cf35328c23bd759164abf649e039b73f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.targets.fa` | 62,101 | 26 | `963aa51de4c8b1f210bd33f41b930c7c57eae5815314ddd9995ce62a355abeb5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.targets.fa` | 76,212 | 32 | `3782840d5c9698d8de73ede427fab4d930a83c69995b21080a88447fdf382b94` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.targets.fa` | 29,123 | 12 | `f4ea570bc1ac2e4858ffb1f029b540dcea7f3c741e68bf0946b4761eb8b5718d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.targets.fa` | 33,434 | 14 | `6f2288da5e0c3e620baf7b47ddfa2f43a095797f5f23df2f83a30d14701feea3` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_iso1.transcripts.fa` | 200,990 | 88 | `8e99485ea4a5bcf09c6a206a264b40952af06cecee522b2d93103b31a52b354a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_ref.transcripts.fa` | 188,111 | 88 | `68f1dedc19aefa08ec7a08e535bf9c3f9cfb2818a9d8fa997917b6185e6b6e2a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.iso1.at_a4.transcripts.fa` | 114,888 | 54 | `0689ade447892000fd953a3c65c6f2602c236549f81f63ec249a03b674c9227c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.ref.at_a4.transcripts.fa` | 145,996 | 66 | `3cb5c2181c2cb053308e7aeafbaf9dda5c25ea9d96fab5f1ecb40f2405fd46a9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.transcripts.fa` | 78,498 | 66 | `d83330670da1466d8c6a98edcf4e361136175668e7ae684ff8131fc141751db6` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.transcripts.fa` | 86,490 | 68 | `409c0b4dc9c62c135fa173eca3dfdb9ffbec56ae4fc2e050b753695f0fa7ddfa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.transcripts.fa` | 59,094 | 18 | `4a4cce512e781502b1187dd677f8d661e2ada25d5e8a74dfe8ed22a03aad0f4f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.transcripts.fa` | 29,220 | 16 | `773d3247cc9954604f8d7d4652cd2e6a0117f47f332c3317510fb4c7c1acf1d9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_iso1.local_k11_w3.junctions.tsv` | 11,519 | 60 | `04b1aa26283cc57b3f0124febcec2096bda5f02f6afc60b30ffa4d977939f614` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_iso1.local_k11_w3.recheck.junctions.tsv` | 10,370 | 59 | `cb777eb802eae8eb12b7a036c60aa0e9616b6a31ed8b8b7f8fd33964ab85fd84` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_ref.local_k11_w3.junctions.tsv` | 10,962 | 57 | `6b2dd4fa1889dc0622befbfe7a3f191ee90a6f50c9120331216ea198795bce26` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_ref.local_k11_w3.recheck.junctions.tsv` | 8,127 | 50 | `b714584d438c784f3c57d914f503377388c451b996fc0548a946685d63cf2171` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.iso1.at_a4.local_k11_w3.junctions.tsv` | 5,506 | 28 | `2f7833f03952d23cadc4b46cb1f5b9d46337c93c0610998322c98766bd95d91d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.iso1.at_a4.local_k11_w3.recheck.junctions.tsv` | 5,816 | 42 | `73713c7db8f8900efd4bca5d1607da5eefcd0cddd3fd4f510b699849c5999b09` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.ref.at_a4.local_k11_w3.junctions.tsv` | 7,318 | 38 | `a8f4163a9084d0b40f156e163102d2f6bf415da237db82c1aca8536f495083b5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.ref.at_a4.local_k11_w3.recheck.junctions.tsv` | 7,292 | 50 | `573d35d4e3ed3673eeaf5a04d093e9b4b6194a2fb2017fd70ba3290faf253db7` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.local_k11_w3.junctions.tsv` | 12,790 | 68 | `9cba86fb79437f6da724d1cca0d3f4c6943013f914eb07b52f8988c7072409d5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.local_k11_w3.recheck.junctions.tsv` | 8,282 | 46 | `2f8f8f96f218690af3a7fe16fc8211064a7c26489697f25e18d5bc48b8a3eb01` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.local_k13_w5.junctions.tsv` | 7,741 | 40 | `5d94b81fc944430ead756f8992b06d6d00b42fbe076d849bc9143f6cc971b46a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.local_k13_w5.recheck.junctions.tsv` | 6,202 | 46 | `2e1ee326881d321fd46caebd49c4e04eb7f909261a0f4f736acad5400d6e6bb3` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.local_k11_w3.junctions.tsv` | 13,546 | 72 | `7a46cd540f6ef0a03f93b323599ff21c04445f2c068d9319cd17e72d10e336eb` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.local_k11_w3.recheck.junctions.tsv` | 9,000 | 49 | `057567cf031e59e42c4ae84132eab1d8a00b6f43146f852c40bc0e6887511bbd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.local_k13_w5.junctions.tsv` | 8,493 | 44 | `7e8b6178ae03c361f7f2cd497dd369e5e087a8ecf918b10d5f5fce165597b331` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.local_k13_w5.recheck.junctions.tsv` | 6,920 | 49 | `2299f080aee0bae202a6a1ef718867c966c67ed8ea20926c463d2d9b42ae9e8e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.local_k11_w3.junctions.tsv` | 1,746 | 7 | `483325217ab88dcdf6be55eab70035caf9b51397ed9cd1aa509598d045ebeebe` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.local_k11_w3.recheck.junctions.tsv` | 1,465 | 10 | `58c8654dc777e327e8368e0dbd7936f3f846d925d8e6d80eb3e5d3d861ca75b0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.local_k13_w5.junctions.tsv` | 847 | 2 | `7953c67d43a0c10f004952e8064b4a64a5b6b463e0caa5c060bee93f5cacbaf9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.local_k13_w5.recheck.junctions.tsv` | 1,293 | 10 | `e6b7877b2d802c21a34406294845b3b133b556cedf7150bfd2713a4e22a4acbb` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.local_k11_w3.junctions.tsv` | 2,112 | 9 | `1293b6e4e0d3f02d16d85fbfa62f2e6c4c745dd7fa47a926da6cd37e0ee9e1f9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.local_k11_w3.recheck.junctions.tsv` | 1,462 | 9 | `b321348f757f21f115dbb2df291190281daf778aaf0b37f341989dd5fe16c1aa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.local_k13_w5.junctions.tsv` | 1,399 | 5 | `d47191233594082e4f749b7c37a0409db3f97764c5d88447d5077f1907d84345` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.local_k13_w5.recheck.junctions.tsv` | 1,363 | 9 | `d583a6340ba3c4d66d722e16cab69cd5d8026d280ecb182c7253a07a916875c7` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_iso1.local_k11_w3.per_junction.tsv` | 9,317,025 | 154,744 | `36d191ccc7a78ab2a2d577b05ef79fca3a897666c10844153cdd03cb940aba28` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_ref.local_k11_w3.per_junction.tsv` | 9,317,025 | 154,744 | `7cb1a27c27f9baf03db96b8613691ad581fcb98bfb62a2064daa32842cc87c41` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.iso1.at_a4.local_k11_w3.per_junction.tsv` | 9,317,025 | 154,744 | `061c11392fd6e77d42f0e1dd7d83dcc614c68588bc6e3964f428a1cbb5373efe` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.ref.at_a4.local_k11_w3.per_junction.tsv` | 9,317,025 | 154,744 | `e9258359613913f4a6d49befcd543895c815abb94133757b663b7ce6eef96078` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.local_k11_w3.per_junction.tsv` | 9,317,025 | 154,744 | `59457b4cf84c296cb334250db9beeeae5b459e688d71ed9353ce79c0740b1fd9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.local_k13_w5.per_junction.tsv` | 9,317,025 | 154,744 | `52c07c883acf340146ff2c6abcab877f1b1adffb4c0b2c15cdf3096df4462efe` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.local_k11_w3.per_junction.tsv` | 9,317,025 | 154,744 | `0db9fbc0e1b29fe845cb342f50ce4d224d2d50ff9b7febc1efbc4ffc797a7004` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.local_k13_w5.per_junction.tsv` | 9,317,025 | 154,744 | `0137738e62588b00142415313a96809075f011387538bddb673f9309bbd89707` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.local_k11_w3.per_junction.tsv` | 9,317,025 | 154,744 | `5cf621e9371619934a69d7964318aac56ab19e1fa2f737a2bdbe2a1f32829c3e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.local_k13_w5.per_junction.tsv` | 9,317,025 | 154,744 | `52553af508924c09e8156abdd94c98b743da08596cfbebbaf80f978db75a1526` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.local_k11_w3.per_junction.tsv` | 9,317,025 | 154,744 | `fb3b670ddda7c256fe3d42b244c389d407b421aebd268aa40213336db7ba562d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.local_k13_w5.per_junction.tsv` | 9,317,025 | 154,744 | `52c595341244ca0c04a55c39e3b9a7fe2167d8a2437c8cf2c3c14d45776df6a3` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_iso1.local_k11_w3.summary.json` | 859 | 34 | `8f3aac842e375070780b42191e94b67333823606f1d7e124a24b32135c049951` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.a4.at_ref.local_k11_w3.summary.json` | 861 | 34 | `2e6d5dbaba817fe3d56271e07e37627bdcec357a5fe68b4c1cec03f0379ae6fa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.iso1.at_a4.local_k11_w3.summary.json` | 813 | 32 | `1ab9046d7205b59b94e8378af3b777ca63fd0252c0397822198e7e59b80d44a0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k11_w3.ref.at_a4.local_k11_w3.summary.json` | 813 | 32 | `1425be50e1b8bf9164301d7e6f4764db30fe02c9b686840fe7ed83efe3154f38` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.local_k11_w3.summary.json` | 859 | 34 | `34e6904e15651be4eb4d73f594b8fbe356ecda88d8c24778e6a5a7c07b36b39d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_iso1.local_k13_w5.summary.json` | 855 | 34 | `c676aee1d34d3d4b383ed8c20ecff6e1ab062939db1649dcfe4e49d87a834a26` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.local_k11_w3.summary.json` | 859 | 34 | `44ccdb6f5ae882a9777ddfb4be51b944f750b43ae00d5fc29cc2d2d246034c4b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.a4.at_ref.local_k13_w5.summary.json` | 855 | 34 | `5a2cb7d2caf578dbfc704edc856c7e181774e953ccfa718a26a767bebe248053` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.local_k11_w3.summary.json` | 810 | 32 | `efbe680741ae39e005a97aa61e02004b74c3931ed3b7f50c073435d7055b5c3d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.iso1.at_a4.local_k13_w5.summary.json` | 766 | 30 | `3310d9dae82b723f97a1cb0e2b37f306ab3c8a3838cf3c43776da091a4560fa9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.local_k11_w3.summary.json` | 811 | 32 | `a6bd12e3d1facc60c384d165f2de817b2bb1c52e218c9576540cdb5d58282232` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/recheck/k13_w5.ref.at_a4.local_k13_w5.summary.json` | 766 | 30 | `ed3e9729b253220e7283af8855182ed74428b7a48126431df24a6b5e716530f0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/k11_w3.a4.at_ref.introns.fa` | 216,584 | 64 | `0daa35bf3ef74cff90b8002eecd4569cef7f0a90f76fa344555d9a6c87b2ed44` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/k13_w5.a4.at_ref.introns.fa` | 225,728 | 66 | `cf060a8e5334ad6980db33863c46db04a471aba767112d792fd9eadcf7bb428f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/run004.a4.at_ref.introns.fa` | 216,584 | 64 | `0daa35bf3ef74cff90b8002eecd4569cef7f0a90f76fa344555d9a6c87b2ed44` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/check.paf` | 158 | 1 | `d88bba5f8478180d90e018a720bafd9235097eb14c72c5fc08e9d1167e5b9350` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/k11_w3.a4.at_ref.each_other.paf` | 115,231 | 529 | `75f4340c79559907e3fadc354da9d1c324934b622db907e3eed2bdc06d5a3333` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/k11_w3.a4.at_ref.elements.paf` | 57,855 | 114 | `9b7f3919ad2bc8a74ee32d0057e65a7add70e26ee92fc9b2420e87d871bd17d0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/k13_w5.a4.at_ref.each_other.paf` | 129,086 | 594 | `c156f6fe91729e4f8bc585149ed3405edd53c06ccae5dfdbd741f1d76ee9d96b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/k13_w5.a4.at_ref.elements.paf` | 58,911 | 117 | `7529479eb20fe129e0de258c6690488a7424f2fc71bd349a4f2d2cd3559690d2` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/run004.a4.at_ref.each_other.paf` | 115,231 | 529 | `75f4340c79559907e3fadc354da9d1c324934b622db907e3eed2bdc06d5a3333` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/run004.a4.at_ref.elements.paf` | 57,855 | 114 | `9b7f3919ad2bc8a74ee32d0057e65a7add70e26ee92fc9b2420e87d871bd17d0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/check.element.fa` | 1,210 | 2 | `8d11fba1c391ba6a2bada7cf7cd73a2179361b550f5c5bc369af38f77f416560` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/check.query.fa` | 1,516 | 2 | `6d0a97677720bd555fe3eabafff7ed98cca1de8d4e35636f6b7570ed7641cbfd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/library.dfam_drosophila.fa` | 1,182,378 | 19,787 | `7998fca73e83234a195bb32735efe05309b08e7d14d8097e4cf25242c1036bd5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/library-source/Dfam-curated_only-1.embl.gz` | 30,902,108 | . | `d368710320429ffcb8196ac0880fd428763221e278984e4fd1832ae129589a54` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/library.flybase.fa` | 814,098 | 13,574 | `8dff7f6c25b357d64184f232eff7e533058492ca7b118a06dac7d54bce13a922` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/flybase-source/transposon_sequence_set.fa.gz` | 244,407 | . | `eaef0f2f782108a78395c5eff12381d0b11373c60a9b8a294cad6e2f5e56c6fd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/flybase/k11_w3.a4.at_ref.elements.paf` | 27,093 | 90 | `c2536ec3debff453a2bf04a07907bdaf724a98c6985d7c63e87c9bf315d8656b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/flybase/k13_w5.a4.at_ref.elements.paf` | 27,750 | 93 | `6a40f4520d7f508f8ffb6af7e2d2e13b0e14a9a8486e619f2a82fccf2520b361` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/flybase/run004.a4.at_ref.elements.paf` | 27,093 | 90 | `c2536ec3debff453a2bf04a07907bdaf724a98c6985d7c63e87c9bf315d8656b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/bergman-source/transposon_sequence_set.fa` | 814,098 | 13,574 | `8dff7f6c25b357d64184f232eff7e533058492ca7b118a06dac7d54bce13a922` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/bergman-source/D_mel_transposon_sequence_set.fa` | 640,581 | 10,650 | `8f06ef5d5010f9caa08938d4b62e8d8f11cdba821765e274c9c13df68c88612d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/bergman-source/transposon_sequence_set.gff` | 188,966 | 924 | `e68526fca03e23b73869f56779dbd49aeef092de6c4d760339d24d4174e15e42` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/bergman-source/transposon_sequence_set.readme.txt` | 23,134 | 464 | `d649efa4a99b2549b37bdf34fdf67d80ade1ac937630973258442243cf286e57` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/step0/locus_matching.held_out_seeds.tsv` | 41,195 | 610 | `a7d7f2bf4ac642b8a8af3a88d60272eec5417c4dc20774eaab288355d92d5917` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/step0/locus_matching.places.tsv` | 261,564 | 3,890 | `2bb9f80e5acbd77073b4d9e774fb17661d2b71fc9757f48b64b2c2914d21f01b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/step0/short_exons.by_length.tsv` | 4,294 | 115 | `70920dc99690304bf7a1d7f6ddc9c2f9460ec7ff357312f197aeb38b56f9982c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/step0/truth_alignment_settings.held_out_seeds.tsv` | 12,538 | 267 | `fca697cc6aaa83a2477981e7a75cb7e7e5f7a66ca496638cdc7108abc49562e2` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/step0/truth_alignment_settings.junctions.tsv` | 180,955 | 3,891 | `ead94a7c33fcd52f98aeaaf25ec32955bfa2b30b795ece210bcda00aa7f86d56` |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/step0/truth_alignment_settings.later_seeds.tsv` | 56,815 | 1,227 | `7c1cf484299edb98aa003f57e0850109eafb90345182dca1311da97297ab332b` |
