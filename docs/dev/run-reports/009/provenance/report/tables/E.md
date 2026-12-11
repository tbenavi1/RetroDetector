`compare/windows.by_class.tsv`, set out with the classes of run 003 and what run 006 kept in columns of their own. Each cell is the junctions that are called, which is to say that meet the minimum of 10 after the genome stage. The first line is how many junctions the column has: **[ran]**

| Table | Reads align elsewhere | Reads mostly hold the intron, kept by run 006 | Reads mostly hold the intron, dropped by run 006 | Reads lack the intron at the gene | Conflicting | No majority | Unclear | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Junctions that run 003 called | 574 | 133 | 734 | 45 | 10 | 4 | 1 | 1,501 |
| `cli:10`, the package's rule, window of 10 | 574 | 133 | 0 | 45 | 10 | 4 | 1 | 767 |
| `cli:25`, the package's rule, window of 25 | 494 | 75 | 0 | 45 | 2 | 4 | 1 | 621 |
| `cli:50`, the package's rule, window of 50 | 440 | 61 | 0 | 43 | 2 | 2 | 1 | 549 |
| `cli:100`, the package's rule, window of 100 | 365 | 50 | 0 | 35 | 2 | 2 | 1 | 455 |
| `span_only:25`, span alone, window of 25 | 540 | 111 | 0 | 45 | 10 | 4 | 1 | 711 |
| `span_only:50`, span alone, window of 50 | 508 | 109 | 0 | 45 | 10 | 4 | 1 | 677 |
| `span_only:100`, span alone, window of 100 | 465 | 107 | 0 | 37 | 10 | 2 | 1 | 622 |

The seven columns of classes are 1,501 junctions together, and the column `All` has 1,501. **[ran]**

The same as the genes with a called junction. A gene with junctions of two classes is in two columns, so the columns do not add up to the last: **[ran]**

| Table | Reads align elsewhere | Reads mostly hold the intron, kept by run 006 | Reads mostly hold the intron, dropped by run 006 | Reads lack the intron at the gene | Conflicting | No majority | Unclear | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Genes of the junctions that run 003 called | 130 | 69 | 254 | 21 | 6 | 2 | 1 | 462 |
| `cli:10` | 130 | 69 | 0 | 21 | 6 | 2 | 1 | 219 |
| `cli:25` | 103 | 27 | 0 | 21 | 2 | 2 | 1 | 148 |
| `cli:50` | 96 | 19 | 0 | 20 | 2 | 1 | 1 | 132 |
| `cli:100` | 84 | 15 | 0 | 17 | 2 | 1 | 1 | 114 |
| `span_only:25` | 124 | 54 | 0 | 21 | 6 | 2 | 1 | 199 |
| `span_only:50` | 118 | 53 | 0 | 21 | 6 | 2 | 1 | 192 |
| `span_only:100` | 109 | 51 | 0 | 18 | 6 | 1 | 1 | 177 |

The junctions that keep their call as a share of those that the window of 10 calls after the genome stage, which is what run 006 kept: **[ran]**

| Table | Reads align elsewhere | Reads mostly hold the intron, kept by run 006 | Reads mostly hold the intron, dropped by run 006 | Reads lack the intron at the gene | Conflicting | No majority | Unclear | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `cli:25` | 494 of 574 (86.1%) | 75 of 133 (56.4%) | 0 of 0 | 45 of 45 (100.0%) | 2 of 10 (20.0%) | 4 of 4 (100.0%) | 1 of 1 (100.0%) | 621 of 767 (81.0%) |
| `cli:50` | 440 of 574 (76.7%) | 61 of 133 (45.9%) | 0 of 0 | 43 of 45 (95.6%) | 2 of 10 (20.0%) | 2 of 4 (50.0%) | 1 of 1 (100.0%) | 549 of 767 (71.6%) |
| `cli:100` | 365 of 574 (63.6%) | 50 of 133 (37.6%) | 0 of 0 | 35 of 45 (77.8%) | 2 of 10 (20.0%) | 2 of 4 (50.0%) | 1 of 1 (100.0%) | 455 of 767 (59.3%) |
| `span_only:25` | 540 of 574 (94.1%) | 111 of 133 (83.5%) | 0 of 0 | 45 of 45 (100.0%) | 10 of 10 (100.0%) | 4 of 4 (100.0%) | 1 of 1 (100.0%) | 711 of 767 (92.7%) |
| `span_only:50` | 508 of 574 (88.5%) | 109 of 133 (82.0%) | 0 of 0 | 45 of 45 (100.0%) | 10 of 10 (100.0%) | 4 of 4 (100.0%) | 1 of 1 (100.0%) | 677 of 767 (88.3%) |
| `span_only:100` | 465 of 574 (81.0%) | 107 of 133 (80.5%) | 0 of 0 | 37 of 45 (82.2%) | 10 of 10 (100.0%) | 2 of 4 (50.0%) | 1 of 1 (100.0%) | 622 of 767 (81.1%) |

**An addition: the same before the genome stage.** The junctions that meet the minimum in the support table of the evidence stage alone (`evidence/wN/wN.junction_support.tsv`), by the same classes. It shows what the wider window takes away on its own, before the genome stage is asked. Every junction that a wider window calls is one of the 1,501: **[ran]**

| Table | Reads align elsewhere | Reads mostly hold the intron, kept by run 006 | Reads mostly hold the intron, dropped by run 006 | Reads lack the intron at the gene | Conflicting | No majority | Unclear | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Evidence stage alone, window of 10 | 574 | 133 | 734 | 45 | 10 | 4 | 1 | 1,501 |
| Evidence stage alone, window of 25 | 494 | 75 | 30 | 45 | 2 | 4 | 1 | 651 |
| Evidence stage alone, window of 50 | 440 | 61 | 3 | 43 | 2 | 2 | 1 | 552 |
| Evidence stage alone, window of 100 | 365 | 50 | 0 | 35 | 2 | 2 | 1 | 455 |

And what the genome stage then takes from each (`junctions_no_longer_meeting_min_support` of the summaries of step D): window of 10: 734 of 1,501; window of 25: 30 of 651; window of 50: 3 of 552; window of 100: 0 of 455. **[ran]**

What each of the two tests takes, for each window: the junctions that the window of 10 calls and "span alone" does not, and those that "span alone" calls and the package's rule does not: **[ran]**

| Window | Called with the window of 10 | Called with span alone | Lost by covering the window | Called with the package's rule | Lost by the inserted bases as well | Called by the package's rule and not by span alone |
|---|---:|---:|---:|---:|---:|---:|
| 25 | 767 | 711 | 56 | 621 | 90 | 0 |
| 50 | 767 | 677 | 90 | 549 | 128 | 0 |
| 100 | 767 | 622 | 145 | 455 | 167 | 0 |

The supporting molecules of the 1,501 junctions, added up (`compare/windows.junctions.tsv`, the columns `supporting_molecules_NAME`). A molecule that supports two junctions is counted twice: **[ran]**

| Table | Supporting molecules, added up over the junctions | Junctions with none | Junctions called |
|---|---:|---:|---:|
| `cli:10` | 126,901 | 580 | 767 |
| `cli:25` | 109,618 | 837 | 621 |
| `cli:50` | 95,296 | 908 | 549 |
| `cli:100` | 79,159 | 1,011 | 455 |
| `span_only:25` | 118,378 | 772 | 711 |
| `span_only:50` | 111,527 | 811 | 677 |
| `span_only:100` | 101,172 | 860 | 622 |

`compare/windows.by_class.tsv`, whole: **[ran]**

| `majority_in_run_003` | `kept_by_run_006` | `junctions` | `genes` | `called_cli:10` | `genes_called_cli:10` | `called_cli:25` | `genes_called_cli:25` | `called_cli:50` | `genes_called_cli:50` | `called_cli:100` | `genes_called_cli:100` | `called_span_only:25` | `genes_called_span_only:25` | `called_span_only:50` | `genes_called_span_only:50` | `called_span_only:100` | `genes_called_span_only:100` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conflicting` | `yes` | 10 | 6 | 10 | 6 | 2 | 2 | 2 | 2 | 2 | 2 | 10 | 6 | 10 | 6 | 10 | 6 |
| `conflicting` | `all` | 10 | 6 | 10 | 6 | 2 | 2 | 2 | 2 | 2 | 2 | 10 | 6 | 10 | 6 | 10 | 6 |
| `intron_deleted` | `yes` | 45 | 21 | 45 | 21 | 45 | 21 | 43 | 20 | 35 | 17 | 45 | 21 | 45 | 21 | 37 | 18 |
| `intron_deleted` | `all` | 45 | 21 | 45 | 21 | 45 | 21 | 43 | 20 | 35 | 17 | 45 | 21 | 45 | 21 | 37 | 18 |
| `intron_present` | `no` | 734 | 254 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `yes` | 133 | 69 | 133 | 69 | 75 | 27 | 61 | 19 | 50 | 15 | 111 | 54 | 109 | 53 | 107 | 51 |
| `intron_present` | `all` | 867 | 315 | 133 | 69 | 75 | 27 | 61 | 19 | 50 | 15 | 111 | 54 | 109 | 53 | 107 | 51 |
| `mapped_elsewhere` | `yes` | 574 | 130 | 574 | 130 | 494 | 103 | 440 | 96 | 365 | 84 | 540 | 124 | 508 | 118 | 465 | 109 |
| `mapped_elsewhere` | `all` | 574 | 130 | 574 | 130 | 494 | 103 | 440 | 96 | 365 | 84 | 540 | 124 | 508 | 118 | 465 | 109 |
| `none` | `yes` | 4 | 2 | 4 | 2 | 4 | 2 | 2 | 1 | 2 | 1 | 4 | 2 | 4 | 2 | 2 | 1 |
| `none` | `all` | 4 | 2 | 4 | 2 | 4 | 2 | 2 | 1 | 2 | 1 | 4 | 2 | 4 | 2 | 2 | 1 |
| `unclear` | `yes` | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `unclear` | `all` | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `all` | `all` | 1,501 | 462 | 767 | 219 | 621 | 148 | 549 | 132 | 455 | 114 | 711 | 199 | 677 | 192 | 622 | 177 |

`compare/windows.junctions.tsv` has 1,501 lines, one for each junction, and is in the folder whole. **[ran]**

The introns of genes and the genes that meet the minimum with each table, from the summaries of step D: **[ran]**

| Table | Junctions that meet the minimum | Introns of genes that meet it (`introns_meeting_min_support`) | Genes with a junction that meets it (`genes_meeting_min_support`) | Genes that meet it by an intron (`genes_meeting_min_support_by_an_intron`) |
|---|---:|---:|---:|---:|
| `cli:10`, the package's rule, window of 10 | 767 | 351 | 219 | 219 |
| `cli:25`, the package's rule, window of 25 | 621 | 258 | 148 | 148 |
| `cli:50`, the package's rule, window of 50 | 549 | 227 | 132 | 132 |
| `cli:100`, the package's rule, window of 100 | 455 | 188 | 114 | 114 |
| `span_only:25`, span alone, window of 25 | 711 | 317 | 199 | 199 |
| `span_only:50`, span alone, window of 50 | 677 | 301 | 192 | 192 |
| `span_only:100`, span alone, window of 100 | 622 | 277 | 177 | 177 |
