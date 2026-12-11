`preflight.runs.tsv`, whole: **[ran]**

| `line` | `run_accession` | `planned` | `archive_status` | `records_1` | `records_2` | `in_step` | `lengths_1` | `lengths_2` | `bases` | `reads_without_a_mate` | `records_as_in_the_list` | `bases_as_in_the_list` | `archive_now_as_in_the_list` | `usable` | `used` | `state` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 303 | SRR835228 | yes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | technical_failure |
| 306 | SRR835242 | yes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | technical_failure |
| 335 | SRR018521 | yes | verified | 21450832 | 21450832 | yes | 45:21450832 | 45:21450832 | 1930574880 | 0 | yes | yes | yes | yes | yes | ok |
| 335 | SRR018522 | yes | verified | 8808367 | 8808367 | yes | 45:8808367 | 45:8808367 | 792753030 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018592 | yes | verified | 10190478 | 10190478 | yes | 75:10190478 | 75:10190478 | 1528571700 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018593 | yes | verified | 10302670 | 10302670 | yes | 75:10302670 | 75:10302670 | 1545400500 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018591 | if_the_preflight_passes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | did_not_pass |
| 399 | SRR933575 | yes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | technical_failure |
| 427 | SRR933577 | yes | verified | 32053468 | 32053468 | yes | 45:32053468 | 45:32053468 | 2884812120 | 0 | yes | yes | yes | yes | yes | ok |
| 437 | SRR835333 | yes | verified | 46855270 | 46855270 | yes | 45:21604032;125:25251238 | 45:21604032;125:25251238 | 8257172380 | 0 | yes | yes | yes | yes | yes | ok |
| 714 | SRR933588 | yes | verified | 21045461 | 21045461 | yes | 75:21045461 | 75:21045461 | 3156819150 | 0 | yes | yes | yes | yes | yes | ok |
| 859 | SRR933600 | yes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | technical_failure |

`preflight.lines.tsv`, whole: **[ran]**

| `line` | `runs_used` | `runs_not_used` | `pairs` | `bases` | `depth_at_168_mb` | `mate_lengths` | `state` |
|---|---|---|---|---|---|---|---|
| 303 | . | SRR835228:technical_failure | 0 | 0 | 0.0 | . | a_planned_run_failed |
| 306 | . | SRR835242:technical_failure | 0 | 0 | 0.0 | . | a_planned_run_failed |
| 335 | SRR018521;SRR018522 | . | 30259199 | 2723327910 | 16.2 | 45 | ok |
| 380 | SRR018592;SRR018593 | SRR018591:did_not_pass | 20493148 | 3073972200 | 18.3 | 75 | ok |
| 399 | . | SRR933575:technical_failure | 0 | 0 | 0.0 | . | a_planned_run_failed |
| 427 | SRR933577 | . | 32053468 | 2884812120 | 17.2 | 45 | ok |
| 437 | SRR835333 | . | 46855270 | 8257172380 | 49.1 | 45;125 | ok |
| 714 | SRR933588 | . | 21045461 | 3156819150 | 18.8 | 75 | ok |
| 859 | . | SRR933600:technical_failure | 0 | 0 | 0.0 | . | a_planned_run_failed |

What `summarize` printed on standard error (`logs/summarize.txt`): `planned and not usable: SRR835228, SRR835242, SRR933575, SRR933600`. **[ran]**

For each run: **[ran]**

- **`SRR835228`, line 303.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `yes`, usable `no`, used `no`, state `technical_failure`. **[ran]**
- **`SRR835242`, line 306.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `yes`, usable `no`, used `no`, state `technical_failure`. **[ran]**
- **`SRR018521`, line 335.** Status `verified`. The mates are in step. File 1: 21,450,832 of 45 bases. File 2: 21,450,832 of 45 bases. Records: the two files hold the 21,450,832 of the list (21,450,832 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,930,574,880 of the list (1,930,574,880 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018522`, line 335.** Status `verified`. The mates are in step. File 1: 8,808,367 of 45 bases. File 2: 8,808,367 of 45 bases. Records: the two files hold the 8,808,367 of the list (8,808,367 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 792,753,030 of the list (792,753,030 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018592`, line 380.** Status `verified`. The mates are in step. File 1: 10,190,478 of 75 bases. File 2: 10,190,478 of 75 bases. Records: the two files hold the 10,190,478 of the list (10,190,478 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,528,571,700 of the list (1,528,571,700 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018593`, line 380.** Status `verified`. The mates are in step. File 1: 10,302,670 of 75 bases. File 2: 10,302,670 of 75 bases. Records: the two files hold the 10,302,670 of the list (10,302,670 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,545,400,500 of the list (1,545,400,500 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018591`, line 380.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `if_the_preflight_passes`, usable `no`, used `no`, state `did_not_pass`. **[ran]**
- **`SRR933575`, line 399.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `yes`, usable `no`, used `no`, state `technical_failure`. **[ran]**
- **`SRR933577`, line 427.** Status `verified`. The mates are in step. File 1: 32,053,468 of 45 bases. File 2: 32,053,468 of 45 bases. Records: the two files hold the 32,053,468 of the list (32,053,468 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 2,884,812,120 of the list (2,884,812,120 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR835333`, line 437.** Status `verified`. The mates are in step. File 1: 21,604,032 of 45 bases, 25,251,238 of 125 bases. File 2: 21,604,032 of 45 bases, 25,251,238 of 125 bases. Records: the two files hold the 46,855,270 of the list (46,855,270 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 8,257,172,380 of the list (8,257,172,380 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR933588`, line 714.** Status `verified`. The mates are in step. File 1: 21,045,461 of 75 bases. File 2: 21,045,461 of 75 bases. Records: the two files hold the 21,045,461 of the list (21,045,461 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 3,156,819,150 of the list (3,156,819,150 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR933600`, line 859.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `yes`, usable `no`, used `no`, state `technical_failure`. **[ran]**
