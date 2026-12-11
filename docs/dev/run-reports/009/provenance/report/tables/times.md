Every `retrodetector`, `samtools`, and `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`): **[ran]**

| Step | Command | Record | Wall time (h:mm:ss or m:ss) | Maximum resident set size, kB | GB | Exit status |
|---|---|---|---:|---:|---:|---:|
| A | `samtools view -h $TX_BAM`, step A | `A.samtools_view.time` | 5:41.97 | 12,772 | 0.01 | 0 |
| A | `retrodetector junction-evidence`, window of 10 | `A.junction_evidence.time` | 5:42.04 | 83,264 | 0.08 | 0 |
| B | `samtools view -h $TX_BAM`, step B, window of 25 | `B.samtools_view.w25.time` | 5:46.08 | 12,672 | 0.01 | 0 |
| B | `retrodetector junction-evidence --junction-overhang 25` | `B.junction_evidence.w25.time` | 5:46.13 | 67,132 | 0.06 | 0 |
| B | `samtools view -h $TX_BAM`, step B, window of 50 | `B.samtools_view.w50.time` | 5:42.08 | 12,824 | 0.01 | 0 |
| B | `retrodetector junction-evidence --junction-overhang 50` | `B.junction_evidence.w50.time` | 5:42.15 | 68,828 | 0.07 | 0 |
| B | `samtools view -h $TX_BAM`, step B, window of 100 | `B.samtools_view.w100.time` | 5:43.05 | 12,672 | 0.01 | 0 |
| B | `retrodetector junction-evidence --junction-overhang 100` | `B.junction_evidence.w100.time` | 5:43.10 | 62,208 | 0.06 | 0 |
| C | `samtools view -h $TX_BAM`, step C | `C.samtools_view.time` | 1:12.96 | 12,672 | 0.01 | 0 |
| C | **`python $S/window_records.py`** | `C.window_records.time` | 1:44.04 | 4,394,916 | 4.19 | 0 |
| C | `python window_tabulate.py` (the tabulations) | `C.window_tabulate.time` | 0:06.34 | 10,368 | 0.01 | 0 |
| C | `python window_aligned.py` (the addition, job 41708067) | `C.window_aligned.time` | 0:08.41 | 10,752 | 0.01 | 0 |
| D | `retrodetector genome-evidence`, `cli.w10` | `D.genome_evidence.cli.w10.time` | 0:47.15 | 3,225,752 | 3.08 | 0 |
| D | `retrodetector genome-evidence`, `cli.w25` | `D.genome_evidence.cli.w25.time` | 0:34.42 | 2,479,432 | 2.36 | 0 |
| D | `retrodetector genome-evidence`, `span_only.w25` | `D.genome_evidence.span_only.w25.time` | 0:36.13 | 2,606,828 | 2.49 | 0 |
| D | `retrodetector genome-evidence`, `cli.w50` | `D.genome_evidence.cli.w50.time` | 0:31.04 | 2,350,160 | 2.24 | 0 |
| D | `retrodetector genome-evidence`, `span_only.w50` | `D.genome_evidence.span_only.w50.time` | 0:34.63 | 2,537,852 | 2.42 | 0 |
| D | `retrodetector genome-evidence`, `cli.w100` | `D.genome_evidence.cli.w100.time` | 0:30.55 | 2,212,264 | 2.11 | 0 |
| D | `retrodetector genome-evidence`, `span_only.w100` | `D.genome_evidence.span_only.w100.time` | 0:33.42 | 2,451,168 | 2.34 | 0 |
| E | `python $S/by_window.py` | `E.by_window.time` | 0:00.11 | 24,576 | 0.02 | 0 |
| F | `python $T/bai_panel_match.py support` | `F.bai_panel_match.time` | 0:00.74 | 155,428 | 0.15 | 0 |
| F | `python $S/same_panel_result.py` | `F.same_panel_result.time` | 0:00.07 | 13,824 | 0.01 | 0 |

The seconds of each step of the main job (`provenance/run-logs/main.seconds.41707324.txt`): **[ran]**

```
step checks: 12 seconds
step A: 342 seconds
step B: 1032 seconds
step C: 111 seconds
step D: 249 seconds
step E: 0 seconds
step F: 1 seconds
step left: 2 seconds
```
