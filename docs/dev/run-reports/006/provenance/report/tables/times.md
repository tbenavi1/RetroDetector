| Step | Command | Wall time | User seconds | System seconds | Maximum resident set size, kB | GiB | Exit status | File |
|---|---|---:|---:|---:|---:|---:|---:|---|
| A | `samtools view -h $TX_BAM`, the first half of the pipe | 6:03.66 | 13.97 | 1.69 | 13,208 | 0.01 | 0 | `provenance/time/A.samtools_view.time` |
| A | `retrodetector junction-evidence`, the second half of the pipe | 6:03.78 | 356.78 | 3.25 | 83,684 | 0.08 | 0 | `provenance/time/A.junction_evidence.time` |
| B | `samtools view -N genome/read_names.txt -o genome/supporting.sam $GENOME_BAM` | 1:50.89 | 95.04 | 6.35 | 8,064 | 0.01 | 0 | `provenance/time/B.samtools_view.time` |
| C | `retrodetector genome-evidence --probe 50` | 0:56.10 | 51.27 | 4.11 | 3,198,356 | 3.05 | 0 | `provenance/time/C.genome_evidence.probe50.time` |
| C | `retrodetector genome-evidence --probe 25` | 0:53.56 | 49.23 | 3.51 | 3,164,344 | 3.02 | 0 | `provenance/time/C.genome_evidence.probe25.time` |
| C | `retrodetector genome-evidence --probe 100` | 0:59.22 | 51.63 | 3.74 | 3,267,260 | 3.12 | 0 | `provenance/time/C.genome_evidence.probe100.time` |
| D | `by_class_of_run_003.py`, probe 50 | 0:00.55 | 0.06 | 0.01 | 21,312 | 0.02 | 0 | `provenance/time/D.by_class.probe50.time` |
| D | `by_class_of_run_003.py`, probe 25 | 0:00.21 | 0.06 | 0.01 | 21,312 | 0.02 | 0 | `provenance/time/D.by_class.probe25.time` |
| D | `by_class_of_run_003.py`, probe 100 | 0:00.14 | 0.05 | 0.01 | 21,024 | 0.02 | 0 | `provenance/time/D.by_class.probe100.time` |
| E | `read_by_read.py`, probe 50 | 0:20.97 | 18.97 | 1.69 | 1,366,668 | 1.30 | 0 | `provenance/time/E.read_by_read.probe50.time` |
| E | `read_by_read.py`, probe 25 | 0:23.34 | 19.22 | 1.67 | 1,365,504 | 1.30 | 0 | `provenance/time/E.read_by_read.probe25.time` |
| E | `read_by_read.py`, probe 100 | 0:22.31 | 19.25 | 2.00 | 1,366,384 | 1.30 | 0 | `provenance/time/E.read_by_read.probe100.time` |
| F | `show_records.py` | 0:03.22 | 1.46 | 0.65 | 130,540 | 0.12 | 0 | `provenance/time/F.show_records.time` |
| G | `junction_reach_rules.py` | 0:07.93 | 7.53 | 0.13 | 134,860 | 0.13 | 0 | `provenance/time/G.reach_rules.time` |

Seconds per step, as the job script counted them (`provenance/run-logs/main.seconds.41688297.txt`):

```
step checks: 98 seconds
step A: 366 seconds
step B: 119 seconds
step C: 170 seconds
step D: 1 seconds
step E: 67 seconds
step F: 4 seconds
step G: 8 seconds
```
