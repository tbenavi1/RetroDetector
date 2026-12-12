Wall time and maximum resident set size of every `samtools` and `python` command, each under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | `inspect_draw.py molecules`, part L | 8.20 | 1,575,100 | 1.50 | 0 | `provenance/time/A.molecules.time` |
| B | `samtools view` of `TX_BAM` | 14.38 | 12,288 | 0.01 | 0 | `provenance/time/B.samtools_view.time` |
| B | `inspect_draw.py records`, part L | 26.00 | 23,808 | 0.02 | 0 | `provenance/time/B.records.time` |
| C | `inspect_draw.py molecules --shared-only` | 1.33 | 259,504 | 0.25 | 0 | `provenance/time/C.molecules.time` |
| C | `samtools view` of `bam/transcripts.bam` of run 010 | 196.91 | 10,368 | 0.01 | 0 | `provenance/time/C.samtools_view.time` |
| C | `inspect_draw.py records` | 197.34 | 22,272 | 0.02 | 0 | `provenance/time/C.records.time` |
| C | `inspect_draw.py changed --shared-only` | 0.30 | 20,736 | 0.02 | 0 | `provenance/time/C.changed.time` |
| D | `inspect_draw.py molecules --lines 669` | 1.12 | 260,280 | 0.25 | 0 | `provenance/time/D.molecules.time` |
| D | `samtools view` of `bam/transcripts.bam` of run 010 | 190.79 | 10,368 | 0.01 | 0 | `provenance/time/D.samtools_view.time` |
| D | `inspect_draw.py records` | 191.72 | 23,424 | 0.02 | 0 | `provenance/time/D.records.time` |
| D | `inspect_draw.py changed --lines 669` | 2.14 | 21,120 | 0.02 | 0 | `provenance/time/D.changed.time` |

The seconds of each step as the job scripts counted them (`provenance/run-logs/*.seconds.JOB.txt`): **[ran]**

| Job | Script | Step | Seconds |
|---|---|---|---:|
| 41722659 | part_L | step A | 8 |
| 41722659 | part_L | step B | 26 |
| 41722660 | step_C | step C | 199 |
| 41722661 | step_D | step D | 198 |

**The bytes written,** from the sizes that each job took of its files at its end (`provenance/run-logs/sizes_and_lines.L.tsv`, `.C.tsv`, and `.D.tsv`). The logs of the run are not counted here: **[ran]**

|  | Files | Bytes | The three largest |
|---|---:|---:|---|
| Steps A and B: `long/inspect.*` | 11 | 1,272,825 | `inspect.molecules.tsv` 786,584, `inspect.transcript_records.tsv` 263,468, `inspect.examples.tsv` 110,735 |
| Step C: `short/inspect.*` | 12 | 107,439 | `inspect.molecules.tsv` 54,991, `inspect.transcript_records.tsv` 22,206, `inspect.examples.tsv` 16,845 |
| Step D: `short/joint.*` | 12 | 140,707 | `joint.molecules.tsv` 131,482, `joint.summary.json` 2,023, `joint.genome_records.tsv` 1,487 |
