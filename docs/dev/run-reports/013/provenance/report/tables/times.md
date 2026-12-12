Wall time and maximum resident set size of every command that ran under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | the code before, read from its checkout (job of part S) | 0.82 | 21,120 | 0.02 | 0 | `provenance/time/A.before.41720591.time` |
| A | the code after (job of part S) | 0.13 | 21,504 | 0.02 | 0 | `provenance/time/A.after.41720591.time` |
| A | the code before (job of part L) | 1.01 | 20,736 | 0.02 | 0 | `provenance/time/A.before.41720592.time` |
| A | the code after (job of part L) | 0.18 | 21,888 | 0.02 | 0 | `provenance/time/A.after.41720592.time` |
| B | `genome-evidence` with the code before, probe 10 | 8.00 | 735,368 | 0.70 | 0 | `provenance/time/B.genome_evidence.time` |
| C | `samtools view -h` of `bam/transcripts.bam` | 525.09 | 10,836 | 0.01 | 0 | `provenance/time/C.samtools_view.time` |
| C | `junction-evidence` with the code after | 525.17 | 92,956 | 0.09 | 0 | `provenance/time/C.junction_evidence.time` |
| D | `samtools view -h -N` of `bam/genome.bam` | 44.49 | 7,680 | 0.01 | 0 | `provenance/time/D.samtools_view.time` |
| E | `genome-evidence` with the code after, probe 10 | 8.92 | 735,916 | 0.70 | 0 | `provenance/time/E.genome_evidence.time` |
| E | the check of the summary | 0.04 | 10,368 | 0.01 | 0 | `provenance/time/E.check.time` |
| F | `before_and_after.py` | 1.38 | 16,128 | 0.02 | 0 | `provenance/time/F.before_and_after.time` |
| G | `between_genes.py compare` | 2.68 | 326,388 | 0.31 | 0 | `provenance/time/G.between_genes.time` |
| H | `samtools view` of `bam/transcripts.bam` | 192.02 | 10,368 | 0.01 | 0 | `provenance/time/H.samtools_view.time` |
| H | `aligned_at_junction.py records` | 192.09 | 243,784 | 0.23 | 0 | `provenance/time/H.records.time` |
| H | `aligned_at_junction.py compare` | 2.40 | 342,332 | 0.33 | 0 | `provenance/time/H.compare.time` |
| I | `genome-evidence` with the code before, probe 50 | 51.66 | 3,231,876 | 3.08 | 0 | `provenance/time/I.genome_evidence.before.time` |
| I | `genome-evidence` with the code after, probe 50 | 45.70 | 3,231,572 | 3.08 | 0 | `provenance/time/I.genome_evidence.after.time` |
| I | `before_and_after.py` | 8.83 | 17,664 | 0.02 | 0 | `provenance/time/I.before_and_after.time` |

The seconds of each step as the job scripts counted them, which hold everything that a step did (`provenance/run-logs/main.seconds.JOB.txt`): **[ran]**

| Job |  | Step | Seconds |
|---|---|---|---:|
| 41720590 | the checks | `checks_L` | 10 |
| 41720590 | the checks | `checks_S` | 34 |
| 41720591 | part S | `A` | 2 |
| 41720591 | part S | `B` | 9 |
| 41720591 | part S | `C` | 525 |
| 41720591 | part S | `D` | 45 |
| 41720591 | part S | `E` | 9 |
| 41720591 | part S | `F` | 2 |
| 41720591 | part S | `G` | 3 |
| 41720591 | part S | `H` | 195 |
| 41720591 | part S | `left_S` | 0 |
| 41720592 | part L | `need_L` | 0 |
| 41720592 | part L | `A` | 4 |
| 41720592 | part L | `I` | 107 |
| 41720592 | part L | `left_L` | 1 |
