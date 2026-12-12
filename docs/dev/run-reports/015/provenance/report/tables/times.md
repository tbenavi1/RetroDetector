Wall time and maximum resident set size of every `samtools` and `python` command, each under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | `samtools view` of `TX_BAM` | 53.46 | 12,672 | 0.01 | 0 | `provenance/time/A.samtools_view.time` |
| A | `aligned_at_junction.py records`, part L | 53.76 | 1,350,172 | 1.29 | 0 | `provenance/time/A.records.time` |
| B | `aligned_at_junction.py compare`, part L | 16.10 | 1,850,620 | 1.76 | 0 | `provenance/time/B.compare.time` |
| B | `same_as_run_012.py`, part L | 0.11 | 19,584 | 0.02 | 0 | `provenance/time/B.same.time` |
| C | `samtools view` of `bam/transcripts.bam` of run 010 | 158.36 | 9,792 | 0.01 | 0 | `provenance/time/C.samtools_view.time` |
| C | `aligned_at_junction.py records`, part S | 158.42 | 244,604 | 0.23 | 0 | `provenance/time/C.records.time` |
| D | `aligned_at_junction.py compare`, rows of run 010 | 3.75 | 399,952 | 0.38 | 0 | `provenance/time/D.compare.time` |
| D | `same_as_run_012.py`, step D | 0.08 | 17,664 | 0.02 | 0 | `provenance/time/D.same.time` |
| E | `aligned_at_junction.py compare`, rows of run 013 | 3.78 | 400,084 | 0.38 | 0 | `provenance/time/E.compare.time` |
| E | `same_as_run_012.py --before`, step E | 0.07 | 16,512 | 0.02 | 0 | `provenance/time/E.same.time` |
| E | `same_as_run_012.py --gapless-as`, step E | 0.05 | 13,440 | 0.01 | 0 | `provenance/time/E.gapless_as.time` |

By step. The two commands of a pipe run at the same time, so a step with a pipe has the longer of the two as its time, and the peak is that of the one command with the highest: **[ran]**

| Step | Wall time, seconds | Peak memory, GiB |
|---|---:|---:|
| A | 53.8 | 1.29 |
| B | 16.2 | 1.76 |
| C | 158.4 | 0.23 |
| D | 3.8 | 0.38 |
| E | 3.9 | 0.38 |

**The two records tables,** which stay on scratch. Each has a header and one line for a row of its evidence table: **[ran]**

| Table | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `long/records.tsv` | 72,557,396 | 673,273 | `d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6` |
| `short/records.tsv` | 10,005,233 | 100,270 | `acb0e767db54d69a2a4799e50a2cb0d23e07dbaf7967266a6db2e854b87df41e` |

The tables of introns and of junctions, which go into the folder if they are under 5 MB (taken here as 5,000,000 bytes): **[ran]**

| Table | Bytes | Lines |  |
|---|---:|---:|---|
| `long/aligned.introns.tsv` | 203,155 | 1,414 | under 5 MB: in the folder |
| `long/aligned.junctions.tsv` | 500,665 | 3,197 | under 5 MB: in the folder |
| `short/aligned.introns.tsv` | 148,002 | 1,019 | under 5 MB: in the folder |
| `short/aligned.junctions.tsv` | 313,178 | 2,403 | under 5 MB: in the folder |
| `short/aligned.run013.introns.tsv` | 148,002 | 1,019 | under 5 MB: in the folder |
| `short/aligned.run013.junctions.tsv` | 313,178 | 2,403 | under 5 MB: in the folder |
