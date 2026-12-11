Wall time and peak memory of the `measure` command of each run (`logs/measure.RUN.time`, from `/usr/bin/time -v`): **[ran]**

| Run | Pairs | Wall time, seconds | Minutes | User and system time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Million pairs a second |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SRR835228` | . | 0.3 | 0.0 | 0.0 | 18,432 | 0.018 | 0 | . |
| `SRR835242` | . | 0.3 | 0.0 | 0.0 | 18,432 | 0.018 | 0 | . |
| `SRR018521` | 21,450,832 | 128.9 | 2.1 | 126.4 | 21,504 | 0.021 | 0 | 0.17 |
| `SRR018522` | 8,808,367 | 49.7 | 0.8 | 48.8 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR018592` | 10,190,478 | 68.4 | 1.1 | 66.7 | 21,888 | 0.021 | 0 | 0.15 |
| `SRR018593` | 10,302,670 | 69.6 | 1.2 | 68.1 | 21,888 | 0.021 | 0 | 0.15 |
| `SRR018591` | . | 0.3 | 0.0 | 0.0 | 18,048 | 0.017 | 0 | . |
| `SRR933575` | . | 0.3 | 0.0 | 0.0 | 18,048 | 0.017 | 0 | . |
| `SRR933577` | 32,053,468 | 181.7 | 3.0 | 178.7 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR835333` | 46,855,270 | 305.5 | 5.1 | 299.7 | 22,656 | 0.022 | 0 | 0.15 |
| `SRR933588` | 21,045,461 | 129.8 | 2.2 | 127.3 | 21,888 | 0.021 | 0 | 0.16 |
| `SRR933600` | . | 0.3 | 0.0 | 0.0 | 18,432 | 0.018 | 0 | . |

Bytes on scratch (`du -sb fastq .`, `logs/bytes_on_scratch.txt`): `fastq/` 28,511,294,214 (28.51 GB), and the rest of the run directory `work/` 86,661. The 16 whole FASTQ files together are 20,918,321,477 bytes. 5 files named `.part` are what is left of fetches that the server closed: 7,592,968,641 bytes. **[ran]**
