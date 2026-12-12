Wall time and peak memory of the `measure` command of each run (`logs/measure.RUN.time`, from `/usr/bin/time -v`): **[ran]**

| Run | Pairs | Wall time, seconds | Minutes | User and system time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Million pairs a second |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SRR835228` | 161,621,929 | 1,053.9 | 17.6 | 1,033.3 | 22,272 | 0.021 | 0 | 0.15 |
| `SRR835242` | 63,246,817 | 424.3 | 7.1 | 414.1 | 23,040 | 0.022 | 0 | 0.15 |
| `SRR018521` | 21,450,832 | 128.9 | 2.1 | 126.4 | 21,504 | 0.021 | 0 | 0.17 |
| `SRR018522` | 8,808,367 | 49.7 | 0.8 | 48.8 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR018592` | 10,190,478 | 68.4 | 1.1 | 66.7 | 21,888 | 0.021 | 0 | 0.15 |
| `SRR018593` | 10,302,670 | 69.6 | 1.2 | 68.1 | 21,888 | 0.021 | 0 | 0.15 |
| `SRR018591` | 10,046,350 | 67.1 | 1.1 | 65.3 | 22,272 | 0.021 | 0 | 0.15 |
| `SRR933575` | 27,838,535 | 158.9 | 2.6 | 156.0 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR933577` | 32,053,468 | 181.7 | 3.0 | 178.7 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR835333` | 46,855,270 | 305.5 | 5.1 | 299.7 | 22,656 | 0.022 | 0 | 0.15 |
| `SRR933588` | 21,045,461 | 129.8 | 2.2 | 127.3 | 21,888 | 0.021 | 0 | 0.16 |
| `SRR933600` | 18,459,744 | 111.8 | 1.9 | 109.7 | 23,040 | 0.022 | 0 | 0.17 |

Bytes on scratch after the last summary job (`du -sb fastq .`, `run-logs/bytes_on_scratch.txt`): `fastq/` 48,403,446,977 (48.40 GB), and the rest of the run directory `work/` 35,666,158,184 (35.67 GB): `du` counts a folder once, so its line for `.` is without `fastq/`. Together 84,069,605,161 bytes (84.07 GB). The 24 whole FASTQ files together are 48,403,442,881 bytes. No file named `.part` is left in `fastq/`. **[ran]**

Outside `fastq/`, the run directory holds bytes of FASTQ files in two folders (`run-logs/set_aside.tsv`): `set-aside/` with 3 files of 23,414,386,204 bytes (23.41 GB), which are the copies with another MD5, and `fetch-ranges/` with 12 files of 12,251,113,793 bytes (12.25 GB), which are the byte ranges of the file that was fetched again in ranges, and the parts of the ranges that were fetched in parts. **[ran]**
