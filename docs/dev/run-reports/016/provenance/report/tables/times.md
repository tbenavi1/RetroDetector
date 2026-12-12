Wall time and maximum resident set size of each command, each under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | `aligned_at_junction.py compare --lost`, part L | 23.79 | 1,851,824 | 1.77 | 0 | `provenance/time/A.compare.time` |
| A | `lost_adds_up.py`, part L | 0.14 | 21,280 | 0.02 | 0 | `provenance/time/A.adds_up.time` |
| B | `aligned_at_junction.py compare --lost`, part S | 6.48 | 401,100 | 0.38 | 0 | `provenance/time/B.compare.time` |
| B | `lost_adds_up.py`, part S | 0.17 | 18,144 | 0.02 | 0 | `provenance/time/B.adds_up.time` |

By step, the two commands of a step one after the other: **[ran]**

| Step | Wall time, seconds | Peak memory, GiB |
|---|---:|---:|
| A | 23.9 | 1.77 |
| B | 6.7 | 0.38 |

The tables of the two steps that the specification asks for. A table of breaks goes into the folder if it is under 5 MB (taken here as 5,000,000 bytes): **[ran]**

| Table | Bytes | Lines |  |
|---|---:|---:|---|
| `long/aligned.lost.tsv` | 115,137 | 923 | in the folder |
| `long/aligned.lost_breaks.tsv` | 172,353 | 2,052 | in the folder |
| `long/aligned.summary.json` | 11,048 | 370 | in the folder |
| `short/aligned.run013.lost.tsv` | 62,819 | 520 | in the folder |
| `short/aligned.run013.lost_breaks.tsv` | 13,119 | 148 | in the folder |
| `short/aligned.run013.summary.json` | 10,912 | 370 | in the folder |
