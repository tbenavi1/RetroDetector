#### Resources of the `assembly_junctions.py` commands of step B (`provenance/run-logs/SETTING.NAME.junctions.time`, from `/usr/bin/time -v`)

| Setting | Assembly | Wall time, seconds | User and system time, seconds | Maximum resident set size, kB | The same in GiB |
|---|---|---:|---:|---:|---:|
| `k11_w3` | `ref` | 29.95 | 29.29 | 333,292 | 0.32 |
| `k11_w3` | `iso1` | 37.02 | 36.77 | 345,460 | 0.33 |
| `k11_w3` | `a4` | 39.57 | 39.29 | 348,668 | 0.33 |
| `k11_w3` | `a4old` | 32.99 | 31.88 | 335,124 | 0.32 |
| `k13_w5` | `ref` | 19.67 | 19.53 | 332,612 | 0.32 |
| `k13_w5` | `iso1` | 25.70 | 25.45 | 336,096 | 0.32 |
| `k13_w5` | `a4` | 26.87 | 26.68 | 335,376 | 0.32 |
| `k13_w5` | `a4old` | 25.37 | 25.11 | 334,160 | 0.32 |

#### Wall time of the flank alignments of step D, per setting (16 `minimap2` commands each)

| Setting | What the job printed |
|---|---|
| `k11_w3` | k11_w3 flank alignments: 143 seconds, 4 threads |
| `k13_w5` | k13_w5 flank alignments: 142 seconds, 4 threads |

#### Wall time of each step, as the two job scripts counted it

| Step | Seconds | File |
|---|---:|---|
| 0 | 296 | `provenance/run-logs/main.seconds.41689442.txt` |
| A | 3 | `provenance/run-logs/main.seconds.41689442.txt` |
| B | 255 | `provenance/run-logs/main.seconds.41689442.txt` |
| C | 6 | `provenance/run-logs/main.seconds.41689442.txt` |
| D | 466 | `provenance/run-logs/main.seconds.41689442.txt` |
| E | 2 | `provenance/run-logs/main.seconds.41689442.txt` |
| F | 6 | `provenance/run-logs/panel.seconds.41690233.txt` |
| G | 0 | `provenance/run-logs/panel.seconds.41690233.txt` |
| H | 0 | `provenance/run-logs/panel.seconds.41690233.txt` |
