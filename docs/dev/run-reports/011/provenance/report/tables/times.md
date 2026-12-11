Every `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`): **[ran]**

| Step | Command | Record | Wall time (m:ss) | Maximum resident set size, kB | GB | Exit status |
|---|---|---|---:|---:|---:|---:|
| A | `python $B/reading_places.py`, the opposed readings | `A.reading_places.time` | 0:01.48 | 248,292 | 0.24 | 0 |
| B | `python $S/006/read_by_read.py --all-readings` | `B.read_by_read.time` | 0:18.38 | 1,366,192 | 1.30 | 0 |
| B | `python $S/011/readings_check.py` | `B.readings_check.time` | 0:00.86 | 247,452 | 0.24 | 0 |
| B | `python $B/reading_places.py`, every reading | `B.reading_places.time` | 0:04.98 | 255,116 | 0.24 | 0 |
| C | `python $B/reading_places.py`, every row | `C.reading_places.time` | 0:17.26 | 256,836 | 0.24 | 0 |
| addition | `python rows_and_readings.py`, added (section 10) | `addition.rows_and_readings.time` | 0:04.68 | 126,376 | 0.12 | 0 |
| addition | `python readings_and_their_rows.py`, added (section 10) | `addition.readings_and_their_rows.time` | 0:04.69 | 547,192 | 0.52 | 0 |

The seconds of each step of the main job (`provenance/run-logs/main.seconds.41708682.txt`): **[ran]**

```
step checks: 9 seconds
step A: 2 seconds
step B: 24 seconds
step C: 17 seconds
step left: 1 seconds
```

Every file that the steps wrote, with its size and lines (`provenance/run-logs/sizes_and_lines.tsv`): **[ran]**

| File | Bytes | Lines |
|---|---:|---:|
| `opposed/probe50.introns.tsv` | 15,880 | 121 |
| `opposed/probe50.rows.tsv` | 3,149,018 | 11,310 |
| `opposed/probe50.summary.json` | 8,680 | 330 |
| `readings/check.json` | 529 | 27 |
| `readings/places.introns.tsv` | 79,231 | 628 |
| `readings/places.rows.tsv` | 48,581,835 | 179,650 |
| `readings/places.summary.json` | 36,124 | 921 |
| `readings/probe50.cross.tsv` | 883 | 19 |
| `readings/probe50.for_review.tsv` | 2,130 | 11 |
| `readings/probe50.junctions.tsv` | 157,099 | 1,502 |
| `readings/probe50.opposed.tsv` | 2,120,140 | 11,310 |
| `readings/probe50.readings.tsv` | 37,515,356 | 179,650 |
| `readings/probe50.summary.json` | 453 | 22 |
| `all/probe50.introns.tsv` | 171,888 | 1,414 |
| `all/probe50.rows.tsv` | 159,393,199 | 673,273 |
| `all/probe50.summary.json` | 22,161 | 830 |
