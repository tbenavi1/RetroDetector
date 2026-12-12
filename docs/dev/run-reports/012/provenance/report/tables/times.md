Wall time and peak memory of each command (`provenance/time/*.time`, from `/usr/bin/time -v`). The two commands of a pipe ran at the same time, so their wall times are of the same minutes: **[ran]**

| Command | Wall time, seconds | Minutes | User and system time, seconds | Maximum resident set size, kB | The same in GiB | Exit status |
|---|---:|---:|---:|---:|---:|---:|
| A: `samtools view` of `TX_BAM` | 46.0 | 0.8 | 13.8 | 12,672 | 0.01 | 0 |
| A: `aligned_at_junction.py records` | 46.7 | 0.8 | 40.8 | 1,348,884 | 1.29 | 0 |
| B: `aligned_at_junction.py compare` | 20.5 | 0.3 | 20.2 | 3,124,496 | 2.98 | 0 |
| C: `samtools view` of `bam/transcripts.bam` of run 010 | 191.6 | 3.2 | 190.4 | 10,368 | 0.01 | 0 |
| C: `aligned_at_junction.py records` | 191.7 | 3.2 | 84.3 | 243,528 | 0.23 | 0 |
| D: `aligned_at_junction.py compare` | 2.5 | 0.0 | 2.2 | 342,372 | 0.33 | 0 |

The seconds of each step of the job, checks and all (`provenance/run-logs/main.seconds.*.txt`): **[ran]**

```
step checks: 18 seconds
step A: 47 seconds
step B: 20 seconds
step known_L: 1 seconds
step C: 191 seconds
step D: 3 seconds
step known_S: 0 seconds
step left: 3 seconds
```

Every file that the run wrote under `long/` and `short/` (`provenance/run-logs/sizes_and_lines.tsv`): **[ran]**

| File | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `long/aligned.by_class.tsv` | 4,975 | 89 | `48d06b970bda58b8014b2edc937d0dd5a6d165c78c24127c604da71dd21b43da` |
| `long/aligned.by_row_class.tsv` | 2,415 | 26 | `590f32cc13941045def33e476876bc5dc670c9462985447417f555a3c1f9ee84` |
| `long/aligned.conditions.tsv` | 1,347 | 12 | `fb396139149c1cb6be0c2d2aa334a5b106807b90ca4d548076ff84057443fa68` |
| `long/aligned.introns.tsv` | 149,177 | 1,414 | `09157f2ca1c6a48ef230fd59e14c5a2417cb5632476c016cf7641a1cfadfc2a2` |
| `long/aligned.junctions.tsv` | 378,604 | 3,197 | `cd18493640acc341898034762f44d32a0102870f632d4ec1829d0804f9a824a2` |
| `long/aligned.kinds.tsv` | 5,407 | 197 | `10d95647e3ba054ef29738dc98111df6f7bd8fb5f200fa04ae9080824289701c` |
| `long/aligned.summary.json` | 7,149 | 233 | `fea840cb14828c5ada64fcf0b016f0bb98cb3e727f3f896f3d558a921097a219` |
| `long/records.tsv` | 62,188,876 | 673,273 | `70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c` |
| `short/aligned.conditions.tsv` | 1,264 | 12 | `1032b881355547ce5a688cbdd915eb59866535666d7580c2dc76bc63fa83b51a` |
| `short/aligned.introns.tsv` | 109,658 | 1,019 | `555de6ddd20116d461e515c6f75e9e23516030bb31f29e0c8a4c65dac5c657d7` |
| `short/aligned.junctions.tsv` | 223,889 | 2,403 | `59f74d925ad2daf12118611c594f48c6b10d68a293584b762144d223d2a8c833` |
| `short/aligned.kinds.tsv` | 2,494 | 90 | `9f49f1dd19361796b9dc9c749a0f6ac46175560c9c83226df8df99d73975cd2a` |
| `short/aligned.summary.json` | 6,713 | 228 | `80a297f99ff5553a8496cf0e7050331807b3cacc7a47f0c5fa27e9a88acff529` |
| `short/records.tsv` | 8,326,998 | 100,270 | `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763` |
