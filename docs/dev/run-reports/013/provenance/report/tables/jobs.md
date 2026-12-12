From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 15: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41720589 | `rd013_setup` | `provenance/scripts/setup.sbatch`: the two environments, the second checkout, and the versions | 2 | 8G | 2026-12-11T19:41:37 | 00:07:30 | COMPLETED, 0:0 | 2613936K | `g-c-1-7-23` |
| 41720590 | `rd013_checks` | `provenance/scripts/main.sbatch` with `STEPS="checks_L checks_S"`: the checksum checks of the inputs of both parts | 2 | 16G | 2026-12-11T19:49:38 | 00:00:54 | COMPLETED, 0:0 | 16775416K | `g-c-1-4-19` |
| 41720591 | `rd013_part_S` | `provenance/scripts/main.sbatch` with `STEPS="A B C D E F G H left_S"`: part S | 2 | 16G | 2026-12-11T19:50:38 | 00:13:13 | COMPLETED, 0:0 | 845796K | `g-c-1-4-19` |
| 41720592 | `rd013_part_L` | `provenance/scripts/main.sbatch` with `STEPS="need_L A I left_L"`: part L | 2 | 16G | 2026-12-11T19:50:38 | 00:02:03 | COMPLETED, 0:0 | 6589.50M | `g-c-1-6-21` |
