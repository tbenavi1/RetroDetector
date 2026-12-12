From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in the section on resources: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41713764 | `rd012_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 2 | 8G | 2026-12-11T15:04:32 | 00:02:23 | COMPLETED, 0:0 | 2612844K | `g-c-1-4-29` |
| 41713765 | `rd012_main` | `provenance/scripts/main.sbatch`: the checksum checks, steps A to D, the things known beforehand, and the files that stay | 2 | 32G | 2026-12-11T15:07:13 | 00:04:47 | COMPLETED, 0:0 | 10600388K | `g-c-1-4-13` |
