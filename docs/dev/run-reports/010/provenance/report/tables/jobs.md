From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 14: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41708236 | `rd010_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 4 | 16G | 2026-12-11T11:34:32 | 00:02:45 | COMPLETED, 0:0 | 2614880K | `g-c-1-6-29` |
| 41708237 | `rd010_main` | `provenance/scripts/main.sbatch`: the checksum checks, steps A to G, and the files that stay | 32 | 96G | 2026-12-11T11:38:08 | 01:55:34 | COMPLETED, 0:0 | 58148628K | `g-c-1-4-28` |
| 41708238_1 | `rd010_paralog` | `provenance/scripts/paralog.sbatch`: step H, one read length for a task | 1 | 16G | 2026-12-11T11:38:08 | 00:13:14 | COMPLETED, 0:0 | 484180K | `g-c-1-4-06` |
| 41708238_2 | `rd010_paralog` | `provenance/scripts/paralog.sbatch`: step H, one read length for a task | 1 | 16G | 2026-12-11T11:38:08 | 00:16:04 | COMPLETED, 0:0 | 628460K | `g-c-1-4-06` |
| 41708238_3 | `rd010_paralog` | `provenance/scripts/paralog.sbatch`: step H, one read length for a task | 1 | 16G | 2026-12-11T11:38:08 | 00:19:58 | COMPLETED, 0:0 | 811444K | `g-c-1-4-06` |
