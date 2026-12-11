From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 11: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41707323 | `rd009_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 4 | 16G | 2026-12-11T10:44:59 | 00:04:11 | COMPLETED, 0:0 | 2618232K | `g-c-1-4-35` |
| 41707324 | `rd009_main` | `provenance/scripts/main.sbatch`: the checksum checks, steps A to F, and the files that stay | 4 | 64G | 2026-12-11T10:50:00 | 00:29:11 | COMPLETED, 0:0 | 8840M | `g-c-1-6-24` |
| 41708067 | `rd009_aligned` | `provenance/scripts/aligned.sbatch`: the addition to step C | 1 | 4G | 2026-12-11T11:20:30 | 00:00:09 | COMPLETED, 0:0 | 132532K | `g-c-1-4-20` |
