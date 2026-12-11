From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 11: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41708681 | `rd011_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 2 | 8G | 2026-12-11T12:19:31 | 00:01:53 | COMPLETED, 0:0 | 2211152K | `g-c-1-4-20` |
| 41708682 | `rd011_main` | `provenance/scripts/main.sbatch`: the checksum checks, steps A to C, and the files that stay | 1 | 48G | 2026-12-11T12:21:47 | 00:00:54 | COMPLETED, 0:0 | 4773204K | `g-c-1-4-10` |
| 41708725 | `rd011_addition` | `provenance/scripts/addition.sbatch`: the first added tabulation | 1 | 8G | 2026-12-11T12:26:21 | 00:00:05 | COMPLETED, 0:0 | 314800K | `g-c-1-4-20` |
| 41708742 | `rd011_addition2` | `provenance/scripts/addition2.sbatch`: the second added tabulation | 1 | 8G | 2026-12-11T12:27:18 | 00:00:05 | COMPLETED, 0:0 | 543776K | `g-c-1-4-10` |
