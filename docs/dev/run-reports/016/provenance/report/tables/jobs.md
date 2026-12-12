From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). One core for each job, as the specification says is enough: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41743527 | `rd016_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 1 | 8G | 2026-12-12T14:06:47 | 00:01:50 | COMPLETED, 0:0 | 2216352K | `g-c-1-6-27` |
| 41743528 | `rd016_checks` | `provenance/scripts/checks.sbatch`: the inputs are verified | 1 | 8G | 2026-12-12T14:09:10 | 00:00:03 | COMPLETED, 0:0 | 260948K | `g-h-1-8-25` |
| 41743529 | `rd016_step_A` | `provenance/scripts/step_A.sbatch`: step A, part L | 1 | 16G | 2026-12-12T14:09:40 | 00:00:25 | COMPLETED, 0:0 | 2059708K | `g-c-1-6-27` |
| 41743530 | `rd016_step_B` | `provenance/scripts/step_B.sbatch`: step B, part S | 1 | 16G | 2026-12-12T14:09:40 | 00:00:08 | COMPLETED, 0:0 | 434504K | `g-c-1-6-28` |
