From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). Two cores were asked for, since a pipe has two processes, and no command has an option for threads: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41722657 | `rd014_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 2 | 8G | 2026-12-11T22:09:50 | 00:02:52 | COMPLETED, 0:0 | 2611976K | `g-c-1-4-15` |
| 41722658 | `rd014_checks` | `provenance/scripts/checks.sbatch`: every input is verified | 2 | 16G | 2026-12-11T22:12:54 | 00:00:40 | COMPLETED, 0:0 | 10315132K | `g-c-1-4-15` |
| 41722659 | `rd014_part_L` | `provenance/scripts/part_L.sbatch`: steps A and B | 2 | 16G | 2026-12-11T22:13:41 | 00:00:36 | COMPLETED, 0:0 | 3943144K | `g-c-1-7-22` |
| 41722660 | `rd014_step_C` | `provenance/scripts/step_C.sbatch`: step C | 2 | 16G | 2026-12-11T22:13:41 | 00:03:20 | COMPLETED, 0:0 | 6032128K | `g-c-1-7-22` |
| 41722661 | `rd014_step_D` | `provenance/scripts/step_D.sbatch`: step D | 2 | 16G | 2026-12-11T22:13:41 | 00:03:23 | COMPLETED, 0:0 | 252952K | `g-c-1-4-15` |
