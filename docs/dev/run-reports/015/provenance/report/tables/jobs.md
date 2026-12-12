From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). Two cores were asked for, since a pipe has two processes, and no command has an option for threads: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41734643 | `rd015_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 2 | 8G | 2026-12-12T11:16:47 | 00:02:16 | COMPLETED, 0:0 | 2617524K | `g-c-1-4-30` |
| 41734644 | `rd015_checks` | `provenance/scripts/checks.sbatch`: the inputs are verified | 2 | 8G | 2026-12-12T11:19:47 | 00:00:18 | COMPLETED, 0:0 | 7284740K | `g-c-1-4-02` |
| 41734645 | `rd015_part_L` | `provenance/scripts/part_L.sbatch`: steps A and B | 2 | 16G | 2026-12-12T11:20:47 | 00:01:12 | COMPLETED, 0:0 | 1925416K | `g-c-1-4-02` |
| 41734646 | `rd015_step_C` | `provenance/scripts/step_C.sbatch`: step C | 2 | 16G | 2026-12-12T11:20:47 | 00:02:41 | COMPLETED, 0:0 | 6601180K | `g-c-1-7-29` |
| 41734647 | `rd015_step_D` | `provenance/scripts/step_D.sbatch`: step D | 2 | 16G | 2026-12-12T11:23:48 | 00:00:05 | COMPLETED, 0:0 | 405492K | `g-c-1-4-02` |
| 41734648 | `rd015_step_E` | `provenance/scripts/step_E.sbatch`: step E | 2 | 16G | 2026-12-12T11:24:48 | 00:00:05 | COMPLETED, 0:0 | 395552K | `g-c-1-4-02` |
