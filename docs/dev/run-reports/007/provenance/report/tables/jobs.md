From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41688247 | `rd007_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 4 | 16G | 2026-12-10T16:03:24 | 00:05:43 | COMPLETED, 0:0 | 3201760K | `g-c-1-4-10` |
| 41688357 | `rd007_main` | `provenance/scripts/main.sbatch`: never started (section 5.3, deviation 2) | 0 | 64G | None | 00:00:00 | CANCELLED by the user, 0:0 | . | `None assigned` |
| 41689442 | `rd007_main` | `provenance/scripts/main.sbatch`: steps 0 to E | 4 | 16G | 2026-12-10T16:42:43 | 00:17:09 | COMPLETED, 0:0 | 3721372K | `g-h-1-9-07` |
| 41690233 | `rd007_panel` | `provenance/scripts/panel.sbatch`: steps F, G, and H | 4 | 16G | 2026-12-10T17:01:52 | 00:00:09 | COMPLETED, 0:0 | 867596K | `g-c-1-7-30` |
| 41690282 | `rd007_sha` | `provenance/scripts/checksums.sbatch`: the files that stay on the cluster | 4 | 8G | 2026-12-10T17:05:54 | 00:00:07 | COMPLETED, 0:0 | 1976348K | `g-c-1-4-32` |
