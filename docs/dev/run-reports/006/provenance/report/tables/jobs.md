From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41688246 | `rd006_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 4 | 16G | 2026-12-10T16:03:24 | 00:03:49 | COMPLETED, 0:0 | 2615600K | `g-h-1-9-19` |
| 41688297 | `rd006_main` | `provenance/scripts/main.sbatch`: the checksum checks and steps A to G | 4 | 64G | 2026-12-10T16:07:26 | 00:13:58 | COMPLETED, 0:0 | 31051060K | `g-c-1-7-26` |
| 41688908 | `rd006_sha` | `provenance/scripts/checksums.sbatch`: the files that stay on the cluster | 4 | 8G | 2026-12-10T16:24:34 | 00:00:11 | COMPLETED, 0:0 | 2648K | `g-c-1-7-26` |
