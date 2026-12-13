From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). One core for each job, as the specification says is enough: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41748024 | `rd017_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 1 | 8G | 2026-12-12T21:04:54 | 00:02:31 | COMPLETED, 0:0 | 2200172K | `g-c-1-4-02` |
| 41748025 | `rd017_checks` | `provenance/scripts/checks.sbatch`: the inputs are verified | 1 | 8G | 2026-12-12T21:07:34 | 00:00:05 | COMPLETED, 0:0 | 261852K | `g-c-1-6-27` |
| 41748026 | `rd017_step_A` | `provenance/scripts/step_A.sbatch`: step A, part L | 1 | 16G | 2026-12-12T21:07:49 | 00:00:18 | COMPLETED, 0:0 | 2044432K | `g-c-1-4-16` |
| 41748027 | `rd017_step_B` | `provenance/scripts/step_B.sbatch`: step B, part S | 1 | 16G | 2026-12-12T21:07:49 | 00:00:09 | COMPLETED, 0:0 | 404736K | `g-c-1-6-26` |
