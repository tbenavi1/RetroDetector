From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41696593 | `rd008_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 2 | 8G | 2026-12-10T23:47:52 | 00:03:27 | COMPLETED, 0:0 | 2220336K | `g-c-1-4-14` |
| 41696594 | `rd008_fetch` | `provenance/scripts/fetch.sbatch`: step A, and the start of step B on one connection (section 4, deviation 1) | 1 | 4G | 2026-12-10T23:51:34 | 00:28:15 | CANCELLED by the user, 0:0 | 841.50M | `g-c-1-4-17` |
| 41696596 | `rd008_summary` | `provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay | 0 | 4G | None | 00:00:00 | CANCELLED, 0:0 | . | `None assigned` |
| 41696595_[1-12] | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 0 | 4G | None | 00:00:00 | CANCELLED, 0:0 | . | `None assigned` |
| 41697213 | `rd008_verify` | `provenance/scripts/verify.sbatch`: step B, the checksums and the one second fetch | 1 | 4G | 2026-12-11T02:43:45 | 02:57:05 | COMPLETED, 0:0 | 4197464K | `g-c-1-4-11` |
| 41697215 | `rd008_summary` | `provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay | 2 | 4G | 2026-12-11T05:46:11 | 00:01:35 | COMPLETED, 0:0 | 4192448K | `g-c-1-4-10` |
| 41697212_1 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:20:06 | 02:15:01 | COMPLETED, 0:0 | 2098456K | `g-c-1-4-33` |
| 41697212_2 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:20:06 | 00:29:29 | COMPLETED, 0:0 | 2100912K | `g-c-1-4-34` |
| 41697212_3 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:20:06 | 00:17:16 | COMPLETED, 0:0 | 2093496K | `g-c-1-6-28` |
| 41697212_4 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:20:06 | 00:22:28 | COMPLETED, 0:0 | 602700K | `g-c-1-6-29` |
| 41697212_5 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:20:06 | 00:10:24 | COMPLETED, 0:0 | 782976K | `g-c-1-6-29` |
| 41697212_6 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:20:06 | 00:11:57 | COMPLETED, 0:0 | 1499980K | `g-c-1-4-03` |
| 41697212_7 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:30:35 | 00:00:01 | COMPLETED, 0:0 | 5696K | `g-c-1-6-29` |
| 41697212_8 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:30:41 | 00:19:00 | COMPLETED, 0:0 | 522200K | `g-c-1-6-29` |
| 41697212_9 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:32:04 | 00:22:18 | COMPLETED, 0:0 | 2097556K | `g-c-1-4-12` |
| 41697212_10 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:37:26 | 00:56:52 | COMPLETED, 0:0 | 2099964K | `g-c-1-4-20` |
| 41697212_11 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:42:35 | 00:38:20 | COMPLETED, 0:0 | 2096164K | `g-c-1-4-24` |
| 41697212_12 | `rd008_files` | `provenance/scripts/fetch_files.sbatch`: step B, the files of one run | 1 | 2G | 2026-12-11T00:49:53 | 00:17:19 | COMPLETED, 0:0 | 445676K | `g-c-1-7-30` |
| 41697214_1 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:00:00 | COMPLETED, 0:0 | 13380K | `g-c-1-4-07` |
| 41697214_2 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:00:00 | COMPLETED, 0:0 | 13128K | `g-c-1-4-07` |
| 41697214_3 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:02:09 | COMPLETED, 0:0 | 2103304K | `g-c-1-4-07` |
| 41697214_4 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:00:49 | COMPLETED, 0:0 | 616016K | `g-c-1-4-07` |
| 41697214_5 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:01:08 | COMPLETED, 0:0 | 1487984K | `g-c-1-4-07` |
| 41697214_6 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:01:09 | COMPLETED, 0:0 | 1504224K | `g-c-1-4-01` |
| 41697214_7 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:00:00 | COMPLETED, 0:0 | 12100K | `g-c-1-4-01` |
| 41697214_8 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:00:00 | COMPLETED, 0:0 | 11588K | `g-c-1-4-01` |
| 41697214_9 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:03:01 | COMPLETED, 0:0 | 2288332K | `g-c-1-4-01` |
| 41697214_10 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:05:05 | COMPLETED, 0:0 | 4192444K | `g-c-1-4-01` |
| 41697214_11 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:02:10 | COMPLETED, 0:0 | 2295724K | `g-c-1-4-01` |
| 41697214_12 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T05:40:59 | 00:00:00 | COMPLETED, 0:0 | 12208K | `g-c-1-4-01` |
