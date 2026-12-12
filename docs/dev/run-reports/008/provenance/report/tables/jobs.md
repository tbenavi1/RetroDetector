From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41696593 | `rd008_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 2 | 8G | 2026-12-10T23:47:52 | 00:03:27 | COMPLETED, 0:0 | 2220336K | `g-c-1-4-14` |
| 41696594 | `rd008_fetch` | `provenance/scripts/fetch.sbatch`: step A, and the start of step B on one connection (section 4, point 11) | 1 | 4G | 2026-12-10T23:51:34 | 00:28:15 | CANCELLED by the user, 0:0 | 841.50M | `g-c-1-4-17` |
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
| 41704629 | `rd008_summary` | `provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay | 2 | 4G | 2026-12-11T13:22:22 | 00:03:05 | COMPLETED, 0:0 | 4192424K | `g-c-1-6-21` |
| 41704627_1 | `rd008_correction` | `provenance/scripts/correction_fetch.sbatch`: the correction, the files of one run and the `archive` command for it | 1 | 4G | 2026-12-11T07:37:28 | 05:41:16 | COMPLETED, 0:0 | 4194860K | `g-c-1-4-11` |
| 41704627_2 | `rd008_correction` | `provenance/scripts/correction_fetch.sbatch`: the correction, the files of one run and the `archive` command for it | 1 | 4G | 2026-12-11T07:37:28 | 00:52:09 | COMPLETED, 0:0 | 3742412K | `g-c-1-4-11` |
| 41704627_7 | `rd008_correction` | `provenance/scripts/correction_fetch.sbatch`: the correction, the files of one run and the `archive` command for it | 1 | 4G | 2026-12-11T07:37:28 | 00:38:00 | COMPLETED, 0:0 | 1472064K | `g-c-1-4-11` |
| 41704627_8 | `rd008_correction` | `provenance/scripts/correction_fetch.sbatch`: the correction, the files of one run and the `archive` command for it | 1 | 4G | 2026-12-11T07:37:28 | 00:23:03 | COMPLETED, 0:0 | 1146612K | `g-c-1-4-11` |
| 41704627_12 | `rd008_correction` | `provenance/scripts/correction_fetch.sbatch`: the correction, the files of one run and the `archive` command for it | 1 | 4G | 2026-12-11T07:37:28 | 00:30:05 | COMPLETED, 0:0 | 1816252K | `g-c-1-4-14` |
| 41704628_1 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T13:19:22 | 00:00:01 | COMPLETED, 0:0 | 14216K | `g-c-1-4-20` |
| 41704628_2 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T13:19:22 | 00:00:01 | COMPLETED, 0:0 | 14244K | `g-c-1-4-20` |
| 41704628_7 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T13:19:22 | 00:01:07 | COMPLETED, 0:0 | 1481372K | `g-c-1-4-21` |
| 41704628_8 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T13:19:22 | 00:02:39 | COMPLETED, 0:0 | 2240436K | `g-c-1-4-21` |
| 41704628_12 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T13:19:22 | 00:01:52 | COMPLETED, 0:0 | 1832900K | `g-c-1-7-31` |
| 41707254 | `rd008_refetch_verify` | `provenance/scripts/refetch_verify.sbatch`: the state before is copied, then the `archive` command for the run and `cmp` with the file that was set aside | 1 | 4G | 2026-12-11T13:26:23 | 00:00:02 | FAILED, 1:0 | 2M | `g-c-1-4-20` |
| 41707256 | `rd008_summary` | `provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay | 0 | 4G | None | 00:00:00 | CANCELLED, 0:0 | . | `None assigned` |
| 41707253_2 | `rd008_refetch` | `provenance/scripts/refetch.sbatch`: one file again from its first byte, on one connection | 1 | 4G | 2026-12-11T10:41:59 | 02:38:16 | COMPLETED, 0:0 | 2907152K | `g-c-1-4-30` |
| 41707255_[2] | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 0 | 4G | None | 00:00:00 | CANCELLED, 0:0 | . | `None assigned` |
| 41710947 | `rd008_refetch_verify` | `provenance/scripts/refetch_verify.sbatch`: the state before is copied, then the `archive` command for the run and `cmp` with the file that was set aside | 1 | 4G | 2026-12-11T13:27:23 | 00:00:35 | COMPLETED, 0:0 | 4192456K | `g-c-1-4-20` |
| 41710949 | `rd008_summary` | `provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay | 2 | 4G | 2026-12-11T13:36:25 | 00:03:13 | COMPLETED, 0:0 | 4192540K | `g-c-1-4-20` |
| 41710948_2 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T13:28:23 | 00:07:06 | COMPLETED, 0:0 | 4192416K | `g-c-1-4-20` |
| 41711417 | `rd008_refetch_ranges` | `provenance/scripts/refetch_ranges.sbatch`: one file again from its first byte, in eight byte ranges at the same time | 4 | 8G | 2026-12-11T13:47:28 | 01:07:37 | FAILED, 1:0 | 8386776K | `g-c-1-4-32` |
| 41711418 | `rd008_refetch_verify` | `provenance/scripts/refetch_verify.sbatch`: the state before is copied, then the `archive` command for the run and `cmp` with the file that was set aside | 0 | 4G | None | 00:00:00 | CANCELLED, 0:0 | . | `None assigned` |
| 41711420 | `rd008_summary` | `provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay | 0 | 4G | None | 00:00:00 | CANCELLED, 0:0 | . | `None assigned` |
| 41711419_[1] | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 0 | 4G | None | 00:00:00 | CANCELLED, 0:0 | . | `None assigned` |
| 41712201 | `rd008_refetch_ranges_rest` | `provenance/scripts/refetch_ranges_rest.sbatch`: the two ranges that the job before gave up on, and the file put together | 4 | 8G | 2026-12-11T14:18:18 | 01:06:50 | COMPLETED, 0:0 | 8386700K | `g-c-1-4-02` |
| 41713492 | `rd008_refetch_verify` | `provenance/scripts/refetch_verify.sbatch`: the state before is copied, then the `archive` command for the run and `cmp` with the file that was set aside | 1 | 4G | 2026-12-11T15:25:49 | 00:01:03 | COMPLETED, 0:0 | 4191872K | `g-h-1-8-09` |
| 41713494 | `rd008_summary` | `provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay | 2 | 4G | 2026-12-11T15:28:50 | 00:03:22 | COMPLETED, 0:0 | 4192456K | `g-c-1-4-29` |
| 41713493_1 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T15:27:50 | 00:00:01 | COMPLETED, 0:0 | 24908K | `g-c-1-6-28` |
| 41713510 | `rd008_set_aside` | `provenance/scripts/set_aside_sums.sbatch`: sizes and checksums of the files of `set-aside/` and `fetch-ranges/` | 1 | 4G | 2026-12-11T15:32:35 | 00:02:15 | COMPLETED, 0:0 | 4192448K | `g-c-1-4-01` |
| 41714859 | `rd008_compare_bytes` | `provenance/scripts/compare_bytes.sbatch`: every stretch of bytes in which the copies of the two files differ | 1 | 4G | 2026-12-11T15:28:50 | 00:02:34 | COMPLETED, 0:0 | 4194216K | `g-c-1-4-30` |
| 41717680 | `rd008_repair` | `provenance/scripts/repair_from_copies.sbatch`: `SRR835228_2.fastq.gz` put together from its two copies | 1 | 4G | 2026-12-11T17:36:14 | 00:01:27 | COMPLETED, 0:0 | 4194324K | `g-c-1-4-10` |
| 41717681 | `rd008_refetch_verify` | `provenance/scripts/refetch_verify.sbatch`: the state before is copied, then the `archive` command for the run and `cmp` with the file that was set aside | 1 | 4G | 2026-12-11T17:38:15 | 00:00:50 | COMPLETED, 0:0 | 4192440K | `g-c-1-4-04` |
| 41717683 | `rd008_summary` | `provenance/scripts/summary.sbatch`: step D, and the checksums of the files that stay | 2 | 4G | 2026-12-11T17:56:59 | 00:02:52 | COMPLETED, 0:0 | 4192532K | `g-c-1-7-24` |
| 41717684 | `rd008_set_aside` | `provenance/scripts/set_aside_sums.sbatch`: sizes and checksums of the files of `set-aside/` and `fetch-ranges/` | 1 | 4G | 2026-12-11T18:00:02 | 00:02:19 | COMPLETED, 0:0 | 4192448K | `g-c-1-7-23` |
| 41717682_1 | `rd008_measure` | `provenance/scripts/measure.sbatch`: step C, one task for each run | 1 | 4G | 2026-12-11T17:39:15 | 00:17:34 | COMPLETED, 0:0 | 4192464K | `g-c-1-4-10` |
