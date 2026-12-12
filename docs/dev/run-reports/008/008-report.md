# Run report 008: a preflight of the reads of Tan et al. 2016

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/008-preflight-of-the-tan-2016-reads.md`

**This preflight is complete. No run failed.** All twelve runs are `verified` and measured, `summarize` printed nothing on standard error, and no line of `preflight.lines.tsv` says `a_planned_run_failed`. **It was not complete after its first pass,** and it got there by four steps that the specification does not provide for, each decided by Rhyker on 11 December 2026 (section 4). **[ran]**

**The first pass,** which the first commit of this pull request reported as partial (`61ad68f`): 4 planned runs could not be fetched and were technical failures (`SRR835228`, `SRR835242`, `SRR933575`, `SRR933600`). `SRR018591`, which is marked `if_the_preflight_passes`, could not be fetched either, so that by the specification the answer of step E was no. Every failure was a connection, and no file had a checksum that differs (section 6). **[ran]**

**The correction.** The specification allows one second fetch and no more, so the correction waited for a decision. Rhyker decided that the 5 runs are fetched again, `SRR018591` among them, with a fetch that goes on from a part and tries again. The `archive`, `measure`, and `summarize` commands were run again for them (section 7). After it 3 of the 5 runs were `verified`, and 2 had a file with the bytes of the archive's table and another MD5: `SRR835228`, `SRR835242`. **[ran]**

**The files that were fetched again from the first byte.** Rhyker decided for each of the two files that it is fetched again whole, and nothing of the file with the other MD5 is used: `SRR835242_1.fastq.gz` on one connection, after which `SRR835242` was `verified`; `SRR835228_2.fastq.gz` in byte ranges at the same time, after which `SRR835228` was again `checksum_differs`: the new file had the bytes of the archive's table and a third MD5. (section 8) **[ran]**

**The cause.** The copies of the two files differ in 7 stretches of about 200 bytes and nowhere else. In each, one copy holds an error message of the archive's own server (`<Error><Code>ConnectionClosedException</Code>...`) in the place of the bytes of the file. The server wrote its message into the file that it was sending and went on, so the file has the right size and another MD5 (section 9). **[ran]**

**`SRR835228_2.fastq.gz` put together from its two copies.** Rhyker decided that the file is put together from the two copies on scratch, and that the run counts as a failed download if the MD5 does not match. The result is the copy that was fetched in ranges with 603 bytes of the other copy, in the 3 stretches where the first holds the message. The `archive` command gives the archive's MD5 for it, and `SRR835228` is `verified`. (section 9) **[ran]**

No copy with another MD5 is part of the result. They are kept on scratch under `set-aside/`. **[ran]**

The state after each of these steps is kept in this folder, under `first-pass/`, `after-correction/`, `after-first-refetch/`, and `after-second-refetch/` (section 10). **[ran]**


**Nothing was aligned, and no step of RetroDetector was run on these reads.** The files were fetched, their checksums were taken, and the script of the specification counted records, names, and lengths. No read was searched for anything, and I looked at no read. Section 16 says this in full. **[ran]**

Commit: `d71e78e1958d6f1ccb5a545b5bd9b30c86123b08` on `dev`, the merge of pull request 35, in a new clone. It holds the specification and `docs/dev/truth-sets/tan-2016/runs.tsv` as merged (pull requests 33 and 35 are both merged). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

Everything ran on 11 December 2026 (Mountain Standard Time, as the cluster has it), but for the twelve tables of the archive, which were fetched on 10 December 2026 between 23:51 and 23:56. **[ran]**

## 1. Short answers to the four questions

1. **Are the files those that the archive lists, by its checksums?** 12 of the twelve runs are `verified`: the archive lists 24 files, and 24 of them have the archive's MD5 in the status of their run. No file of `fastq/` has another MD5. Two files had another MD5 after the correction and were fetched again from the first byte (of `SRR835242`, `SRR835228`, section 8), and `SRR835228_2.fastq.gz` had another MD5 again and was put together from its two copies (section 9). The archive lists a third file, of reads without a mate, for no run. The archive's table gives the reads and bases of `runs.tsv` for 12 of the twelve runs. **[ran]** (sections 5 to 9)
2. **Are the mates of each run in step, and how long are they?** 12 runs were measured, and the mates are in step in 12: the two files have the same number of records, and the names agree in order. The two files hold the reads and bases of `runs.tsv` in 12 of the 12. Every mate of a file has one length in `SRR018521` (45 and 45 bases), `SRR018522` (45 and 45 bases), `SRR018592` (75 and 75 bases), `SRR018593` (75 and 75 bases), `SRR018591` (75 and 73 bases), `SRR933577` (45 and 45 bases), `SRR933588` (75 and 75 bases), `SRR933600` (75 and 75 bases). The mates have several lengths in `SRR835228` (45, 64, 100, 125 bases), `SRR835242` (45, 64, 75, 125 bases), `SRR933575` (45, 75 bases), `SRR835333` (45, 125 bases). **[ran]** (section 11)
3. **What is the depth of each line in paired reads?** At 168 Mb, from the bases of the mates of the runs that are used: line 303 175.5x, line 306 70.3x, line 335 16.2x, line 380 27.1x, line 399 17.5x, line 427 17.2x, line 437 49.1x, line 714 18.8x, line 859 16.5x. Every line has the state `ok`. **[ran]** (section 14)
4. **Is run SRR018591 of line 380 usable?** `used` is `yes` and `state` is `passed`. Its status is `verified`. Its two files have 10,046,350 and 10,046,350 records, the names agree in order: yes. File 1: 10,046,350 of 75 bases. File 2: 10,046,350 of 73 bases. After the first pass the answer was no, since the run could not be fetched; the answer now rests on the correction, which is a deviation that Rhyker decided. **[ran]** (section 13)


## 2. Code, tools, and environment

- Commit `d71e78e1958d6f1ccb5a545b5bd9b30c86123b08` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, before and after the checksum job, after each summary job, and after the last job of the run (the `*checkout-status*` files of `run-logs/` are empty). **[ran]**
- A fresh environment with Python and nothing else: `conda create --override-channels -c conda-forge python=3.12`. Python 3.12.16. The package `retrodetector` is not installed in it. **[ran]**
- The `PATH` of every job is that environment and the system directories. No `bwa`, `minimap2`, `samtools`, `bowtie2`, or `blastn` is on it: the setup job looked for each and found none. **[ran]**
- curl 7.76.1, GNU coreutils 8.32 (`md5sum`, `sha256sum`, `cat`, `stat`, `cp`, `mv`), GNU diffutils (`cmp`), GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package list of the environment is in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit: d71e78e1958d6f1ccb5a545b5bd9b30c86123b08
tracked changes: []
python: Python 3.12.16
retrodetector installed in this environment: no
aligners on the PATH of the jobs: 
curl: curl 7.76.1 (x86_64-redhat-linux-gnu) libcurl/7.76.1 OpenSSL/3.5.1 zlib/1.2.11 nghttp2/1.43.0
md5sum and sha256sum: md5sum (GNU coreutils) 8.32
gzip: gzip 1.12
time: time (GNU Time) 1.9
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 3. Commands, Slurm scripts, and jobs

`C` is the checkout, `T` is `$C/docs/dev/truth-sets/tan-2016`, and `S` is `$C/docs/dev/run-specs/008`. The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run008/work`, which was new. Every job script is in `provenance/scripts/`, and every script that works in the run directory starts with the lines that the specification gives. `RUNS` was twelve accessions in every job. **[ran]**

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


The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

```
setup=41696593
fetch=41696594 (steps A and B)
measure=41696595 (step C, an array of twelve tasks)
summary=41696596 (step D and the checksums of the files that stay)
files=41697212 (step B, the files: an array of twelve tasks, six at a time; submitted after the first fetch job was cancelled)
verify=41697213 (step B, the checksums and the one second fetch)
measure_second=41697214 (step C, an array of twelve tasks; the same script as the first, which never started)
summary_second=41697215 (step D and the checksums of the files that stay; the same script as the first, which never started)
correction=41704627 (the correction fetch and the archive command for SRR835228, SRR835242, SRR018591, SRR933575, SRR933600: tasks 1, 2, 7, 8, 12; decided by Rhyker on 11 December 2026)
measure_correction=41704628 (step C for those five runs: tasks 1, 2, 7, 8, 12)
summary_correction=41704629 (step D again, and the checksums of the files that stay)
refetch=41707253 (SRR835242_1.fastq.gz again from its first byte, after its checksum differed; decided by Rhyker on 11 December 2026; task 2)
refetch_verify=41707254 (after the jobs of the correction: the state after the correction is copied, then the archive command for SRR835242)
measure_refetch=41707255 (step C for SRR835242: task 2)
summary_refetch=41707256 (step D again, and the checksums of the files that stay)
refetch_verify_second=41710947 (41707254 failed on a line of the job script before it wrote anything)
measure_refetch_second=41710948
summary_refetch_second=41710949
refetch_ranges=41711417 (SRR835228_2 from the first byte, in 8 byte ranges at the same time; decided by Rhyker on 11 December 2026)
refetch_ranges_verify=41711418
measure_refetch_ranges=41711419
summary_refetch_ranges=41711420
refetch_ranges_rest=41712201 (ranges 1 and 3 of SRR835228_2, which the archive refused to 41711417 a hundred times each)
refetch_ranges_verify_second=41713492 (41711418 to 41711420 were cancelled when 41711417 ended without ranges 1 and 3)
measure_refetch_ranges_second=41713493
summary_refetch_ranges_second=41713494
set_aside_sums=41713510 (sizes and checksums of the files under set-aside/ and fetch-ranges/, which stay on the cluster)
compare_bytes=41714859 (where the copies of SRR835242_1 and SRR835228_2 differ, as stretches of bytes; nothing is fetched)
repair=41717680 (SRR835228_2 put together from the two copies on scratch; decided by Rhyker on 11 December 2026)
repair_verify=41717681
measure_repair=41717682
summary_repair=41717683
set_aside_sums_second=41717684
```


Step A, as it ran in job 41696594 (`provenance/scripts/fetch.sbatch`): **[ran]**

```sh
for run in $RUNS; do
    curl -sS --fail -o archive/$run.tsv \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=run_accession,sample_accession,experiment_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes" \
        || { rm -f archive/$run.tsv; echo "$run" >> logs/table_not_fetched.txt; }
done
```

Step B, the fetch of one file in the first pass, as it ran in the tasks of job 41697212 (`provenance/scripts/fetch_files.sbatch`). `SCHEME` is `https` if the directory `https://ftp.sra.ebi.ac.uk/vol1/fastq/` answers and `ftp` otherwise, and `location` is one entry of `fastq_ftp`: **[ran]**

```sh
curl -sS --fail --retry 3 --retry-delay 60 --connect-timeout 120 -o fastq/$name.part "$SCHEME://$location" \
    2> logs/fetch/$name.$pass.err || code=$?
if [ $code -eq 0 ]; then
    mv fastq/$name.part fastq/$name
fi
```

Step B, the checksums, as it ran in job 41697213 (`provenance/scripts/verify.sbatch`): **[ran]**

```sh
for run in $RUNS; do
    python $S/fastq_mates.py archive --run $run \
        --table archive/$run.tsv --fastq fastq --out status/$run.json
done 2> logs/archive.txt
```

The fetch of the correction (job 41704627, `provenance/scripts/correction_fetch.sbatch`) and of the first file that was fetched again (job 41707253, `provenance/scripts/refetch.sbatch`), inside a loop that tries again up to 200 times and takes the other scheme after an error. The file gets its name when it has the bytes of the archive's table: **[ran]**

```sh
curl -sS --fail -C - --connect-timeout 120 --speed-limit 1000 --speed-time 300 -o fastq/$name.part "$scheme://$location" \
    2>> logs/correction/$name.err || code=$?
```

The fetch of one byte range of the second file that was fetched again (jobs 41711417 and 41712201, `provenance/scripts/refetch_ranges.sbatch` and `refetch_ranges_rest.sbatch`), inside a loop that goes on from the next byte that is missing (`from`) and takes the other scheme after an error. A piece is added to the range only if HTTPS answered 206 and it has no more bytes than were asked for: **[ran]**

```sh
http=$(curl -sS --fail -r $from-$last --connect-timeout 120 --speed-limit 1000 --speed-time 300 -o $piece -w '%{http_code}' "$scheme://$location" \
    2>> $L/$name.range.$k.err) || code=$?
```

The `archive` command for one run, after the correction and after each file that was fetched again (`correction_fetch.sbatch` and `refetch_verify.sbatch`). It is the command of the specification for one run, with its standard error in a file of its own: **[ran]**

```sh
python $S/fastq_mates.py archive --run $run \
    --table archive/$run.tsv --fastq fastq --out status/$run.json 2> logs/refetch/$run.archive.txt
```

Step C, as it ran in the tasks of the `rd008_measure` jobs (`provenance/scripts/measure.sbatch`), one run a task: **[ran]**

```sh
/usr/bin/time -v -o logs/measure.$run.time \
python $S/fastq_mates.py measure \
    --status status/$run.json --out mates/$run.json 2> logs/measure.$run.txt
```

Step D, as it ran in each `rd008_summary` job (`provenance/scripts/summary.sbatch`), five times in all, the last in job 41717683: **[ran]**

```sh
python $S/fastq_mates.py summarize --runs $T/runs.tsv \
    --status status --mates mates --out preflight 2> logs/summarize.txt
```

## 4. Deviations from the specification, and additions

**Decided by Rhyker on 11 December 2026.** The specification says of a file that is missing or whose checksum differs: "fetched once more, and the command is run again for that run. Once, and no more." The four steps below go past that. I did not start any of them on my own: I reported and asked, and each was a decision of Rhyker. **[ran]**

1. **[ran]** **The correction.** After the first pass, five runs were not verified, each for a file that could not be fetched (section 6). Rhyker decided that the five are fetched again, `SRR018591` among them ("yes, submit the correction fetch and include SRR018591"). The fetch went on from the part that the first pass had left (`curl -C -`), took HTTPS and FTP in turn, and tried again up to 200 times. Then the `archive` command was run again for each of the five, `measure` for those that were verified, and `summarize` (jobs 41704627, 41704628, 41704629; section 7).
2. **[ran]** **`SRR835242_1.fastq.gz` was fetched again from its first byte.** After the correction it had the bytes of the archive's table and another MD5. Rhyker decided that it is fetched again from the first byte. I moved the file to `set-aside/SRR835242_1.fastq.gz.checksum_differs` with `mv -n`, and its status to `set-aside/SRR835242.status.checksum_differs.json`. Job 41707253 fetched the file on one connection, and the `archive`, `measure`, and `summarize` commands were run again (jobs 41710947, 41710948, 41710949; section 8).
3. **[ran]** **`SRR835228_2.fastq.gz` was fetched again from its first byte, in eight byte ranges at the same time.** After the correction it too had the bytes of the archive's table and another MD5. Rhyker decided that it is fetched again from the first byte, and asked for a faster way if there is one. I moved the file and its status to `set-aside/` as before. Jobs 41711417 and 41712201 fetched the file in ranges, from the location of the archive's table and from no other source, and put the ranges together in their order with `cat`. The `archive`, `measure`, and `summarize` commands were run again (jobs 41713492, 41713493, 41713494; section 8). The new file again had the bytes of the archive's table and another MD5, a third one.
4. **[ran]** **`SRR835228_2.fastq.gz` was put together from its two copies.** I compared the two copies byte by byte, found that they differ in five stretches of 201 bytes, and found in each stretch an error message of the archive's server in one copy (section 9). I reported that and proposed to put the file together from the two copies. Rhyker decided: "yes, try to repair the file from the two copies already on scratch. if the md5 doesn't match, then just consider that one a failed download and proceed with the report for the rest of the files". Job 41717680 moved the copy of the ranges to `set-aside/SRR835228_2.fastq.gz.checksum_differs.second`, copied it, and wrote the bytes of the copy of the correction into the three stretches where the copy of the ranges holds the message. The `archive`, `measure`, and `summarize` commands were run again (jobs 41717681, 41717682, 41717683; section 9). Nothing was fetched for it.
5. **[ran]** **A FASTQ file was moved, fetched, or written after a step B.** The specification says: "Do not fetch, move, or rewrite a FASTQ file between step B and step C." Each file of points 2 to 4 was moved out of `fastq/` after the `archive` command had given its run `checksum_differs`, and a new file was fetched or put together. No `measure` command had read any of them, since `measure` reads the files of verified runs only. For every run, no file of that run was fetched, moved, or rewritten between its last `archive` command and its `measure` command. Files of other runs were being fetched while some runs were measured. The `measure` command takes the MD5 of the bytes that it reads, and for every run that MD5 is the one of the status, for both files (section 11).
6. **[ran]** **No file with another MD5 is in the result.** The three copies of `set-aside/` are kept on scratch. They were read by `cmp`, by `md5sum` and `sha256sum`, by the scripts of point 7, and by the job of point 4, which took 603 bytes of one of them. They are in no status, no measurement, and no table. The file of point 4 counts only because the `archive` command gives it the archive's MD5.
7. **[ran]** **Scripts of mine that read bytes of the files, outside the specification:** `compare_bytes.py` (every stretch in which two copies differ), `stretch_bytes.py` (how many values of a byte a stretch has in each copy), and `stretch_message.py` (whether a stretch holds the message of the server, and the message). I ran the first in a job and the other two from the login node, where they read the stretches and, for the last, 300 bytes before and after each. Before `stretch_message.py` existed I counted the bytes of the seven stretches with few values by kind, and then printed four of them from the login node, which is how I read the message. Section 16 says what was printed and why it is no look at a read.

**My own errors and what they cost.** **[ran]**

8. **[ran]** **Job 41707254 failed on a line of my job script.** `refetch_verify.sbatch` looked for the name of the run between spaces in `RUNS`, which holds one accession on a line, did not find `SRR835242`, and ended with `SRR835242 is not a run of runs.tsv` before it wrote anything. The two jobs behind it (41707255, 41707256) were cancelled by Slurm. I corrected the line and submitted the script again (41710947). The script as first submitted is `provenance/report/refetch_verify.as-first-submitted.sbatch`. No file was fetched or changed by the failed job.
9. **[ran]** **I found the second file with another MD5 four hours later than I could have.** `SRR835228_2.fastq.gz` was whole at 09:23, and the `archive` command for its run ran at 13:18, when the other file of the run was whole: the command needs both. I could have taken the MD5 of the one file at 09:23 and asked about both files at once.
10. **[ran]** **The first job of the ranges ended with an error, as written.** The archive refused two of the eight connections of job 41711417 a hundred times each, so ranges 1 and 3 had no byte, the job ended with exit 1 (`the file is not complete`), and the three jobs behind it (41711418, 41711419, 41711420) were cancelled by Slurm. Job 41712201 fetched the two ranges in two parts each and put the file together, and the three jobs were submitted again (41713492, 41713493, 41713494).

**The first pass.** **[ran]**

11. **[ran]** **The first fetch job was cancelled, and the files were fetched by other job scripts.** Job 41696594 (`fetch.sbatch`) ran step A and then began to fetch the files one after the other on one connection, by FTP. It got about 0.5 to 0.6 MB a second: 866 MB of the first file in 24 minutes. The archive lists 48.4 GB, so the job would have needed about a day against its limit of 24 hours. Rhyker cancelled it at my request on 11 December at 00:19. No file was complete, and `logs/fetch.first-job.tsv` holds its header and no line. The part of the first file that it had fetched was overwritten by the next fetch. The two jobs that waited for it (41696595 and 41696596) never started and were cancelled by Slurm with it.
12. **[ran]** **The fetch as it then ran** is `fetch_files.sbatch` (job 41697212): one task for each run, six tasks at a time, and the two files of a run at the same time. The checksums are `verify.sbatch` (job 41697213), which holds the loop of the `archive` command as the specification gives it. Step A was not run again: the twelve tables of `archive/` are those of job 41696594.
13. **[ran]** **Tests of the rate, outside any job script.** Before I asked for the cancel I asked the archive from the login node for the first bytes of six files, with `curl -r` and `-o /dev/null`, for at most 40 seconds each: `SRR018522_1` by HTTPS and by FTP, and then, at the same time and by FTP, `SRR018522_1`, `SRR018522_2`, `SRR018591_1`, `SRR018592_1`, `SRR018593_1`, and `SRR933600_1`. Each request got between 7 and 22 MB. Nothing was written to a file and nothing was read. It showed that connections add up, which is why the fetch was split.
14. **[ran]** **HTTPS and FTP.** Each task of the first pass asked the directory `https://ftp.sra.ebi.ac.uk/vol1/fastq/` first and took FTP if that did not answer. Nine tasks found HTTPS and three FTP (section 6). The first job, on another node, was refused on port 443 and took FTP. The scheme of every fetch is in the `url` of `logs/fetch.tsv`.
15. **[ran]** **What "a fetch" was in the first pass.** One `curl` command for one file, to `NAME.part`, which gets its name only when curl ends without an error. `--retry 3` did not start a fetch again in any case of this run: curl ended at once with exit 7 or 18 (section 6). The scripts of the first pass do not go on from a part that is there, and do not change the scheme within a job.
16. **[ran]** **The second fetch of the specification** ("once, and no more") is in `verify.sbatch`: after the loop of the `archive` command, each run that is not verified gets each of its files that is missing fetched once more, one after the other, and the `archive` command is run once more for that run. The status of the first loop is kept in `run-logs/first-status/`.

**Additions and names.** **[ran]**

17. **[ran]** **Step C ran as one task for each run,** as the specification allows, with `/usr/bin/time -v` around the command. The standard error of each task is `logs/measure.RUN.txt`, and each summary job put the twelve together as `logs/measure.txt`, in the order of `runs.tsv`.
18. **[ran]** **The standard error of `summarize`** is kept as `logs/summarize.txt`. The specification does not ask for it.
19. **[ran]** **`logs/` is `run-logs/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
20. **[ran]** **The first lines of the job scripts.** Each script has the three lines of the specification. Between the `mkdir` line and the `RUNS=` line it reads `common.sh`, which sets `T`, `S`, and the `PATH`, since `RUNS` needs `T`.
21. **[ran]** **The state after each step is kept.** `first-pass/`, `after-correction/`, `after-first-refetch/`, and `after-second-refetch/` hold the statuses, the measurements, the two tables, and the logs of the summary as they were, and `first-pass/` also holds the partial report and all its logs. Section 10 puts the five states side by side.
22. **[ran]** **A last job lists what is on scratch outside `fastq/`** (`set_aside_sums.sbatch`, job 41717684, and before the file was put together job 41713510): the size, MD5, and SHA-256 of the three copies of `set-aside/` and of the ranges of `fetch-ranges/`. It is `left-on-cluster.set-aside.tsv` in this folder, and the list of the earlier job is `run-logs/set_aside.before_the_repair.tsv`. For job 41717684 I added the name of the third copy to the loop of the script.
23. **[read]** **The specification of step B says that a third file "is read once".** No run has a third file, so that part of the command did nothing here.

## 5. Step A: what the archive lists

`logs/table_not_fetched.txt`: the file does not exist. All twelve tables were fetched at the first request. **[ran]**

The twelve tables, each whole, as the archive gave them: **[ran]**

`archive/SRR835228.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR835228	SAMN00014228	SRX005986	PAIRED	161621929	29486219138	ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835228/SRR835228_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835228/SRR835228_2.fastq.gz	19fa7aa524536a7a3d35ff7805bb9956;14b9557e750a8aaf75447137066538ec	9375360029;9800891033
```

`archive/SRR835242.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR835242	SAMN00014230	SRX006140	PAIRED	63246817	11817901026	ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835242/SRR835242_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835242/SRR835242_2.fastq.gz	b67a0fde81f30f1c68988cc10a75d421;985fd94655fd13ee1d152fc073047bf3	3812604138;4002521378
```

`archive/SRR018521.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR018521	SAMN00014256	SRX006278	PAIRED	21450832	1930574880	ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018521/SRR018521_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018521/SRR018521_2.fastq.gz	78c72df6d050623be2901dbb89bf9a45;0e675e47e332e7d41b6a6150456c0947	1065638287;1066524213
```

`archive/SRR018522.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR018522	SAMN00014256	SRX006279	PAIRED	8808367	792753030	ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018522/SRR018522_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018522/SRR018522_2.fastq.gz	50c3c18f0a048dea37dab6e9343c0cad;0c0a08a6dbdd146e8e2dcd50c78a1817	303142167;309810500
```

`archive/SRR018592.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR018592	SAMN00014261	SRX006300	PAIRED	10190478	1528571700	ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018592/SRR018592_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018592/SRR018592_2.fastq.gz	3c7c1cd8fe647ef7cf01c54d5aeb6069;9f283c167a296d17132f8a38a5fa8b68	768448141;735548107
```

`archive/SRR018593.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR018593	SAMN00014261	SRX006300	PAIRED	10302670	1545400500	ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018593/SRR018593_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018593/SRR018593_2.fastq.gz	1ceb3c7ae240f990dc454459841caee2;3db0c51497eb94ca4bcedb34ef6c490f	774644868;746564621
```

`archive/SRR018591.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR018591	SAMN00014261	SRX006300	PAIRED	10046350	1486859800	ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018591/SRR018591_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018591/SRR018591_2.fastq.gz	a1763d1a0d400eddc3699fdedfd82a66;6f5a2cd9b08d8a22b824d2e3b84b1097	761459931;731405498
```

`archive/SRR933575.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR933575	SAMN00014236	SRX006153	PAIRED	27838535	2945422290	ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933575/SRR933575_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933575/SRR933575_2.fastq.gz	5a07f3f7025e0f63f69b31b3b46ac579;216468588668cb3a44e20c4f27f487c4	1160255929;1106081830
```

`archive/SRR933577.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR933577	SAMN00014237	SRX006155	PAIRED	32053468	2884812120	ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933577/SRR933577_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933577/SRR933577_2.fastq.gz	46304e58bdc81aebe25be655e3501c3f;d4c39547d85e224d2e82548793fc9e51	1163175689;1158597314
```

`archive/SRR835333.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR835333	SAMN00014238	SRX006156	PAIRED	46855270	8257172380	ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835333/SRR835333_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835333/SRR835333_2.fastq.gz	13e979fc384da14b01b72a0d549c9936;d5e8ea931dd053ccdad5dfbbd2043d60	2752050824;2636921699
```

`archive/SRR933588.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR933588	SAMN00014246	SRX006166	PAIRED	21045461	3156819150	ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933588/SRR933588_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933588/SRR933588_2.fastq.gz	f840ed32a9ab36a4604caa29d4f941a6;5f36d3915ed1d19869092900bcf810d1	1132960246;1195691593
```

`archive/SRR933600.tsv`

```
run_accession	sample_accession	experiment_accession	library_layout	read_count	base_count	fastq_ftp	fastq_md5	fastq_bytes
SRR933600	SAMN00014253	SRX006176	PAIRED	18459744	2768961600	ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933600/SRR933600_1.fastq.gz;ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933600/SRR933600_2.fastq.gz	6e916c34c6f5044383ffc6f7eecd4450;074853e3820efe9c1062ba96d7be4862	951386194;891758652
```

The archive of today beside the list (`runs.tsv`, as reviewed, with the counts that the archive gave on 10 December 2026): **[ran]**

| Line | Run | Reads in the list | Reads in the archive today | Bases in the list | Bases in the archive today | Layout today | Layout as in the list | Experiment today | Experiment as in the list | Sample today (BioSample) | `archive_now_as_in_the_list` of step D |
|---|---|---:|---:|---:|---:|---|---|---|---|---|---|
| 303 | `SRR835228` | 161,621,929 | 161,621,929 | 29,486,219,138 | 29,486,219,138 | PAIRED | yes | SRX005986 | yes | SAMN00014228 | yes |
| 306 | `SRR835242` | 63,246,817 | 63,246,817 | 11,817,901,026 | 11,817,901,026 | PAIRED | yes | SRX006140 | yes | SAMN00014230 | yes |
| 335 | `SRR018521` | 21,450,832 | 21,450,832 | 1,930,574,880 | 1,930,574,880 | PAIRED | yes | SRX006278 | yes | SAMN00014256 | yes |
| 335 | `SRR018522` | 8,808,367 | 8,808,367 | 792,753,030 | 792,753,030 | PAIRED | yes | SRX006279 | yes | SAMN00014256 | yes |
| 380 | `SRR018592` | 10,190,478 | 10,190,478 | 1,528,571,700 | 1,528,571,700 | PAIRED | yes | SRX006300 | yes | SAMN00014261 | yes |
| 380 | `SRR018593` | 10,302,670 | 10,302,670 | 1,545,400,500 | 1,545,400,500 | PAIRED | yes | SRX006300 | yes | SAMN00014261 | yes |
| 380 | `SRR018591` | 10,046,350 | 10,046,350 | 1,486,859,800 | 1,486,859,800 | PAIRED | yes | SRX006300 | yes | SAMN00014261 | yes |
| 399 | `SRR933575` | 27,838,535 | 27,838,535 | 2,945,422,290 | 2,945,422,290 | PAIRED | yes | SRX006153 | yes | SAMN00014236 | yes |
| 427 | `SRR933577` | 32,053,468 | 32,053,468 | 2,884,812,120 | 2,884,812,120 | PAIRED | yes | SRX006155 | yes | SAMN00014237 | yes |
| 437 | `SRR835333` | 46,855,270 | 46,855,270 | 8,257,172,380 | 8,257,172,380 | PAIRED | yes | SRX006156 | yes | SAMN00014238 | yes |
| 714 | `SRR933588` | 21,045,461 | 21,045,461 | 3,156,819,150 | 3,156,819,150 | PAIRED | yes | SRX006166 | yes | SAMN00014246 | yes |
| 859 | `SRR933600` | 18,459,744 | 18,459,744 | 2,768,961,600 | 2,768,961,600 | PAIRED | yes | SRX006176 | yes | SAMN00014253 | yes |


## 6. Step B in the first pass: the files and their checksums

This section is the first pass alone, as the partial report gave it. Sections 7 to 9 say what came after. **[ran]**

Every fetch of a file, one line each (`logs/fetch.tsv`). `curl_exit` 0 means that curl ended without an error.

| Run | File | Pass | URL | `curl_exit` | Bytes | Seconds | Ended at |
|---|---|---|---|---:|---:|---:|---|
| `SRR835228` | `SRR835228_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835228/SRR835228_1.fastq.gz` | 18 | . | 552 | 2026-12-11T00:29:20-07:00 |
| `SRR835228` | `SRR835228_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835228/SRR835228_2.fastq.gz` | 18 | . | 8,099 | 2026-12-11T02:35:07-07:00 |
| `SRR835242` | `SRR835242_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835242/SRR835242_1.fastq.gz` | 18 | . | 1,766 | 2026-12-11T00:49:35-07:00 |
| `SRR835242` | `SRR835242_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835242/SRR835242_2.fastq.gz` | 18 | . | 1,762 | 2026-12-11T00:49:31-07:00 |
| `SRR018521` | `SRR018521_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018521/SRR018521_1.fastq.gz` | 0 | 1,065,638,287 | 852 | 2026-12-11T00:34:22-07:00 |
| `SRR018521` | `SRR018521_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018521/SRR018521_2.fastq.gz` | 0 | 1,066,524,213 | 1,033 | 2026-12-11T00:37:22-07:00 |
| `SRR018522` | `SRR018522_1.fastq.gz` | first | `ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018522/SRR018522_1.fastq.gz` | 0 | 303,142,167 | 544 | 2026-12-11T00:29:17-07:00 |
| `SRR018522` | `SRR018522_2.fastq.gz` | first | `ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018522/SRR018522_2.fastq.gz` | 0 | 309,810,500 | 1,341 | 2026-12-11T00:42:34-07:00 |
| `SRR018592` | `SRR018592_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018592/SRR018592_1.fastq.gz` | 18 | . | 54 | 2026-12-11T00:21:04-07:00 |
| `SRR018592` | `SRR018592_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018592/SRR018592_2.fastq.gz` | 0 | 735,548,107 | 620 | 2026-12-11T00:30:30-07:00 |
| `SRR018593` | `SRR018593_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018593/SRR018593_1.fastq.gz` | 0 | 774,644,868 | 633 | 2026-12-11T00:30:42-07:00 |
| `SRR018593` | `SRR018593_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018593/SRR018593_2.fastq.gz` | 0 | 746,564,621 | 714 | 2026-12-11T00:32:03-07:00 |
| `SRR018591` | `SRR018591_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018591/SRR018591_1.fastq.gz` | 7 | . | 0 | 2026-12-11T00:30:36-07:00 |
| `SRR018591` | `SRR018591_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018591/SRR018591_2.fastq.gz` | 7 | . | 0 | 2026-12-11T00:30:36-07:00 |
| `SRR933575` | `SRR933575_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933575/SRR933575_1.fastq.gz` | 7 | . | 0 | 2026-12-11T00:30:42-07:00 |
| `SRR933575` | `SRR933575_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933575/SRR933575_2.fastq.gz` | 0 | 1,106,081,830 | 1,138 | 2026-12-11T00:49:40-07:00 |
| `SRR933577` | `SRR933577_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933577/SRR933577_1.fastq.gz` | 0 | 1,163,175,689 | 1,334 | 2026-12-11T00:54:22-07:00 |
| `SRR933577` | `SRR933577_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933577/SRR933577_2.fastq.gz` | 0 | 1,158,597,314 | 1,099 | 2026-12-11T00:50:27-07:00 |
| `SRR835333` | `SRR835333_1.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835333/SRR835333_1.fastq.gz` | 0 | 2,752,050,824 | 3,409 | 2026-12-11T01:34:16-07:00 |
| `SRR835333` | `SRR835333_2.fastq.gz` | first | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835333/SRR835333_2.fastq.gz` | 0 | 2,636,921,699 | 2,764 | 2026-12-11T01:23:31-07:00 |
| `SRR933588` | `SRR933588_1.fastq.gz` | first | `ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933588/SRR933588_1.fastq.gz` | 0 | 1,132,960,246 | 1,710 | 2026-12-11T01:11:13-07:00 |
| `SRR933588` | `SRR933588_2.fastq.gz` | first | `ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933588/SRR933588_2.fastq.gz` | 0 | 1,195,691,593 | 2,292 | 2026-12-11T01:20:55-07:00 |
| `SRR933600` | `SRR933600_1.fastq.gz` | first | `ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933600/SRR933600_1.fastq.gz` | 18 | . | 1,033 | 2026-12-11T01:07:12-07:00 |
| `SRR933600` | `SRR933600_2.fastq.gz` | first | `ftp://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933600/SRR933600_2.fastq.gz` | 18 | . | 287 | 2026-12-11T00:54:46-07:00 |
| `SRR835228` | `SRR835228_1.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835228/SRR835228_1.fastq.gz` | 7 | . | 1 | 2026-12-11T02:44:42-07:00 |
| `SRR835228` | `SRR835228_2.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835228/SRR835228_2.fastq.gz` | 18 | . | 5,447 | 2026-12-11T04:15:29-07:00 |
| `SRR835242` | `SRR835242_1.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835242/SRR835242_1.fastq.gz` | 18 | . | 976 | 2026-12-11T04:31:45-07:00 |
| `SRR835242` | `SRR835242_2.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR835/SRR835242/SRR835242_2.fastq.gz` | 0 | 4,002,521,378 | 3,474 | 2026-12-11T05:29:39-07:00 |
| `SRR018592` | `SRR018592_1.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018592/SRR018592_1.fastq.gz` | 0 | 768,448,141 | 661 | 2026-12-11T05:40:40-07:00 |
| `SRR018591` | `SRR018591_1.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018591/SRR018591_1.fastq.gz` | 7 | . | 0 | 2026-12-11T05:40:45-07:00 |
| `SRR018591` | `SRR018591_2.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR018/SRR018591/SRR018591_2.fastq.gz` | 7 | . | 0 | 2026-12-11T05:40:45-07:00 |
| `SRR933575` | `SRR933575_1.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933575/SRR933575_1.fastq.gz` | 7 | . | 0 | 2026-12-11T05:40:45-07:00 |
| `SRR933600` | `SRR933600_1.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933600/SRR933600_1.fastq.gz` | 7 | . | 0 | 2026-12-11T05:40:49-07:00 |
| `SRR933600` | `SRR933600_2.fastq.gz` | second | `https://ftp.sra.ebi.ac.uk/vol1/fastq/SRR933/SRR933600/SRR933600_2.fastq.gz` | 7 | . | 0 | 2026-12-11T05:40:49-07:00 |

The scheme that each task of the fetch found (`logs/fetch/RUN.scheme.txt`; HTTPS is asked first, FTP if it does not answer): `ftp` for 3 runs; `https` for 9 runs. **[ran]**

34 fetches, 18 of them with an error of curl. The 16 fetches that ended whole brought 20,918,321,477 bytes in 23,618 seconds, added up over the connections, which is 0.89 MB a second for one connection. **[ran]**

The fetches that ended with an error, with what curl printed (`logs/fetch/FILE.PASS.err`). Exit 7 is a connection that was not made, and exit 18 is a transfer that the server closed before the end: **[ran]**

| Run | File | Pass | Scheme | `curl_exit` | What curl printed | Seconds | Ended at |
|---|---|---|---|---:|---|---:|---|
| `SRR835228` | `SRR835228_1.fastq.gz` | first | https | 18 | `curl: (18) transfer closed with 8836789277 bytes remaining to read` | 552 | 2026-12-11T00:29:20-07:00 |
| `SRR835228` | `SRR835228_2.fastq.gz` | first | https | 18 | `curl: (18) transfer closed with 2242890393 bytes remaining to read` | 8,099 | 2026-12-11T02:35:07-07:00 |
| `SRR835242` | `SRR835242_1.fastq.gz` | first | https | 18 | `curl: (18) transfer closed with 2137140393 bytes remaining to read` | 1,766 | 2026-12-11T00:49:35-07:00 |
| `SRR835242` | `SRR835242_2.fastq.gz` | first | https | 18 | `curl: (18) transfer closed with 2150729633 bytes remaining to read` | 1,762 | 2026-12-11T00:49:31-07:00 |
| `SRR018592` | `SRR018592_1.fastq.gz` | first | https | 18 | `curl: (18) transfer closed with 715200395 bytes remaining to read` | 54 | 2026-12-11T00:21:04-07:00 |
| `SRR018591` | `SRR018591_1.fastq.gz` | first | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 0 | 2026-12-11T00:30:36-07:00 |
| `SRR018591` | `SRR018591_2.fastq.gz` | first | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 0 | 2026-12-11T00:30:36-07:00 |
| `SRR933575` | `SRR933575_1.fastq.gz` | first | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 0 | 2026-12-11T00:30:42-07:00 |
| `SRR933600` | `SRR933600_1.fastq.gz` | first | ftp | 18 | `curl: (18) transfer closed with 683995218 bytes remaining to read` | 1,033 | 2026-12-11T01:07:12-07:00 |
| `SRR933600` | `SRR933600_2.fastq.gz` | first | ftp | 18 | `curl: (18) transfer closed with 714156092 bytes remaining to read` | 287 | 2026-12-11T00:54:46-07:00 |
| `SRR835228` | `SRR835228_1.fastq.gz` | second | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 1 | 2026-12-11T02:44:42-07:00 |
| `SRR835228` | `SRR835228_2.fastq.gz` | second | https | 18 | `curl: (18) transfer closed with 4273654425 bytes remaining to read` | 5,447 | 2026-12-11T04:15:29-07:00 |
| `SRR835242` | `SRR835242_1.fastq.gz` | second | https | 18 | `curl: (18) transfer closed with 2730436393 bytes remaining to read` | 976 | 2026-12-11T04:31:45-07:00 |
| `SRR018591` | `SRR018591_1.fastq.gz` | second | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 0 | 2026-12-11T05:40:45-07:00 |
| `SRR018591` | `SRR018591_2.fastq.gz` | second | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 0 | 2026-12-11T05:40:45-07:00 |
| `SRR933575` | `SRR933575_1.fastq.gz` | second | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 0 | 2026-12-11T05:40:45-07:00 |
| `SRR933600` | `SRR933600_1.fastq.gz` | second | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 0 | 2026-12-11T05:40:49-07:00 |
| `SRR933600` | `SRR933600_2.fastq.gz` | second | https | 7 | `curl: (7) Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` | 0 | 2026-12-11T05:40:49-07:00 |

What was tried in the first pass for each run that was then not verified: **[ran]**

- `SRR835228`: `SRR835228_1.fastq.gz` first fetch by HTTPS: curl exit 18 after 552 s; `SRR835228_2.fastq.gz` first fetch by HTTPS: curl exit 18 after 8,099 s; `SRR835228_1.fastq.gz` second fetch by HTTPS: curl exit 7 after 1 s; `SRR835228_2.fastq.gz` second fetch by HTTPS: curl exit 18 after 5,447 s. Status after the second fetch: `file_missing` (fastq/SRR835228_1.fastq.gz is not there). **[ran]**
- `SRR835242`: `SRR835242_1.fastq.gz` first fetch by HTTPS: curl exit 18 after 1,766 s; `SRR835242_2.fastq.gz` first fetch by HTTPS: curl exit 18 after 1,762 s; `SRR835242_1.fastq.gz` second fetch by HTTPS: curl exit 18 after 976 s; `SRR835242_2.fastq.gz` second fetch by HTTPS: fetched. Status after the second fetch: `file_missing` (fastq/SRR835242_1.fastq.gz is not there). **[ran]**
- `SRR018591`: `SRR018591_1.fastq.gz` first fetch by HTTPS: curl exit 7 after 0 s; `SRR018591_2.fastq.gz` first fetch by HTTPS: curl exit 7 after 0 s; `SRR018591_1.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s; `SRR018591_2.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s. Status after the second fetch: `file_missing` (fastq/SRR018591_1.fastq.gz is not there). **[ran]**
- `SRR933575`: `SRR933575_1.fastq.gz` first fetch by HTTPS: curl exit 7 after 0 s; `SRR933575_2.fastq.gz` first fetch by HTTPS: fetched; `SRR933575_1.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s. Status after the second fetch: `file_missing` (fastq/SRR933575_1.fastq.gz is not there). **[ran]**
- `SRR933600`: `SRR933600_1.fastq.gz` first fetch by FTP: curl exit 18 after 1,033 s; `SRR933600_2.fastq.gz` first fetch by FTP: curl exit 18 after 287 s; `SRR933600_1.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s; `SRR933600_2.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s. Status after the second fetch: `file_missing` (fastq/SRR933600_1.fastq.gz is not there). **[ran]**

Each file that the archive lists, with its size and MD5 in the archive's table and as fetched. The MD5 found is the one in the status of the run, taken by the `archive` command. The command stops at the first file of a run that is missing, so in the first pass it took no MD5 for any file of a run that was not verified: **[ran]**

| Run | File | `fastq_bytes` of the archive | Bytes fetched | The same | `fastq_md5` of the archive | MD5 found | The same |
|---|---|---:|---:|---|---|---|---|
| `SRR835228` | `SRR835228_1.fastq.gz` | 9,375,360,029 | not fetched | . | `19fa7aa524536a7a3d35ff7805bb9956` | not taken | . |
| `SRR835228` | `SRR835228_2.fastq.gz` | 9,800,891,033 | not fetched | . | `14b9557e750a8aaf75447137066538ec` | not taken | . |
| `SRR835242` | `SRR835242_1.fastq.gz` | 3,812,604,138 | not fetched | . | `b67a0fde81f30f1c68988cc10a75d421` | not taken | . |
| `SRR835242` | `SRR835242_2.fastq.gz` | 4,002,521,378 | 4,002,521,378 | yes | `985fd94655fd13ee1d152fc073047bf3` | not taken | . |
| `SRR018521` | `SRR018521_1.fastq.gz` | 1,065,638,287 | 1,065,638,287 | yes | `78c72df6d050623be2901dbb89bf9a45` | `78c72df6d050623be2901dbb89bf9a45` | yes |
| `SRR018521` | `SRR018521_2.fastq.gz` | 1,066,524,213 | 1,066,524,213 | yes | `0e675e47e332e7d41b6a6150456c0947` | `0e675e47e332e7d41b6a6150456c0947` | yes |
| `SRR018522` | `SRR018522_1.fastq.gz` | 303,142,167 | 303,142,167 | yes | `50c3c18f0a048dea37dab6e9343c0cad` | `50c3c18f0a048dea37dab6e9343c0cad` | yes |
| `SRR018522` | `SRR018522_2.fastq.gz` | 309,810,500 | 309,810,500 | yes | `0c0a08a6dbdd146e8e2dcd50c78a1817` | `0c0a08a6dbdd146e8e2dcd50c78a1817` | yes |
| `SRR018592` | `SRR018592_1.fastq.gz` | 768,448,141 | 768,448,141 | yes | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | yes |
| `SRR018592` | `SRR018592_2.fastq.gz` | 735,548,107 | 735,548,107 | yes | `9f283c167a296d17132f8a38a5fa8b68` | `9f283c167a296d17132f8a38a5fa8b68` | yes |
| `SRR018593` | `SRR018593_1.fastq.gz` | 774,644,868 | 774,644,868 | yes | `1ceb3c7ae240f990dc454459841caee2` | `1ceb3c7ae240f990dc454459841caee2` | yes |
| `SRR018593` | `SRR018593_2.fastq.gz` | 746,564,621 | 746,564,621 | yes | `3db0c51497eb94ca4bcedb34ef6c490f` | `3db0c51497eb94ca4bcedb34ef6c490f` | yes |
| `SRR018591` | `SRR018591_1.fastq.gz` | 761,459,931 | not fetched | . | `a1763d1a0d400eddc3699fdedfd82a66` | not taken | . |
| `SRR018591` | `SRR018591_2.fastq.gz` | 731,405,498 | not fetched | . | `6f5a2cd9b08d8a22b824d2e3b84b1097` | not taken | . |
| `SRR933575` | `SRR933575_1.fastq.gz` | 1,160,255,929 | not fetched | . | `5a07f3f7025e0f63f69b31b3b46ac579` | not taken | . |
| `SRR933575` | `SRR933575_2.fastq.gz` | 1,106,081,830 | 1,106,081,830 | yes | `216468588668cb3a44e20c4f27f487c4` | not taken | . |
| `SRR933577` | `SRR933577_1.fastq.gz` | 1,163,175,689 | 1,163,175,689 | yes | `46304e58bdc81aebe25be655e3501c3f` | `46304e58bdc81aebe25be655e3501c3f` | yes |
| `SRR933577` | `SRR933577_2.fastq.gz` | 1,158,597,314 | 1,158,597,314 | yes | `d4c39547d85e224d2e82548793fc9e51` | `d4c39547d85e224d2e82548793fc9e51` | yes |
| `SRR835333` | `SRR835333_1.fastq.gz` | 2,752,050,824 | 2,752,050,824 | yes | `13e979fc384da14b01b72a0d549c9936` | `13e979fc384da14b01b72a0d549c9936` | yes |
| `SRR835333` | `SRR835333_2.fastq.gz` | 2,636,921,699 | 2,636,921,699 | yes | `d5e8ea931dd053ccdad5dfbbd2043d60` | `d5e8ea931dd053ccdad5dfbbd2043d60` | yes |
| `SRR933588` | `SRR933588_1.fastq.gz` | 1,132,960,246 | 1,132,960,246 | yes | `f840ed32a9ab36a4604caa29d4f941a6` | `f840ed32a9ab36a4604caa29d4f941a6` | yes |
| `SRR933588` | `SRR933588_2.fastq.gz` | 1,195,691,593 | 1,195,691,593 | yes | `5f36d3915ed1d19869092900bcf810d1` | `5f36d3915ed1d19869092900bcf810d1` | yes |
| `SRR933600` | `SRR933600_1.fastq.gz` | 951,386,194 | not fetched | . | `6e916c34c6f5044383ffc6f7eecd4450` | not taken | . |
| `SRR933600` | `SRR933600_2.fastq.gz` | 891,758,652 | not fetched | . | `074853e3820efe9c1062ba96d7be4862` | not taken | . |

Whole files of runs that were not verified after the first pass. The `archive` command stops at the first file of a run that is missing, so no status of the first pass holds a checksum of these. The MD5 here is the one that `md5sum` gave in the summary job of the first pass. It is no status: **[ran]**

| Run | File | Bytes | The bytes of the archive | MD5 by `md5sum` | `fastq_md5` of the archive | The same |
|---|---|---:|---|---|---|---|
| `SRR835242` | `SRR835242_2.fastq.gz` | 4,002,521,378 | yes | `985fd94655fd13ee1d152fc073047bf3` | `985fd94655fd13ee1d152fc073047bf3` | yes |
| `SRR933575` | `SRR933575_2.fastq.gz` | 1,106,081,830 | yes | `216468588668cb3a44e20c4f27f487c4` | `216468588668cb3a44e20c4f27f487c4` | yes |

`logs/archive.txt`, whole. It is the standard error of the loop, so it also holds the trace of the shell (`set -x`), in the lines that start with `+`. The other twelve lines are what the command printed: **[ran]**

```
+ [02:43:48] for run in $RUNS
+ [02:43:48] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR835228 --table archive/SRR835228.tsv --fastq fastq --out status/SRR835228.json
SRR835228: file_missing fastq/SRR835228_1.fastq.gz is not there
+ [02:43:48] for run in $RUNS
+ [02:43:48] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR835242 --table archive/SRR835242.tsv --fastq fastq --out status/SRR835242.json
SRR835242: file_missing fastq/SRR835242_1.fastq.gz is not there
+ [02:43:48] for run in $RUNS
+ [02:43:48] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR018521 --table archive/SRR018521.tsv --fastq fastq --out status/SRR018521.json
SRR018521: verified
+ [02:43:57] for run in $RUNS
+ [02:43:57] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR018522 --table archive/SRR018522.tsv --fastq fastq --out status/SRR018522.json
SRR018522: verified
+ [02:43:58] for run in $RUNS
+ [02:43:58] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR018592 --table archive/SRR018592.tsv --fastq fastq --out status/SRR018592.json
SRR018592: file_missing fastq/SRR018592_1.fastq.gz is not there
+ [02:43:59] for run in $RUNS
+ [02:43:59] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR018593 --table archive/SRR018593.tsv --fastq fastq --out status/SRR018593.json
SRR018593: verified
+ [02:44:03] for run in $RUNS
+ [02:44:03] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR018591 --table archive/SRR018591.tsv --fastq fastq --out status/SRR018591.json
SRR018591: file_missing fastq/SRR018591_1.fastq.gz is not there
+ [02:44:03] for run in $RUNS
+ [02:44:03] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR933575 --table archive/SRR933575.tsv --fastq fastq --out status/SRR933575.json
SRR933575: file_missing fastq/SRR933575_1.fastq.gz is not there
+ [02:44:03] for run in $RUNS
+ [02:44:03] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR933577 --table archive/SRR933577.tsv --fastq fastq --out status/SRR933577.json
SRR933577: verified
+ [02:44:10] for run in $RUNS
+ [02:44:10] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR835333 --table archive/SRR835333.tsv --fastq fastq --out status/SRR835333.json
SRR835333: verified
+ [02:44:29] for run in $RUNS
+ [02:44:29] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR933588 --table archive/SRR933588.tsv --fastq fastq --out status/SRR933588.json
SRR933588: verified
+ [02:44:39] for run in $RUNS
+ [02:44:39] python /scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector/docs/dev/run-specs/008/fastq_mates.py archive --run SRR933600 --table archive/SRR933600.tsv --fastq fastq --out status/SRR933600.json
SRR933600: file_missing fastq/SRR933600_1.fastq.gz is not there
```

`logs/fetched_once_more.txt`: the files that were fetched once more, each once. **[ran]**

```
SRR835228: SRR835228_1.fastq.gz, fetched once more (first status file_missing)
SRR835228: SRR835228_2.fastq.gz, fetched once more (first status file_missing)
SRR835242: SRR835242_1.fastq.gz, fetched once more (first status file_missing)
SRR835242: SRR835242_2.fastq.gz, fetched once more (first status file_missing)
SRR018592: SRR018592_1.fastq.gz, fetched once more (first status file_missing)
SRR018591: SRR018591_1.fastq.gz, fetched once more (first status file_missing)
SRR018591: SRR018591_2.fastq.gz, fetched once more (first status file_missing)
SRR933575: SRR933575_1.fastq.gz, fetched once more (first status file_missing)
SRR933600: SRR933600_1.fastq.gz, fetched once more (first status file_missing)
SRR933600: SRR933600_2.fastq.gz, fetched once more (first status file_missing)
```

`logs/archive.second.txt`, what the `archive` command printed when it was run again: **[ran]**

```
SRR835228: file_missing fastq/SRR835228_1.fastq.gz is not there
SRR835242: file_missing fastq/SRR835242_1.fastq.gz is not there
SRR018592: verified
SRR018591: file_missing fastq/SRR018591_1.fastq.gz is not there
SRR933575: file_missing fastq/SRR933575_1.fastq.gz is not there
SRR933600: file_missing fastq/SRR933600_1.fastq.gz is not there
```

The status of every run after the first pass (`first-pass/status/RUN.json`): **[ran]**

| Run | `status` | `note` | Files with a checksum | `library_layout` | `sample_accession` | Reads without a mate (third file): records | Bases |
|---|---|---|---:|---|---|---:|---:|
| `SRR835228` | `file_missing` | fastq/SRR835228_1.fastq.gz is not there | 0 | PAIRED | SAMN00014228 | . | . |
| `SRR835242` | `file_missing` | fastq/SRR835242_1.fastq.gz is not there | 0 | PAIRED | SAMN00014230 | . | . |
| `SRR018521` | `verified` | . | 2 | PAIRED | SAMN00014256 | 0 | 0 |
| `SRR018522` | `verified` | . | 2 | PAIRED | SAMN00014256 | 0 | 0 |
| `SRR018592` | `verified` | . | 2 | PAIRED | SAMN00014261 | 0 | 0 |
| `SRR018593` | `verified` | . | 2 | PAIRED | SAMN00014261 | 0 | 0 |
| `SRR018591` | `file_missing` | fastq/SRR018591_1.fastq.gz is not there | 0 | PAIRED | SAMN00014261 | . | . |
| `SRR933575` | `file_missing` | fastq/SRR933575_1.fastq.gz is not there | 0 | PAIRED | SAMN00014236 | . | . |
| `SRR933577` | `verified` | . | 2 | PAIRED | SAMN00014237 | 0 | 0 |
| `SRR835333` | `verified` | . | 2 | PAIRED | SAMN00014238 | 0 | 0 |
| `SRR933588` | `verified` | . | 2 | PAIRED | SAMN00014246 | 0 | 0 |
| `SRR933600` | `file_missing` | fastq/SRR933600_1.fastq.gz is not there | 0 | PAIRED | SAMN00014253 | . | . |


## 7. The correction

Job 41704627 ran its five tasks from 07:37 on 11 December. Four ended between 08:00 and 08:30, and the task of `SRR835228` at 13:18. **[ran]**

Each file of the runs of the correction (`logs/correction/FILE.line` and `FILE.attempts.tsv`). An attempt is one `curl -C -` command, which goes on from the bytes that are there. A file gets its name when it has the bytes of the archive's table: **[ran]**

| Run | File | What the correction started from | Attempts | How the attempts ended | Bytes at the end | `fastq_bytes` of the archive | The same | Time |
|---|---|---|---:|---|---:|---:|---|---|
| `SRR835228` | `SRR835228_1.fastq.gz` | went on from a part of 538,570,752 bytes | 4 | 1 by FTP with curl exit 0, 1 by FTP with curl exit 18, 2 by HTTPS with curl exit 18 | 9,375,360,029 | 9,375,360,029 | yes | 20,426 s, ended 2026-12-11T13:17:56-07:00 |
| `SRR835228` | `SRR835228_2.fastq.gz` | went on from a part of 5,527,236,608 bytes | 3 | 1 by FTP with curl exit 18, 1 by HTTPS with curl exit 0, 1 by HTTPS with curl exit 18 | 9,800,891,033 | 9,800,891,033 | yes | 6,344 s, ended 2026-12-11T09:23:14-07:00 |
| `SRR835242` | `SRR835242_1.fastq.gz` | went on from a part of 1,082,167,745 bytes | 1 | 1 by HTTPS with curl exit 0 | 3,812,604,138 | 3,812,604,138 | yes | 3,113 s, ended 2026-12-11T08:29:23-07:00 |
| `SRR835242` | `SRR835242_2.fastq.gz` | whole since the first pass, not fetched again | . | . | 4,002,521,378 | 4,002,521,378 | yes | . |
| `SRR018591` | `SRR018591_1.fastq.gz` | from the first byte | 6 | 1 by FTP with curl exit 0, 2 by FTP with curl exit 18, 2 by HTTPS with curl exit 18, 1 by HTTPS with curl exit 7 | 761,459,931 | 761,459,931 | yes | 2,275 s, ended 2026-12-11T08:15:25-07:00 |
| `SRR018591` | `SRR018591_2.fastq.gz` | from the first byte | 2 | 1 by FTP with curl exit 0, 1 by HTTPS with curl exit 7 | 731,405,498 | 731,405,498 | yes | 1,806 s, ended 2026-12-11T08:07:36-07:00 |
| `SRR933575` | `SRR933575_1.fastq.gz` | from the first byte | 1 | 1 by HTTPS with curl exit 0 | 1,160,255,929 | 1,160,255,929 | yes | 1,377 s, ended 2026-12-11T08:00:27-07:00 |
| `SRR933575` | `SRR933575_2.fastq.gz` | whole since the first pass, not fetched again | . | . | 1,106,081,830 | 1,106,081,830 | yes | . |
| `SRR933600` | `SRR933600_1.fastq.gz` | went on from a part of 267,390,976 bytes | 2 | 1 by FTP with curl exit 0, 1 by HTTPS with curl exit 7 | 951,386,194 | 951,386,194 | yes | 1,800 s, ended 2026-12-11T08:07:29-07:00 |
| `SRR933600` | `SRR933600_2.fastq.gz` | went on from a part of 177,602,560 bytes | 2 | 1 by FTP with curl exit 0, 1 by HTTPS with curl exit 18 | 891,758,652 | 891,758,652 | yes | 1,471 s, ended 2026-12-11T08:02:00-07:00 |

All attempts by how curl ended: exit 0 (ended without an error) 8 times; exit 7 (a connection that was not made) 3 times; exit 18 (a transfer that the server closed before the end) 10 times. **[ran]**

What the `archive` command printed when it was run again for each of these runs (`logs/correction/RUN.archive.txt`): **[ran]**

```
SRR835228: checksum_differs SRR835228_2.fastq.gz has 6cb87c2601d1941dd8a50b7db00a0178, and the archive 14b9557e750a8aaf75447137066538ec
SRR835242: checksum_differs SRR835242_1.fastq.gz has b3c0c7df7d0350acbcf9427187fd8715, and the archive b67a0fde81f30f1c68988cc10a75d421
SRR018591: verified
SRR933575: verified
SRR933600: verified
```

Every file that the archive lists, with the MD5 in the status of its run after the correction (`after-correction/status/RUN.json`): **[ran]**

| Run | File | `fastq_md5` of the archive | MD5 in the status | The same | The status is of |
|---|---|---|---|---|---|
| `SRR835228` | `SRR835228_1.fastq.gz` | `19fa7aa524536a7a3d35ff7805bb9956` | `19fa7aa524536a7a3d35ff7805bb9956` | yes | the correction |
| `SRR835228` | `SRR835228_2.fastq.gz` | `14b9557e750a8aaf75447137066538ec` | `6cb87c2601d1941dd8a50b7db00a0178` | no | the correction |
| `SRR835242` | `SRR835242_1.fastq.gz` | `b67a0fde81f30f1c68988cc10a75d421` | `b3c0c7df7d0350acbcf9427187fd8715` | no | the correction |
| `SRR835242` | `SRR835242_2.fastq.gz` | `985fd94655fd13ee1d152fc073047bf3` | not taken | . | the correction |
| `SRR018521` | `SRR018521_1.fastq.gz` | `78c72df6d050623be2901dbb89bf9a45` | `78c72df6d050623be2901dbb89bf9a45` | yes | the first pass |
| `SRR018521` | `SRR018521_2.fastq.gz` | `0e675e47e332e7d41b6a6150456c0947` | `0e675e47e332e7d41b6a6150456c0947` | yes | the first pass |
| `SRR018522` | `SRR018522_1.fastq.gz` | `50c3c18f0a048dea37dab6e9343c0cad` | `50c3c18f0a048dea37dab6e9343c0cad` | yes | the first pass |
| `SRR018522` | `SRR018522_2.fastq.gz` | `0c0a08a6dbdd146e8e2dcd50c78a1817` | `0c0a08a6dbdd146e8e2dcd50c78a1817` | yes | the first pass |
| `SRR018592` | `SRR018592_1.fastq.gz` | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | yes | the first pass |
| `SRR018592` | `SRR018592_2.fastq.gz` | `9f283c167a296d17132f8a38a5fa8b68` | `9f283c167a296d17132f8a38a5fa8b68` | yes | the first pass |
| `SRR018593` | `SRR018593_1.fastq.gz` | `1ceb3c7ae240f990dc454459841caee2` | `1ceb3c7ae240f990dc454459841caee2` | yes | the first pass |
| `SRR018593` | `SRR018593_2.fastq.gz` | `3db0c51497eb94ca4bcedb34ef6c490f` | `3db0c51497eb94ca4bcedb34ef6c490f` | yes | the first pass |
| `SRR018591` | `SRR018591_1.fastq.gz` | `a1763d1a0d400eddc3699fdedfd82a66` | `a1763d1a0d400eddc3699fdedfd82a66` | yes | the correction |
| `SRR018591` | `SRR018591_2.fastq.gz` | `6f5a2cd9b08d8a22b824d2e3b84b1097` | `6f5a2cd9b08d8a22b824d2e3b84b1097` | yes | the correction |
| `SRR933575` | `SRR933575_1.fastq.gz` | `5a07f3f7025e0f63f69b31b3b46ac579` | `5a07f3f7025e0f63f69b31b3b46ac579` | yes | the correction |
| `SRR933575` | `SRR933575_2.fastq.gz` | `216468588668cb3a44e20c4f27f487c4` | `216468588668cb3a44e20c4f27f487c4` | yes | the correction |
| `SRR933577` | `SRR933577_1.fastq.gz` | `46304e58bdc81aebe25be655e3501c3f` | `46304e58bdc81aebe25be655e3501c3f` | yes | the first pass |
| `SRR933577` | `SRR933577_2.fastq.gz` | `d4c39547d85e224d2e82548793fc9e51` | `d4c39547d85e224d2e82548793fc9e51` | yes | the first pass |
| `SRR835333` | `SRR835333_1.fastq.gz` | `13e979fc384da14b01b72a0d549c9936` | `13e979fc384da14b01b72a0d549c9936` | yes | the first pass |
| `SRR835333` | `SRR835333_2.fastq.gz` | `d5e8ea931dd053ccdad5dfbbd2043d60` | `d5e8ea931dd053ccdad5dfbbd2043d60` | yes | the first pass |
| `SRR933588` | `SRR933588_1.fastq.gz` | `f840ed32a9ab36a4604caa29d4f941a6` | `f840ed32a9ab36a4604caa29d4f941a6` | yes | the first pass |
| `SRR933588` | `SRR933588_2.fastq.gz` | `5f36d3915ed1d19869092900bcf810d1` | `5f36d3915ed1d19869092900bcf810d1` | yes | the first pass |
| `SRR933600` | `SRR933600_1.fastq.gz` | `6e916c34c6f5044383ffc6f7eecd4450` | `6e916c34c6f5044383ffc6f7eecd4450` | yes | the correction |
| `SRR933600` | `SRR933600_2.fastq.gz` | `074853e3820efe9c1062ba96d7be4862` | `074853e3820efe9c1062ba96d7be4862` | yes | the correction |

The status of every run, after the first pass and after the correction: **[ran]**

| Run | `status` after the first pass | `status` after the correction | `note` after the correction | Files with a checksum | Reads without a mate (third file): records |
|---|---|---|---|---:|---:|
| `SRR835228` | `file_missing` | `checksum_differs` | SRR835228_2.fastq.gz has 6cb87c2601d1941dd8a50b7db00a0178, and the archive 14b9557e750a8aaf75447137066538ec | 2 | . |
| `SRR835242` | `file_missing` | `checksum_differs` | SRR835242_1.fastq.gz has b3c0c7df7d0350acbcf9427187fd8715, and the archive b67a0fde81f30f1c68988cc10a75d421 | 1 | . |
| `SRR018521` | `verified` | `verified` | . | 2 | 0 |
| `SRR018522` | `verified` | `verified` | . | 2 | 0 |
| `SRR018592` | `verified` | `verified` | . | 2 | 0 |
| `SRR018593` | `verified` | `verified` | . | 2 | 0 |
| `SRR018591` | `file_missing` | `verified` | . | 2 | 0 |
| `SRR933575` | `file_missing` | `verified` | . | 2 | 0 |
| `SRR933577` | `verified` | `verified` | . | 2 | 0 |
| `SRR835333` | `verified` | `verified` | . | 2 | 0 |
| `SRR933588` | `verified` | `verified` | . | 2 | 0 |
| `SRR933600` | `file_missing` | `verified` | . | 2 | 0 |

What `summarize` printed on standard error after the correction (`after-correction/run-logs/summarize.txt`): `planned and not usable: SRR835228, SRR835242`. **[ran]**


**Two of the eight files that the correction completed had the bytes of the archive's table and another MD5.** Six had the archive's MD5. By the specification a run with such a file is `checksum_differs`, and a planned run that is not verified is a technical failure, so the preflight was still partial after the correction. **[ran]**

## 8. The two files that were fetched again from the first byte

**`SRR835242_1.fastq.gz` of `SRR835242`, on one connection.** The attempts of the fetch from the first byte (`run-logs/refetch/SRR835242_1.fastq.gz.attempts.tsv`). Each is one `curl -C -` command, which goes on from the part that this same fetch had written: **[ran]**

| Attempt | Scheme | curl exit | Bytes of the part after it | Ended at |
|---:|---|---:|---:|---|
| 1 | HTTPS | 18 | 230,927,745 | 2026-12-11T10:46:40-07:00 |
| 2 | FTP | 18 | 853,126,529 | 2026-12-11T11:17:39-07:00 |
| 3 | HTTPS | 7 | 853,126,529 | 2026-12-11T11:18:09-07:00 |
| 4 | FTP | 0 | 3,812,604,138 | 2026-12-11T13:20:15-07:00 |

4 attempts in 9,489 seconds, ended 2026-12-11T13:20:15-07:00. The file has 3,812,604,138 bytes, and the archive's table gives 3,812,604,138: the same. **[ran]**

The file that was set aside beside the new one (`run-logs/refetch/SRR835242_1.fastq.gz.cmp.txt`: the sizes by `stat`, and what `cmp` printed, which stops at the first byte that differs and prints nothing when there is none): **[ran]**

```
+ [13:27:48] stat -c '%s bytes: %n' fastq/SRR835242_1.fastq.gz set-aside/SRR835242_1.fastq.gz.checksum_differs
3812604138 bytes: fastq/SRR835242_1.fastq.gz
3812604138 bytes: set-aside/SRR835242_1.fastq.gz.checksum_differs
+ [13:27:48] cmp fastq/SRR835242_1.fastq.gz set-aside/SRR835242_1.fastq.gz.checksum_differs
fastq/SRR835242_1.fastq.gz set-aside/SRR835242_1.fastq.gz.checksum_differs differ: char 3611468877, line 13390659
+ [13:27:58] true
```

What the `archive` command printed when it was run again for `SRR835242` after this fetch (`run-logs/refetch/SRR835242.archive.txt`): **[ran]**

```
SRR835242: verified
```

**`SRR835228_2.fastq.gz` of `SRR835228`, in 8 byte ranges at the same time.** Each range was asked for on a connection of its own (`curl -r FIRST-LAST`), and a transfer that ended early went on from the next byte that was missing. The ranges and the attempts of the first job (`run-logs/refetch-ranges/SRR835228_2.fastq.gz.ranges.tsv` and `SRR835228_2.fastq.gz.attempts.tsv`). An attempt is one `curl` command: **[ran]**

| Range | First byte | Last byte | Bytes | Attempts | How the attempts ended | Bytes after the last attempt | The whole range | First attempt ended | Last attempt ended |
|---:|---:|---:|---:|---:|---|---:|---|---|---|
| 0 | 0 | 1,225,111,379 | 1,225,111,380 | 2 | 1 by FTP with curl exit 0, 1 by HTTPS with curl exit 7 | 1,225,111,380 | yes | 13:47:32 | 14:55:05 |
| 1 | 1,225,111,380 | 2,450,222,759 | 1,225,111,380 | 100 | 49 by FTP with curl exit 56, 1 by FTP with curl exit 7, 50 by HTTPS with curl exit 7 | 0 | no | 13:47:33 | 14:21:06 |
| 2 | 2,450,222,760 | 3,675,334,139 | 1,225,111,380 | 1 | 1 by HTTPS with curl exit 0 | 1,225,111,380 | yes | 14:32:50 | 14:32:50 |
| 3 | 3,675,334,140 | 4,900,445,519 | 1,225,111,380 | 100 | 49 by FTP with curl exit 56, 1 by FTP with curl exit 7, 50 by HTTPS with curl exit 7 | 0 | no | 13:47:33 | 14:21:06 |
| 4 | 4,900,445,520 | 6,125,556,899 | 1,225,111,380 | 1 | 1 by HTTPS with curl exit 0 | 1,225,111,380 | yes | 14:32:50 | 14:32:50 |
| 5 | 6,125,556,900 | 7,350,668,279 | 1,225,111,380 | 1 | 1 by FTP with curl exit 0 | 1,225,111,380 | yes | 14:34:24 | 14:34:24 |
| 6 | 7,350,668,280 | 8,575,779,659 | 1,225,111,380 | 1 | 1 by HTTPS with curl exit 0 | 1,225,111,380 | yes | 14:35:18 | 14:35:18 |
| 7 | 8,575,779,660 | 9,800,891,032 | 1,225,111,373 | 1 | 1 by FTP with curl exit 0 | 1,225,111,373 | yes | 14:40:10 | 14:40:10 |

The first job made 207 attempts in 4,054 seconds and ended 2026-12-11T14:55:05-07:00. It did not put the file together, since not every range had its bytes. **[ran]**

The ranges that the first job gave up on after 100 attempts were asked for again by a second job, each in parts at the same time (`run-logs/refetch-ranges/SRR835228_2.fastq.gz.parts.tsv` and `SRR835228_2.fastq.gz.attempts.rest.tsv`): **[ran]**

| Range | Part | First byte | Last byte | Bytes | Attempts | How the attempts ended | Bytes after the last attempt | The whole part | First attempt ended | Last attempt ended |
|---:|---:|---:|---:|---:|---:|---|---:|---|---|---|
| 1 | 0 | 1,225,111,380 | 1,837,667,069 | 612,555,690 | 16 | 1 by FTP with curl exit 0, 7 by FTP with curl exit 56, 8 by HTTPS with curl exit 7 | 612,555,690 | yes | 14:35:25 | 15:24:12 |
| 1 | 1 | 1,837,667,070 | 2,450,222,759 | 612,555,690 | 1 | 1 by FTP with curl exit 0 | 612,555,690 | yes | 14:56:35 | 14:56:35 |
| 3 | 0 | 3,675,334,140 | 4,287,889,829 | 612,555,690 | 1 | 1 by HTTPS with curl exit 0 | 612,555,690 | yes | 14:54:38 | 14:54:38 |
| 3 | 1 | 4,287,889,830 | 4,900,445,519 | 612,555,690 | 1 | 1 by FTP with curl exit 0 | 612,555,690 | yes | 15:11:05 | 15:11:05 |

The second job made 19 attempts. When every range had its bytes it put the ranges together in their order and ended 2026-12-11T15:25:08-07:00. The file has 9,800,891,033 bytes, and the archive's table gives 9,800,891,033: the same. **[ran]**

All attempts of the two jobs by how curl ended: exit 0 (ended without an error) 10 times; exit 7 (a connection that was not made) 111 times; exit 56 (a connection that failed while receiving) 105 times. **[ran]**

The file that was set aside beside the new one (`after-second-refetch/run-logs/refetch/SRR835228_2.fastq.gz.cmp.txt`: the sizes by `stat`, and what `cmp` printed, which stops at the first byte that differs and prints nothing when there is none): **[ran]**

```
+ [15:26:48] stat -c '%s bytes: %n' fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs
9800891033 bytes: fastq/SRR835228_2.fastq.gz
9800891033 bytes: set-aside/SRR835228_2.fastq.gz.checksum_differs
+ [15:26:48] cmp fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs
fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs differ: char 1355515102, line 4923386
+ [15:26:52] true
```

What the `archive` command printed when it was run again for `SRR835228` after this fetch (`after-second-refetch/run-logs/refetch/SRR835228.archive.txt`): **[ran]**

```
SRR835228: checksum_differs SRR835228_2.fastq.gz has a004b11e5e06afc46cc5aca787f53847, and the archive 14b9557e750a8aaf75447137066538ec
```

The MD5 of each of these files: in the archive's table, in the status after the correction (`after-correction/status/RUN.json`), and in the status after the file was fetched again: **[ran]**

| Run | File | `fastq_md5` of the archive | MD5 after the correction | MD5 after the fetch from the first byte | The same as the archive's |
|---|---|---|---|---|---|
| `SRR835242` | `SRR835242_1.fastq.gz` | `b67a0fde81f30f1c68988cc10a75d421` | `b3c0c7df7d0350acbcf9427187fd8715` | `b67a0fde81f30f1c68988cc10a75d421` | yes |
| `SRR835228` | `SRR835228_2.fastq.gz` | `14b9557e750a8aaf75447137066538ec` | `6cb87c2601d1941dd8a50b7db00a0178` | `a004b11e5e06afc46cc5aca787f53847` | no |


## 9. Why the files had another MD5, and the file that was put together from its two copies

`cmp` stops at the first byte that differs. A script of mine, `compare_bytes.py`, goes on and gives every stretch of bytes in which two copies of a file differ (job 41714859; `run-logs/compare-bytes/`). It compares the compressed files as bytes and decompresses nothing. The job ran before the file was put together, so in its logs and in `FILE.stretch_bytes.tsv` the path `fastq/SRR835228_2.fastq.gz` is the copy of the ranges, which is now `set-aside/SRR835228_2.fastq.gz.checksum_differs.second`. What it printed for the two files: **[ran]**

```
SRR835228_2.fastq.gz.txt: 5 stretches, 1001 bytes that differ, of 9800891033 and 9800891033 bytes
SRR835242_1.fastq.gz.txt: 2 stretches, 398 bytes that differ, of 3812604138 and 3812604138 bytes
```

Every stretch in which the copies of a file differ, the copy that holds the message of the archive's server there, and the transfer that brought those bytes of that copy (`run-logs/compare-bytes/FILE.stretches.tsv` and `FILE.message.tsv`). For `SRR835242_1.fastq.gz` the other copy is the file that has the archive's MD5: **[ran]**

| File | First byte that differs | Last | Bytes that differ | The copy with the message | First byte of the message | Bytes of the message | The transfer of that copy | Without the message there |
|---|---:|---:|---:|---|---:|---:|---|---|
| `SRR835228_2.fastq.gz` | 1,355,515,102 | 1,355,515,302 | 200 | the copy of the correction | 1,355,515,102 | 201 | the part that the first pass left (one HTTPS transfer), bytes 1 to 5,527,236,608 | the copy fetched in ranges, the file put together |
| `SRR835228_2.fastq.gz` | 5,335,329,946 | 5,335,330,146 | 200 | the copy fetched in ranges | 5,335,329,946 | 201 | range 4 (HTTPS; 1 transfer with bytes), bytes 4,900,445,521 to 6,125,556,900 | the copy of the correction, the file put together |
| `SRR835228_2.fastq.gz` | 7,933,528,121 | 7,933,528,321 | 200 | the copy fetched in ranges | 7,933,528,121 | 201 | range 6 (HTTPS; 1 transfer with bytes), bytes 7,350,668,281 to 8,575,779,660 | the copy of the correction, the file put together |
| `SRR835228_2.fastq.gz` | 8,643,243,326 | 8,643,243,526 | 200 | the copy of the correction | 8,643,243,326 | 201 | attempt 3 of the correction (HTTPS, curl exit 0), bytes 8,045,738,172 to 9,800,891,033 | the copy fetched in ranges, the file put together |
| `SRR835228_2.fastq.gz` | 8,791,277,368 | 8,791,277,568 | 201 | the copy fetched in ranges | 8,791,277,368 | 201 | range 7 (FTP; 1 transfer with bytes), bytes 8,575,779,661 to 9,800,891,033 | the copy of the correction, the file put together |
| `SRR835242_1.fastq.gz` | 3,611,468,877 | 3,611,469,075 | 199 | the copy of the correction | 3,611,468,877 | 199 | attempt 1 of the correction (HTTPS, curl exit 0), bytes 1,082,167,746 to 3,812,604,138 | the file with the archive's MD5 |
| `SRR835242_1.fastq.gz` | 3,762,904,937 | 3,762,905,135 | 199 | the copy of the correction | 3,762,904,937 | 199 | attempt 1 of the correction (HTTPS, curl exit 0), bytes 1,082,167,746 to 3,812,604,138 | the file with the archive's MD5 |

In each of the 7 stretches one copy holds a line of text of the server in the place of the bytes of the file, and the other copy does not. The first of them, whole, and the numbers of the others (`run-logs/compare-bytes/FILE.message.tsv`): **[ran]**

```
<Error><Code>ConnectionClosedException</Code><Message>Premature end of Content-Length delimited message body (expected: 8,511,052,729; received: 65,676,797)</Message><ErrorMessage/><RequestId/></Error>
```

| File | First byte of the message | `expected` | `received` |
|---|---:|---:|---:|
| `SRR835228_2.fastq.gz` | 1,355,515,102 | 8,511,052,729 | 65,676,797 |
| `SRR835228_2.fastq.gz` | 5,335,329,946 | 4,493,355,673 | 27,794,585 |
| `SRR835228_2.fastq.gz` | 7,933,528,121 | 1,900,269,984 | 32,907,071 |
| `SRR835228_2.fastq.gz` | 8,643,243,326 | 1,180,908,579 | 23,260,871 |
| `SRR835228_2.fastq.gz` | 8,791,277,368 | 1,028,635,289 | 19,021,623 |
| `SRR835242_1.fastq.gz` | 3,611,468,877 | 230,863,209 | 29,727,947 |
| `SRR835242_1.fastq.gz` | 3,762,904,937 | 132,551,602 | 82,852,400 |

The MD5 of each range of `SRR835228_2.fastq.gz` as it was fetched, of the same bytes of the copy of the ranges, which was then in `fastq/`, and of the same bytes of the copy of the correction (`run-logs/compare-bytes/SRR835228_2.fastq.gz.ranges.md5.tsv`): **[ran]**

| Range | First byte (from 0) | Bytes | MD5 as fetched | MD5 of these bytes of the copy of the ranges | MD5 of these bytes of the copy of the correction | The range and the copy of the ranges the same | The two copies the same |
|---:|---:|---:|---|---|---|---|---|
| 0 | 0 | 1,225,111,380 | `f92da53c20ef0f98d6b643275e114459` | `f92da53c20ef0f98d6b643275e114459` | `f92da53c20ef0f98d6b643275e114459` | yes | yes |
| 1 | 1,225,111,380 | 1,225,111,380 | `b8736e68c1354a2c4236b4de33f7307d` | `b8736e68c1354a2c4236b4de33f7307d` | `2c295431a6b0b059e5bb100e7500be60` | yes | no |
| 2 | 2,450,222,760 | 1,225,111,380 | `55351441108fd45603a2a05da1865451` | `55351441108fd45603a2a05da1865451` | `55351441108fd45603a2a05da1865451` | yes | yes |
| 3 | 3,675,334,140 | 1,225,111,380 | `273052c082ad4777e17f8ab44b28888c` | `273052c082ad4777e17f8ab44b28888c` | `273052c082ad4777e17f8ab44b28888c` | yes | yes |
| 4 | 4,900,445,520 | 1,225,111,380 | `d2b75260dcbfbf3f9432ab0a2d51317a` | `d2b75260dcbfbf3f9432ab0a2d51317a` | `91cce48e4840351da86e2b852a12da5b` | yes | no |
| 5 | 6,125,556,900 | 1,225,111,380 | `ccadbc2ca73259af7461cb25af4c31f6` | `ccadbc2ca73259af7461cb25af4c31f6` | `ccadbc2ca73259af7461cb25af4c31f6` | yes | yes |
| 6 | 7,350,668,280 | 1,225,111,380 | `59e3478beed28edbc7c87e1fd8214a17` | `59e3478beed28edbc7c87e1fd8214a17` | `24bc35b17d43deef10abf79f6f91a467` | yes | no |
| 7 | 8,575,779,660 | 1,225,111,373 | `7d9be47223498d16907ec5c7e4596252` | `7d9be47223498d16907ec5c7e4596252` | `9d987f823c1ae9639121b92723cc0c22` | yes | no |


**What the message is, as far as I can tell.** The text is an error of a program that was reading a file over HTTP and found that the connection closed before the length that it had been told ("Premature end of Content-Length delimited message body"). It stands inside files that I asked the archive for, over HTTPS and over FTP, and the `expected` and `received` numbers are of no request that my scripts made. So I take it that a program on the archive's side reads the file from a store of its own, that its read failed, and that it wrote its error into what it was sending me and then went on with the file. I did not ask the archive, and I know nothing of its servers beyond these bytes. **[inferred]**

**Why the size is right and the MD5 is not.** Each message stands in the place of as many bytes of the file as it has itself: the copies have the same size, and the bytes before and after a stretch are the same in both. A check of the size passes such a file. The MD5 of the `archive` command does not, and it is the only thing in this run that showed it. **[ran]**

**Why the two copies together are enough.** A message is in one copy at a place where the other copy has other bytes, and at no place in both. If the other copy has the bytes of the file there, the copy without any message is the file. That is what the next step tried, and the MD5 of the archive decided it. **[inferred]**

**`SRR835228_2.fastq.gz` put together from its two copies** (job 41717680, `provenance/scripts/repair_from_copies.sbatch`). The job compared the two copies again before it changed anything (`run-logs/repair/SRR835228_2.fastq.gz.compare.before.txt`): **[ran]**

```
5 stretches, 1001 bytes that differ, of 9800891033 and 9800891033 bytes
```

The result is the copy that was fetched in ranges, with the bytes of the copy of the correction in each stretch where the copy of the ranges holds the message (`run-logs/repair/SRR835228_2.fastq.gz.patched.tsv`): **[ran]**

| First byte | Last byte | Bytes | The message of the server is in | The bytes of the result are from |
|---:|---:|---:|---|---|
| 1,355,515,102 | 1,355,515,302 | 201 | the copy of the correction | kept, the copy of the ranges |
| 5,335,329,946 | 5,335,330,146 | 201 | the copy of the ranges | the copy of the correction |
| 7,933,528,121 | 7,933,528,321 | 201 | the copy of the ranges | the copy of the correction |
| 8,643,243,326 | 8,643,243,526 | 201 | the copy of the correction | kept, the copy of the ranges |
| 8,791,277,368 | 8,791,277,568 | 201 | the copy of the ranges | the copy of the correction |

3 stretches and 603 bytes were written from the copy of the correction, of 9,800,891,033 bytes. Every byte of the result was fetched from the location of the archive's table. **[ran]**

The result against each of the two copies, by the same script (`run-logs/repair/SRR835228_2.fastq.gz.compare.after.txt`; the first line is against the copy of the correction, the second against the copy of the ranges): **[ran]**

```
2 stretches, 400 bytes that differ, of 9800891033 and 9800891033 bytes
3 stretches, 601 bytes that differ, of 9800891033 and 9800891033 bytes
```

The same job as after a fetch then ran `cmp` on the result and the copy of the correction (`run-logs/refetch/SRR835228_2.fastq.gz.cmp.txt`): **[ran]**

```
+ [17:39:02] stat -c '%s bytes: %n' fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs
9800891033 bytes: fastq/SRR835228_2.fastq.gz
9800891033 bytes: set-aside/SRR835228_2.fastq.gz.checksum_differs
+ [17:39:02] cmp fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs
fastq/SRR835228_2.fastq.gz set-aside/SRR835228_2.fastq.gz.checksum_differs differ: char 1355515102, line 4923386
+ [17:39:05] true
```

What the `archive` command printed when it was run again for `SRR835228` after that (`run-logs/refetch/SRR835228.archive.txt`): **[ran]**

```
SRR835228: verified
```

The MD5 of the result is `14b9557e750a8aaf75447137066538ec`, and the archive's table gives `14b9557e750a8aaf75447137066538ec`: the same. The status of `SRR835228` is `verified`. **[ran]**


Every file that the archive lists, with the MD5 in the status of its run as it is now (`status/RUN.json`): **[ran]**

| Run | File | `fastq_md5` of the archive | MD5 in the status | The same | The status of the run is of |
|---|---|---|---|---|---|
| `SRR835228` | `SRR835228_1.fastq.gz` | `19fa7aa524536a7a3d35ff7805bb9956` | `19fa7aa524536a7a3d35ff7805bb9956` | yes | the file put together from two copies |
| `SRR835228` | `SRR835228_2.fastq.gz` | `14b9557e750a8aaf75447137066538ec` | `14b9557e750a8aaf75447137066538ec` | yes | the file put together from two copies |
| `SRR835242` | `SRR835242_1.fastq.gz` | `b67a0fde81f30f1c68988cc10a75d421` | `b67a0fde81f30f1c68988cc10a75d421` | yes | a fetch from the first byte |
| `SRR835242` | `SRR835242_2.fastq.gz` | `985fd94655fd13ee1d152fc073047bf3` | `985fd94655fd13ee1d152fc073047bf3` | yes | a fetch from the first byte |
| `SRR018521` | `SRR018521_1.fastq.gz` | `78c72df6d050623be2901dbb89bf9a45` | `78c72df6d050623be2901dbb89bf9a45` | yes | the first pass |
| `SRR018521` | `SRR018521_2.fastq.gz` | `0e675e47e332e7d41b6a6150456c0947` | `0e675e47e332e7d41b6a6150456c0947` | yes | the first pass |
| `SRR018522` | `SRR018522_1.fastq.gz` | `50c3c18f0a048dea37dab6e9343c0cad` | `50c3c18f0a048dea37dab6e9343c0cad` | yes | the first pass |
| `SRR018522` | `SRR018522_2.fastq.gz` | `0c0a08a6dbdd146e8e2dcd50c78a1817` | `0c0a08a6dbdd146e8e2dcd50c78a1817` | yes | the first pass |
| `SRR018592` | `SRR018592_1.fastq.gz` | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | yes | the first pass |
| `SRR018592` | `SRR018592_2.fastq.gz` | `9f283c167a296d17132f8a38a5fa8b68` | `9f283c167a296d17132f8a38a5fa8b68` | yes | the first pass |
| `SRR018593` | `SRR018593_1.fastq.gz` | `1ceb3c7ae240f990dc454459841caee2` | `1ceb3c7ae240f990dc454459841caee2` | yes | the first pass |
| `SRR018593` | `SRR018593_2.fastq.gz` | `3db0c51497eb94ca4bcedb34ef6c490f` | `3db0c51497eb94ca4bcedb34ef6c490f` | yes | the first pass |
| `SRR018591` | `SRR018591_1.fastq.gz` | `a1763d1a0d400eddc3699fdedfd82a66` | `a1763d1a0d400eddc3699fdedfd82a66` | yes | the correction |
| `SRR018591` | `SRR018591_2.fastq.gz` | `6f5a2cd9b08d8a22b824d2e3b84b1097` | `6f5a2cd9b08d8a22b824d2e3b84b1097` | yes | the correction |
| `SRR933575` | `SRR933575_1.fastq.gz` | `5a07f3f7025e0f63f69b31b3b46ac579` | `5a07f3f7025e0f63f69b31b3b46ac579` | yes | the correction |
| `SRR933575` | `SRR933575_2.fastq.gz` | `216468588668cb3a44e20c4f27f487c4` | `216468588668cb3a44e20c4f27f487c4` | yes | the correction |
| `SRR933577` | `SRR933577_1.fastq.gz` | `46304e58bdc81aebe25be655e3501c3f` | `46304e58bdc81aebe25be655e3501c3f` | yes | the first pass |
| `SRR933577` | `SRR933577_2.fastq.gz` | `d4c39547d85e224d2e82548793fc9e51` | `d4c39547d85e224d2e82548793fc9e51` | yes | the first pass |
| `SRR835333` | `SRR835333_1.fastq.gz` | `13e979fc384da14b01b72a0d549c9936` | `13e979fc384da14b01b72a0d549c9936` | yes | the first pass |
| `SRR835333` | `SRR835333_2.fastq.gz` | `d5e8ea931dd053ccdad5dfbbd2043d60` | `d5e8ea931dd053ccdad5dfbbd2043d60` | yes | the first pass |
| `SRR933588` | `SRR933588_1.fastq.gz` | `f840ed32a9ab36a4604caa29d4f941a6` | `f840ed32a9ab36a4604caa29d4f941a6` | yes | the first pass |
| `SRR933588` | `SRR933588_2.fastq.gz` | `5f36d3915ed1d19869092900bcf810d1` | `5f36d3915ed1d19869092900bcf810d1` | yes | the first pass |
| `SRR933600` | `SRR933600_1.fastq.gz` | `6e916c34c6f5044383ffc6f7eecd4450` | `6e916c34c6f5044383ffc6f7eecd4450` | yes | the correction |
| `SRR933600` | `SRR933600_2.fastq.gz` | `074853e3820efe9c1062ba96d7be4862` | `074853e3820efe9c1062ba96d7be4862` | yes | the correction |


## 10. The five states of the run

The five states are: after the first pass (`first-pass/`), after the correction (`after-correction/`), after the first file was fetched again (`after-first-refetch/`), after the second file was fetched again (`after-second-refetch/`), and now, after that file was put together from its two copies (the folder itself). The status of each run in each (`status/RUN.json`): **[ran]**

| Line | Run | Planned | first pass | after the correction | after the first file fetched again | after the second file fetched again | now |
|---|---|---|---|---|---|---|---|
| 303 | `SRR835228` | yes | `file_missing` | `checksum_differs` | `checksum_differs` | `checksum_differs` | `verified` |
| 306 | `SRR835242` | yes | `file_missing` | `checksum_differs` | `verified` | `verified` | `verified` |
| 335 | `SRR018521` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 335 | `SRR018522` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 380 | `SRR018592` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 380 | `SRR018593` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 380 | `SRR018591` | if_the_preflight_passes | `file_missing` | `verified` | `verified` | `verified` | `verified` |
| 399 | `SRR933575` | yes | `file_missing` | `verified` | `verified` | `verified` | `verified` |
| 427 | `SRR933577` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 437 | `SRR835333` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 714 | `SRR933588` | yes | `verified` | `verified` | `verified` | `verified` | `verified` |
| 859 | `SRR933600` | yes | `file_missing` | `verified` | `verified` | `verified` | `verified` |

`used` and `state` of each run in each (`preflight.runs.tsv`): **[ran]**

| Line | Run | first pass | after the correction | after the first file fetched again | after the second file fetched again | now |
|---|---|---|---|---|---|---|
| 303 | `SRR835228` | `no`, `technical_failure` | `no`, `technical_failure` | `no`, `technical_failure` | `no`, `technical_failure` | `yes`, `ok` |
| 306 | `SRR835242` | `no`, `technical_failure` | `no`, `technical_failure` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 335 | `SRR018521` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 335 | `SRR018522` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 380 | `SRR018592` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 380 | `SRR018593` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 380 | `SRR018591` | `no`, `did_not_pass` | `yes`, `passed` | `yes`, `passed` | `yes`, `passed` | `yes`, `passed` |
| 399 | `SRR933575` | `no`, `technical_failure` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 427 | `SRR933577` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 437 | `SRR835333` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 714 | `SRR933588` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |
| 859 | `SRR933600` | `no`, `technical_failure` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` | `yes`, `ok` |

The 7 runs that neither the correction nor a fetch from the first byte touched: the line of `preflight.runs.tsv` is the same in all five states for 7, and the status and the measurement are the same files as after the first pass, byte for byte, for 7. **[ran]**

The 3 runs of the correction that were not fetched again after it: the line, the status, and the measurement are the same as after the correction for 3. **[ran]**

`SRR835242`, whose file was fetched again first: the line, the status, and the measurement are the same now as after that fetch. **[ran]**

The runs that are used for each line, in the five states (`preflight.lines.tsv`): **[ran]**

| Line | first pass | after the correction | after the first file fetched again | after the second file fetched again | now |
|---|---|---|---|---|---|
| 303 | . | . | . | . | SRR835228 |
| 306 | . | . | SRR835242 | SRR835242 | SRR835242 |
| 335 | SRR018521, SRR018522 | SRR018521, SRR018522 | SRR018521, SRR018522 | SRR018521, SRR018522 | SRR018521, SRR018522 |
| 380 | SRR018592, SRR018593 | SRR018592, SRR018593, SRR018591 | SRR018592, SRR018593, SRR018591 | SRR018592, SRR018593, SRR018591 | SRR018592, SRR018593, SRR018591 |
| 399 | . | SRR933575 | SRR933575 | SRR933575 | SRR933575 |
| 427 | SRR933577 | SRR933577 | SRR933577 | SRR933577 | SRR933577 |
| 437 | SRR835333 | SRR835333 | SRR835333 | SRR835333 | SRR835333 |
| 714 | SRR933588 | SRR933588 | SRR933588 | SRR933588 | SRR933588 |
| 859 | . | SRR933600 | SRR933600 | SRR933600 | SRR933600 |

The depth at 168 Mb and the state of each line: **[ran]**

| Line | Depth: first pass | Depth: after the correction | Depth: after the first file fetched again | Depth: after the second file fetched again | Depth: now | State: first pass | State: after the correction | State: after the first file fetched again | State: after the second file fetched again | State: now |
|---|---:|---:|---:|---:|---:|---|---|---|---|---|
| 303 | 0.0x | 0.0x | 0.0x | 0.0x | 175.5x | `a_planned_run_failed` | `a_planned_run_failed` | `a_planned_run_failed` | `a_planned_run_failed` | `ok` |
| 306 | 0.0x | 0.0x | 70.3x | 70.3x | 70.3x | `a_planned_run_failed` | `a_planned_run_failed` | `ok` | `ok` | `ok` |
| 335 | 16.2x | 16.2x | 16.2x | 16.2x | 16.2x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 380 | 18.3x | 27.1x | 27.1x | 27.1x | 27.1x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 399 | 0.0x | 17.5x | 17.5x | 17.5x | 17.5x | `a_planned_run_failed` | `ok` | `ok` | `ok` | `ok` |
| 427 | 17.2x | 17.2x | 17.2x | 17.2x | 17.2x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 437 | 49.1x | 49.1x | 49.1x | 49.1x | 49.1x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 714 | 18.8x | 18.8x | 18.8x | 18.8x | 18.8x | `ok` | `ok` | `ok` | `ok` | `ok` |
| 859 | 0.0x | 16.5x | 16.5x | 16.5x | 16.5x | `a_planned_run_failed` | `ok` | `ok` | `ok` | `ok` |


## 11. Step C: the mates

`logs/measure.txt`, the standard error of the twelve `measure` commands, put together in the order of `runs.tsv`: empty. No command printed anything. **[ran]**

The measurement of every run (`mates/RUN.json`): **[ran]**

| Run | Measurement | Records, file 1 | Records, file 2 | Names agree in order | Records whose names differ | `in_step` | Lengths of the mates, file 1 | Lengths of the mates, file 2 | Pairs with mates of equal length | MD5 of the bytes measured is the MD5 of the status, both files |
|---|---|---:|---:|---|---:|---|---|---|---:|---|
| `SRR835228` | measured | 161,621,929 | 161,621,929 | yes | 0 | yes | 39,768,292 of 45 bases, 2,083,911 of 64 bases, 86,041,985 of 100 bases, 33,727,741 of 125 bases | 39,768,292 of 45 bases, 2,083,911 of 64 bases, 86,041,985 of 100 bases, 33,727,741 of 125 bases | 161,621,929 | yes |
| `SRR835242` | measured | 63,246,817 | 63,246,817 | yes | 0 | yes | 14,684,056 of 45 bases, 4,255,162 of 64 bases, 11,252,245 of 75 bases, 33,055,354 of 125 bases | 14,684,056 of 45 bases, 4,255,162 of 64 bases, 11,252,245 of 75 bases, 33,055,354 of 125 bases | 63,246,817 | yes |
| `SRR018521` | measured | 21,450,832 | 21,450,832 | yes | 0 | yes | 21,450,832 of 45 bases | 21,450,832 of 45 bases | 21,450,832 | yes |
| `SRR018522` | measured | 8,808,367 | 8,808,367 | yes | 0 | yes | 8,808,367 of 45 bases | 8,808,367 of 45 bases | 8,808,367 | yes |
| `SRR018592` | measured | 10,190,478 | 10,190,478 | yes | 0 | yes | 10,190,478 of 75 bases | 10,190,478 of 75 bases | 10,190,478 | yes |
| `SRR018593` | measured | 10,302,670 | 10,302,670 | yes | 0 | yes | 10,302,670 of 75 bases | 10,302,670 of 75 bases | 10,302,670 | yes |
| `SRR018591` | measured | 10,046,350 | 10,046,350 | yes | 0 | yes | 10,046,350 of 75 bases | 10,046,350 of 73 bases | 0 | yes |
| `SRR933575` | measured | 27,838,535 | 27,838,535 | yes | 0 | yes | 20,505,966 of 45 bases, 7,332,569 of 75 bases | 20,505,966 of 45 bases, 7,332,569 of 75 bases | 27,838,535 | yes |
| `SRR933577` | measured | 32,053,468 | 32,053,468 | yes | 0 | yes | 32,053,468 of 45 bases | 32,053,468 of 45 bases | 32,053,468 | yes |
| `SRR835333` | measured | 46,855,270 | 46,855,270 | yes | 0 | yes | 21,604,032 of 45 bases, 25,251,238 of 125 bases | 21,604,032 of 45 bases, 25,251,238 of 125 bases | 46,855,270 | yes |
| `SRR933588` | measured | 21,045,461 | 21,045,461 | yes | 0 | yes | 21,045,461 of 75 bases | 21,045,461 of 75 bases | 21,045,461 | yes |
| `SRR933600` | measured | 18,459,744 | 18,459,744 | yes | 0 | yes | 18,459,744 of 75 bases | 18,459,744 of 75 bases | 18,459,744 | yes |

No run has a name that differs between its two files, so there are no first names that differ to give. **[ran]**


The bases of each file of mates: **[ran]**

| Run | Bases, file 1 | Bases, file 2 | Bases, both |
|---|---:|---:|---:|
| `SRR835228` | 14,743,109,569 | 14,743,109,569 | 29,486,219,138 |
| `SRR835242` | 5,908,950,513 | 5,908,950,513 | 11,817,901,026 |
| `SRR018521` | 965,287,440 | 965,287,440 | 1,930,574,880 |
| `SRR018522` | 396,376,515 | 396,376,515 | 792,753,030 |
| `SRR018592` | 764,285,850 | 764,285,850 | 1,528,571,700 |
| `SRR018593` | 772,700,250 | 772,700,250 | 1,545,400,500 |
| `SRR018591` | 753,476,250 | 733,383,550 | 1,486,859,800 |
| `SRR933575` | 1,472,711,145 | 1,472,711,145 | 2,945,422,290 |
| `SRR933577` | 1,442,406,060 | 1,442,406,060 | 2,884,812,120 |
| `SRR835333` | 4,128,586,190 | 4,128,586,190 | 8,257,172,380 |
| `SRR933588` | 1,578,409,575 | 1,578,409,575 | 3,156,819,150 |
| `SRR933600` | 1,384,480,800 | 1,384,480,800 | 2,768,961,600 |


## 12. Step D: the summary

`preflight.runs.tsv`, whole: **[ran]**

| `line` | `run_accession` | `planned` | `archive_status` | `records_1` | `records_2` | `in_step` | `lengths_1` | `lengths_2` | `bases` | `reads_without_a_mate` | `records_as_in_the_list` | `bases_as_in_the_list` | `archive_now_as_in_the_list` | `usable` | `used` | `state` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 303 | SRR835228 | yes | verified | 161621929 | 161621929 | yes | 45:39768292;64:2083911;100:86041985;125:33727741 | 45:39768292;64:2083911;100:86041985;125:33727741 | 29486219138 | 0 | yes | yes | yes | yes | yes | ok |
| 306 | SRR835242 | yes | verified | 63246817 | 63246817 | yes | 45:14684056;64:4255162;75:11252245;125:33055354 | 45:14684056;64:4255162;75:11252245;125:33055354 | 11817901026 | 0 | yes | yes | yes | yes | yes | ok |
| 335 | SRR018521 | yes | verified | 21450832 | 21450832 | yes | 45:21450832 | 45:21450832 | 1930574880 | 0 | yes | yes | yes | yes | yes | ok |
| 335 | SRR018522 | yes | verified | 8808367 | 8808367 | yes | 45:8808367 | 45:8808367 | 792753030 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018592 | yes | verified | 10190478 | 10190478 | yes | 75:10190478 | 75:10190478 | 1528571700 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018593 | yes | verified | 10302670 | 10302670 | yes | 75:10302670 | 75:10302670 | 1545400500 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018591 | if_the_preflight_passes | verified | 10046350 | 10046350 | yes | 75:10046350 | 73:10046350 | 1486859800 | 0 | yes | yes | yes | yes | yes | passed |
| 399 | SRR933575 | yes | verified | 27838535 | 27838535 | yes | 45:20505966;75:7332569 | 45:20505966;75:7332569 | 2945422290 | 0 | yes | yes | yes | yes | yes | ok |
| 427 | SRR933577 | yes | verified | 32053468 | 32053468 | yes | 45:32053468 | 45:32053468 | 2884812120 | 0 | yes | yes | yes | yes | yes | ok |
| 437 | SRR835333 | yes | verified | 46855270 | 46855270 | yes | 45:21604032;125:25251238 | 45:21604032;125:25251238 | 8257172380 | 0 | yes | yes | yes | yes | yes | ok |
| 714 | SRR933588 | yes | verified | 21045461 | 21045461 | yes | 75:21045461 | 75:21045461 | 3156819150 | 0 | yes | yes | yes | yes | yes | ok |
| 859 | SRR933600 | yes | verified | 18459744 | 18459744 | yes | 75:18459744 | 75:18459744 | 2768961600 | 0 | yes | yes | yes | yes | yes | ok |

`preflight.lines.tsv`, whole: **[ran]**

| `line` | `runs_used` | `runs_not_used` | `pairs` | `bases` | `depth_at_168_mb` | `mate_lengths` | `state` |
|---|---|---|---|---|---|---|---|
| 303 | SRR835228 | . | 161621929 | 29486219138 | 175.5 | 45;64;100;125 | ok |
| 306 | SRR835242 | . | 63246817 | 11817901026 | 70.3 | 45;64;75;125 | ok |
| 335 | SRR018521;SRR018522 | . | 30259199 | 2723327910 | 16.2 | 45 | ok |
| 380 | SRR018592;SRR018593;SRR018591 | . | 30539498 | 4560832000 | 27.1 | 73;75 | ok |
| 399 | SRR933575 | . | 27838535 | 2945422290 | 17.5 | 45;75 | ok |
| 427 | SRR933577 | . | 32053468 | 2884812120 | 17.2 | 45 | ok |
| 437 | SRR835333 | . | 46855270 | 8257172380 | 49.1 | 45;125 | ok |
| 714 | SRR933588 | . | 21045461 | 3156819150 | 18.8 | 75 | ok |
| 859 | SRR933600 | . | 18459744 | 2768961600 | 16.5 | 75 | ok |

What `summarize` printed on standard error (`logs/summarize.txt`): nothing. **[ran]**

For each run: **[ran]**

- **`SRR835228`, line 303.** Status `verified`. The mates are in step. File 1: 39,768,292 of 45 bases, 2,083,911 of 64 bases, 86,041,985 of 100 bases, 33,727,741 of 125 bases. File 2: 39,768,292 of 45 bases, 2,083,911 of 64 bases, 86,041,985 of 100 bases, 33,727,741 of 125 bases. Records: the two files hold the 161,621,929 of the list (161,621,929 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 29,486,219,138 of the list (29,486,219,138 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR835242`, line 306.** Status `verified`. The mates are in step. File 1: 14,684,056 of 45 bases, 4,255,162 of 64 bases, 11,252,245 of 75 bases, 33,055,354 of 125 bases. File 2: 14,684,056 of 45 bases, 4,255,162 of 64 bases, 11,252,245 of 75 bases, 33,055,354 of 125 bases. Records: the two files hold the 63,246,817 of the list (63,246,817 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 11,817,901,026 of the list (11,817,901,026 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018521`, line 335.** Status `verified`. The mates are in step. File 1: 21,450,832 of 45 bases. File 2: 21,450,832 of 45 bases. Records: the two files hold the 21,450,832 of the list (21,450,832 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,930,574,880 of the list (1,930,574,880 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018522`, line 335.** Status `verified`. The mates are in step. File 1: 8,808,367 of 45 bases. File 2: 8,808,367 of 45 bases. Records: the two files hold the 8,808,367 of the list (8,808,367 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 792,753,030 of the list (792,753,030 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018592`, line 380.** Status `verified`. The mates are in step. File 1: 10,190,478 of 75 bases. File 2: 10,190,478 of 75 bases. Records: the two files hold the 10,190,478 of the list (10,190,478 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,528,571,700 of the list (1,528,571,700 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018593`, line 380.** Status `verified`. The mates are in step. File 1: 10,302,670 of 75 bases. File 2: 10,302,670 of 75 bases. Records: the two files hold the 10,302,670 of the list (10,302,670 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,545,400,500 of the list (1,545,400,500 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018591`, line 380.** Status `verified`. The mates are in step. File 1: 10,046,350 of 75 bases. File 2: 10,046,350 of 73 bases. Records: the two files hold the 10,046,350 of the list (10,046,350 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,486,859,800 of the list (1,486,859,800 in the two files). The archive of today gives the counts of the list. Planned `if_the_preflight_passes`, usable `yes`, used `yes`, state `passed`. **[ran]**
- **`SRR933575`, line 399.** Status `verified`. The mates are in step. File 1: 20,505,966 of 45 bases, 7,332,569 of 75 bases. File 2: 20,505,966 of 45 bases, 7,332,569 of 75 bases. Records: the two files hold the 27,838,535 of the list (27,838,535 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 2,945,422,290 of the list (2,945,422,290 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR933577`, line 427.** Status `verified`. The mates are in step. File 1: 32,053,468 of 45 bases. File 2: 32,053,468 of 45 bases. Records: the two files hold the 32,053,468 of the list (32,053,468 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 2,884,812,120 of the list (2,884,812,120 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR835333`, line 437.** Status `verified`. The mates are in step. File 1: 21,604,032 of 45 bases, 25,251,238 of 125 bases. File 2: 21,604,032 of 45 bases, 25,251,238 of 125 bases. Records: the two files hold the 46,855,270 of the list (46,855,270 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 8,257,172,380 of the list (8,257,172,380 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR933588`, line 714.** Status `verified`. The mates are in step. File 1: 21,045,461 of 75 bases. File 2: 21,045,461 of 75 bases. Records: the two files hold the 21,045,461 of the list (21,045,461 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 3,156,819,150 of the list (3,156,819,150 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR933600`, line 859.** Status `verified`. The mates are in step. File 1: 18,459,744 of 75 bases. File 2: 18,459,744 of 75 bases. Records: the two files hold the 18,459,744 of the list (18,459,744 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 2,768,961,600 of the list (2,768,961,600 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**


## 13. Step E: run SRR018591

The criterion is that of the specification and no other. I looked at no read to decide it. **[read]**

| Criterion of the scoring rule | What was measured | Holds |
|---|---|---|
| The archive's checksums hold | status `verified` | yes |
| Two files with the same number of records | 10,046,350 and 10,046,350 | yes |
| The names agree in order | 0 records whose names differ | yes |
| Every mate of the first file has 75 bases | 10,046,350 of 75 bases | yes |
| Every mate of the second file has 73 bases | 10,046,350 of 73 bases | yes |

`preflight.runs.tsv` has `used` `yes` and `state` `passed` for `SRR018591`. `expected_mate_lengths` of `runs.tsv` is `75;73`. **[ran]**

The run has 10,046,350 pairs and 1,486,859,800 bases in its two files: 753,476,250 and 733,383,550. The list gives 10,046,350 reads and 1,486,859,800 bases. **[ran]**


**The answer is yes.** The status of `SRR018591` is `verified`, and the four criteria of the mates hold, so `summarize` gives `used` `yes` and `state` `passed`. **[ran]**

**After the first pass the answer was no,** by the first criterion alone: both fetches of both files were refused, and no byte of the run was fetched (section 6). The specification says that the answer is then no. The answer of now rests on the correction, which fetched the two files and which the specification does not provide for (section 4, point 1). Both files have the archive's MD5 (section 7). **[ran]**


## 14. Step F: the depth of each line

The depth is the bases of the mates of the used runs over 168 Mb. It is of pairs only, and it is no measured depth of coverage. **[read]** (the specification)

| Line | Runs used | Runs not used | Pairs | Bases | Depth at 168 Mb | Lengths of the mates | State | The table of `README.md`: runs, bases, depth | The bases are those of a row of that table |
|---|---|---|---:|---:|---:|---|---|---|---|
| 303 | SRR835228 | . | 161,621,929 | 29,486,219,138 | 175.5x | 45, 64, 100, 125 | `ok` | SRR835228: 29,486,219,138, 175.5x (the same bases) | yes |
| 306 | SRR835242 | . | 63,246,817 | 11,817,901,026 | 70.3x | 45, 64, 75, 125 | `ok` | SRR835242: 11,817,901,026, 70.3x (the same bases) | yes |
| 335 | SRR018521, SRR018522 | . | 30,259,199 | 2,723,327,910 | 16.2x | 45 | `ok` | SRR018521, SRR018522: 2,723,327,910, 16.2x (the same bases) | yes |
| 380 | SRR018592, SRR018593, SRR018591 | . | 30,539,498 | 4,560,832,000 | 27.1x | 73, 75 | `ok` | SRR018592, SRR018593: 3,073,972,200, 18.3x; with SRR018591: 4,560,832,000, 27.1x (the same bases) | yes |
| 399 | SRR933575 | . | 27,838,535 | 2,945,422,290 | 17.5x | 45, 75 | `ok` | SRR933575: 2,945,422,290, 17.5x (the same bases) | yes |
| 427 | SRR933577 | . | 32,053,468 | 2,884,812,120 | 17.2x | 45 | `ok` | SRR933577: 2,884,812,120, 17.2x (the same bases) | yes |
| 437 | SRR835333 | . | 46,855,270 | 8,257,172,380 | 49.1x | 45, 125 | `ok` | SRR835333: 8,257,172,380, 49.1x (the same bases) | yes |
| 714 | SRR933588 | . | 21,045,461 | 3,156,819,150 | 18.8x | 75 | `ok` | SRR933588: 3,156,819,150, 18.8x (the same bases) | yes |
| 859 | SRR933600 | . | 18,459,744 | 2,768,961,600 | 16.5x | 75 | `ok` | SRR933600: 2,768,961,600, 16.5x (the same bases) | yes |

Reads without a mate, which are in no depth: no run has a third file with a record. **[ran]**


## 15. Step G: resources

Wall time and peak memory of the `measure` command of each run (`logs/measure.RUN.time`, from `/usr/bin/time -v`): **[ran]**

| Run | Pairs | Wall time, seconds | Minutes | User and system time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Million pairs a second |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SRR835228` | 161,621,929 | 1,053.9 | 17.6 | 1,033.3 | 22,272 | 0.021 | 0 | 0.15 |
| `SRR835242` | 63,246,817 | 424.3 | 7.1 | 414.1 | 23,040 | 0.022 | 0 | 0.15 |
| `SRR018521` | 21,450,832 | 128.9 | 2.1 | 126.4 | 21,504 | 0.021 | 0 | 0.17 |
| `SRR018522` | 8,808,367 | 49.7 | 0.8 | 48.8 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR018592` | 10,190,478 | 68.4 | 1.1 | 66.7 | 21,888 | 0.021 | 0 | 0.15 |
| `SRR018593` | 10,302,670 | 69.6 | 1.2 | 68.1 | 21,888 | 0.021 | 0 | 0.15 |
| `SRR018591` | 10,046,350 | 67.1 | 1.1 | 65.3 | 22,272 | 0.021 | 0 | 0.15 |
| `SRR933575` | 27,838,535 | 158.9 | 2.6 | 156.0 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR933577` | 32,053,468 | 181.7 | 3.0 | 178.7 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR835333` | 46,855,270 | 305.5 | 5.1 | 299.7 | 22,656 | 0.022 | 0 | 0.15 |
| `SRR933588` | 21,045,461 | 129.8 | 2.2 | 127.3 | 21,888 | 0.021 | 0 | 0.16 |
| `SRR933600` | 18,459,744 | 111.8 | 1.9 | 109.7 | 23,040 | 0.022 | 0 | 0.17 |

Bytes on scratch after the last summary job (`du -sb fastq .`, `run-logs/bytes_on_scratch.txt`): `fastq/` 48,403,446,977 (48.40 GB), and the rest of the run directory `work/` 35,666,158,184 (35.67 GB): `du` counts a folder once, so its line for `.` is without `fastq/`. Together 84,069,605,161 bytes (84.07 GB). The 24 whole FASTQ files together are 48,403,442,881 bytes. No file named `.part` is left in `fastq/`. **[ran]**

Outside `fastq/`, the run directory holds bytes of FASTQ files in two folders (`run-logs/set_aside.tsv`): `set-aside/` with 3 files of 23,414,386,204 bytes (23.41 GB), which are the copies with another MD5, and `fetch-ranges/` with 12 files of 12,251,113,793 bytes (12.25 GB), which are the byte ranges of the file that was fetched again in ranges, and the parts of the ranges that were fetched in parts. **[ran]**


The `MaxRSS` that Slurm gives for the tasks of `rd008_measure` (section 3) is far higher than the maximum resident set size that `/usr/bin/time` gives here for the same commands. Slurm counts the file cache of the job, which is my reading and not something I measured. **[inferred]**

The times of the fetches, from section 3: the twelve tasks of the first pass ran from 00:20 to 02:35 on 11 December, and the checksum job with its second fetches from 02:43 to 05:40. The correction ran from 07:37 to 13:18. `SRR835242_1.fastq.gz` was fetched again on one connection from 10:41 to 13:20, which is 3.8 GB in 9,489 seconds, or 0.40 MB a second. `SRR835228_2.fastq.gz` was fetched again in ranges from 13:47 to 15:25, which is 9.8 GB in 98 minutes, or 1.67 MB a second, with at most six connections at a time. The job that put the file together from its two copies ran from 17:36 to 17:37. **[ran]**

## 16. What was and was not done with the reads

**Nothing was aligned.** No `bwa`, no `minimap2`, and no other aligner was run, on these reads or on anything else, and none was on the `PATH` of a job. No `retrodetector` command was run, and the package was not installed in the environment of this run. No read was searched for a sequence of a gene, a junction, or a primer, or for any other sequence: no `grep`, `zgrep`, or `zcat` was run on a FASTQ file, by a job or by me, and no file was decompressed but by the `measure` command of the specification. The compressed bytes of the seven stretches, with 300 bytes before and after, were searched in each copy for the first words of the server's message, `<Error><Code>ConnectionClosedException</Code>`, which is no sequence. **[ran]**

What was done with the files of the reads, all of it: **[ran]**

- **[ran]** `curl` fetched them, whole, from a part onward, or in byte ranges. `mv` gave a whole file its name, and `cat` put pieces of a range and the ranges of a file together in their order.
- **[ran]** `mv -n` moved the three copies with another MD5 out of `fastq/` into `set-aside/`.
- **[ran]** `cp` copied one of them, and a few lines of Python wrote 603 bytes of another copy into the copy, at three places (section 9).
- **[ran]** `fastq_mates.py archive` took the MD5 of the bytes of each file of a run, up to the first file that is missing.
- **[ran]** `fastq_mates.py measure` read the two files of each verified run record by record and kept the number of records, whether the names agree in order, and how many mates have each length. It keeps a name only where two names differ, and none differ, so no name of a read is in a file of this run.
- **[ran]** `cmp` compared each file of `set-aside/` with the new file of the same name, byte by byte, as compressed files, and printed the first byte that differs. The "line" that it prints is a count of newline bytes in the compressed bytes and no line of a read. Nothing was decompressed for it.
- **[ran]** `compare_bytes.py` did the same without stopping, and gave every stretch in which two copies differ. `stretch_bytes.py` counted, for each of the seven stretches and each copy, how many bytes are zero and how many values of a byte there are, and printed no byte.
- **[ran]** `tail`, `head`, and `md5sum` took the MD5 of the bytes of each range in two copies.
- **[ran]** **Seven stretches of about 200 bytes were printed, and they are no reads.** In each of the seven stretches one copy has 47 or 48 values of a byte, and the other copy 128 or more, as compressed bytes have (`run-logs/compare-bytes/FILE.stretch_bytes.tsv`). For the seven with few values I counted the letters, digits, spaces, and other bytes, and printed the counts. Then I printed four of them from the login node, and each was the message of section 9. Later `stretch_message.py` wrote the message of all seven into `run-logs/compare-bytes/FILE.message.tsv`, from its first character to its last, and section 9 shows one. The files are compressed, so no read is readable in these bytes, and what was printed is text of the server. No byte of a copy without the message was printed, and no byte outside a message.
- **[ran]** `md5sum`, `sha256sum`, `stat`, `ls`, and `du` were run on the files, for the lists of what stays on the cluster and the sizes.
- **[ran]** From the login node, the first bytes of six files were asked for and sent to `/dev/null`, to measure the rate (section 4, point 13).

I opened no FASTQ file to look at it, and I did not open the supplemental tables of the paper. The runs are the twelve of `runs.tsv`. **[ran]**

This report says what the files are. It says nothing about what is in the reads. **[read]** (the specification)

## 17. Anything surprising

1. **[ran]** **The archive's server wrote its own error message into files that it sent** (section 9). Seven messages of 199 or 201 bytes are in three copies: two in the first copy of `SRR835242_1.fastq.gz` (3.8 GB), two in the first copy of `SRR835228_2.fastq.gz` (9.8 GB), and three in its second copy. Each of these copies has the size of the archive's table.
2. **[ran]** **curl reported nothing.** The table of section 9 gives the transfer that brought each message. Among them are transfers that curl ended with exit 0, and no message is at the first or the last byte of a transfer, so it is no matter of pieces that were put together wrongly. Messages came in transfers by HTTPS and by FTP.
3. **[inferred]** **Large files are the ones at risk.** The 22 files that had the archive's MD5 when they were first whole hold no message, since their MD5 is right. The three copies with messages are of the fourth largest and the largest file of the twelve runs. A file of 9.8 GB came with two messages once and with three once, so fetching it whole a third time had no good chance to give a clean copy. I did not count the bytes of all transfers, and seven messages are few for a rate.
4. **[inferred]** **Anything fetched from this archive needs its MD5 checked,** and a right size proves nothing. That holds for any other download from this archive too. I did not check how the downloads of earlier runs were verified.
5. **[ran]** **The archive took six connections of eight.** In the fetch in ranges, two of the eight ranges were refused a hundred times each (curl exit 7 by HTTPS, exit 56 by FTP), while five of the other six were whole after one transfer and the sixth after one refusal. When four ranges were complete, the second job asked for four parts: three were taken at once, and the fourth after 15 refusals (section 8).
6. **[ran]** **In the first pass, five of the twelve runs could not be fetched, each for a connection** that the server closed (curl exit 18) or refused (exit 7). Port 443 of `ftp.sra.ebi.ac.uk` answered at some times and not at others, within the same minute (section 6).
7. **[ran]** **The copies of a file agree everywhere else.** `SRR835228_2.fastq.gz` was fetched twice by different transfers, at different times, and its two copies of 9,800,891,033 bytes differ in 1,001 bytes, all of them in the five stretches.
8. **[ran]** **What the reads are like is in sections 1, 11, and 12,** and I add nothing to it here: this report says what the files are.

What I propose, and did not do: **[proposed]**

- **[proposed]** **A fetch for this archive should take the MD5 of each file as soon as the file is whole,** without waiting for the other file of the run. A later specification could say what is done with a file that has another MD5: fetched again in ranges, each range kept, and two copies compared, so that a file can be put together from ranges that agree. It could also allow a fetch that goes on from a part, so that none of this is a deviation.
- **[proposed]** **A review of the step that put `SRR835228_2.fastq.gz` together** (section 9). The file has the archive's MD5, which is the criterion of the specification. Whether a file that was put together from two copies may count is a decision for Rhyker and the review agent, and Rhyker has decided it for this run.
- **[proposed]** **The copies of `set-aside/` and the ranges of `fetch-ranges/` can be deleted** once this report is reviewed: they are in no result. I did not delete them. That is a decision for Rhyker.
- **[proposed]** **The freeze record of the Tan et al. reads can name the checksums of `left-on-cluster.tsv`,** which has the MD5 and the SHA-256 of each of the 24 files as they are on scratch.

## 18. Files

In `docs/dev/run-reports/008/`: **[ran]**

| Path | What it is |
|---|---|
| `008-report.md` | This report |
| `archive/RUN.tsv` | Step A: the archive's table of each run, as fetched |
| `status/RUN.json` | Step B: the status of each of the twelve runs, as the `archive` command wrote it last |
| `mates/RUN.json` | Step C: the measurement of each of the twelve runs, as the `measure` command wrote it |
| `preflight.runs.tsv`, `preflight.lines.tsv` | Step D: the two tables of the last `summarize` |
| `run-logs/` | The `logs/` of the run directory, whole. The repository ignores folders named `logs`, so it has this name here (section 4) |
| `run-logs/correction/`, `run-logs/refetch/`, `run-logs/refetch-ranges/` | Every attempt of the correction and of the two files that were fetched again |
| `run-logs/compare-bytes/`, `run-logs/repair/` | Where the copies differ, the messages of the server, and the file that was put together from its two copies |
| `left-on-cluster.tsv` | Path, size, MD5, and SHA-256 of each FASTQ file of `fastq/`, which stay on the cluster |
| `left-on-cluster.set-aside.tsv` | The same for the files of `set-aside/` and `fetch-ranges/`, which stay on the cluster too and are in no result |
| `first-pass/` | The first pass: the partial report, and its statuses, measurements, tables, and logs |
| `after-correction/`, `after-first-refetch/`, `after-second-refetch/` | The statuses, measurements, tables, and summary logs as they were after the correction and after each of the two files was fetched again. The last also has the logs of the `archive` command and of `cmp` for the copy of the ranges |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of every job and task |
| `provenance/environment/` | Versions and the package list of the environment |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report, the tables that were put into it, and the scripts as they were for the partial report or as first submitted |

No FASTQ file is in the folder. The files that stay on the cluster under `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/`, 24 files, 48,403,442,881 bytes (48.40 GB) (`left-on-cluster.tsv`; the MD5 is the one that `md5sum` gave in the last summary job, and the SHA-256 is from the same job): **[ran]**

| Path | Bytes | MD5 | SHA-256 |
|---|---:|---|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018521_1.fastq.gz` | 1,065,638,287 | `78c72df6d050623be2901dbb89bf9a45` | `d7a193c38d10d24c374f4ff261f4ec41362d738c370da346532ed9ba5a944113` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018521_2.fastq.gz` | 1,066,524,213 | `0e675e47e332e7d41b6a6150456c0947` | `b71ea662fb4c9ca692e2d61c7c8f5865dd9b8bd7c28151b9ad4f0c6beabfc423` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018522_1.fastq.gz` | 303,142,167 | `50c3c18f0a048dea37dab6e9343c0cad` | `7b6b18101fd0e510dfede88b88979939baf15486631e50839f8448a015369d9c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018522_2.fastq.gz` | 309,810,500 | `0c0a08a6dbdd146e8e2dcd50c78a1817` | `534314b28318ee42d74a05fd62eeb14ff41319947ab7aa6a9e89577640e95ecc` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018591_1.fastq.gz` | 761,459,931 | `a1763d1a0d400eddc3699fdedfd82a66` | `37ac1ad7e024fcb9a8400f50540d2c9071d74a942f9eb96d39297bf0388ba874` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018591_2.fastq.gz` | 731,405,498 | `6f5a2cd9b08d8a22b824d2e3b84b1097` | `6f808a6d766d768fc0b523e92f704bdf9c9910b6dfe87fbf8d724de5a3645085` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018592_1.fastq.gz` | 768,448,141 | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | `4b4ed6d60f1606397cf1b3ebe274def8b5623c8698f231fe7399a7089e407a38` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018592_2.fastq.gz` | 735,548,107 | `9f283c167a296d17132f8a38a5fa8b68` | `c7a1852ccef5592f9bd50a232047feb8b48b0a7547ca2cb5e2a967c957ff5a7d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018593_1.fastq.gz` | 774,644,868 | `1ceb3c7ae240f990dc454459841caee2` | `f229b00e641039fc3229d329724860632ad893b8a724a95a19235df0fbfc585c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018593_2.fastq.gz` | 746,564,621 | `3db0c51497eb94ca4bcedb34ef6c490f` | `daffe3b70ed212263f8666531aad55659d7c99b3a3e9f3b78755e0d7143078f5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835228_1.fastq.gz` | 9,375,360,029 | `19fa7aa524536a7a3d35ff7805bb9956` | `0556cfb4cfe7a37a247fa83dc637e38ff9917c9bae6873a369f02e66344cb765` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835228_2.fastq.gz` | 9,800,891,033 | `14b9557e750a8aaf75447137066538ec` | `11666c58d91acce87bd2ef8a75cbe42da1940ba5ad82dbaaca5bf14f26ff244a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835242_1.fastq.gz` | 3,812,604,138 | `b67a0fde81f30f1c68988cc10a75d421` | `0dfcd952e8b8121748c56d34ae8abe3f6d99d7dfa4847a0007fb0330a11ac044` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835242_2.fastq.gz` | 4,002,521,378 | `985fd94655fd13ee1d152fc073047bf3` | `a50887c16fea738a90cde744f1750f844b707cf22613790b326046c191a95d46` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835333_1.fastq.gz` | 2,752,050,824 | `13e979fc384da14b01b72a0d549c9936` | `18da305b6a8900ed7ab230292d2f45d273a88d79d8be5c4f35be397d2a5c7347` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835333_2.fastq.gz` | 2,636,921,699 | `d5e8ea931dd053ccdad5dfbbd2043d60` | `b74e905dcea57039bb026f5ee44a9e94cd907e2173b0a6e0e69bde6bacbb714e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933575_1.fastq.gz` | 1,160,255,929 | `5a07f3f7025e0f63f69b31b3b46ac579` | `3dc43968c2fc8be310e5ab9a7aa3de6bba7407a21cacdeeb0e56cd1cca53ce23` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933575_2.fastq.gz` | 1,106,081,830 | `216468588668cb3a44e20c4f27f487c4` | `7d9b3bf353b93880aef93e63fb745f599e0b6b4c51588d098177c6f1527cb69d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933577_1.fastq.gz` | 1,163,175,689 | `46304e58bdc81aebe25be655e3501c3f` | `747252ebc4e32376c7996b4ce149aae9b7fa2428c77479a13a1583fb21574723` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933577_2.fastq.gz` | 1,158,597,314 | `d4c39547d85e224d2e82548793fc9e51` | `b5ab9b9d0b512ba327872ec286f506237203f7ee56e62b4f079d7601cb33043f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933588_1.fastq.gz` | 1,132,960,246 | `f840ed32a9ab36a4604caa29d4f941a6` | `469d7ba2e4681843057ec40edc80e9eafe0c202034bfe8ff436d0d4c3a9e49cd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933588_2.fastq.gz` | 1,195,691,593 | `5f36d3915ed1d19869092900bcf810d1` | `83015fcbe9f6ebf2df3eab01f2698b602793782a7ff9aa479f25131b2016f67f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933600_1.fastq.gz` | 951,386,194 | `6e916c34c6f5044383ffc6f7eecd4450` | `665672f7412bd3d385c7691ddf32f2093243b8855677b35ab7e68d14140114ee` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933600_2.fastq.gz` | 891,758,652 | `074853e3820efe9c1062ba96d7be4862` | `81976e5fd00e7f7e7caac6cbe994c6f4a7210a4d42f7fc1923e915f291b56861` |


The files outside `fastq/` that hold bytes of a FASTQ file (`run-logs/set_aside.tsv`, from job `rd008_set_aside`): **[ran]**

| File under `work/` | Bytes | MD5 | SHA-256 |
|---|---:|---|---|
| `set-aside/SRR835228_2.fastq.gz.checksum_differs` | 9,800,891,033 | `6cb87c2601d1941dd8a50b7db00a0178` | `77075afd0d7cba5db64b9f6c8f662df165f73d6ba518c1abd12b6d73af72bb9f` |
| `set-aside/SRR835242_1.fastq.gz.checksum_differs` | 3,812,604,138 | `b3c0c7df7d0350acbcf9427187fd8715` | `ca42c0fb43c309ad486003fe3b23bd2e077e1074045e43d8545707e4ce2e519e` |
| `set-aside/SRR835228_2.fastq.gz.checksum_differs.second` | 9,800,891,033 | `a004b11e5e06afc46cc5aca787f53847` | `2e089118ca5a7545895b4c11401683b3777eb8e491533754814f667c9d19e3a9` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.0` | 1,225,111,380 | `f92da53c20ef0f98d6b643275e114459` | `1253d0b3cbfdc1744055286b9250bfef2de6b5756daa8073fce0bcdde12288d0` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.1` | 1,225,111,380 | `b8736e68c1354a2c4236b4de33f7307d` | `ed3bf74c5168720fd87834980fdcdb551a70a304db356fa381de65113ac532bb` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.1.part.0` | 612,555,690 | `0b3de1fb0a219841c8f46743f84c948d` | `9f605a928274ea8e32b63278c0e9de35ba09e5d3b46a3a4e3dad9c7387b53053` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.1.part.1` | 612,555,690 | `bb9ad2aae2b10208554169ed27d748a3` | `93e01ded8c3aa34795ed197ba14f48882ed0d8bec5d260cce9fb19a1cced9c83` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.2` | 1,225,111,380 | `55351441108fd45603a2a05da1865451` | `82f4a7673214c016747aea651cf4e92ce663ef7ee43d651958b1f68bd58267df` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.3` | 1,225,111,380 | `273052c082ad4777e17f8ab44b28888c` | `f67ad34a35e3515d4c8fd6270dda6415d4ac76ec5f094cf74afdfdb35688c005` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.3.part.0` | 612,555,690 | `75de3ff4826af1933551c7af7cade08c` | `00eaf88ba292c0d37ef16b449d6784d7a17aa89fa2e74b077cef1f5f6a29026e` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.3.part.1` | 612,555,690 | `10c3951141eb46fe0739d355e0524c0e` | `e616aafd91bd7029452cf5a84b75c54f85c7adc58cb045440d9fdf6379145882` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.4` | 1,225,111,380 | `d2b75260dcbfbf3f9432ab0a2d51317a` | `f8ece0ddbde6997677bcbb7b2f034f6a337d1c67239768ccc09a7a9bea89904a` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.5` | 1,225,111,380 | `ccadbc2ca73259af7461cb25af4c31f6` | `5df0ce836a3dbe27fbe7edd284a957a08b1c9e68e67a19aa7907aefde87a964a` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.6` | 1,225,111,380 | `59e3478beed28edbc7c87e1fd8214a17` | `67894996a545b7219a89a3443c057fc007180c14c2c8b9eb456f325fdf2556bf` |
| `fetch-ranges/SRR835228_2.fastq.gz.range.7` | 1,225,111,373 | `7d9be47223498d16907ec5c7e4596252` | `10fa514b5909c0aeafcb3e61d5c1ac1bd33eab45db63662269a881f022ce5b61` |

The ranges of `SRR835228_2.fastq.gz` together have 9,800,891,033 bytes. **[ran]**


Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, the first of these files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
