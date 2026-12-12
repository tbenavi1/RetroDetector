# Run report 008: a preflight of the reads of Tan et al. 2016

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/008-preflight-of-the-tan-2016-reads.md`

**This preflight is PARTIAL.** 4 of the twelve runs are planned and not usable: `SRR835228`, `SRR835242`, `SRR933575`, `SRR933600`. What was tried for each is in section 6. The preflight is not complete until the failure is corrected and the steps are run again for those runs. **[ran]**

`SRR018591`, which is marked `if_the_preflight_passes`, is not verified either (`file_missing`), so by the specification the answer of step E is no. Its files could not be fetched: nothing was measured of its mates (section 9). **[ran]**

7 of the twelve runs are `verified` and measured. In each of them the mates are in step, and the two files hold the reads and bases of `runs.tsv` exactly. No file had a checksum that differs: every run that is not verified has a file that could not be fetched. **[ran]**


**Nothing was aligned, and no step of RetroDetector was run on these reads.** The files were fetched, their checksums were taken, and the script of the specification counted records, names, and lengths. No read was searched for anything, and I looked at no read. Section 12 says this in full. **[ran]**

Commit: `d71e78e1958d6f1ccb5a545b5bd9b30c86123b08` on `dev`, the merge of pull request 35, in a new clone. It holds the specification and `docs/dev/truth-sets/tan-2016/runs.tsv` as merged (pull requests 33 and 35 are both merged). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

The files were fetched on 11 December 2026 (Mountain Standard Time, as the cluster has it). The twelve tables of the archive were fetched on 10 December 2026 between 23:51 and 23:56. **[ran]**

## 1. Short answers to the four questions

1. **Are the files those that the archive lists, by its checksums?** 7 of the twelve runs are `verified`: the archive lists 24 files, and 14 of them, the files of the verified runs, have the archive's MD5. No file has an MD5 that differs: each run that is not verified has a file that is missing. The archive lists a third file, of reads without a mate, for no run. The archive's table of today gives the reads and bases of `runs.tsv` for 12 of the twelve runs. **[ran]** (sections 5 and 6)
2. **Are the mates of each run in step, and how long are they?** 7 runs were measured, and the mates are in step in 7: the two files have the same number of records, and the names agree in order. The two files hold the reads and bases of `runs.tsv` in 7 of the 7. Every mate of a file has one length in `SRR018521` (45 and 45 bases), `SRR018522` (45 and 45 bases), `SRR018592` (75 and 75 bases), `SRR018593` (75 and 75 bases), `SRR933577` (45 and 45 bases), `SRR933588` (75 and 75 bases). The mates have several lengths in `SRR835333` (45, 125 bases). **[ran]** (section 7)
3. **What is the depth of each line in paired reads?** At 168 Mb, from the bases of the mates of the runs that are used: line 303 0.0x, line 306 0.0x, line 335 16.2x, line 380 18.3x, line 399 0.0x, line 427 17.2x, line 437 49.1x, line 714 18.8x, line 859 0.0x. **[ran]** (section 10)
4. **Is run SRR018591 of line 380 usable?** `used` is `no` and `state` is `did_not_pass`. Its status is `file_missing`. It was not measured. **[ran]** (section 9)


## 2. Code, tools, and environment

- Commit `d71e78e1958d6f1ccb5a545b5bd9b30c86123b08` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, before and after the checksum job, and after the summary job (the `*checkout-status*` files of `run-logs/` are empty). **[ran]**
- A fresh environment with Python and nothing else: `conda create --override-channels -c conda-forge python=3.12`. Python 3.12.16. The package `retrodetector` is not installed in it. **[ran]**
- The `PATH` of every job is that environment and the system directories. No `bwa`, `minimap2`, `samtools`, `bowtie2`, or `blastn` is on it: the setup job looked for each and found none. **[ran]**
- curl 7.76.1, GNU coreutils 8.32 (`md5sum`, `sha256sum`), GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package list of the environment is in `provenance/environment/`. **[ran]**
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
```


Step A, as it ran in job 41696594 (`provenance/scripts/fetch.sbatch`): **[ran]**

```sh
for run in $RUNS; do
    curl -sS --fail -o archive/$run.tsv \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=run_accession,sample_accession,experiment_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes" \
        || { rm -f archive/$run.tsv; echo "$run" >> logs/table_not_fetched.txt; }
done
```

Step B, the fetch of one file, as it ran in the tasks of job 41697212 (`provenance/scripts/fetch_files.sbatch`). `SCHEME` is `https` if the directory `https://ftp.sra.ebi.ac.uk/vol1/fastq/` answers and `ftp` otherwise, and `location` is one entry of `fastq_ftp`: **[ran]**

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

Step C, as it ran in the twelve tasks of job 41697214 (`provenance/scripts/measure.sbatch`), one run a task: **[ran]**

```sh
/usr/bin/time -v -o logs/measure.$run.time \
python $S/fastq_mates.py measure \
    --status status/$run.json --out mates/$run.json 2> logs/measure.$run.txt
```

Step D, as it ran in job 41697215 (`provenance/scripts/summary.sbatch`): **[ran]**

```sh
python $S/fastq_mates.py summarize --runs $T/runs.tsv \
    --status status --mates mates --out preflight 2> logs/summarize.txt
```

## 4. Deviations from the specification, and additions

1. **[ran]** **The first fetch job was cancelled, and the files were fetched by other job scripts.** Job 41696594 (`fetch.sbatch`) ran step A and then began to fetch the files one after the other on one connection, by FTP. It got about 0.5 to 0.6 MB a second: 866 MB of the first file in 24 minutes. The archive lists 48.4 GB, so the job would have needed about a day against its limit of 24 hours. Rhyker cancelled it at my request on 11 December at 00:19. No file was complete, and `logs/fetch.first-job.tsv` holds its header and no line. The part of the first file that it had fetched was overwritten by the next fetch. The two jobs that waited for it (41696595 and 41696596) never started and were cancelled by Slurm with it.
2. **[ran]** **The fetch as it then ran** is `fetch_files.sbatch` (job 41697212): one task for each run, six tasks at a time, and the two files of a run at the same time. The checksums are `verify.sbatch` (job 41697213), which holds the loop of the `archive` command as the specification gives it. Step A was not run again: the twelve tables of `archive/` are those of job 41696594.
3. **[ran]** **Tests of the rate, outside any job script.** Before I asked for the cancel I asked the archive from the login node for the first bytes of six files, with `curl -r` and `-o /dev/null`, for at most 40 seconds each: `SRR018522_1` by HTTPS and by FTP, and then, at the same time and by FTP, `SRR018522_1`, `SRR018522_2`, `SRR018591_1`, `SRR018592_1`, `SRR018593_1`, and `SRR933600_1`. Each request got between 7 and 22 MB. Nothing was written to a file and nothing was read. It showed that connections add up, which is why the fetch was split.
4. **[ran]** **HTTPS and FTP.** Each task asked the directory `https://ftp.sra.ebi.ac.uk/vol1/fastq/` first and took FTP if that did not answer. Nine tasks found HTTPS and three FTP (section 6). The first job, on another node, was refused on port 443 and took FTP. The scheme of every fetch is in the `url` of `logs/fetch.tsv`.
5. **[ran]** **What "a fetch" is here.** One `curl` command for one file, to `NAME.part`, which gets its name only when curl ends without an error. `--retry 3` did not start a fetch again in any case of this run: curl ended at once with exit 7 or 18 (section 6). My scripts do not go on from a part that is there, and do not change the scheme within a job.
6. **[ran]** **The second fetch of the specification** ("once, and no more") is in `verify.sbatch`: after the loop of the `archive` command, each run that is not verified gets each of its files that is missing fetched once more, one after the other, and the `archive` command is run once more for that run. The status of the first loop is kept in `run-logs/first-status/`. The job asked for the scheme once, at its start, and found HTTPS. No file was fetched a third time.
7. **[ran]** **Step C ran as one task for each run,** as the specification allows, with `/usr/bin/time -v` around the command. The standard error of each task is `logs/measure.RUN.txt`, and the summary job put the twelve together as `logs/measure.txt`, in the order of `runs.tsv`.
8. **[ran]** **The standard error of `summarize`** is kept as `logs/summarize.txt`. The specification does not ask for it.
9. **[ran]** **`logs/` is `run-logs/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
10. **[ran]** **The first lines of the job scripts.** Each script has the three lines of the specification. Between the `mkdir` line and the `RUNS=` line it reads `common.sh`, which sets `T`, `S`, and the `PATH`, since `RUNS` needs `T`.
11. **[ran]** **`left-on-cluster.tsv` lists the five `.part` files too,** with their sizes and checksums, since they are on scratch. They are no FASTQ files of the archive: each is the start of one. The table has the MD5 and the SHA-256 of each file.
12. **[read]** **The specification of step B says that a third file "is read once".** No run has a third file, so that part of the command did nothing here.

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


## 6. Step B: the files and their checksums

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

What was tried for each run that is not verified: **[ran]**

- `SRR835228`: `SRR835228_1.fastq.gz` first fetch by HTTPS: curl exit 18 after 552 s; `SRR835228_2.fastq.gz` first fetch by HTTPS: curl exit 18 after 8,099 s; `SRR835228_1.fastq.gz` second fetch by HTTPS: curl exit 7 after 1 s; `SRR835228_2.fastq.gz` second fetch by HTTPS: curl exit 18 after 5,447 s. Status after the second fetch: `file_missing` (fastq/SRR835228_1.fastq.gz is not there). **[ran]**
- `SRR835242`: `SRR835242_1.fastq.gz` first fetch by HTTPS: curl exit 18 after 1,766 s; `SRR835242_2.fastq.gz` first fetch by HTTPS: curl exit 18 after 1,762 s; `SRR835242_1.fastq.gz` second fetch by HTTPS: curl exit 18 after 976 s; `SRR835242_2.fastq.gz` second fetch by HTTPS: fetched. Status after the second fetch: `file_missing` (fastq/SRR835242_1.fastq.gz is not there). **[ran]**
- `SRR018591`: `SRR018591_1.fastq.gz` first fetch by HTTPS: curl exit 7 after 0 s; `SRR018591_2.fastq.gz` first fetch by HTTPS: curl exit 7 after 0 s; `SRR018591_1.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s; `SRR018591_2.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s. Status after the second fetch: `file_missing` (fastq/SRR018591_1.fastq.gz is not there). **[ran]**
- `SRR933575`: `SRR933575_1.fastq.gz` first fetch by HTTPS: curl exit 7 after 0 s; `SRR933575_2.fastq.gz` first fetch by HTTPS: fetched; `SRR933575_1.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s. Status after the second fetch: `file_missing` (fastq/SRR933575_1.fastq.gz is not there). **[ran]**
- `SRR933600`: `SRR933600_1.fastq.gz` first fetch by FTP: curl exit 18 after 1,033 s; `SRR933600_2.fastq.gz` first fetch by FTP: curl exit 18 after 287 s; `SRR933600_1.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s; `SRR933600_2.fastq.gz` second fetch by HTTPS: curl exit 7 after 0 s. Status after the second fetch: `file_missing` (fastq/SRR933600_1.fastq.gz is not there). **[ran]**

Each file that the archive lists, with its size and MD5 in the archive's table and as fetched. The MD5 found is the one in the status of the run, taken by the `archive` command. The command stops at the first file of a run that is missing, so it took no MD5 for any file of a run that is not verified: **[ran]**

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

Whole files of runs that are not verified. The `archive` command stops at the first file of a run that is missing, so no status holds a checksum of these. The MD5 here is the one that `md5sum` gave in the summary job, for `left-on-cluster.tsv`. It is no status, and the run stays not verified: **[ran]**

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

The status of every run (`status/RUN.json`): **[ran]**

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


## 7. Step C: the mates

`logs/measure.txt`, the standard error of the twelve `measure` commands, put together in the order of `runs.tsv`: **[ran]**

```
SRR835228 is file_missing: not measured
SRR835242 is file_missing: not measured
SRR018591 is file_missing: not measured
SRR933575 is file_missing: not measured
SRR933600 is file_missing: not measured
```

The measurement of every run (`mates/RUN.json`): **[ran]**

| Run | Measurement | Records, file 1 | Records, file 2 | Names agree in order | Records whose names differ | `in_step` | Lengths of the mates, file 1 | Lengths of the mates, file 2 | Pairs with mates of equal length | MD5 of the bytes measured is the MD5 of the status, both files |
|---|---|---:|---:|---|---:|---|---|---|---:|---|
| `SRR835228` | not measured | . | . | . | . | . | . | . | . | . |
| `SRR835242` | not measured | . | . | . | . | . | . | . | . | . |
| `SRR018521` | measured | 21,450,832 | 21,450,832 | yes | 0 | yes | 21,450,832 of 45 bases | 21,450,832 of 45 bases | 21,450,832 | yes |
| `SRR018522` | measured | 8,808,367 | 8,808,367 | yes | 0 | yes | 8,808,367 of 45 bases | 8,808,367 of 45 bases | 8,808,367 | yes |
| `SRR018592` | measured | 10,190,478 | 10,190,478 | yes | 0 | yes | 10,190,478 of 75 bases | 10,190,478 of 75 bases | 10,190,478 | yes |
| `SRR018593` | measured | 10,302,670 | 10,302,670 | yes | 0 | yes | 10,302,670 of 75 bases | 10,302,670 of 75 bases | 10,302,670 | yes |
| `SRR018591` | not measured | . | . | . | . | . | . | . | . | . |
| `SRR933575` | not measured | . | . | . | . | . | . | . | . | . |
| `SRR933577` | measured | 32,053,468 | 32,053,468 | yes | 0 | yes | 32,053,468 of 45 bases | 32,053,468 of 45 bases | 32,053,468 | yes |
| `SRR835333` | measured | 46,855,270 | 46,855,270 | yes | 0 | yes | 21,604,032 of 45 bases, 25,251,238 of 125 bases | 21,604,032 of 45 bases, 25,251,238 of 125 bases | 46,855,270 | yes |
| `SRR933588` | measured | 21,045,461 | 21,045,461 | yes | 0 | yes | 21,045,461 of 75 bases | 21,045,461 of 75 bases | 21,045,461 | yes |
| `SRR933600` | not measured | . | . | . | . | . | . | . | . | . |

No run has a name that differs between its two files, so there are no first names that differ to give. **[ran]**


The bases of each file of mates: **[ran]**

| Run | Bases, file 1 | Bases, file 2 | Bases, both |
|---|---:|---:|---:|
| `SRR018521` | 965,287,440 | 965,287,440 | 1,930,574,880 |
| `SRR018522` | 396,376,515 | 396,376,515 | 792,753,030 |
| `SRR018592` | 764,285,850 | 764,285,850 | 1,528,571,700 |
| `SRR018593` | 772,700,250 | 772,700,250 | 1,545,400,500 |
| `SRR933577` | 1,442,406,060 | 1,442,406,060 | 2,884,812,120 |
| `SRR835333` | 4,128,586,190 | 4,128,586,190 | 8,257,172,380 |
| `SRR933588` | 1,578,409,575 | 1,578,409,575 | 3,156,819,150 |


## 8. Step D: the summary

`preflight.runs.tsv`, whole: **[ran]**

| `line` | `run_accession` | `planned` | `archive_status` | `records_1` | `records_2` | `in_step` | `lengths_1` | `lengths_2` | `bases` | `reads_without_a_mate` | `records_as_in_the_list` | `bases_as_in_the_list` | `archive_now_as_in_the_list` | `usable` | `used` | `state` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 303 | SRR835228 | yes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | technical_failure |
| 306 | SRR835242 | yes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | technical_failure |
| 335 | SRR018521 | yes | verified | 21450832 | 21450832 | yes | 45:21450832 | 45:21450832 | 1930574880 | 0 | yes | yes | yes | yes | yes | ok |
| 335 | SRR018522 | yes | verified | 8808367 | 8808367 | yes | 45:8808367 | 45:8808367 | 792753030 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018592 | yes | verified | 10190478 | 10190478 | yes | 75:10190478 | 75:10190478 | 1528571700 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018593 | yes | verified | 10302670 | 10302670 | yes | 75:10302670 | 75:10302670 | 1545400500 | 0 | yes | yes | yes | yes | yes | ok |
| 380 | SRR018591 | if_the_preflight_passes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | did_not_pass |
| 399 | SRR933575 | yes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | technical_failure |
| 427 | SRR933577 | yes | verified | 32053468 | 32053468 | yes | 45:32053468 | 45:32053468 | 2884812120 | 0 | yes | yes | yes | yes | yes | ok |
| 437 | SRR835333 | yes | verified | 46855270 | 46855270 | yes | 45:21604032;125:25251238 | 45:21604032;125:25251238 | 8257172380 | 0 | yes | yes | yes | yes | yes | ok |
| 714 | SRR933588 | yes | verified | 21045461 | 21045461 | yes | 75:21045461 | 75:21045461 | 3156819150 | 0 | yes | yes | yes | yes | yes | ok |
| 859 | SRR933600 | yes | file_missing | . | . | . | . | . | . | . | . | . | yes | no | no | technical_failure |

`preflight.lines.tsv`, whole: **[ran]**

| `line` | `runs_used` | `runs_not_used` | `pairs` | `bases` | `depth_at_168_mb` | `mate_lengths` | `state` |
|---|---|---|---|---|---|---|---|
| 303 | . | SRR835228:technical_failure | 0 | 0 | 0.0 | . | a_planned_run_failed |
| 306 | . | SRR835242:technical_failure | 0 | 0 | 0.0 | . | a_planned_run_failed |
| 335 | SRR018521;SRR018522 | . | 30259199 | 2723327910 | 16.2 | 45 | ok |
| 380 | SRR018592;SRR018593 | SRR018591:did_not_pass | 20493148 | 3073972200 | 18.3 | 75 | ok |
| 399 | . | SRR933575:technical_failure | 0 | 0 | 0.0 | . | a_planned_run_failed |
| 427 | SRR933577 | . | 32053468 | 2884812120 | 17.2 | 45 | ok |
| 437 | SRR835333 | . | 46855270 | 8257172380 | 49.1 | 45;125 | ok |
| 714 | SRR933588 | . | 21045461 | 3156819150 | 18.8 | 75 | ok |
| 859 | . | SRR933600:technical_failure | 0 | 0 | 0.0 | . | a_planned_run_failed |

What `summarize` printed on standard error (`logs/summarize.txt`): `planned and not usable: SRR835228, SRR835242, SRR933575, SRR933600`. **[ran]**

For each run: **[ran]**

- **`SRR835228`, line 303.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `yes`, usable `no`, used `no`, state `technical_failure`. **[ran]**
- **`SRR835242`, line 306.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `yes`, usable `no`, used `no`, state `technical_failure`. **[ran]**
- **`SRR018521`, line 335.** Status `verified`. The mates are in step. File 1: 21,450,832 of 45 bases. File 2: 21,450,832 of 45 bases. Records: the two files hold the 21,450,832 of the list (21,450,832 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,930,574,880 of the list (1,930,574,880 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018522`, line 335.** Status `verified`. The mates are in step. File 1: 8,808,367 of 45 bases. File 2: 8,808,367 of 45 bases. Records: the two files hold the 8,808,367 of the list (8,808,367 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 792,753,030 of the list (792,753,030 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018592`, line 380.** Status `verified`. The mates are in step. File 1: 10,190,478 of 75 bases. File 2: 10,190,478 of 75 bases. Records: the two files hold the 10,190,478 of the list (10,190,478 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,528,571,700 of the list (1,528,571,700 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018593`, line 380.** Status `verified`. The mates are in step. File 1: 10,302,670 of 75 bases. File 2: 10,302,670 of 75 bases. Records: the two files hold the 10,302,670 of the list (10,302,670 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 1,545,400,500 of the list (1,545,400,500 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR018591`, line 380.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `if_the_preflight_passes`, usable `no`, used `no`, state `did_not_pass`. **[ran]**
- **`SRR933575`, line 399.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `yes`, usable `no`, used `no`, state `technical_failure`. **[ran]**
- **`SRR933577`, line 427.** Status `verified`. The mates are in step. File 1: 32,053,468 of 45 bases. File 2: 32,053,468 of 45 bases. Records: the two files hold the 32,053,468 of the list (32,053,468 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 2,884,812,120 of the list (2,884,812,120 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR835333`, line 437.** Status `verified`. The mates are in step. File 1: 21,604,032 of 45 bases, 25,251,238 of 125 bases. File 2: 21,604,032 of 45 bases, 25,251,238 of 125 bases. Records: the two files hold the 46,855,270 of the list (46,855,270 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 8,257,172,380 of the list (8,257,172,380 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR933588`, line 714.** Status `verified`. The mates are in step. File 1: 21,045,461 of 75 bases. File 2: 21,045,461 of 75 bases. Records: the two files hold the 21,045,461 of the list (21,045,461 pairs, and 0 reads without a mate in a third file). Bases: the two files hold the 3,156,819,150 of the list (3,156,819,150 in the two files). The archive of today gives the counts of the list. Planned `yes`, usable `yes`, used `yes`, state `ok`. **[ran]**
- **`SRR933600`, line 859.** Status `file_missing`. Not measured, since the status is not `verified`. The archive of today gives the counts of the list. Planned `yes`, usable `no`, used `no`, state `technical_failure`. **[ran]**


## 9. Step E: run SRR018591

The criterion is that of the specification and no other. I looked at no read to decide it. **[read]**

| Criterion of the scoring rule | What was measured | Holds |
|---|---|---|
| The archive's checksums hold | status `file_missing`: fastq/SRR018591_1.fastq.gz is not there | no |
| The mates | not measured | no |

`preflight.runs.tsv` has `used` `no` and `state` `did_not_pass` for `SRR018591`. `expected_mate_lengths` of `runs.tsv` is `75;73`. **[ran]**


**The answer is no, by the first criterion alone.** The status of SRR018591 is not `verified` after the second fetch, and the specification says that the answer of step E is then no. **[ran]**

**The cause is the connection and not the run.** Both fetches of both files ended in less than a second with curl exit 7, `Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` (section 6). No byte of the run was fetched. So this run says nothing about the other four criteria: whether there are two files with the same number of records, whether the names agree, and whether the mates have 75 and 73 bases is as open as it was before the run. **[inferred]**

The archive's table lists the run as `PAIRED` with two files, 10,046,350 reads and 1,486,859,800 bases, the counts of `runs.tsv` (section 5). **[ran]**

## 10. Step F: the depth of each line

The depth is the bases of the mates of the used runs over 168 Mb. It is of pairs only, and it is no measured depth of coverage. **[read]** (the specification)

| Line | Runs used | Runs not used | Pairs | Bases | Depth at 168 Mb | Lengths of the mates | State | The table of `README.md`: runs, bases, depth | The bases are those of a row of that table |
|---|---|---|---:|---:|---:|---|---|---|---|
| 303 | . | SRR835228:technical_failure | 0 | 0 | 0.0x | . | `a_planned_run_failed` | SRR835228: 29,486,219,138, 175.5x | no |
| 306 | . | SRR835242:technical_failure | 0 | 0 | 0.0x | . | `a_planned_run_failed` | SRR835242: 11,817,901,026, 70.3x | no |
| 335 | SRR018521, SRR018522 | . | 30,259,199 | 2,723,327,910 | 16.2x | 45 | `ok` | SRR018521, SRR018522: 2,723,327,910, 16.2x (the same bases) | yes |
| 380 | SRR018592, SRR018593 | SRR018591:did_not_pass | 20,493,148 | 3,073,972,200 | 18.3x | 75 | `ok` | SRR018592, SRR018593: 3,073,972,200, 18.3x (the same bases); with SRR018591: 4,560,832,000, 27.1x | yes |
| 399 | . | SRR933575:technical_failure | 0 | 0 | 0.0x | . | `a_planned_run_failed` | SRR933575: 2,945,422,290, 17.5x | no |
| 427 | SRR933577 | . | 32,053,468 | 2,884,812,120 | 17.2x | 45 | `ok` | SRR933577: 2,884,812,120, 17.2x (the same bases) | yes |
| 437 | SRR835333 | . | 46,855,270 | 8,257,172,380 | 49.1x | 45, 125 | `ok` | SRR835333: 8,257,172,380, 49.1x (the same bases) | yes |
| 714 | SRR933588 | . | 21,045,461 | 3,156,819,150 | 18.8x | 75 | `ok` | SRR933588: 3,156,819,150, 18.8x (the same bases) | yes |
| 859 | . | SRR933600:technical_failure | 0 | 0 | 0.0x | . | `a_planned_run_failed` | SRR933600: 2,768,961,600, 16.5x | no |

Reads without a mate, which are in no depth: no run has a third file with a record. **[ran]**


## 11. Step G: resources

Wall time and peak memory of the `measure` command of each run (`logs/measure.RUN.time`, from `/usr/bin/time -v`): **[ran]**

| Run | Pairs | Wall time, seconds | Minutes | User and system time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Million pairs a second |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `SRR835228` | . | 0.3 | 0.0 | 0.0 | 18,432 | 0.018 | 0 | . |
| `SRR835242` | . | 0.3 | 0.0 | 0.0 | 18,432 | 0.018 | 0 | . |
| `SRR018521` | 21,450,832 | 128.9 | 2.1 | 126.4 | 21,504 | 0.021 | 0 | 0.17 |
| `SRR018522` | 8,808,367 | 49.7 | 0.8 | 48.8 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR018592` | 10,190,478 | 68.4 | 1.1 | 66.7 | 21,888 | 0.021 | 0 | 0.15 |
| `SRR018593` | 10,302,670 | 69.6 | 1.2 | 68.1 | 21,888 | 0.021 | 0 | 0.15 |
| `SRR018591` | . | 0.3 | 0.0 | 0.0 | 18,048 | 0.017 | 0 | . |
| `SRR933575` | . | 0.3 | 0.0 | 0.0 | 18,048 | 0.017 | 0 | . |
| `SRR933577` | 32,053,468 | 181.7 | 3.0 | 178.7 | 22,272 | 0.021 | 0 | 0.18 |
| `SRR835333` | 46,855,270 | 305.5 | 5.1 | 299.7 | 22,656 | 0.022 | 0 | 0.15 |
| `SRR933588` | 21,045,461 | 129.8 | 2.2 | 127.3 | 21,888 | 0.021 | 0 | 0.16 |
| `SRR933600` | . | 0.3 | 0.0 | 0.0 | 18,432 | 0.018 | 0 | . |

Bytes on scratch (`du -sb fastq .`, `logs/bytes_on_scratch.txt`): `fastq/` 28,511,294,214 (28.51 GB), and the rest of the run directory `work/` 86,661. The 16 whole FASTQ files together are 20,918,321,477 bytes. 5 files named `.part` are what is left of fetches that the server closed: 7,592,968,641 bytes. **[ran]**


The `MaxRSS` that Slurm gives for the same tasks (section 3) is far higher, up to 4.2 GB against 22 MB here. Slurm counts the file cache of the job, which is my reading and not something I measured. **[inferred]**

The fetch: the twelve tasks of job 41697212 ran from 00:20 to 02:35 on 11 December, and the checksum job with its second fetches from 02:43 to 05:40. The sizes and times of every fetch are in section 6. **[ran]**

## 12. What was and was not done with the reads

**Nothing was aligned.** No `bwa`, no `minimap2`, and no other aligner was run, on these reads or on anything else, and none was on the `PATH` of a job. No `retrodetector` command was run, and the package was not installed in the environment of this run. No read was searched for a sequence of a gene, a junction, or a primer, or for any other sequence: no `grep`, `zgrep`, or `zcat` was run on a FASTQ file, by a job or by me. **[ran]**

What was done with the files of the reads, all of it: **[ran]**

- **[ran]** `curl` fetched them, and `mv` gave a whole file its name.
- **[ran]** `fastq_mates.py archive` took the MD5 of the bytes of each file of a run, up to the first file that is missing.
- **[ran]** `fastq_mates.py measure` read the two files of each verified run record by record and kept the number of records, whether the names agree in order, and how many mates have each length. It keeps a name only where two names differ, and none differ, so no name of a read is in a file of this run.
- **[ran]** `md5sum`, `sha256sum`, `stat`, `ls`, and `du` were run on the files, for `left-on-cluster.tsv` and the sizes.
- **[ran]** From the login node, the first bytes of six files were asked for and sent to `/dev/null`, to measure the rate (section 4, deviation 3).

I opened no FASTQ file to look at it, and I did not open the supplemental tables of the paper. The runs are the twelve of `runs.tsv`. **[ran]**

This report says what the files are. It says nothing about what is in the reads. **[read]** (the specification)

## 13. Anything surprising

1. **[ran]** **Five of the twelve runs could not be fetched, and none of them for its content.** No file has a checksum that differs. Every failure is a connection: curl exit 18, where the server closed a transfer before the end, or curl exit 7, where port 443 refused the connection (section 6). Both happened by HTTPS, and exit 18 happened by FTP too (`SRR933600`).
2. **[ran]** **The server closed long transfers.** Of the 24 first fetches, 14 ended whole, 7 were closed before the end, and 3 were refused. Of the 10 second fetches, 2 ended whole, 2 were closed, and 6 were refused. Large files were closed more often, but `SRR018592_1` was closed after 54 seconds and 53 MB.
3. **[ran]** **Port 443 of `ftp.sra.ebi.ac.uk` answered at some times and not at others.** It was refused for the first job at 23:56 and answered for five of the six tasks that started at 00:20. At 00:30 it was refused for three fetches, while a fourth that started in the same second went through. It answered for the checksum job at 02:43, was refused for that job's first fetch at 02:44, answered for the next four, and was refused for the last five at 05:40.
4. **[inferred]** **My fetch was too simple for this server.** It does not go on from a part, does not try the other scheme when one is refused, and has two attempts by the specification. A fetch that resumes (`curl -C -`) and tries again on every error would very likely have brought every file. That is a fault of my job script and no finding about the runs.
5. **[ran]** **Two whole files of runs that are not verified are on scratch:** `SRR835242_2.fastq.gz` and `SRR933575_2.fastq.gz`. The `archive` command stops at the first file of a run that is missing, so their checksums are in no status. The MD5 that `md5sum` gave for `left-on-cluster.tsv` is in section 6, beside the archive's.
6. **[ran]** **`SRR835333` has mates of two lengths,** 45 and 125 bases, in the same numbers in both files (21,604,032 and 25,251,238), and each pair has two mates of the same length. `runs.tsv` gives 45 and 125 as the read lengths of Table S1 for this line. Every other measured run has one length in both files.
7. **[ran]** **For the seven runs that were measured, everything is as the list has it:** records and bases to the base, the names in step, and no third file. For the five lines that have all their planned runs, the bases are those of the table in `README.md` (section 10).
8. **[ran]** **No run has a third file** of reads without a mate, in the archive's tables of all twelve.

What I propose, and did not do: **[proposed]**

- **[proposed]** **A correction for the four planned runs** (`SRR835228`, `SRR835242`, `SRR933575`, `SRR933600`): fetch the files that are missing with a fetch that resumes and tries again, then run the `archive` and `measure` commands again for those four runs, and `summarize` again. The specification says that the preflight is not complete until then. It also says "once, and no more" for the second fetch, so I did not start a third on my own. The job script is written and not submitted (`provenance/scripts/correction_fetch.sbatch`).
- **[proposed]** **SRR018591 is a decision for Rhyker and the review agent.** By the specification its answer is no. But the run was never reached, so the answer is no for a refused connection. If the rule should rest on the mates of this run, it has to be fetched and measured, and the specification as it stands does not provide for that.

## 14. Files

In `docs/dev/run-reports/008/`: **[ran]**

| Path | What it is |
|---|---|
| `008-report.md` | This report |
| `archive/RUN.tsv` | Step A: the archive's table of each run, as fetched |
| `status/RUN.json` | Step B: the status of each of the twelve runs, as the `archive` command wrote it |
| `mates/RUN.json` | Step C: the measurement of each verified run, as the `measure` command wrote it |
| `preflight.runs.tsv`, `preflight.lines.tsv` | Step D: the two tables of `summarize` |
| `run-logs/` | The `logs/` of the run directory, whole. The repository ignores folders named `logs`, so it has this name here (section 4) |
| `left-on-cluster.tsv` | Path, size, MD5, and SHA-256 of each FASTQ file that stays on the cluster |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of every job and task |
| `provenance/environment/` | Versions and the package list of the environment |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

No FASTQ file is in the folder. The files that stay on the cluster, 21 files, 28,511,290,118 bytes (28.51 GB), under `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/` (`left-on-cluster.tsv`; the MD5 is the one that `md5sum` gave in the summary job, and the SHA-256 is from the same job): **[ran]**

| Path | Bytes | MD5 | SHA-256 |
|---|---:|---|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018521_1.fastq.gz` | 1,065,638,287 | `78c72df6d050623be2901dbb89bf9a45` | `d7a193c38d10d24c374f4ff261f4ec41362d738c370da346532ed9ba5a944113` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018521_2.fastq.gz` | 1,066,524,213 | `0e675e47e332e7d41b6a6150456c0947` | `b71ea662fb4c9ca692e2d61c7c8f5865dd9b8bd7c28151b9ad4f0c6beabfc423` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018522_1.fastq.gz` | 303,142,167 | `50c3c18f0a048dea37dab6e9343c0cad` | `7b6b18101fd0e510dfede88b88979939baf15486631e50839f8448a015369d9c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018522_2.fastq.gz` | 309,810,500 | `0c0a08a6dbdd146e8e2dcd50c78a1817` | `534314b28318ee42d74a05fd62eeb14ff41319947ab7aa6a9e89577640e95ecc` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018592_1.fastq.gz` | 768,448,141 | `3c7c1cd8fe647ef7cf01c54d5aeb6069` | `4b4ed6d60f1606397cf1b3ebe274def8b5623c8698f231fe7399a7089e407a38` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018592_2.fastq.gz` | 735,548,107 | `9f283c167a296d17132f8a38a5fa8b68` | `c7a1852ccef5592f9bd50a232047feb8b48b0a7547ca2cb5e2a967c957ff5a7d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018593_1.fastq.gz` | 774,644,868 | `1ceb3c7ae240f990dc454459841caee2` | `f229b00e641039fc3229d329724860632ad893b8a724a95a19235df0fbfc585c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR018593_2.fastq.gz` | 746,564,621 | `3db0c51497eb94ca4bcedb34ef6c490f` | `daffe3b70ed212263f8666531aad55659d7c99b3a3e9f3b78755e0d7143078f5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835228_1.fastq.gz.part` | 538,570,752 | `6b903d2ccc9e227cfaab0d9fa1bd054c` | `a340c5a8d15742b7ac2d60c7853393e3594f0f07290556ef9a0017b2b8531628` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835228_2.fastq.gz.part` | 5,527,236,608 | `27c1355625ab78c0d92f787e6be4cae2` | `8b6e0df7c8d25fd6b9792806963abb6dabf7a9948c7bb785e3faffba7559d763` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835242_1.fastq.gz.part` | 1,082,167,745 | `2116a437826fea10d9183a27603f56a2` | `3817a93222c902e86fa4f25c577e0e78b6cb80698ed75aac6c6a03ebfa7baa48` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835242_2.fastq.gz` | 4,002,521,378 | `985fd94655fd13ee1d152fc073047bf3` | `a50887c16fea738a90cde744f1750f844b707cf22613790b326046c191a95d46` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835333_1.fastq.gz` | 2,752,050,824 | `13e979fc384da14b01b72a0d549c9936` | `18da305b6a8900ed7ab230292d2f45d273a88d79d8be5c4f35be397d2a5c7347` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR835333_2.fastq.gz` | 2,636,921,699 | `d5e8ea931dd053ccdad5dfbbd2043d60` | `b74e905dcea57039bb026f5ee44a9e94cd907e2173b0a6e0e69bde6bacbb714e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933575_2.fastq.gz` | 1,106,081,830 | `216468588668cb3a44e20c4f27f487c4` | `7d9b3bf353b93880aef93e63fb745f599e0b6b4c51588d098177c6f1527cb69d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933577_1.fastq.gz` | 1,163,175,689 | `46304e58bdc81aebe25be655e3501c3f` | `747252ebc4e32376c7996b4ce149aae9b7fa2428c77479a13a1583fb21574723` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933577_2.fastq.gz` | 1,158,597,314 | `d4c39547d85e224d2e82548793fc9e51` | `b5ab9b9d0b512ba327872ec286f506237203f7ee56e62b4f079d7601cb33043f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933588_1.fastq.gz` | 1,132,960,246 | `f840ed32a9ab36a4604caa29d4f941a6` | `469d7ba2e4681843057ec40edc80e9eafe0c202034bfe8ff436d0d4c3a9e49cd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933588_2.fastq.gz` | 1,195,691,593 | `5f36d3915ed1d19869092900bcf810d1` | `83015fcbe9f6ebf2df3eab01f2698b602793782a7ff9aa479f25131b2016f67f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933600_1.fastq.gz.part` | 267,390,976 | `301f954eb4a63c1ed78cb1f8e58c6aa2` | `7e2d935c07b655ffbbe4b5adb9dca2183d01b539d8a7487709f44d3784e3bdb9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/SRR933600_2.fastq.gz.part` | 177,602,560 | `9fa73d84ca7bc7aa1a39f8a7808c54b7` | `4566a4e7b128c5759f91d138cc4f6d782f9e1b332984b7e1070a3c62e02ebc9c` |


Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
