# Run report 008: a preflight of the reads of Tan et al. 2016

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/008-preflight-of-the-tan-2016-reads.md`

<!--INCLUDE:first-->

**Nothing was aligned, and no step of RetroDetector was run on these reads.** The files were fetched, their checksums were taken, and the script of the specification counted records, names, and lengths. No read was searched for anything, and I looked at no read. Section 12 says this in full. **[ran]**

Commit: `d71e78e1958d6f1ccb5a545b5bd9b30c86123b08` on `dev`, the merge of pull request 35, in a new clone. It holds the specification and `docs/dev/truth-sets/tan-2016/runs.tsv` as merged (pull requests 33 and 35 are both merged). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

The files were fetched on 11 December 2026 (Mountain Standard Time, as the cluster has it). The twelve tables of the archive were fetched on 10 December 2026 between 23:51 and 23:56. **[ran]**

## 1. Short answers to the four questions

<!--INCLUDE:answers-->

## 2. Code, tools, and environment

- Commit `d71e78e1958d6f1ccb5a545b5bd9b30c86123b08` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run008/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, before and after the checksum job, and after the summary job (the `*checkout-status*` files of `run-logs/` are empty). **[ran]**
- A fresh environment with Python and nothing else: `conda create --override-channels -c conda-forge python=3.12`. Python 3.12.16. The package `retrodetector` is not installed in it. **[ran]**
- The `PATH` of every job is that environment and the system directories. No `bwa`, `minimap2`, `samtools`, `bowtie2`, or `blastn` is on it: the setup job looked for each and found none. **[ran]**
- curl 7.76.1, GNU coreutils 8.32 (`md5sum`, `sha256sum`), GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package list of the environment is in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. Commands, Slurm scripts, and jobs

`C` is the checkout, `T` is `$C/docs/dev/truth-sets/tan-2016`, and `S` is `$C/docs/dev/run-specs/008`. The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run008/work`, which was new. Every job script is in `provenance/scripts/`, and every script that works in the run directory starts with the lines that the specification gives. `RUNS` was twelve accessions in every job. **[ran]**

<!--INCLUDE:jobs-->

The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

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

<!--INCLUDE:A-->

## 6. Step B: the files and their checksums

<!--INCLUDE:B-->

## 7. Step C: the mates

<!--INCLUDE:C-->

## 8. Step D: the summary

<!--INCLUDE:D-->

## 9. Step E: run SRR018591

The criterion is that of the specification and no other. I looked at no read to decide it. **[read]**

<!--INCLUDE:E-->

**The answer is no, by the first criterion alone.** The status of SRR018591 is not `verified` after the second fetch, and the specification says that the answer of step E is then no. **[ran]**

**The cause is the connection and not the run.** Both fetches of both files ended in less than a second with curl exit 7, `Failed to connect to ftp.sra.ebi.ac.uk port 443: Connection refused` (section 6). No byte of the run was fetched. So this run says nothing about the other four criteria: whether there are two files with the same number of records, whether the names agree, and whether the mates have 75 and 73 bases is as open as it was before the run. **[inferred]**

The archive's table lists the run as `PAIRED` with two files, 10,046,350 reads and 1,486,859,800 bases, the counts of `runs.tsv` (section 5). **[ran]**

## 10. Step F: the depth of each line

The depth is the bases of the mates of the used runs over 168 Mb. It is of pairs only, and it is no measured depth of coverage. **[read]** (the specification)

<!--INCLUDE:F-->

## 11. Step G: resources

<!--INCLUDE:G-->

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

No FASTQ file is in the folder. The files that stay on the cluster, <!--LEFT_COUNT-->, under `/scratch/rranallo-benavidez/retrodetector-work/run008/work/fastq/` (`left-on-cluster.tsv`; the MD5 is the one that `md5sum` gave in the summary job, and the SHA-256 is from the same job): **[ran]**

<!--LEFT_TABLE-->

Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
