# Run report 019: the scored run on the nine lines of Tan et al. 2016

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 13 December 2026
Specification: `docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md`

**The run was made once, and all of it ran:** steps A and B, the rehearsal (steps C, D to H, and I), steps D to H for each of the nine lines, and step J once, after all nine lines had ended without an error. No job of a step failed, no line was started again, and step J was started one time. **[ran]**

**This report does not interpret the result.** It says what the tables say. Whether an event that is not found is a miss of the detector, a matter of depth, or a copy that differs from the annotated transcript is not decided by this run, and I do not guess. **[read]** (the specification)

**The first submission of the jobs ended before any step of the specification,** on a check of my own in a job that is no step, and the run was submitted a second time with the same job scripts after Rhyker had said yes (section 11, point 1). No step ran twice. **[ran]**

**No gene was looked up, and no gene but those of the ten events is named in this folder** (section 12). **[ran]**

`RUN_COMMIT`: `467e0c30d86348699a39f6e1f24b6660c0370e37`, typed into the job scripts from the message that started the run, in a new clone with full history. Every job tested that its checkout was at that commit and clean. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. The primary result

<!--INCLUDE:primary-->

An event is `found` when one eligible intron has the cutoff or more under a condition. The two events that are `not_assessable` are those that the freeze record names as not eligible, and the script counts them in the ten and not in the eight. **[read]** (the specification and `score/tan-2016.events.tsv`)

## 2. Beside it, and never added to it

<!--INCLUDE:beside-->

## 3. Every candidate intron

<!--INCLUDE:introns-->

**`before` and `resolved` are counts of the package:** `before` is all molecules that cover the window of the junction, and `resolved` is the supporting ones that are shown to lack the intron. `resolved` can be more than the molecules under the primary condition and is no part of them. **[read]** (the specification)

## 4. Shared support of the candidate introns

Its counts are of the package's supporting molecules (`counts_are_of` is `as_now` on every line), and it decides nothing. It gives the number of other genes (`other_genes_counted`) and not their names, which stay in the tables of the lines on project storage. **[read]** (the specification and the file)

<!--INCLUDE:shared-->

## 5. The weaker table, apart

**This table is never added to the results above.** It counts at any intron of the gene, also at one that is not the intron of the event, and it has a line for each of the two genes of T10. **[read]** (the specification and the file)

<!--INCLUDE:genes-->

## 6. Every line, as counts without a gene's name

Nothing in this report lists the genes of a line. The tables of a line that have a row for a gene or an intron are not in this folder (section 13). **[ran]**

<!--INCLUDE:lines_reads-->

<!--INCLUDE:lines_stages-->

<!--INCLUDE:lines_conditions-->

## 7. The rehearsal passed

The rehearsal ran before any sequence of the nine lines was parsed or mapped: job 41767178 ended at 20:45:50 on 13 December 2026, and the first job of a line started at 20:46:01, by the `afterok` dependency of Slurm (section 10). It ran the job script of a line (`provenance/scripts/line.sbatch`) with `LINE=rehearsal`, on the indexes that step B had made, with the same tools. **[ran]**

<!--INCLUDE:rehearsal-->

`rehearsal/check.json`, the two tables of `rehearsal/tables/`, and `bam/rehearsal/reads_in.tsv` are in this folder. **[ran]**

## 8. Wall time, peak memory, and anything surprising

<!--INCLUDE:jobs-->

The `MaxRSS` of `setup` and of the copy is the 16 GiB that each of the two jobs asked for. Both ended without an error, and Slurm reports no job of the run as out of memory. The most of a line is that of line 303, of the 128 GiB that it asked for. **[ran]**

**Anything surprising.** These are statements of what the files say. None of them is an explanation. **[ran]**

<!--INCLUDE:surprising-->

<!--INCLUDE:expected-->

## 9. Code, tools, environment, and threads

- **Commit.** `467e0c30d86348699a39f6e1f24b6660c0370e37` of `dev`, the merge of pull request 70, which signed the freeze record. The clone is new, with full history (`git rev-parse --is-shallow-repository` printed `false`), at `/scratch/rranallo-benavidez/retrodetector-work/run019/RetroDetector`. It was the head of `dev` when it was cloned. **[ran]**
- **The checkout stayed clean.** The first block of every job tested it (`git status --porcelain --untracked-files=no` printed nothing), and after the last job `git status --porcelain --ignored` printed nothing either: no tracked file differs and no file was added, also no ignored one. `PYTHONDONTWRITEBYTECODE=1` was set in every job, so Python wrote nothing beside the scripts. **[ran]**
- **The freeze.** `provenance/freeze-files.check.txt`, which step A wrote, says that the record is frozen on 13 December 2026 with the code of commit `f4b58f25437ba21c6d4700536dd184456fcca8b5`, that the bound files are those of the reviewed commit, and that there are 31 files, as in the manifest. **[ran]**
- **The inputs.** `provenance/inputs.check.txt` has `OK` for the five files (the events, the lines, `J`, `TX`, and `GENOME`), `provenance/reads.check.txt` has `OK` for the 24 files of the twelve runs, and `provenance/rehearsal-reads.check.txt` has `OK` for the two files of ISO1. Step A read the 24 files as bytes and parsed no sequence. **[ran]**
- **The tools.** `bwa` 0.7.17-r1188 and `samtools` 1.16.1 with htslib 1.21, and Python 3.12.16, in two environments that were made new for this run from the lists of package files that run 010 recorded (`provenance/environment/`). The package files are those of run 010, name for name: 26 of the Python environment and 32 of the tools. **[ran]**
- **What the tools say of themselves** is in `provenance/versions/<job>.txt` for each of the twelve jobs, whole. The twelve files are the same, byte for byte. **[ran]**
- **The package was not installed.** It ran from the checkout by `PYTHONPATH`, as the steps write it, and `RETRODETECTOR_REVISION` was taken out of the environment by the first block of every job. Every summary of a line names `467e0c30d86348699a39f6e1f24b6660c0370e37` as its code revision, without `+changes` (section 6 is made by a script that stops otherwise, and so does `score.py`). **[ran]**
- **Threads.** `THREADS` was the number of cores of the job: 4 for `setup`, 32 for `rehearsal` and for each of the nine lines, and 8 for `score` (`provenance/jobs/`, one file for each job). It is `-t` of the `bwa mem` commands and `-@` of one `samtools view`. Every other command ran on one thread. **[ran]**
- **The environment of a job.** `LC_ALL=C`, `PYTHONNOUSERSITE=1`, `PYTHONDONTWRITEBYTECODE=1`, and `TMPDIR` on scratch, as in run 010. Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, git 2.47.3. **[ran]**

What the job of the environments recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 10. The jobs and their scripts

The order was that of the message that started the run, and each job waited for the one before it with `--dependency=afterok`: `setup`, then `rehearsal`, then the nine lines, which could run side by side, then `score`, which waited for all nine. Every job was submitted with `--kill-on-invalid-dep=yes`, so a job whose dependency could not be met any more would have left the queue. **[ran]**

The job numbers with their state are in the table of section 8, and in `provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`. The numbers of the two submissions are in `provenance/jobids.first-submission.txt` and `provenance/jobids.second-submission.txt`. **[ran]**

**The commands of the steps are the text of the specification, byte for byte.** `provenance/scripts/make_job_scripts.py` copied the shell blocks out of the markdown file of the checkout into three scripts, and I compared each of the eleven blocks with the scripts before the first submission: the first block stands in all three, steps A and B in `setup.sbatch`, steps C to I in `line.sbatch`, and step J in `score.sbatch` and nowhere else. The three scripts had the same SHA-256 at the second submission as at the first (`provenance/scripts.before-submission.sha256`, which `submit_again.sh` tested). **[ran]**

**One script for the rehearsal and for a line.** `line.sbatch` runs step C before steps D to H and step I after them when `LINE` is `rehearsal`, and steps D to H alone for a line of the nine. **[ran]**

The job script of steps A and B (`provenance/scripts/setup.sbatch`), whole: **[ran]**

<!--FILE:hpc/scripts/setup.sbatch-->

The job script of the rehearsal and of a line (`provenance/scripts/line.sbatch`), whole: **[ran]**

<!--FILE:hpc/scripts/line.sbatch-->

The job script of step J (`provenance/scripts/score.sbatch`), whole: **[ran]**

<!--FILE:hpc/scripts/score.sbatch-->

The script of the second submission, which is the one whose jobs ran the steps (`provenance/scripts/submit_again.sh`), whole: **[ran]**

<!--FILE:hpc/scripts/submit_again.sh-->

The other scripts are in `provenance/scripts/`: `env.sbatch` (the two environments), `submit.sh` (the first submission), `copy_to_project.sbatch` (the copy to project storage), and the scripts that made this report. **[ran]**

## 11. Deviations from the specification, and what I added to it

1. **The first submission ended before any step.** I submitted thirteen jobs at 20:27 on 13 December 2026: a job of my own that made the two environments (41767094, `provenance/scripts/env.sbatch`), and behind it `setup`, `rehearsal`, the nine lines, and `score` (41767095 to 41767106). The job of the environments built both environments and wrote what the tools say, and then ended with status 1 at its last check of the version of `bwa`: the line `bwa 2>&1 | grep -q '^Version: 0.7.17-r1188$'` runs under `pipefail`, and `bwa` without arguments ends with 1, so the line failed although the version was the right one. **The error was mine, in a line that is no command of the specification.** Slurm then took the twelve jobs behind it out of the queue (`CANCELLED`, with no start time and an elapsed time of 00:00:00). **No step had run, no input had been read, and `work/` held one empty folder.** **[ran]**
2. **I stopped and asked.** The message that started the run says to stop and report on a command failure and to resolve nothing by judgment. I ran by hand the checks that the job had not reached (the package files are those of run 010, the three versions, and that the package is not installed), reported, and asked Rhyker whether to submit again. Rhyker said yes. The second submission (41767177 to 41767189, `provenance/scripts/submit_again.sh`) used the same three job scripts, tested by their checksums, and did not run the job of the environments again. **[ran]**
3. **A job that is no step of the specification.** The specification has four kinds of job and names the tools "as run 010 recorded them". It says nothing of where they come from, and rule 9 lists what the run reads, which has no folder of run 010. So I made the two environments new, in a job before `setup`, from the two lists of package files in run report 010. **[ran]**
4. **Lines around the blocks of the specification.** Each job script sets the names that the specification leaves to the cluster (`C`, `RUN_COMMIT`, `READS`, `TX`, `J`, `GENOME`, `ISO1`, `THREADS`, `JOB`, and `LINE`), the `PATH`, and the settings of section 9, and changes into `work/`. After the first block it writes one line about the job to `provenance/jobs/<job>.<number>.txt` and turns on `set -x` with the time of day, so that the log shows which command ended a job. None of this changes an option of a command. **[ran]**
5. **One guard of mine.** A job of a line of the nine ends unless `rehearsal/check.json` is there and not empty (`test -s`). It can stop a job and can change no result. It stopped none. **[ran]**
6. **The logs of Slurm are under `work/slurm/`,** and are copied to project storage with the rest. They are in this folder too, under `provenance/slurm/`, since they hold the standard error of every command, whole. **[ran]**
7. **What I read before the first job, on the login node.** The names and the sizes of the 24 files of `READS`, of the three reference files, and of the two files of ISO1 (`stat` and `find`, no content). One run of `freeze_files.py --signed` on the checkout, with its output outside the run. What `samtools`, `bwa`, and `python` of the folders of run 010 say of themselves, to see that the first block would pass, and that Python also ran `make_job_scripts.py`. **Those programs of run 010 are outside what rule 9 lists.** No job used them, and no file of a run was read with them. A named pipe was made and removed in a folder of my own on scratch, to see that scratch has them. **[ran]**
8. **What I opened, and when.** Before step J had ended (22:52:12) I read the states of the jobs from `sacct` and `squeue`, the files of `provenance/` that step A and step C wrote, the two files of the rehearsal that section 7 shows, and the names of the files in `provenance/jobs/` and `provenance/versions/`. I opened no table and no log of a line. After step J I read the five files of `score/`, the log of step J, and, to write this report, the tables and summaries of the lines that section 6 names and the log of one line. **[ran]**
9. **The copy to project storage has two files of the rehearsal.** The specification leaves out `index/`, `rehearsal/`, and the folders named `rehearsal`. `genome/rehearsal.read_names.txt` and `genome/rehearsal.supporting.sam` are in no such folder, so they were copied (section 13). They are of ISO1, which is development data. **[ran]**
10. **Nothing was deleted.** The two indexes and the folders of the rehearsal are still on scratch. **[ran]**

No setting, cutoff, condition, read, or event was changed, before or after a table of this run existed. I chose no setting from a table. **[ran]**

## 12. What was not done, and the search for gene names

- **No gene was looked up.** I searched for no gene anywhere: not in a list of known retrogenes, not in FlyBase, not in the paper of Tan et al., and not on the web. A gene in this report is one that a file of `score/` names, and those are the genes of `assay_events.tsv`. I say of no gene that it has or lacks a copy. **[ran]**
- **Nothing was compared with the panel of Bai et al.,** and I did not open `docs/dev/truth-sets/bai-panel-curation/`. **[ran]**
- **No tracked file was modified,** and no command of the specification failed. **[ran]**
- **No line was scored alone, and no count of a line was reported before step J.** **[ran]**
- **No FASTQ, BAM, or SAM file, no evidence table, no records table, and no list of read names is in this folder,** and no table of the folder has a column of read names. The script that put the folder together read the names of all reads in the evidence of the nine lines and of the rehearsal (`genome/<line>.read_names.txt`) and found none of them among the words of the folder. **[ran]**
- **No table with a row for a gene or an intron is in this folder but the five files of `score/`.** **[ran]**

**The search for gene names.** Every gene of the annotation has an identifier that begins with `Dmel` and an underscore. The command below was run in the folder as it is committed. The pattern is written with brackets, so that the command itself does not match: **[ran]**

```sh
grep -rc 'Dmel[_]' docs/dev/run-reports/019 | grep -v ':0$' | sort
```

What it found, as the number of lines of each file that have the pattern: **[ran]**

<!--SEARCH-->

So the pattern occurs in four of the five files of `score/` and in this report, and nowhere else. `score/tan-2016.summary.json` has no line with it. The script that put the folder together also read every identifier that the pattern begins: each of them is one of the eleven genes of the ten events, as `score/tan-2016.events.tsv` and `score/tan-2016.genes.tsv` name them. **[ran]**

## 13. What stays on the cluster, and the copy on project storage

**The copy.** The work directory was copied to `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019/` without `index/`, `rehearsal/`, and the folders named `rehearsal`, by a job of its own after step J (`provenance/scripts/copy_to_project.sbatch`). Every file was copied whole with `cp`, and the SHA-256 and the size of every copy are those of its source. The manifest of the copy is `copy-manifest.tsv` in this folder: the path under `work/`, the bytes, the lines (`.` for a BAM file), and the SHA-256 at the source and at the copy. No attempt was moved aside, since no line was started again. **[ran]**

<!--INCLUDE:copy-->

**What stays, and is not in this folder** (<!--LEFT_COUNT-->): `left-on-cluster.tsv` lists every file of `work/` whose content is not in this folder, with its path on scratch, its size, its line count, its SHA-256, and the path of its copy on project storage, or `.` where it has none. By folder: **[ran]**

<!--LEFT_TABLE-->

- **The tables that have a row for a gene or an intron stay there, whatever their size:** `<line>.genome_support.tsv` and `<line>.genome_intron_support.tsv`, the tables of `junction/<line>/<line>.aligned` for introns and genes, `<line>.between_genes.introns.tsv` and `<line>.between_genes.gene_pairs.tsv`, and `<line>.junction_support.tsv` of step E. **[ran]**
- `<line>.aligned.breakdown.tsv` and `<line>.aligned.gaps.tsv` of step G have no row for a gene, and the deliverables do not list them, so they stay there too. **[ran]**
- **The files with read names stay there:** the BAM and SAM files, the evidence tables, the records tables, the distances tables, and the lists of read names. **[ran]**
- The two environments, the package files of conda, and my job folder are on scratch beside `work/` and are not listed. Scratch is purged after 30 days. **[ran]**

## 14. The files of this folder

- `019-report.md`, this report. **[ran]**
- `score/`: the five files of `score.py`, as it wrote them. **[ran]**
- For each of the nine lines, the tables that count and name no gene, under the paths that they have in `work/`: `bam/<line>/reads_in.tsv` and the flagstat files of step D, `evidence/<line>/<line>.junction_evidence.summary.json`, `genome/<line>/<line>.genome_evidence.summary.json`, `junction/<line>/<line>.aligned.conditions.tsv`, `<line>.aligned.kinds.tsv`, `<line>.aligned.summary.json`, and `<line>.records.summary.json`, and `compare/<line>/<line>.between_genes.summary.json` and `<line>.distances.summary.json`. **[ran]**
- `rehearsal/check.json`, `rehearsal/tables/preflight.lines.tsv` and `preflight.runs.tsv`, and `bam/rehearsal/reads_in.tsv`. **[ran]**
- `provenance/`: the files of steps A and C, `versions/`, `jobs/`, `scripts/` (the job scripts and every script of mine), `sacct.tsv` and `sacct.maxrss.tsv`, the job numbers of both submissions, `environment/`, `slurm/`, and `report/` with the template of this report. **[ran]**
- `copy-manifest.tsv`, `left-on-cluster.tsv`, and `files.sha256` over everything in the folder but itself. **[ran]**
