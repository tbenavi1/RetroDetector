# Run report 011: where the readings of run 006 lie

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/011-where-the-readings-of-run-006-lie.md`

Commit: `8553f73954b99308d33d52514155b5db2a2db97f` on `dev`, the merge of pull request 43, in a new clone. The merge of pull request 42 (`b8feceefb1f6a09be781609eb73fa5f64ac3517c`) is an ancestor of it, and the clone holds the specification, `docs/dev/benchmarks/reading_places.py`, and `docs/dev/run-specs/011/readings_check.py`. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

**No check ended the job script, and no row falls out of the annotation.** The checksum checks and steps A to C ran once each, in the order of the specification, in one job on one core. The three tables of step A are the committed ones byte for byte, the five files of step B are those of run 006 byte for byte, the four checks of `readings_check.py` hold, and in step C no row is without its transcript in the annotation, has another gene there, or has another intron. So the notice that the specification asks for at the top, when more than one row in a hundred falls out, is not needed. **[ran]**

**This run measures no accuracy and changes no call.** It read tables that exist and aligned nothing. It touched no read of Tan et al., compared nothing with the panel of Bai et al., opened nothing of `docs/dev/truth-sets/bai-panel-curation/`, and I looked up no gene of the output in any list. **[ran]**

A gene at a place is not thereby a paralog, and where bases lie is not where a read came from. Neither the class of run 003 nor the category of run 006 is truth. **[read]** (the specification)

## 1. What the run found, in short

<!--INCLUDE:answers-->

## 2. Code, tools, and environment

- Commit `8553f73954b99308d33d52514155b5db2a2db97f` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, after the main job, and after the two added jobs (`tracked changes: []` below, and the three `*checkout-status*` files of `provenance/run-logs/` are empty). **[ran]**
- A fresh environment with Python and nothing else: `conda create --override-channels -c conda-forge python=3.12`. Python 3.12.16. The package is not installed in it, as the specification allows, and the setup job says so. **[ran]**
- GNU time 1.9, GNU coreutils 8.32, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package list of the environment is in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. Commands and jobs

The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run011/work`, which was new. The names are those of the specification's table of inputs, and `provenance/scripts/common.sh` sets them. The job scripts are in `provenance/scripts/`, and their output in `provenance/slurm/`. **[ran]**

<!--INCLUDE:jobs-->

The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

The start of the job script, after `common.sh`, as the specification gives it (`provenance/scripts/main.sbatch`): **[ran]**

```sh
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs
R3=$C/docs/dev/run-reports/003
R6=$C/docs/dev/run-reports/006
mkdir -p opposed readings all
```

Step A, as it ran in job 41708682. `same` is a function of the job script that runs `cmp` on its two files and, when they differ, saves the first lines of `diff` and ends the script: **[ran]**

```sh
/usr/bin/time -v -o logs/A.reading_places.time \
python $B/reading_places.py --rows $R6/reads/probe50.opposed.tsv \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --out opposed/probe50
for end in rows.tsv introns.tsv summary.json; do
    same opposed/probe50.$end $B/opposed_readings/probe50.$end A
done
```

Step B: **[ran]**

```sh
/usr/bin/time -v -o logs/B.read_by_read.time \
python $S/006/read_by_read.py $R3/introns/ont_run001.junctions.tsv $E $G $ALL \
    readings/probe50 --all-readings
for end in junctions.tsv cross.tsv opposed.tsv for_review.tsv summary.json; do
    same readings/probe50.$end $R6/reads/probe50.$end B
done
/usr/bin/time -v -o logs/B.readings_check.time \
python $S/011/readings_check.py --readings readings/probe50.readings.tsv \
    --opposed $R6/reads/probe50.opposed.tsv --summary $R6/reads/probe50.summary.json \
    --out readings/check.json
/usr/bin/time -v -o logs/B.reading_places.time \
python $B/reading_places.py --rows readings/probe50.readings.tsv \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --group-by reading,examined,class_in_run_003 --out readings/places
```

Step C: **[ran]**

```sh
/usr/bin/time -v -o logs/C.reading_places.time \
python $B/reading_places.py --rows $ALL \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --out all/probe50
```

The two added jobs, which the specification does not ask for (section 5, deviation 4, and section 10): **[ran]**

```sh
/usr/bin/time -v -o logs/addition.rows_and_readings.time \
python $R/hpc/scripts/rows_and_readings.py all/probe50.rows.tsv readings/probe50.readings.tsv addition/rows_and_readings.tsv
/usr/bin/time -v -o logs/addition.readings_and_their_rows.time \
python $R/hpc/scripts/readings_and_their_rows.py all/probe50.rows.tsv readings/places.rows.tsv addition/readings_and_their_rows
```

## 4. The checksum checks of the inputs

The main job made these checks before step A, and would have ended if one had failed. **[ran]**

<!--INCLUDE:checks-->

## 5. Deviations from the specification

1. **The `cmp` commands are not under `/usr/bin/time -v`.** The specification says to run each command under it. Each of the five `python` commands is. The eight `cmp` commands and the `mkdir` are not: the job script records the seconds of each whole step instead (section 11), and the longest step took 24 seconds. **[ran]**
2. **`cmp` is wrapped in a function** of the job script, which saves the first forty lines of `diff` before it ends the script when two files differ. No two files differed, so it saved nothing. **[ran]**
3. **Two checks more than the specification names.** The line count of `ALL` (673,273, which the specification gives), and every file of run reports 003 and 006 in the checkout against the `files.sha256` of its report, since the steps read their tables from there. **[ran]**
4. **Two tabulations of my own,** in two jobs after the main job (41708725 and 41708742): the rows of step C by whether their read is a reading of step B, and the other rows of each reading. They read three tables that the main job wrote, change none of its files, decide nothing, and are in section 10 and in `addition/`. I added them because the tables of steps B and C look so different that a reader would ask why, and the summaries of the two steps cannot answer it. **[ran]**
5. **"In the report, whole."** The specification asks for `readings/check.json`, `readings/places.summary.json`, and `all/probe50.summary.json` in the report, whole. The three are in this folder as files, unchanged, and `check.json` is quoted in section 7 as well. The two summaries have 921 and 830 lines, and I did not paste them into this text. Sections 8 and 9 set out every count of their four lists by group. **[ran]**
6. **The memory asked for was far more than was used:** 48 GB for the main job. The largest `python` command used 1.3 GB by `/usr/bin/time`, and `sacct` gives 4.8 GB as `MaxRSS` of the whole batch step (section 3). I did not find out which command that was. The checksum of the 3.1 GB file `G` is among the commands that are not under `/usr/bin/time`. **[ran]**
7. Nothing else differs: the commands, their options, and their order are those of the specification, no command was run twice, and no file of the checkout was changed. **[ran]**

## 6. Step A: the opposed readings, made again

<!--INCLUDE:A-->

**The three files are the committed ones, byte for byte.** The cluster's copy of the annotation gives what was made outside the cluster. **[ran]**

## 7. Step B: every reading that run 006 compared

<!--INCLUDE:B_checks-->

## 8. Step B: where the readings lie

A reading is one read name at one junction, among the reads that run 003 examined. Its category in run 006 is that of its rows by an order, and its place is the place of the one row that `read_by_read.py` wrote for it (section 10 has the other rows). **[read]** (`docs/dev/run-specs/006/read_by_read.py`)

<!--INCLUDE:B-->

### The opposed readings of both groups together, beside step A

<!--INCLUDE:B_opposed-->

### The expectation of the specification

The specification guesses that the readings on which both rules say "elsewhere" lie mostly on another contig or far from the gene, and so differ from the opposed ones, which all lie within 100,000 bases. **[read]**

<!--INCLUDE:B_guess-->

**It is so for nine in ten of them, and not for the rest.** Of the readings on which both rules say "elsewhere", 90.5% (`all_examined`) and 94.7% (`capped`) lie on another contig or farther than 100,000 bases, and no opposed reading does. The other 9.5% and 5.3% lie within 100,000 bases of the intron, where every opposed reading lies. The summary gives the patterns of the readings on the contig of the gene at any distance, and not of those within 100,000 bases alone: of those on the contig, 13,783 of 15,878 (`all_examined`) and 3,204 of 4,204 (`capped`) have an exon of another gene under at least one base (the tables of patterns above). **[ran]** So the distance from the gene separates most of the readings that are the same from the opposed ones, and it does not separate all of them. This is a description of two sets of readings and no rule: no cutoff follows from it, and the specification says that none is chosen from this run. **[inferred]**

### The introns of the readings

<!--INCLUDE:B_introns-->

## 9. Step C: every row of the evidence, described

**This step compares no readings.** It has every row of every read of every junction with support. A read can have several rows with different categories, run 003 examined a part of the reads of 227 junctions, and the majority of a junction does not say what one read of it is. **[read]** (the specification)

<!--INCLUDE:C-->

## 10. Additions: rows beside readings

These two tabulations are mine, and the specification does not ask for them (section 5, deviation 4). They count and decide nothing. **[ran]**

<!--INCLUDE:addition-->

What follows from the three tables: **[inferred]**

- **Most rows of step C belong to few read names.** The reads that run 003 did not examine, at the 227 junctions where it stopped, have 12.4 rows for a read name at a junction, and the readings whose written row is `elsewhere` with both bases in exons of the gene have 30.6 rows `elsewhere` each. So a count of rows weighs those read names many times, and the tables of step C must not be read as shares of reads or of molecules. **[inferred]**
- For 98.9% of readings, every row in the selected category has the same annotation pattern. Of the 10,191 readings with several rows in that category, 2,002 (19.6%) have more than one pattern. Where the rows differ, all but 23 readings differ between places inside the gene itself. **[ran]**
- I did not look at what those junctions or genes are, and this run cannot say why a read name has thirty rows for one junction. **[ran]**

## 11. Wall time and peak memory

<!--INCLUDE:times-->

## 12. Anything surprising

1. **The whole run took under a minute.** The main job ran 54 seconds, of which steps A to C took 43. **[ran]**
2. **The rows of step C and the readings of step B give two different pictures, and both are right about what they count.** Nearly three in four rows `elsewhere` have both bases in exons of the gene itself, and about one in eighteen readings `elsewhere` does (section 1, point 6, and section 10). The specification says that step C is a description of rows and no comparison of readings. The size of the difference is what I did not expect. **[ran]**
3. **Some readings that are the same by both rules lie where the opposed ones lie.** 7,268 readings on which both rules say "elsewhere" lie within 100,000 bases of the intron (section 8). **[ran]**
4. **The 627 introns of step B are the 615 and the 12 of step C.** In the table of readings every intron has "every junction in the comparison", since that table holds only junctions of the comparison. In the table of all rows, 12 of those introns also have a junction that the comparison lacks, and so they are in none of the groups of the table of introns in section 9. **[inferred]** (615 + 12 = 627; I did not compare the two lists of introns line by line)
5. **`rows_whose_intron_differs_from_the_annotation` is `null` in the summaries of steps A and B, and 0 in that of step C.** The tables of readings have no columns for the intron, so there is nothing to compare, and the table of all rows has them. **[ran]** (the three summaries) and **[read]** (the description in `reading_places.py`)
6. Nothing failed, and no command printed a warning: the standard error of the main job holds only the trace of its commands. **[ran]**

## 13. Known limits

These are the limits that the specification states, and this run adds none of its own beyond section 10. **[read]**

- The annotation decides the names. A copy that the annotation has as a gene of its own shows as "exons of another gene", exactly as a neighboring paralog does, and this run cannot tell the two apart. **[read]**
- One probe distance, 50 bases, and one sample. **[read]**
- The reach of the transcript record is not joined here, and no cutoff is chosen from this run. **[read]**
- Where bases lie is not where a read came from. **[read]**
- No truth: the majority of run 003 is a label by at most 200 reads for a junction. **[read]**

## 14. The files of this folder, and what stays on the cluster

| Path | What |
|---|---|
| `011-report.md` | this report |
| `readings/check.json` | step B: what `readings_check.py` wrote |
| `readings/places.summary.json` | step B: the summary of the places of the 179,649 readings, whole |
| `readings/places.introns.tsv` | step B: one line for each of the 627 introns (79,231 bytes) |
| `all/probe50.summary.json` | step C: the summary of the places of the 673,272 rows, whole |
| `all/probe50.introns.tsv` | step C: one line for each of the 1,413 introns (171,888 bytes) |
| `addition/` | the four small tables of my two tabulations (section 10) |
| `left-on-cluster.tsv` | path, size, line count, and SHA-256 of the three tables of rows that stay on the cluster |
| `files.sha256` | SHA-256 of every file of this folder but itself |
| `provenance/scripts/` | the job scripts, the two added scripts, and the scripts that made this report |
| `provenance/slurm/` | standard output and standard error of every job |
| `provenance/run-logs/`, `provenance/time/` | the checks, the comparisons, and the records of `/usr/bin/time -v` |
| `provenance/environment/` | versions and the package list |
| `provenance/report/` | the template of this report and the generated tables |
| `provenance/jobids.txt`, `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv` | the jobs |

Both tables of introns are under 5 MB and are in the folder. **[ran]**

The three files of step A (`opposed/probe50.rows.tsv`, `.introns.tsv`, `.summary.json`) and the five files of step B that run 006 also has are not in this folder: they are byte for byte the files at `docs/dev/benchmarks/opposed_readings/` and `docs/dev/run-reports/006/reads/` (sections 6 and 7). **[ran]**

The repository's `.gitignore` leaves out folders named `logs`, so the logs of the run are under `provenance/run-logs/` and `provenance/time/`. **[read]**

What stays on the cluster (<!--LEFT_COUNT-->), from `left-on-cluster.tsv`: **[ran]**

<!--LEFT_TABLE-->

The run directory holds 240 MB, and with the environment, the package cache, and the clone the run has 1.3 GB on scratch (`du -sh`). **[ran]** Scratch is purged on Fridays of files older than 30 days, so the first purge that can take these files is that of Friday 15 January 2027. **[inferred]** (from the cluster's policy as I have it noted)
