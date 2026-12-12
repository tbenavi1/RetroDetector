# Run report 015: one stretch without a gap at the junction

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 12 December 2026
Specification: `docs/dev/run-specs/015-one-stretch-without-a-gap-at-the-junction.md`

**All of it ran: part L (steps A and B) and part S (steps C, D, and E).** The inputs were verified first, and no step stopped. `same_as_run_012.py` ran four times and stopped in none. **[ran]**

**This run measures no accuracy, changes no call, and chooses nothing.** It aligned nothing. Nobody knows where these reads came from. A junction that loses its call under a rule is not thereby shown to be wrong, and one that keeps it is not shown to be right. The condition for Tan et al. is not chosen from this run alone. **[read]** (the specification)

**No gene was looked up, and no read of Tan et al. was touched** (section 3). **[ran]**

**The two samples are two technologies and are not compared with each other.** Part L is the long reads of run 001, and part S the pairs of ISO1. No molecule of one is paired with a molecule of the other. **[read]** (the specification)

Commit: `6812005661447ece1b4d973fa024ca54192fd90a` on `dev`, the merge of pull request 56, in a new clone. It contains the specification, `docs/dev/run-specs/015/same_as_run_012.py`, `docs/dev/run-specs/015/introns_of_part_s.tsv`, and `docs/dev/benchmarks/aligned_at_junction.py` as merged, and run reports 013 and 014. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

How a pair counts, as the specification gives it: one row is one alignment record of one mate at one junction of one transcript, and a condition holds for a molecule at an intron when one row of it passes the whole condition and the genome stage does not leave that row out. **[read]** (the specification)

## 1. Anything surprising, and the results in short

<!--INCLUDE:surprising-->

<!--INCLUDE:short-->

## 2. Code, tools, and environment

- Commit `6812005661447ece1b4d973fa024ca54192fd90a` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run015/RetroDetector`, checked out at that commit, which was the head of `dev`. `git log` of the clone has the merges of pull requests 54 (`50d79b4`), 55 (`5b2fbf9`), and 56 (`6812005`). **[ran]**
- The checkout was clean when the jobs ran and after each: `git status --porcelain` printed nothing in the setup job and after each of the five jobs, and no ignored file was in it either (`provenance/environment/versions.txt`, and the `*.checkout-status.*` and `*.checkout-ignored.*` files of `provenance/run-logs/`, which are empty). Before the jobs I had written a folder of bytecode into it myself and removed it (section 6, point 9). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16, and samtools 1.16.1 in an environment of its own, as in runs 012 and 014. The package `retrodetector` is not installed: the scripts read it from the checkout. **[ran]**
- `samtools --version` says `samtools 1.16.1` and `Using htslib 1.21`, as in run 012, whose environment was made by the same command. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job. The commands of the specification ran as `python`, without `-I`, so the second setting held and nothing was written into the checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. No gene was looked up, and no read of Tan et al. was touched

- **[ran]** **No gene was looked up.** I searched for no gene anywhere: not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web. Nothing was compared with the panel of Bai et al., and I did not open `docs/dev/truth-sets/bai-panel-curation/`. A gene in this report is the name that a table of this run gives it. The genes that lose their last call are given as counts, and their names are in `aligned.genes.tsv` of each step, where the script of the checkout wrote them.
- **[ran]** **No read of Tan et al. was touched.** No job and no command of mine in this run read a file of run 008 or anything under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The paths that the jobs read are those of section 5 and the checkout, and the job scripts name no other.
- **[ran]** **Nothing was aligned.** The run called `samtools view` on two alignment files that exist, and the two scripts of the checkout.
- **[ran]** **No setting was chosen from a table of this run.** The conditions and the K are those of the specification, and every command ran once.
- **[ran]** **No read name is in this report or its folder.** The two records tables stay on scratch. The script that put the folder together checks that no table has a column of read names and that no read name of the two records tables is anywhere in the folder (section 6, point 8).

## 4. Commands, Slurm scripts, and jobs

<!--INCLUDE:jobs-->

`MaxRSS` of `sacct` is that of the whole batch step, and holds the file cache of the job where a job takes checksums of large files. The memory of a command is the number of `/usr/bin/time` in section 12. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

How the jobs were submitted, from the login node. Part L and step C waited for the job of the checks, step D for step C, and step E for steps C and D: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K0=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes hpc/scripts/checks.sbatch)
PL=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/part_L.sbatch)
SC=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/step_C.sbatch)
SD=$(sbatch --parsable --dependency=afterok:$SC --kill-on-invalid-dep=yes hpc/scripts/step_D.sbatch)
SE=$(sbatch --parsable --dependency=afterok:$SC:$SD --kill-on-invalid-dep=yes hpc/scripts/step_E.sbatch)
```

Every job script reads `provenance/scripts/common.sh` first, which sets `C`, the names of the inputs, and the `PATH`, and goes to the run directory `/scratch/rranallo-benavidez/retrodetector-work/run015/work`, which was new. Then come the lines with which the specification says every job script starts: **[ran]**

<!--FILE:hpc/scripts/common.sh-->

`provenance/scripts/checks.sbatch`, whole. The lines of the specification are between the two marks: **[ran]**

<!--FILE:hpc/scripts/checks.sbatch-->

`provenance/scripts/part_L.sbatch`, steps A and B: **[ran]**

<!--FILE:hpc/scripts/part_L.sbatch-->

`provenance/scripts/step_C.sbatch`, step C: **[ran]**

<!--FILE:hpc/scripts/step_C.sbatch-->

`provenance/scripts/step_D.sbatch`, step D: **[ran]**

<!--FILE:hpc/scripts/step_D.sbatch-->

`provenance/scripts/step_E.sbatch`, step E. Its third command is the last line of the job, with nothing behind it: **[ran]**

<!--FILE:hpc/scripts/step_E.sbatch-->

## 5. The inputs, verified first

All checks ran in a job of their own, before anything else. Part L and step C started only after it had ended without an error. A report that did not hold, or a file of part L that was gone or differed, would have ended that job, and nothing else would have run. A file of part S that was gone or differed would have been written down, the step that needs it would have been left out, and the rest would have run. **[ran]**

<!--INCLUDE:checks-->

No input was missing, and none differs. The files of run 001 on scratch are purged on or after Friday 8 January 2027, and those of runs 006 and 009 on or after 15 January, as the specification says. This run ran on 12 December 2026, before both. **[read]** (the specification, and the date of the jobs)

## 6. Deviations from the specification, and additions

1. **[ran]** **Six jobs.** The setup, the checks of the inputs, part L (steps A and B), step C, step D, and step E. Part L and step C ran after the checks, step D after step C, and step E after steps C and D, each with `--dependency=afterok`.
2. **[ran]** **Two cores for each job,** where the specification says that one is enough: steps A and C are a pipe of `samtools view` and `python`, which are two processes. No command has an option for threads.
3. **[ran]** **`/usr/bin/time -v` is around every `samtools` and every `python` command,** each side of a pipe with a record of its own.
4. **[ran]** **The standard output and standard error of each `python` command are kept in files of `logs/` and printed.** The `|| code=$?` after a command is for that: the job prints the files and then ends with the status of the command if it is not 0. None was. **The third command of step E has nothing behind it:** it is the last line of the job, its output goes into two files, and a `trap` prints them when the job ends, whatever its status.
5. **[ran]** **The checksum of the first fourteen columns is computed twice** in steps A and C: once to write it into `logs/`, and then in the line of the specification that tests it.
6. **[ran]** **The checks of the inputs go further than the specification asks.** The report of run 006 was checked against its `files.sha256` too, since its `left-on-cluster.tsv` gives the checksum of `E`. The report of run 001 has no `files.sha256`: its `provenance/counts/merged_bams.sha256`, which gives the checksum of `TX_BAM`, is a tracked file of a clean checkout, and the job of the checks wrote that down. The job also checked that the two checksums of the job scripts are those that run reports 012 and 013 give for their records tables. The files of part S were checked in three groups, by the step that needs them, so that one missing file would leave out its step alone.
7. **[ran]** **"In the report, whole."** The tables that the specification asks for are in this folder whole, as the script wrote them. In this document they are shown as the specification asks to state them. Where a table of one intron from `aligned.intron_gaps.tsv` has more than 30 lines, the 30 with the most rows are shown, and the rest is in the folder. `aligned.gaps.tsv` is shown by side, by what ends the run, by length, and by run, and not line by line.
8. **[ran]** **Checks of the folder, as additions.** The script that puts the folder together refuses a BAM or SAM file and a records table. It refuses any table with a column `read_name`, any read name of the two records tables anywhere in the folder, and any stretch of twenty or more letters of `A`, `C`, `G`, `T`, and `N`. It copies a table of introns or of junctions only if it is under 5,000,000 bytes, which is how I took "under 5 MB".
9. **[ran]** **A folder of bytecode that I wrote into the checkout, and removed.** Before the jobs I ran `python3 docs/dev/benchmarks/aligned_at_junction.py compare --help` on the login node to read its options, without `PYTHONDONTWRITEBYTECODE`. That wrote `src/retrodetector/__pycache__/` with two files, which git ignores. I removed the folder. No tracked file changed, `git status --porcelain --ignored` printed nothing afterwards, and the setup job, which ran after it, recorded a clean checkout without an ignored file.
10. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The checkout, the two environments, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run015/`, as in the runs before. Everything that a step wrote is under `work/`.
11. **[ran]** **What I read outside the directories of rule 5.** To write the job scripts and the scripts of this report I read my own scripts of run 014 (its `hpc/` folder, which is no work directory), and the records of `/usr/bin/time` in run report 012, to ask for enough memory.
12. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.

## 7. Step A, part L: what every record does at its junction

<!--INCLUDE:A_printed-->

The first fourteen columns of `long/records.tsv` are the table of run 012: the checksum is the one that the specification gives, `70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c`, and step B started. **[ran]**

## 8. Step B, part L: the conditions, the breakdown, and the introns of the draw

### What the commands printed

<!--INCLUDE:B_printed-->

<!--INCLUDE:L_known-->

### The ten rules

<!--INCLUDE:L_rules-->

For `gapless_K` above 1 the specification offers no number, so there is nothing to set these beside. **[read]** (the specification)

<!--INCLUDE:L_beyond-->

### The breakdown

<!--INCLUDE:L_breakdown-->

### The gaps

<!--INCLUDE:L_gaps-->

The run counts gaps and does not say whether a gap comes from the molecule, from an error of the read, or from where the aligner placed it. **[read]** (the specification)

### The fifteen introns of the draw

**The twelve of the draw, the one joint failure, and the two targeted introns are three groups, and stay apart.** The classes are for a K of 5. **[read]** (the specification)

<!--INCLUDE:L_listed-->

### The sites of run report 014

<!--INCLUDE:L_sites-->

Run 014 found the same molecules at the forms of `CG2033`. The table adds how many each form keeps under each rule, and nothing on which form a molecule came from. **[read]** (the specification, and run report 014)

## 9. Step C, part S: what every record does at its junction

<!--INCLUDE:C_printed-->

The first fourteen columns of `short/records.tsv` are the table of runs 012 and 013: the checksum is the one that the specification gives, `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763`, and steps D and E started. **[ran]**

## 10. Step D, part S on the rows of run 010, which run 012 counted

**This step reproduces run 012.** Its ten rules are in one table here, and the rest of what step B asks for is given from step E. **[read]** (the specification)

<!--INCLUDE:D_printed-->

<!--INCLUDE:D_known-->

<!--INCLUDE:D_rules-->

## 11. Step E, part S on the rows of run 013, as the genome stage decides today

**This step is the main result for the pairs, and the one that goes with the package as it is.** **[read]** (the specification)

### What the first two commands printed

<!--INCLUDE:E_printed-->

The report of run 013 has no intron table of the comparison, and the script says that it did not compare one. **[ran]**

<!--INCLUDE:E_known-->

### The third command: the prediction for steps D and E

<!--INCLUDE:E_third_printed-->

<!--INCLUDE:third-->

### The ten rules

<!--INCLUDE:E_rules-->

<!--INCLUDE:E_beyond-->

### The breakdown

<!--INCLUDE:E_breakdown-->

### The gaps

<!--INCLUDE:E_gaps-->

### The four introns of the draw that have rows on the pairs

The three of step C of run 014 and the joint intron of its step D, in the groups of the draw, which stay apart. **[read]** (the specification)

<!--INCLUDE:E_listed-->

### The sites of run report 014, and the joint intron

<!--INCLUDE:E_sites-->

### Step E beside step D

<!--INCLUDE:E_less_D-->

## 12. Step F: resources

<!--INCLUDE:times-->

## 13. Known limits

- **[read]** No truth. A rule that leaves fewer calls is not more right for that. (the specification)
- **[read]** A gap in an alignment can come from the molecule, from an error of the read, or from where the aligner placed it. The run counts gaps and does not say which. (the specification)
- **[read]** `gapless_K` allows substitutions. It asks nothing of the bases themselves. (the specification)
- **[read]** The K are seven values. Nothing between them and nothing above 10 is measured, and the window of the evidence stage stays at ten bases. (the specification)
- **[read]** The classes of the breakdown are for a K of 5 and are tested in one order: a row that is crossed is `crossed` whatever else it does. A row has one class. (the specification)
- **[read]** The tables of gaps give lengths above 10 as `11+` and no length of clipped bases. The exact values are in the records tables on scratch. (the specification)
- **[read]** A row of the evidence stage covers ten transcript bases on each side, so an alignment that ends within ten bases of a junction has no row and is in no table. (the specification)
- **[read]** Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did. (the specification)
- **[read]** The conditions are applied after the genome stage, to its rows. A rule in the package would be applied at one place, and that place is not chosen here. (the specification)
- **[inferred]** The sentences of this report on a class that "holds the most" are made by a script from the tables. They say which count is the largest and whether it is more than half, and nothing on why.

## 14. Files

In `docs/dev/run-reports/015/`: **[ran]**

| Path | What it is |
|---|---|
| `015-report.md` | This report |
| `long/aligned.conditions.tsv`, `.breakdown.tsv`, `.gaps.tsv`, `.intron_breakdown.tsv`, `.intron_gaps.tsv`, `.genes.tsv`, `.kinds.tsv`, `.summary.json`, `.introns.tsv`, `.junctions.tsv` | Step B, part L |
| `short/aligned.` and the same ten endings | Step D, the rows of run 010 |
| `short/aligned.run013.` and the same ten endings | Step E, the rows of run 013 |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of the tables that stay on scratch |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package lists of the two environments |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

No BAM or SAM file and no records table is in the folder, and no table of it has a read name. **[ran]**

The tables that stay on scratch, <!--LEFT_COUNT--> (`left-on-cluster.tsv`). The two records tables hold the read names of every row: **[ran]**

<!--LEFT_TABLE-->

Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
