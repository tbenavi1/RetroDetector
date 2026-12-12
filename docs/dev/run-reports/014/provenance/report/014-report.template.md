# Run report 014: the review agent's draw of run 012, molecule by molecule

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/014-the-review-agents-draw-of-run-012.md`

**All of it ran: part L (steps A and B), step C, and step D.** Every input was verified first, and no step stopped. **[ran]**

**This run measures no accuracy and decides nothing.** Nobody knows where these reads came from, and the script assigns no origin to a molecule. It aligned nothing: it read tables and alignments that runs 001, 006, 009, 010, and 012 made. No condition is chosen from it. **[read]** (the specification)

**No gene was looked up, and no read of Tan et al. was touched** (section 3). **[ran]**

**The twelve of the draw, the one joint failure, and the two targeted introns are three things, and stay apart in this report.** Step D, the joint intron on the pairs of ISO1, is a fourth and is apart from all three. **[read]** (the specification)

Commit: `d1b647c4a9cf2922e2da761988fcf4003790d82a` on `dev`, the merge of pull request 53, in a new clone. It contains the specification, `docs/dev/run-specs/014/inspect_draw.py`, and `docs/dev/run-specs/014/draw.tsv` (pull request 52, merged as `874b62b`), and run report 013 (pull request 53). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. Anything surprising, and the results in short

<!--INCLUDE:short-->

## 2. Code, tools, and environment

- Commit `d1b647c4a9cf2922e2da761988fcf4003790d82a` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run014/RetroDetector`. `git log` of the clone has the merges of pull requests 52 (`874b62b`) and 53 (`d1b647c`). **[ran]**
- The checkout was clean before and after: `git status --porcelain` printed nothing in the setup job and after each of the four jobs, and no ignored file was in it either (`provenance/environment/versions.txt`, and the `*.checkout-status.*` and `*.checkout-ignored.*` files of `provenance/run-logs/`, which are empty). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16, and samtools 1.16.1 in an environment of its own, as in run 012. The package `retrodetector` is not installed: the script reads it from the checkout. **[ran]**
- `samtools --version` says `samtools 1.16.1` and `Using htslib 1.21`, as in run 012, whose environment was made by the same command. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job. The commands of the specification ran as `python`, without `-I`, so the second setting held and nothing was written into the checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. No gene was looked up, and no read of Tan et al. was touched

- **[ran]** **No gene was looked up.** I searched for no gene of the draw anywhere: not in a list of retrogenes, not in FlyBase, not in the literature, not in the panel of Bai et al., and not on the web. I did not open `docs/dev/truth-sets/bai-panel-curation/`. A gene in this report is the name that `draw.tsv` gives it, and what is said of an intron comes from the tables and records of this run. The script of this report prints those names and reads nothing about them.
- **[ran]** **No read of Tan et al. was touched.** No job and no command of mine in this run read a file of run 008 or anything under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The paths that the jobs read are those of section 5 and the checkout, and the job scripts name no other.
- **[ran]** **Nothing was aligned.** The run called `samtools view` on two alignment files that exist, and the script of the specification.
- **[ran]** **No base of a read is in this report or its folder, and no read name but those of the examples.** The script that put the folder together checks both (section 6, point 9).

## 4. Commands, Slurm scripts, and jobs

<!--INCLUDE:jobs-->

`MaxRSS` of `sacct` is that of the whole batch step, and holds the file cache of the job where a job takes checksums of large files. The memory of a command is the number of `/usr/bin/time` in section 12. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

How the jobs were submitted, from the login node. The three jobs of the steps waited for the job of the checks: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes hpc/scripts/checks.sbatch)
PL=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes hpc/scripts/part_L.sbatch)
SC=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes hpc/scripts/step_C.sbatch)
SD=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes hpc/scripts/step_D.sbatch)
```

Every job script reads `provenance/scripts/common.sh` first, which sets `C`, the names of the inputs, and the `PATH`, and goes to the run directory `/scratch/rranallo-benavidez/retrodetector-work/run014/work`, which was new: **[ran]**

<!--FILE:hpc/scripts/common.sh-->

`provenance/scripts/checks.sbatch`, whole. The lines of the specification are between the two marks: **[ran]**

<!--FILE:hpc/scripts/checks.sbatch-->

`provenance/scripts/part_L.sbatch`, steps A and B: **[ran]**

<!--FILE:hpc/scripts/part_L.sbatch-->

`provenance/scripts/step_C.sbatch`, step C in a job script of its own: **[ran]**

<!--FILE:hpc/scripts/step_C.sbatch-->

`provenance/scripts/step_D.sbatch`, step D in a job script of its own: **[ran]**

<!--FILE:hpc/scripts/step_D.sbatch-->

## 5. Every input, verified first

All checks ran in a job of their own. The jobs of part L, step C, and step D started only after it had ended without an error. A file of part L that was gone or differed would have ended that job, and nothing else would have run. A file of part S that was gone or differed would have been written down, and steps C and D would have ended at their first line while part L ran. **[ran]**

<!--INCLUDE:checks-->

No input was missing, and none differs. The files of run 001 go from scratch on or after Friday 8 January 2027, and those of runs 006, 009, and 010 on or after 15 January, as the specification says. This run ran on 11 December 2026. **[read]** (the specification)

## 6. Deviations from the specification, and additions

1. **[ran]** **Five jobs.** The setup, the checks of the inputs, part L (steps A and B), step C, and step D. Steps C and D each have a job script of their own, as the specification asks. The three jobs of the steps ran at the same time: they read the same inputs, change none, and write files of different names.
2. **[ran]** **`/usr/bin/time -v` is around every `samtools` and every `python` command,** each side of a pipe with a record of its own.
3. **[ran]** **The standard error of each `python` command is kept in a file of `logs/` and printed.** The `|| code=$?` after a command is for that: the job prints the file and then ends with the status of the command if it is not 0. None was.
4. **[ran]** **The report of run 001 has no `files.sha256`.** Its `provenance/counts/merged_bams.sha256`, which gives the checksum of `TX_BAM`, is a tracked file of a clean checkout, and the job of the checks wrote that down. The reports of runs 006, 009, 010, 012, and 013 were each checked against their own `files.sha256`, which the specification asks for run 012 alone.
5. **[ran]** **"In the report, whole."** The tables that the specification asks for are in this folder whole, as the script wrote them. In this document the lines of `sites`, `candidates`, `patterns`, `kinds`, `placement`, and `row_pairs` are all shown, intron by intron and not as one table each. The examples and their records are shown without the column `cigar`: the transcript record of a long read has a CIGAR of up to 833 characters here, and `at_the_junction` is the part of it that the specification asks about. `inspect.summary.json` is in the folder, and its numbers are in the tables of sections 7 to 11.
6. **[ran]** **Two words of this report have a number behind them, which I chose.** "One pattern holds most molecules" means more than half of the molecules of the intron. "Nearly every molecule" means nine in ten or more. Neither is a setting of the run, and neither changes a table.
7. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The checkout, the two environments, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run014/`, as in the runs before. Everything that a step wrote is under `work/`.
8. **[ran]** **What I read outside the directories of rule 7.** To write the job scripts and the scripts of this report I read my own scripts of runs 012 and 013 (their `hpc/` folders, which are no work directories). The script of this report reads `docs/dev/run-reports/013/compare/rule.introns.tsv` in the checkout for one line of section 11, and counts no support of run 013 itself.
9. **[ran]** **Checks of the folder, as additions.** The script that puts the folder together refuses a BAM or SAM file, a table of records of run 012, and a table of molecules. It refuses a table with read names other than the three tables of examples of each part, any read name that is not one of the examples, and any stretch of twenty or more letters of `A`, `C`, `G`, `T`, and `N`. It checks that every table has the `selection`, the `stratum`, and the line of the draw.
10. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.

## 7. Steps A and B, part L: the twelve of the draw

<!--INCLUDE:L_printed-->

### What is known beforehand, part L

<!--INCLUDE:L_known-->

### The twelve introns of the draw

Three from each of four strata. Three introns of a stratum of 22, 12, 8, or 13 give no rate. **[read]** (the specification)

<!--INCLUDE:L_draw-->

## 8. Part L: the one joint failure

The one intron that only the two parts of the condition together take. It is no part of the draw of twelve. **[read]** (the specification)

<!--INCLUDE:L_joint-->

## 9. Part L: the two targeted introns

**These two were chosen for what was already seen of them, and say nothing about how often anything happens.** **[read]** (the specification)

<!--INCLUDE:L_targeted-->

A molecule that is not direct at the drawn intron and also meets the direct criterion at a candidate has a record that meets the direct criterion at that other annotated junction. That says nothing about where the molecule came from, and nothing yet about a copy. **[read]** (the specification)

## 10. Step C, part S: the three introns that are also lost on the pairs of ISO1

One intron of the draw (`CG40196`) and the two targeted ones. A molecule is a pair here, and either mate can give its class. **The tables of this step are of the rows of run 010,** the baseline that run 012 counted, and not of the rows of run 013. **[read]** (the specification)

<!--INCLUDE:C_known-->

<!--INCLUDE:C_introns-->

### What run 013 changed at the three introns

<!--INCLUDE:C_changed-->

## 11. Step D, apart from the three groups: the joint intron on the pairs of ISO1

**This is one more targeted comparison, added after run 013, and apart from the three introns of step C.** The intron of line 669 loses its call on the pairs in another way than on the long reads. The tables of this step are of the rows of run 010. **[read]** (the specification)

<!--INCLUDE:D_known-->

<!--INCLUDE:D_intron-->

### Beside the same intron in part L, within each sample

<!--INCLUDE:D_beside-->

### What run 013 changed at this intron

<!--INCLUDE:D_changed-->

## 12. Step E: resources

<!--INCLUDE:times-->

## 13. Which of the things known beforehand hold

<!--INCLUDE:known-->

## 14. Known limits

- **[read]** No truth. A molecule that is not direct at the drawn intron and also meets the direct criterion at a candidate says nothing about where it came from. (the specification)
- **[read]** Fifteen introns, of which two were chosen. Three from a stratum of 22 give no rate. (the specification)
- **[read]** The classes go by the transcript record at the junction. Two transcripts of a gene, or the two mates of a pair, can give one molecule two classes at one intron, and the first in the order of the script counts. Direct evidence comes first. (the specification)
- **[read]** A site is an annotated intron of the gene that has rows. An annotated intron without a supporting record is not in the tables, and an intron that is not annotated cannot be a site at all. The 50 bases are for finding sites, and are no claim about how far a junction can shift. (the specification)
- **[read]** A molecule that is direct at two candidates is counted at each, and once among the distinct molecules. The run does not say which of the two it supports. (the specification)
- **[read]** The gap of a pattern is the longest deletion or skip that touches either of the two bases. It is not a distance to another junction. (the specification)
- **[read]** The examples show the records of at most five molecules for an intron. Step B gives spans, and makes no statement on whether a read continues beside a place. (the specification)
- **[read]** Part S is of the rows of run 010, before the short-probe change. (the specification)
- **[inferred]** The sentences of this report on the examples are made by a script from the two tables of records. They count records, contigs, strands, and spans of read bases, and compare strings of `at_the_junction`. They are no reading of what a molecule is.

## 15. Files

In `docs/dev/run-reports/014/`: **[ran]**

| Path | What it is |
|---|---|
| `014-report.md` | This report |
| `long/inspect.sites.tsv`, `.candidates.tsv`, `.patterns.tsv`, `.kinds.tsv`, `.placement.tsv`, `.row_pairs.tsv`, `.examples.tsv`, `.transcript_records.tsv`, `.genome_records.tsv`, `.summary.json` | Part L, steps A and B |
| `short/inspect.` and the same ten endings, and `short/inspect.changed_rows.tsv` | Step C |
| `short/joint.` and the same ten endings, and `short/joint.changed_rows.tsv` | Step D |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of the three tables that stay on scratch |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package lists of the two environments |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

Every table of the three parts has the `selection`, the `stratum`, and the line of the draw. No BAM or SAM file and no table of records of run 012 is in the folder. **[ran]**

The tables that stay on scratch, <!--LEFT_COUNT--> (`left-on-cluster.tsv`): `inspect.molecules.tsv` of each part and `joint.molecules.tsv` of step D. They hold the read names of every molecule of their introns: **[ran]**

<!--LEFT_TABLE-->

Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these three files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
