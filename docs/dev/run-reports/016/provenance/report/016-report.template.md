# Run report 016: the molecules that a flank takes away

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 12 December 2026
Specification: `docs/dev/run-specs/016-the-molecules-that-a-flank-takes-away.md`

**All of it ran: step A (part L, the long reads) and step B (part S, the pairs of ISO1 on the rows of run 013).** The inputs were verified first, and no step stopped. `lost_adds_up.py` ran twice and stopped in neither. **[ran]**

**This run measures no accuracy, changes no call, and chooses nothing.** It aligned nothing and read the records that run 015 wrote. Nobody knows where these reads came from. **[read]** (the specification)

**A break names no other boundary.** A gap of some length beside a junction does not show that a copy has another junction there, and this report proposes none. A break that recurs at an intron has more than one possible cause: the sequence of what the reads came from, a systematic error of the reads, a repeat, and where the aligner places a gap. The run tells none of them from another. **[read]** (the specification)

**No gene was looked up, and no read of Tan et al. was touched** (section 3). **[ran]**

**Each pair of rules is counted apart, and each sample apart.** The three pairs are never added: the same molecule can be lost in more than one of them. The two samples are two technologies and are not compared with each other. **[read]** (the specification)

Commit: `e4ded5947426d4551ff9ef831e07b1db40c071ca` on `dev`, the merge of pull request 61, in a new clone. It contains the specification, `docs/dev/run-specs/016/lost_adds_up.py`, and `docs/dev/benchmarks/aligned_at_junction.py` with `--lost` as merged, and run report 015. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

The words of the tables, as the script of the checkout defines them. A molecule is **lost** in a pair of rules when it counts under the first and not under the second. A **break** is a side of the junction where the stretch without a gap is shorter than K, with what ends it (`I`, `D`, or `N`), its length in full, and the run, which is the aligned bases before it. Read bases inserted between the two bases that meet at the junction are a break on the side `junction` with a run of 0. `left` and `right` are on the transcript. The **top break** of an intron is the one that the most lost molecules have, and its **share** is `with_top` over `lost`. **[read]** (`docs/dev/benchmarks/aligned_at_junction.py`)

## 1. Anything surprising, and the results in short

<!--INCLUDE:surprising-->

## 2. Code, tools, and environment

- Commit `e4ded5947426d4551ff9ef831e07b1db40c071ca` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run016/RetroDetector`, checked out at that commit, which was the head of `dev`. `git log` of the clone has the merges of pull requests 60 (`e1867c1`) and 61 (`e4ded59`). **[ran]**
- The checkout was clean before and after: `git status --porcelain` printed nothing in the setup job and after each of the three jobs, and no ignored file was in it either (`provenance/environment/versions.txt`, and the `*.checkout-status.*` and `*.checkout-ignored.*` files of `provenance/run-logs/`, which are empty). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16. samtools is not needed and was not installed. The package `retrodetector` is not installed: the scripts read it from the checkout. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job. The commands of the specification ran as `python`, without `-I`, so the second setting held and nothing was written into the checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. No gene was looked up, and no read of Tan et al. was touched

- **[ran]** **No gene was looked up.** I searched for no gene anywhere: not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web. Nothing was compared with the panel of Bai et al., and I did not open `docs/dev/truth-sets/bai-panel-curation/`. A gene in this report is the name that a table of this run gives it.
- **[ran]** **No boundary is named.** A break is given as the table gives it: its side, what ends the run, its length, and the run. This report says of no intron that its annotation is wrong or that its copy differs, and names no form of an intron as the copied one.
- **[ran]** **No read of Tan et al. was touched.** No job and no command of mine in this run read a file of run 008 or anything under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The paths that the jobs read are those of section 5 and the checkout, and the job scripts name no other.
- **[ran]** **Nothing was aligned, and no records table was made again.** The two steps read the two records tables that run 015 left on scratch, after their checksums were verified.
- **[ran]** **No setting was chosen from a table of this run.** The pairs of rules and the K are those of the specification, and every command ran once.
- **[ran]** **No read name is in this report or its folder.** The script that put the folder together checks that no table has a column of read names and that no read name of the two records tables is anywhere in the folder (section 6, point 6).

## 4. Commands, Slurm scripts, and jobs

<!--INCLUDE:jobs-->

`MaxRSS` of `sacct` is that of the whole batch step, and holds the file cache of the job where a job takes checksums of large files. The memory of a command is the number of `/usr/bin/time` in section 9. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

How the jobs were submitted, from the login node. Steps A and B waited for the job of the checks: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K0=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes hpc/scripts/checks.sbatch)
SA=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/step_A.sbatch)
SB=$(sbatch --parsable --dependency=afterok:$K0 --kill-on-invalid-dep=yes hpc/scripts/step_B.sbatch)
```

Every job script reads `provenance/scripts/common.sh` first, which sets `C`, the names of the inputs, and the `PATH`, and goes to the run directory `/scratch/rranallo-benavidez/retrodetector-work/run016/work`, which was new. Then come the lines with which the specification says every job script starts: **[ran]**

<!--FILE:hpc/scripts/common.sh-->

`provenance/scripts/checks.sbatch`, whole. The lines of the specification are between the two marks: **[ran]**

<!--FILE:hpc/scripts/checks.sbatch-->

`provenance/scripts/step_A.sbatch`, step A: **[ran]**

<!--FILE:hpc/scripts/step_A.sbatch-->

`provenance/scripts/step_B.sbatch`, step B: **[ran]**

<!--FILE:hpc/scripts/step_B.sbatch-->

## 5. The inputs, verified first

All checks ran in a job of their own, before anything else. Steps A and B started only after it had ended without an error. A report that did not hold, or a file of part L that was gone or differed, would have ended that job, and nothing else would have run. A file of part S that was gone or differed would have been written down, step B would have ended at its first line, and step A would have run. **[ran]**

<!--INCLUDE:checks-->

No input was missing, and none differs. The rows of run 009 on scratch are purged on or after Friday 15 January 2027, as the specification says. This run ran on 12 December 2026, before that. **[read]** (the specification, and the date of the jobs)

## 6. Deviations from the specification, and additions

1. **[ran]** **Four jobs.** The setup, the checks of the inputs, step A, and step B, each with one core. Steps A and B ran at the same time after the checks: they read different inputs and write files of different names.
2. **[ran]** **`/usr/bin/time -v` is around each `python` command.**
3. **[ran]** **The standard output and standard error of each `python` command are kept in files of `logs/` and printed.** The `|| code=$?` after a command is for that: the job prints the files and then ends with the status of the command if it is not 0. None was.
4. **[ran]** **The tables of run 015 that the steps write again stay on scratch and are not in the folder,** as the specification says. The check found each of the nine the same as that of run report 015, byte for byte, in both steps.
5. **[ran]** **In this document a table of the breaks of one line shows its 12 breaks with the most molecules,** where a line has more. For `Dmel_CR45851` all breaks are shown, as the specification asks. The tables are in the folder whole.
6. **[ran]** **Checks of the folder, as additions.** The script that puts the folder together refuses a BAM or SAM file and a records table. It refuses any table with a column `read_name`, any read name of the two records tables of run 015 anywhere in the folder, and any stretch of twenty or more letters of `A`, `C`, `G`, `T`, and `N`. It copies a table of breaks only if it is under 5,000,000 bytes, which is how I took "under 5 MB". It refuses a statement of this document without a label.
7. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The checkout, the environment, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run016/`, as in the runs before. Everything that a step wrote is under `work/`.
8. **[ran]** **What I read outside the directories of rule 5.** To write the job scripts and the scripts of this report I read my own scripts of run 015 (its `hpc/` folder, which is no work directory).
9. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.

## 7. Step A, part L: the molecules that a flank takes away, on the long reads

### What the commands printed

<!--INCLUDE:L_printed-->

<!--INCLUDE:L_known-->

### The introns that lose the call at a flank of five

The main comparison, each pair of rules apart. Every one of these introns is a line of `long/aligned.lost.tsv`, which is in the folder. **[read]** (the specification)

<!--INCLUDE:L_five-->

### A flank of three

<!--INCLUDE:L_three-->

### Three lines that the review named

<!--INCLUDE:L_named-->

### The introns of the draw

<!--INCLUDE:L_draw-->

## 8. Step B, part S: the same on the pairs of ISO1, rows of run 013

**A molecule is a pair here,** and its breaks are those of the rows of both mates that pass the rule to start from. The genes of this part have the prefix `Dmel_` in the tables. **[read]** (the specification, and the tables)

### What the commands printed

<!--INCLUDE:S_printed-->

<!--INCLUDE:S_known-->

### The introns that lose the call at a flank of five

<!--INCLUDE:S_five-->

### A flank of three

<!--INCLUDE:S_three-->

### Two introns that the specification names

<!--INCLUDE:S_named-->

### The four lines of the draw that have rows on the pairs

<!--INCLUDE:S_draw-->

## 9. Step C: resources

<!--INCLUDE:times-->

## 10. Known limits

- **[read]** No truth. A break that every lost molecule of an intron shares is not thereby explained. (the specification)
- **[read]** A break is read from an alignment. Where the aligner could have placed a gap at more than one place, the table has the place that it chose. (the specification)
- **[read]** The breaks of a molecule are those of its rows that count and pass the rule to start from. A row that the genome stage leaves out, or that fails the rule to start from, adds none. (the specification)
- **[read]** A row with a gap on each side within K bases has two breaks, and so does a molecule with one on each mate. The top break is one of them, and `tied` says when another has as many molecules. (the specification)
- **[read]** The K are those of run 015. The window of the evidence stage stays at ten bases, so an alignment that ends within ten bases of a junction has no row. (the specification)
- **[read]** Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did. (the specification)
- **[read]** The cut-offs of 90% and 50% are a way to count and define no kind of intron. (the specification)
- **[inferred]** The sentences of this report on top breaks are made by a script from the two tables. They tally sides, kinds, lengths, and runs, and say nothing on why a break is there.

## 11. Files

In `docs/dev/run-reports/016/`: **[ran]**

| Path | What it is |
|---|---|
| `016-report.md` | This report |
| `long/aligned.lost.tsv`, `long/aligned.lost_breaks.tsv`, `long/aligned.summary.json` | Step A, part L |
| `short/aligned.run013.lost.tsv`, `short/aligned.run013.lost_breaks.tsv`, `short/aligned.run013.summary.json` | Step B, part S |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of any table of the two steps that the specification asks for and that is not in the folder |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, the sizes and checksums of every file that a step wrote, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package list of the environment |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

No BAM or SAM file and no records table is in the folder, and no table of it has a read name. The nine tables of each step that are those of run 015 are not put in again: they are in `docs/dev/run-reports/015/`, and their sizes and checksums as this run wrote them are in `provenance/run-logs/sizes_and_lines.A.tsv` and `.B.tsv`. **[ran]**

The tables that the specification asks for and that stay on scratch are <!--LEFT_COUNT-->. Each of the two tables of breaks is under 5 MB and is in the folder whole, so `left-on-cluster.tsv` has its header and no other line: **[ran]**

<!--LEFT_TABLE-->
