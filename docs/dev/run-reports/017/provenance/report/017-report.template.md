# Run report 017: the lost molecules, once each

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 12 December 2026. Corrected on 13 December 2026 (section 6, point 10)
Specification: `docs/dev/run-specs/017-the-lost-molecules-once-each.md`

**All of it ran: step A (part L, the long reads, with the groups and the draw) and step B (part S, the pairs of ISO1 on the rows of run 013).** The inputs were verified first, and no step stopped. `shared_adds_up.py` ran twice and stopped in neither. **[ran]**

**This run measures no accuracy, changes no call, and chooses no rule.** It aligned nothing, read no sequence, and read the records that run 015 wrote. Nobody knows where these reads came from. **[read]** (the specification)

**A count of distinct molecules cannot by itself establish independent loci, or accuracy.** A set that two introns share has more than one possible cause: a read that aligns to the transcripts of several genes that are alike, one read with rows at two introns of one gene, and two genes with one interval. The run tells none of them from another, and this report says of no gene that it is a copy of another. **[read]** (the specification)

**No gene was looked up, no sequence was looked at, and no read of Tan et al. was touched** (section 3). **[ran]**

**Each pair of rules is counted apart, and each sample apart.** The four pairs are never added, and neither are the two samples, which are two technologies and are not compared with each other. A number that adds over introns is of **molecules at an intron**, and the size of a union is of **molecules**. **[read]** (the specification)

Commit: `fe838ca58e52367ce09b226bf13b6859a6e10b8d` on `dev`, the merge of pull request 64, in a new clone. It contains the specification, `docs/dev/benchmarks/shared_loss.py`, and run report 016 as pull request 62 merged it (`c4ee48c`). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

The words of the tables, as the script of the checkout defines them. For a pair of rules, the **loss set** of an intron that the first rule calls is the set of molecules that count there under the first rule and not under the second. An intron that the first rule does not call has no loss set and no line. An intron **loses the call** when the second rule does not call it. A gene **loses its last call** when it is called under the first rule and not under the second. Two introns have **the same set** when each has every lost molecule of the other, and a **component** is every intron that is joined to another by an overlap, directly or through others. An intron is a gene and an interval, so two genes with one interval are two introns. **[read]** (`docs/dev/benchmarks/shared_loss.py`)

## 1. Anything surprising, and the results in short

<!--INCLUDE:surprising-->

## 2. Code, tools, and environment

- Commit `fe838ca58e52367ce09b226bf13b6859a6e10b8d` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run017/RetroDetector`, which was the head of `dev` when it was cloned. `git log` of the clone has the merges of pull requests 62 (`c4ee48c`, run report 016), 63 (`ec5788d`), and 64 (`fe838ca`, this specification). **[ran]**
- The checkout was clean before and after: `git status --porcelain` printed nothing in the setup job and after each of the three jobs, and no ignored file was in it either (`provenance/environment/versions.txt`, and the `*.checkout-status.*` and `*.checkout-ignored.*` files of `provenance/run-logs/`, which are empty). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16. samtools is not needed and was not installed. The package `retrodetector` is not installed: the scripts read what they need from the checkout. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job. The commands of the specification ran as `python`, without `-I`, so the second setting held and nothing was written into the checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. No gene was looked up, no sequence was looked at, and no read of Tan et al. was touched

- **[ran]** **No gene was looked up.** I searched for no gene anywhere: not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web. Nothing was compared with the panel of Bai et al., and I did not open `docs/dev/truth-sets/bai-panel-curation/`. A gene in this report is the name that a table of this run gives it.
- **[ran]** **No sequence was looked at.** The two commands read the records tables and the rows. The script that checks the folder reads the read names of the two records tables, to see that none is in the folder, and uses no other column. I looked at no row of those tables myself, at no read, and at no site of the draw. The sample stays provisional until the review agent has checked both tables of the draw.
- **[ran]** **No read of Tan et al. was touched.** No job and no command of mine in this run read a file of run 008 or anything under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The paths that the jobs read are those of section 5 and the checkout, and the job scripts name no other.
- **[ran]** **Nothing was aligned, and no records table was made again.** The two steps read the two records tables that run 015 left on scratch, after their checksums were verified.
- **[ran]** **No setting was chosen from a table of this run.** The pairs of rules, the groups, and the draw are those of the specification, and every command ran once.
- **[ran]** **No table of this run has a read name, and no read name is in this report or its folder.** The sets of molecules stayed in the memory of the script. The script that put the folder together checks that no table has a column of read names and that no read name of the two records tables is anywhere in the folder (section 6, point 6).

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

Every job script reads `provenance/scripts/common.sh` first, which sets `C`, the names of the inputs, and the `PATH`, and goes to the run directory `/scratch/rranallo-benavidez/retrodetector-work/run017/work`, which was new. Then come the lines with which the specification says every job script starts: **[ran]**

<!--FILE:hpc/scripts/common.sh-->

`provenance/scripts/checks.sbatch`, whole. The lines of the specification are between the two marks: **[ran]**

<!--FILE:hpc/scripts/checks.sbatch-->

`provenance/scripts/step_A.sbatch`, step A: **[ran]**

<!--FILE:hpc/scripts/step_A.sbatch-->

`provenance/scripts/step_B.sbatch`, step B: **[ran]**

<!--FILE:hpc/scripts/step_B.sbatch-->

## 5. The inputs, verified first

All checks ran in a job of their own, before anything else. Steps A and B started only after it had ended without an error. A report that did not hold, a draw that was not the file of the specification, or a file of part L that was gone or differed, would have ended that job, and nothing else would have run. A file of part S that was gone or differed would have been written down, step B would have ended at its first line, and step A would have run. **[ran]**

<!--INCLUDE:checks-->

No input was missing, and none differs. The rows of run 009 on scratch are purged on or after Friday 15 January 2027, as the specification says. This run ran on 12 December 2026, before that. **[read]** (the specification, and the date of the jobs)

## 6. Deviations from the specification, and additions

1. **[ran]** **Four jobs.** The setup, the checks of the inputs, step A, and step B, each with one core. Steps A and B ran at the same time after the checks: they read different inputs and write files of different names.
2. **[ran]** **`/usr/bin/time -v` is around each `python` command.**
3. **[ran]** **The standard output and standard error of each `python` command are kept in files of `logs/` and printed.** The `|| code=$?` after a command is for that: the job prints the files and then ends with the status of the command if it is not 0. None was.
4. **[ran]** **What the job of the checks would have done with a draw that differs.** The specification says to verify `provisional_draw.tsv` against its checksum before anything else, and not what to do if it differs. The job would have ended there, and no step would have run. The draw is the file of the specification, so this did not come up.
5. **[ran]** **This document lists no gene that loses its last call,** as the specification asks, and gives a line for every component of three introns or more. The lines of the components of two introns, of the pairs of introns, and of the genes are in the tables of the folder, which are whole.
6. **[ran]** **Checks of the folder, as additions.** The script that puts the folder together refuses a BAM or SAM file and a records table. It refuses any table with a column `read_name`, any read name of the two records tables of run 015 anywhere in the folder, and any stretch of twenty or more letters of `A`, `C`, `G`, `T`, and `N`. It stops if the two steps wrote any table but the ten and the six of the specification. It refuses a statement of this document without a label.
7. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The checkout, the environment, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run017/`, as in the runs before. Everything that a step wrote is under `work/`.
8. **[ran]** **What I read outside the directories of rule 5.** To write the job scripts and the scripts of this report I read my own scripts of run 016 (its `hpc/` folder, which is no work directory).
9. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
10. **[ran]** **Correction of 13 December 2026, after the review of pull request 66.** The part of section 7 on the draw opened with "The draw of the review agent, applied to the loss sets of `gapless_1` to `gapless_5`". That was wrong for the six lines of the stratum `junction`, two of which are taken: their rows of `long/shared.draw.tsv` start at `aligned_5_and_boundary_aligned`. The mistake was mine, in `provenance/scripts/report_tables.py`, which wrote one pair of rules there for all lines. The script now reads the rules of a line from its own row. The sentence is replaced by the one that the review gave, and `from` and `to`, with the molecules under each of the two rules, are shown with every line of the draw that this document displays. Changed by this correction: `017-report.md`, `provenance/report/tables/L_draw.md`, `provenance/report/017-report.template.md`, `provenance/scripts/report_tables.py`, and `files.sha256`. **Nothing was run again.** The ten tables of `long/` and the six of `short/` are byte for byte as they were, and so are the job scripts, the logs of the jobs, the time records, and the Slurm files.

## 7. Step A, part L: the lost molecules of the long reads, the groups, and the draw

### What the commands printed

<!--INCLUDE:L_printed-->

<!--INCLUDE:L_known-->

### The molecules at an intron, and the molecules

<!--INCLUDE:L_once-->

### The same sets and the overlaps

<!--INCLUDE:L_sets-->

### The four groups

<!--INCLUDE:L_groups-->

### The genes that lose their last call

<!--INCLUDE:L_genes-->

### The draw

<!--INCLUDE:L_draw-->

## 8. Step B, part S: the same on the pairs of ISO1, rows of run 013

**A molecule is a pair here.** No groups and no draw: among the introns that lose the call on the pairs, run 016 has no two with one summary, and the draw is of the long reads. The genes of this part have the prefix `Dmel_` in the tables. **[read]** (the specification, and the tables)

### What the commands printed

<!--INCLUDE:S_printed-->

<!--INCLUDE:S_known-->

### The molecules at an intron, and the molecules

<!--INCLUDE:S_once-->

### The same sets and the overlaps

<!--INCLUDE:S_sets-->

### The genes that lose their last call

<!--INCLUDE:S_genes-->

### The intron that the specification names

<!--INCLUDE:S_named-->

## 9. Step C: resources

<!--INCLUDE:times-->

## 10. Known limits

- **[read]** No truth. That two introns lost the same molecules does not say why, and that they lost different ones does not make either right. (the specification)
- **[read]** A molecule is a read group and a read name within one sample, as the genome stage has it. (the specification)
- **[read]** A loss set is of an informative intron that the first rule calls. A loss at an uncalled intron contributes nothing at that intron. The same molecule can still enter a loss set at another called intron. (the specification)
- **[read]** `kept_elsewhere` counts a lost molecule that still counts under the second rule at any other intron, called or not. (the specification)
- **[read]** The groups are made from the counts of run 016 for one pair of rules. Under another pair they are the same introns, and can be other sets. (the specification)
- **[read]** The draw is of the long reads and was made for an exploratory look. Its strata and their sizes estimate no frequency. The order of the draw is fixed beforehand, so sharing that it accepts is not sharing that no other choice of sites could avoid. (the specification)
- **[read]** Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did. (the specification)
- **[inferred]** The sentences of this report on the groups and the draw are made by a script from the tables. They say what the counts show, and nothing on why two introns share a molecule.

## 11. Files

In `docs/dev/run-reports/017/`: **[ran]**

| Path | What it is |
|---|---|
| `017-report.md` | This report |
| `long/shared.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, `.shared_components.tsv`, `.shared_molecules.tsv`, `.shared_genes.tsv`, `.shared_groups.tsv`, `.shared_group_pairs.tsv`, `long/shared.draw.tsv`, `long/shared.draw_pairs.tsv` | Step A, part L: the ten tables, whole |
| `short/shared.run013.shared.tsv`, `.shared_introns.tsv`, `.shared_pairs.tsv`, `.shared_components.tsv`, `.shared_molecules.tsv`, `.shared_genes.tsv` | Step B, part S: the six tables, whole |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of any table of the two steps that is not in the folder |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, the sizes and checksums of every file that a step wrote, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package list of the environment |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

No BAM or SAM file and no records table is in the folder, and no table of it has a read name. The tables named `shared_molecules` hold counts of molecules by where they are lost, and no name of one. **[ran]**

The tables of the two steps that stay on scratch are <!--LEFT_COUNT-->. `long/shared.shared_pairs.tsv` is under 5 MB and is in the folder whole, so `left-on-cluster.tsv` has its header and no other line: **[ran]**

<!--LEFT_TABLE-->
