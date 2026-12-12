# Run report 013: the genome stage after the short-probe change, on the real reads

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026. Corrected the same day after the review of pull request 53: the text of step F on how the molecules of the changed rows count (section 10), with what section 5, points 14 to 16, lists. No job ran again, and no number of the run changed.
Specification: `docs/dev/run-specs/013-the-genome-stage-after-the-short-probe-change.md`

**Both parts ran, and every check of the specification passed.** Part S is the pairs of ISO1 at a probe of 10, and part L is the long reads of `A4xISO1_F1` at a probe of 50. Each part ran the genome stage with the code before the change and with the code after it, on the same inputs. **[ran]**

**This run measures no accuracy.** Nobody knows where these reads came from. A row that changes its category is not thereby right or wrong. Nothing was compared with the panel of Bai et al., no default was changed, and no setting was chosen from a table of this run. **[read]** (the specification)

**This run touched no read of Tan et al. and read no file of run 008.** **[ran]**

The code after the change: commit `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e` on `dev`, the merge of pull request 50, in a new clone. It holds the specification as revised after review (pull request 48) and run report 012 (pull request 49). The code before the change: commit `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`, in a second checkout made by `git worktree add`, outside the first. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. Anything surprising, and the results in short

<!--INCLUDE:short-->

## 2. Code, tools, and environment

- `C`, the code after: commit `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector`, detached. **[ran]**
- `CB`, the code before: commit `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`, at `/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector-before`, made in the setup job with `git -C $C worktree add $CB c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`. **[ran]**
- Both checkouts were clean before and after: `git status --porcelain` printed nothing for either in the setup job and after each of the three jobs (`provenance/environment/versions.txt`, and the `main.checkout-status.*` and `main.checkout-before-status.*` files of `provenance/run-logs/`, which are empty). **[ran]**
- `RETRODETECTOR_REVISION` was not set in the environment of any job: each job wrote `not set` as its first line. Every command of the package ran through `env -u RETRODETECTOR_REVISION`, as the specification gives it. **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), which gave Python 3.12.16 as in run 010, and samtools 1.16.1 in an environment of its own. The package `retrodetector` is not installed: it ran from the two checkouts by `PYTHONPATH`. **[ran]**
- `samtools --version` says `samtools 1.16.1` and `Using htslib 1.21`, as in run 010, whose environment was made by the same command. **[ran]**
- `PYTHONNOUSERSITE=1` and `PYTHONDONTWRITEBYTECODE=1` were set in every job, so no Python package of the home directory was used and no file was written into a checkout. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. Commands, Slurm scripts, and jobs

<!--INCLUDE:jobs-->

`MaxRSS` of `sacct` is that of the whole batch step. The job of the checks did nothing but take checksums and count lines, and it shows the 16 GB that it asked for: I take it that the number holds the file cache of the job, since `sha256sum` keeps almost nothing in memory. The memory of a command is the number of `/usr/bin/time` in section 15. **[inferred]**

The job ids (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

Every command of the specification ran from one job script, `provenance/scripts/main.sbatch`, in the run directory `/scratch/rranallo-benavidez/retrodetector-work/run013/work`, which was new. `STEPS` names the steps that a job runs. The script was submitted three times: for the checks of the inputs, for part S (steps A to H), and for part L (steps A and I). The two parts waited for the job of the checks. **[ran]**

The script reads `provenance/scripts/common.sh` first, which sets `C`, `CB`, the names of the inputs, and the `PATH`: **[ran]**

<!--FILE:hpc/scripts/common.sh-->

`provenance/scripts/main.sbatch`, whole. The lines of the specification are between the two marks, and the commands of each step are in the function of that step: **[ran]**

<!--FILE:hpc/scripts/main.sbatch-->

How the three jobs and the setup job were submitted, from the login node: **[ran]**

```sh
S0=$(sbatch --parsable hpc/scripts/setup.sbatch)
K=$(sbatch --parsable --dependency=afterok:$S0 --kill-on-invalid-dep=yes --export=ALL,STEPS="checks_L checks_S" --job-name=rd013_checks hpc/scripts/main.sbatch)
PS=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes --export=ALL,STEPS="A B C D E F G H left_S" --job-name=rd013_part_S hpc/scripts/main.sbatch)
PL=$(sbatch --parsable --dependency=afterok:$K --kill-on-invalid-dep=yes --export=ALL,STEPS="need_L A I left_L" --job-name=rd013_part_L hpc/scripts/main.sbatch)
```

## 4. The checksum checks of the inputs

All checks ran in a job of their own, before any step. Part S and part L started only after that job had ended without an error. The job would have ended at the first check of part S that failed. A failed check of part L would have been written down, part L would have ended at its first step, and part S would have run. **[ran]**

<!--INCLUDE:checks-->

No input was missing, and none differs. The files of runs 001 and 003 go from scratch on or after Friday 8 January 2027, and those of runs 006, 009, and 010 on or after 15 January, as the specification says. This run started on 11 December 2026. **[read]** (the specification)

## 5. Deviations from the specification, and additions

1. **[ran]** **Three jobs, and not one.** The specification speaks of the job. I ran the checks of the inputs as one job, part S as a second, and part L as a third, from one script. A check that fails in part S then ends part S alone, as the specification words it ("stop part S"), and part L does not wait for the nine minutes of step C. Step A ran in both jobs, and passed in both.
2. **[ran]** **`/usr/bin/time -v` is around every `samtools` command and every `python` command that is a step of its own,** as section 15 lists them. It is not around the one-line `python -c` of `revision_of`, which I left as the specification gives it, nor around my own `surprise.py` and the few lines of Python that list the read names of the first five changed rows.
3. **[ran]** **`surprise.py` decides whether the control on the same files of step F runs.** The specification says when it runs: a changed row that is not `parent_with_intron` to `unclear`, a column other than `category` that differs, or an intron that loses a call or a molecule. The script reads `compare/rule.summary.json` and `compare/rule.introns.tsv` and prints `surprise: yes` or `surprise: no`. The control would also have run if the script had ended with an error. It printed `no`, so the control was left out.
4. **[ran]** **Steps G and H: the three `cmp` ran twice.** The first time their output went to `logs/G.cmp.txt`, and the second time, without output, the job took the result. An error of `cmp` counts as not equal. The result was `no` both times, and both steps ran.
5. **[ran]** **Step F, the genome records of the first five rows** are taken from `genome/supporting.sam` by `awk`, by read name: read name, flag, contig, position, and CIGAR.
6. **[ran]** **An addition after the jobs: `intron_bases_of_changed_rows.py`.** I ran it from the login node on `compare/rule.changed_rows.tsv` and `genome/supporting.sam` of this run. It counts, from the CIGAR of the genome record of each changed row, the bases of the intron to which a read base is aligned (section 10). The specification does not ask for it. It reads no sequence of a read, changes no file of the run, and wrote one table into `logs/`. After the review I revised it to take a record by its number and to check the read group, the read name, and the mate. I ran the revised script and compared its table with the first by `cmp`: the same, byte for byte. The script in the folder is the revised one.
7. **[ran]** **A second addition: the transcript records of the changed rows.** The script of this report takes the lines of `short/records.tsv` that belong to the changed rows and counts them by `crossed_by` (section 12).
8. **[ran]** **`short/records.tsv` was compared with that of run 012 by its SHA-256 alone,** from `left-on-cluster.tsv` of run report 012 in the checkout. I read no file of the work directory of run 012, which is not among the directories that this run may read.
9. **[ran]** **Files outside `work/`.** The specification says to write everything for this run under `work/`. The two checkouts, the two environments, the job scripts, and the standard output and error of the jobs are beside it, under `/scratch/rranallo-benavidez/retrodetector-work/run013/`, as in the runs before. Everything that a step wrote is under `work/`.
10. **[ran]** **What I read outside the directories of rule 5.** To write the job scripts I read my own job scripts and report scripts of runs 010 and 012 (their `hpc/` folders, which are no work directories). Before the jobs I ran `python -m retrodetector junction-evidence --help` once from the checkout after, on the login node, with the Python of the login node (3.12.13) and `PYTHONDONTWRITEBYTECODE=1`, to see that the stage has `--sample`. It wrote nothing.
11. **[ran]** **The standard error of each command** of the package and of each script of the repository is kept in a file of `logs/` and printed, and after each `cmp` that passed the job wrote a line into `logs/`. These are additions.
12. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
13. **[ran]** **`compare/rule.changed_rows.tsv` is in the folder,** as point 4 of the deliverables asks: it has 8,217 bytes. It is a table of rows with read names, 37 of them. `long/rule.changed_rows.tsv` is in the folder too, with its header and no row.
14. **[ran]** **Corrected after the review of pull request 53: step F.** The first version said that a `parent_with_intron` row of the other mate keeps a molecule from counting. The package does the opposite: one row that counts is enough. Section 10 now says so, counts the 27 molecules from the two row tables (22 newly count, 5 counted already), and gives the three rows at the third intron. Point 1 of section 1 has the same numbers. For that the script of this report reads the two row tables of part S, which it did not read before.
15. **[ran]** **Also after the review: sets, and not counts.** The script of this report now compares the introns and the genes that are called as sets: before against after and against the report of run 010 or 009 (sections 10 and 13), and under each condition of step H against run 012 (section 12). For step H it reads `short/aligned.introns.tsv` of this run. It also calls one function of the package, `intron_bases_needed`, from the checkout after, with three intron lengths (section 10).
16. **[ran]** **A folder of bytecode was written into the checkout after, and removed.** When I first tried the call of point 15 from the login node, Python wrote `src/retrodetector/__pycache__/` into the checkout after: `python -I` does not read `PYTHONDONTWRITEBYTECODE`. The folder is ignored by the repository, no tracked file changed, and `git status --porcelain` printed nothing. I removed the folder, and the script now sets `sys.dont_write_bytecode`. This was after all jobs had ended.

## 6. Step A: the two revisions

<!--INCLUDE:A-->

## 7. Step B, part S: the control, the rule before the change on the files of run 010

<!--INCLUDE:B-->

## 8. Step C, part S: the evidence, made again with today's code

<!--INCLUDE:C-->

## 9. Step D and step E, part S: the genome records with their header, and the rule after the change

### Step D

<!--INCLUDE:D-->

### Step E

<!--INCLUDE:E-->

## 10. Step F, part S: before and after, row by row

<!--INCLUDE:F-->

## 11. Step G, part S: the molecules between genes, again

<!--INCLUDE:G-->

This step describes, and it is no rule. A molecule that fits another gene better is not thereby shown to come from it. **[read]** (run specification 010)

## 12. Step H, part S: the read bases at the junction, again

<!--INCLUDE:H-->

A condition is a description and no rule, and a junction that loses its call under a condition is not thereby shown to be wrong. **[read]** (run specification 012)

## 13. Step I, part L: the long reads, before and after

<!--INCLUDE:I-->

The specification expects that at a probe of 50 the two rules can differ in one case only, a record that leaves more than ten read bases between the two read bases unaligned. No row of this sample is such a case, since no row changed. **[inferred]**

## 14. What the specification expected, and what was found

- **[ran]** **Step B:** the three comparisons were expected to pass, with 85,668, 1,147, 353, 3,414, and 9,687 rows. They passed, with those rows (section 7).
- **[ran]** **Step C:** both tables were expected to be those of run 010 byte for byte, with 100,269 and 2,402 rows of data. They are (section 8).
- **[ran]** **Step D:** the records were expected to be those of run 010, 107,090 of them. They are (section 9).
- **[ran]** **Step E:** the three checks, one sample, and the commit after at both stages. All as asked (section 9).
- **[ran]** **Step F:** every changed row from `parent_with_intron` to `unclear`, no column but `category`, no intron that loses a call or a molecule, resolved support the same. All as expected. The specification offered no number for the rows that change: 37 do (section 10).
- **[ran]** **Step I:** every changed row explained by one record, from `parent_with_intron` to `unclear`. No row changed (section 13).

## 15. Wall time and peak memory

<!--INCLUDE:times-->

## 16. Known limits

- **[read]** No truth. A row that goes from `parent_with_intron` to `unclear` counts as support afterwards because nothing is shown of it. It is not thereby a read of a copy. (the specification)
- **[read]** Part S is one sample of the strain of the reference with pairs of 150 bases, and part L one sample of long reads. Most runs of the lines of Tan et al. have mates of 45 to 75 bases. (the specification)
- **[read]** The two parts use two junction tables and two probes, and are not compared with each other. (the specification)
- **[read]** Steps G and H describe. Neither is a rule. (the specification)
- **[read]** The control of step B shows that the code before the change gives the rows of run 010. It does not show that those rows were right. (the specification)
- **[inferred]** My addition of section 10 counts aligned bases from a CIGAR. An aligned base is not a matching base, and the count says nothing of how well a read fits the intron.

What I propose, and did not do: **[proposed]**

- **[proposed]** **A look by the design agent at the 37 changed rows of part S.** By their genome records the reads are aligned over 19 to 107 bases of the intron, and 36 of the 37 transcript records are crossed by a deletion at the junction. After the change these rows are `unclear` and count as support. Whether that is what the rule should do with them is a question for the design and no finding of this run. The calls do not depend on them here: the two introns had 1,328 and 585 supporting molecules before.

## 17. Files

In `docs/dev/run-reports/013/`: **[ran]**

| Path | What it is |
|---|---|
| `013-report.md` | This report |
| `control/iso1/iso1.genome_evidence.summary.json` | Step B: the summary of the control |
| `evidence/iso1/iso1.junction_evidence.summary.json` | Step C: the summary of the evidence, made again |
| `genome/iso1/iso1.genome_evidence.summary.json`, `iso1.genome_support.tsv`, `iso1.genome_intron_support.tsv` | Step E: the summary and the two support tables of the rule after the change |
| `compare/rule.summary.json`, `.categories.tsv`, `.columns.tsv`, `.introns.tsv`, `.changed_rows.tsv` | Step F: before and after, part S |
| `compare/between_genes.summary.json`, `.introns.tsv`, `.gene_pairs.tsv`, `.legacy.tsv` | Step G |
| `short/aligned.conditions.tsv`, `.kinds.tsv`, `.summary.json` | Step H |
| `long/before/before.genome_evidence.summary.json`, `long/after/after.genome_evidence.summary.json` | Step I: the summaries of the two runs |
| `long/rule.summary.json`, `.categories.tsv`, `.columns.tsv`, `.introns.tsv`, `.changed_rows.tsv` | Step I: before and after, part L |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of the files that stay on the cluster |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts, `surprise.py`, `intron_bases_of_changed_rows.py`, and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package lists of the two environments |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

The control on the same files of step F did not run, so the folder has no `compare/rule_on_the_same_files`. No FASTQ, BAM, or SAM file is in the folder, and no evidence table or row table but the 37 changed rows. **[ran]**

The files that stay on the cluster, <!--LEFT_COUNT--> (`left-on-cluster.tsv`). They are the two tables of step C, `genome/supporting.sam`, the row tables of steps B, E, and I, and `short/records.tsv`. Every table of points 4 and 5 of the deliverables is in the folder: **[ran]**

<!--LEFT_TABLE-->

Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these files go on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
