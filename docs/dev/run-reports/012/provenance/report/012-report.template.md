# Run report 012: read bases aligned at the junction

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/012-read-bases-aligned-at-the-junction.md`

**Both parts ran, and every check of the specification holds.** Part L is the long reads of run 001 with the rows of run 009, and part S is the pairs of ISO1 with the tables of run 010. The five things that the specification says are known beforehand are so. **[ran]**

**This run measures no accuracy, changes no call, and chooses nothing.** It aligned nothing. A junction that loses its call under a condition is not thereby shown to be wrong, and one that keeps it is not shown to be right. **[read]** (the specification)

**Part S is conditional on how the genome stage decides at a short probe today.** Its rows were made at a probe of 10, where one intron base between the probes leaves a read out, by the dev code review of 11 December 2026. A condition on rows cannot bring back a molecule that the stage left out. The numbers of part S are for the comparison with what comes after the fix. **[read]** (the specification)

Commit: `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8` on `dev`, the merge of pull request 47, in a new clone. It contains the specification and `docs/dev/benchmarks/aligned_at_junction.py` as merged (pull request 45), and the reports of runs 010 and 011 (pull requests 47 and 44). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. The results in short

<!--INCLUDE:short-->

## 2. Code, tools, and environment

- Commit `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run012/RetroDetector`, detached. `git status --porcelain` printed nothing after the job (`provenance/run-logs/main.checkout-status.*.txt` is empty). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), and samtools 1.16.1 in an environment of its own, as in runs 003 to 009. The package `retrodetector` is not installed: the script reads it from the checkout, as the specification says. **[ran]**
- `samtools --version` says `samtools 1.16.1` and `Using htslib 1.21`: the package of samtools 1.16.1 came with that library, as in the environments of runs 009 and 010, which were made by the same command. The specification asks for samtools 1.16.1, as in run 001. Step A read the alignments of run 001 with it and found every record where the evidence table of run 006 has it. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. The checksum checks of the inputs

All checks ran before step A, in the same job, and the job would have stopped at the first that failed. **[ran]**

<!--INCLUDE:checks-->

The report of run 010 is in the checkout, since pull request 47 is merged, so its manifests were read from the checkout and not from the commit that the specification names. **[ran]**

## 4. Commands, Slurm scripts, and jobs

<!--INCLUDE:jobs-->

The job ids (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

Every command ran in one job script, `provenance/scripts/main.sbatch`, in the run directory `/scratch/rranallo-benavidez/retrodetector-work/run012/work`, which was new. The first lines of the script after its settings are those of the specification. `C` is the checkout, and the other names are those of the table of inputs in the specification. **[ran]**

```sh
set -euo pipefail
B=$C/docs/dev/benchmarks
REP6=$C/docs/dev/run-reports/006
REP9=$C/docs/dev/run-reports/009
mkdir -p long short
```

Step A, as it ran: **[ran]**

```sh
/usr/bin/time -v -o logs/A.samtools_view.time samtools view $TX_BAM | /usr/bin/time -v -o logs/A.records.time python $B/aligned_at_junction.py records \
    --evidence $E --out long/records.tsv 2> logs/A.records.txt || code=$?
```

Step B, as it ran: **[ran]**

```sh
/usr/bin/time -v -o logs/B.compare.time \
python $B/aligned_at_junction.py compare --records long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --classes $REP6/compare/probe50.junctions.tsv \
    --class-columns majority_in_run_003 still_called \
    --row-classes $PLACES --row-class-columns pattern \
    --out long/aligned 2> logs/B.compare.txt || code=$?
```

Step C, as it ran: **[ran]**

```sh
/usr/bin/time -v -o logs/C.samtools_view.time samtools view $W10/bam/transcripts.bam | /usr/bin/time -v -o logs/C.records.time python $B/aligned_at_junction.py records \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv --out short/records.tsv 2> logs/C.records.txt || code=$?
```

Step D, as it ran: **[ran]**

```sh
/usr/bin/time -v -o logs/D.compare.time \
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $W10/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $W10/genome/iso1/iso1.genome_support.tsv \
    --out short/aligned 2> logs/D.compare.txt || code=$?
```

## 5. Deviations from the specification, and additions

No command of the specification was changed, and no option was added to one. **[ran]**

1. **[ran]** **`/usr/bin/time -v` is around each of the two commands of a pipe,** with a record of its own for `samtools view` and for the script.
2. **[ran]** **The standard error of each command of the script is kept in a file** (`provenance/run-logs/A.records.txt`, `B.compare.txt`, `C.records.txt`, `D.compare.txt`) and printed into the log of the job. The `|| code=$?` after a command is for that: the job prints the file and then ends with the status of the command if it is not 0. None was.
3. **[ran]** **The checks of the things known beforehand are a script of mine,** `provenance/scripts/known_beforehand.py`. It reads the tables that `compare` wrote, writes one line for each check, and ends the job when a check does not hold, so that no later step runs. It counts nothing from a read or a row. The specification gives the checks in words and no command for them.
4. **[ran]** **The job asked for two cores,** since a pipe has two processes. The specification says that one core is enough. No command has an option for threads.
5. **[ran]** **The logs of the run are under `provenance/run-logs/` and `provenance/time/`.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
6. **[ran]** **Nothing of run 008 was read, and no read of Tan et al. was touched.** Run 008 was running on the same cluster at the same time, in its own directory. This run read from the checkout and from the work directories of runs 001, 006, 009, 010, and 011, and wrote under `run012/work` only.
7. **[ran]** **Nothing was compared with the panel of Bai et al.,** `docs/dev/truth-sets/bai-panel-curation/` was not opened, and I looked up no gene of the output in any list. The tables of introns and junctions are in the folder as the script wrote them, and I did not read them gene by gene.

## 6. Step A: the long reads of run 001, what every record does at its junction

<!--INCLUDE:A-->

The step stops when a record is not the one that the evidence table gives for its number, or when its count of aligned bases in the window is not the table's. It did not stop. **[ran]**

## 7. Step B: the long reads of run 001, the conditions

The step stops when the molecules of an intron or of a junction that it counts under `as_now` are not those of the two tables of run 009, or when a line of `PLACES` is of another read or category than the row. It did not stop. **[ran]**

<!--INCLUDE:B-->

### The five things known beforehand

<!--INCLUDE:known_L-->

### The tables of step B, whole

<!--INCLUDE:B_whole-->

## 8. Step C: the pairs of ISO1, what every record does at its junction

<!--INCLUDE:C-->

## 9. Step D: the pairs of ISO1, the conditions

**Conditional on how the genome stage decides at a probe of 10 today** (see the first lines). **[read]**

<!--INCLUDE:D-->

### The checks of step D

<!--INCLUDE:known_S-->

### The tables of step D, whole

<!--INCLUDE:D_whole-->

## 10. Resources

<!--INCLUDE:times-->

## 11. Anything surprising

<!--INCLUDE:surprising-->

## 12. Files

In `docs/dev/run-reports/012/`: **[ran]**

| Path | What it is |
|---|---|
| `012-report.md` | This report |
| `long/aligned.conditions.tsv`, `.by_class.tsv`, `.by_row_class.tsv`, `.kinds.tsv`, `.summary.json`, `.introns.tsv`, `.junctions.tsv` | Part L, as `compare` wrote them |
| `short/aligned.conditions.tsv`, `.kinds.tsv`, `.summary.json`, `.introns.tsv`, `.junctions.tsv` | Part S, as `compare` wrote them. Each is under 5 MB |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of the files that stay on the cluster |
| `files.sha256` | SHA-256 of every file of the folder but itself |
| `provenance/scripts/` | The job scripts, `known_beforehand.py`, and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of the jobs |
| `provenance/run-logs/`, `provenance/time/` | The logs of the run: the checks, what each command printed, and the records of `/usr/bin/time` |
| `provenance/environment/` | Versions and the package lists of the two environments |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |

No SAM or BAM file and no records table is in the folder. The files that stay on the cluster, <!--LEFT_COUNT--> (`left-on-cluster.tsv`): **[ran]**

<!--LEFT_TABLE-->

Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these two files go on or after Friday 15 January 2027. The inputs of part L from runs 001, 006, and 009 go from 8 and 15 January 2027, as the specification says. **[read]** (the cluster's policy, as I know it from earlier runs, and the specification)
