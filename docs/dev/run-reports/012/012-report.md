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

1. **The checks.** 9 of the 9 input files on scratch have the checksum of their manifest, and the files of the 4 reports that this run reads from the checkout are those of their `files.sha256`. The things known beforehand: 21 of 21 checks of part L hold, and 5 of 5 of part S. **[ran]** (sections 3, 7, and 9)
2. **Steps A and C.** The records step did not stop in either part: every record is the one that the evidence table gives for its number. `long/records.tsv` has 673,273 lines and `short/records.tsv` 100,270, the header and one for each row. **[ran]** (sections 6 and 8)
3. **Part L, the calls.** As it is now, 351 introns of 219 genes are called. The introns and the genes that keep their call under each condition: `aligned_1` 330 and 209, `aligned_5` 317 and 202, `aligned_10` 253 and 167, `not_crossed` 329 and 210, `boundary_aligned` 317 and 206, `junction_held` 307 and 200, `aligned_1_and_not_crossed` 326 and 208, `aligned_5_and_not_crossed` 316 and 202, `aligned_5_and_boundary_aligned` 308 and 200, `aligned_5_and_junction_held` 299 and 194. **[ran]** (section 7)
4. **Part L, rows and molecules.** `aligned_1` rejects 235,448 of 673,272 rows (35.0%), and 3,594 of 62,217 molecules lose their last row that qualifies at an intron (5.8%), at 66 introns. For `aligned_10` the same numbers are 496,404 rows (73.7%), 20,578 molecules (33.1%), and 494 introns. **[ran]** (section 7)
5. **Part L, the junctions by what runs 003 and 006 said of them.** The junctions that are called, for four of the seven pairs (the table of section 7 has all): `intron_deleted` and `yes`: 45 now, 30 under `aligned_1`, 22 under `boundary_aligned`, 19 under `aligned_10`; `intron_present` and `yes`: 133 now, 107 under `aligned_1`, 105 under `boundary_aligned`, 55 under `aligned_10`; `mapped_elsewhere` and `yes`: 574 now, 549 under `aligned_1`, 534 under `boundary_aligned`, 449 under `aligned_10`; `conflicting` and `yes`: 10 now, 10 under `aligned_1`, 10 under `boundary_aligned`, 10 under `aligned_10`. The 734 junctions that the genome stage dropped and the 1,695 that are not in the table of run 006 have no call under any condition, as no condition can add one. **[ran]** (section 7)
6. **Part L, the 374,566 rows that the genome stage calls `elsewhere` and whose two read bases both lie in exons of the gene itself** (run 011). 216,924 of them (57.9%) are of a record with one deletion over both bases that meet at the junction, 196,669 (52.5%) have no aligned base on a side, and 230,911 (61.6%) lack a read base at one of the two bases or at both. `aligned_5_and_boundary_aligned` leaves 33,930 (9.1%), and 28,331 (7.6%) have every base of the window aligned. So a deletion over the junction is the record of more than half of these rows, and not of all. **[ran]** (section 7)
7. **Part S, conditional on the genome stage at a probe of 10 as it is today.** As it is now, 184 introns of 134 genes are called. The introns and the genes that keep their call under each condition: `aligned_1` 183 and 134, `aligned_5` 177 and 132, `aligned_10` 168 and 129, `not_crossed` 182 and 134, `boundary_aligned` 178 and 133, `junction_held` 173 and 130, `aligned_1_and_not_crossed` 182 and 134, `aligned_5_and_not_crossed` 176 and 132, `aligned_5_and_boundary_aligned` 173 and 131, `aligned_5_and_junction_held` 168 and 128. `aligned_1` rejects 2,072 of 100,269 rows (2.1%), and 1,495 of 54,425 molecules are lost at an intron (2.7%). **[ran]** (section 9)
8. **What the records do at the junction.** In part L, 265,371 of 673,272 rows (39.4%) are of a record with one deletion over both bases that meet at the junction, and 235,448 (35.0%) have no aligned base on a side. In part S the same are 3,705 of 100,269 (3.7%) and 2,072 (2.1%). No row of either part is crossed by a skip (`N`). **[ran]** (sections 7 and 9)

The two parts are two samples of two technologies, with a probe of 50 and of 10, and are not compared with each other. **[read]** (the specification)


## 2. Code, tools, and environment

- Commit `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run012/RetroDetector`, detached. `git status --porcelain` printed nothing after the job (`provenance/run-logs/main.checkout-status.*.txt` is empty). **[ran]**
- A fresh environment with Python and nothing else (`conda create --override-channels -c conda-forge python=3.12`), and samtools 1.16.1 in an environment of its own, as in runs 003 to 009. The package `retrodetector` is not installed: the script reads it from the checkout, as the specification says. **[ran]**
- `samtools --version` says `samtools 1.16.1` and `Using htslib 1.21`: the package of samtools 1.16.1 came with that library, as in the environments of runs 009 and 010, which were made by the same command. The specification asks for samtools 1.16.1, as in run 001. Step A read the alignments of run 001 with it and found every record where the evidence table of run 006 has it. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit: c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
tracked changes: []
python: Python 3.12.16
retrodetector installed: no
samtools: samtools 1.16.1 Using htslib 1.21 
time: time (GNU Time) 1.9
coreutils: sha256sum (GNU coreutils) 8.32
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 3. The checksum checks of the inputs

All checks ran before step A, in the same job, and the job would have stopped at the first that failed. **[ran]**

The nine files on scratch against the manifests that the specification names (`sha256sum -c`, `provenance/run-logs/check.inputs.txt`; the digests that were expected are in `provenance/run-logs/inputs.expected.sha256`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_intron_support.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_support.tsv: OK
```

The digest that the specification itself gives for `PLACES`, `84fcecf1...5a9e`, is on 1 line of the digests that were expected, so it is the digest of `left-on-cluster.tsv` of run report 011 and of the file. **[ran]**

Sizes and lines of `E`, `ROWS`, and `PLACES` (`provenance/run-logs/check.lines.tsv`): **[ran]**

| File | Bytes | Lines |
|---|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 110,496,888 | 673,273 |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | 142,109,840 | 673,273 |
| `/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv` | 159,393,199 | 673,273 |

The reports in the checkout against their own `files.sha256` (`provenance/run-logs/check.reports.txt`): **[ran]**

```
report 006: 128 files listed, 128 hold
report 009: 121 files listed, 121 hold
report 010: 113 files listed, 113 hold
report 011: 75 files listed, 75 hold
```

The five tables of those reports that this run reads (`provenance/run-logs/check.tables_read.txt`): **[ran]**

```
genome/cli.w10/cli.w10.genome_intron_support.tsv: OK
genome/cli.w10/cli.w10.genome_support.tsv: OK
compare/probe50.junctions.tsv: OK
all/probe50.summary.json: OK
genome/iso1/iso1.genome_evidence.summary.json: OK
```


The report of run 010 is in the checkout, since pull request 47 is merged, so its manifests were read from the checkout and not from the commit that the specification names. **[ran]**

## 4. Commands, Slurm scripts, and jobs

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in the section on resources: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41713764 | `rd012_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 2 | 8G | 2026-12-11T15:04:32 | 00:02:23 | COMPLETED, 0:0 | 2612844K | `g-c-1-4-29` |
| 41713765 | `rd012_main` | `provenance/scripts/main.sbatch`: the checksum checks, steps A to D, the things known beforehand, and the files that stay | 2 | 32G | 2026-12-11T15:07:13 | 00:04:47 | COMPLETED, 0:0 | 10600388K | `g-c-1-4-13` |


The job ids (`provenance/jobids.txt`): **[ran]**

```
setup=41713764
main=41713765 (the checksum checks, steps A to D, the things known beforehand, and the files that stay)
```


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

The step printed (`provenance/run-logs/A.records.txt`): **[ran]**

```
673272 rows of /scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv
```

`long/records.tsv` has 673,273 lines: the header and 673,272 rows. **[ran]**


The step stops when a record is not the one that the evidence table gives for its number, or when its count of aligned bases in the window is not the table's. It did not stop. **[ran]**

## 7. Step B: the long reads of run 001, the conditions

The step stops when the molecules of an intron or of a junction that it counts under `as_now` are not those of the two tables of run 009, or when a line of `PLACES` is of another read or category than the row. It did not stop. **[ran]**

The step printed (`provenance/run-logs/B.compare.txt`): **[ran]**

```
as_now: 0 of 673272 rows rejected, 0 of 62217 molecules at an intron lost, 351 of 351 introns still called
aligned_1: 235448 of 673272 rows rejected, 3594 of 62217 molecules at an intron lost, 330 of 351 introns still called
aligned_5: 387306 of 673272 rows rejected, 6972 of 62217 molecules at an intron lost, 317 of 351 introns still called
aligned_10: 496404 of 673272 rows rejected, 20578 of 62217 molecules at an intron lost, 253 of 351 introns still called
not_crossed: 265371 of 673272 rows rejected, 4404 of 62217 molecules at an intron lost, 329 of 351 introns still called
boundary_aligned: 298074 of 673272 rows rejected, 7885 of 62217 molecules at an intron lost, 317 of 351 introns still called
junction_held: 320600 of 673272 rows rejected, 9434 of 62217 molecules at an intron lost, 307 of 351 introns still called
aligned_1_and_not_crossed: 276268 of 673272 rows rejected, 5102 of 62217 molecules at an intron lost, 326 of 351 introns still called
aligned_5_and_not_crossed: 417516 of 673272 rows rejected, 7666 of 62217 molecules at an intron lost, 316 of 351 introns still called
aligned_5_and_boundary_aligned: 430070 of 673272 rows rejected, 10073 of 62217 molecules at an intron lost, 308 of 351 introns still called
aligned_5_and_junction_held: 452490 of 673272 rows rejected, 11584 of 62217 molecules at an intron lost, 299 of 351 introns still called
```

**As it is now** (`as_now`): 673,272 rows, 586,679 of them of a category that counts, 62,217 pairs of a molecule and an intron that count, 351 introns called, of 219 genes. The window is 10 bases and the minimum is 10 molecules. **[ran]**

**Each condition** (`long/aligned.conditions.tsv`). A share of rows is of the 673,272 rows, and of rows that count of the 586,679. A molecule is lost at an intron when it loses its last row that qualifies there: **[ran]**

| Condition | Rows rejected | Share | Of them, rows whose category counts | Share | Molecules lost at an intron (`molecule_introns_lost`) | Share | Introns with such a molecule | Introns that keep their call | Genes that keep their call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 0 | 0.0% | 0 | 0.0% | 0 | 0.0% | 0 | 351 of 351 | 219 of 219 |
| `aligned_1` | 235,448 | 35.0% | 231,873 | 39.5% | 3,594 | 5.8% | 66 | 330 of 351 | 209 of 219 |
| `aligned_5` | 387,306 | 57.5% | 379,426 | 64.7% | 6,972 | 11.2% | 90 | 317 of 351 | 202 of 219 |
| `aligned_10` | 496,404 | 73.7% | 448,347 | 76.4% | 20,578 | 33.1% | 494 | 253 of 351 | 167 of 219 |
| `not_crossed` | 265,371 | 39.4% | 261,240 | 44.5% | 4,404 | 7.1% | 78 | 329 of 351 | 210 of 219 |
| `boundary_aligned` | 298,074 | 44.3% | 287,814 | 49.1% | 7,885 | 12.7% | 190 | 317 of 351 | 206 of 219 |
| `junction_held` | 320,600 | 47.6% | 304,379 | 51.9% | 9,434 | 15.2% | 244 | 307 of 351 | 200 of 219 |
| `aligned_1_and_not_crossed` | 276,268 | 41.0% | 271,897 | 46.3% | 5,102 | 8.2% | 84 | 326 of 351 | 208 of 219 |
| `aligned_5_and_not_crossed` | 417,516 | 62.0% | 409,262 | 69.8% | 7,666 | 12.3% | 96 | 316 of 351 | 202 of 219 |
| `aligned_5_and_boundary_aligned` | 430,070 | 63.9% | 416,413 | 71.0% | 10,073 | 16.2% | 197 | 308 of 351 | 200 of 219 |
| `aligned_5_and_junction_held` | 452,490 | 67.2% | 432,872 | 73.8% | 11,584 | 18.6% | 251 | 299 of 351 | 194 of 219 |

**The junctions that keep their call, for each pair of `majority_in_run_003` and `still_called`** (`long/aligned.by_class.tsv`, column `called`). The first line gives the junctions of each pair, and the others the junctions that are called under each condition: **[ran]**

|  | `conflicting`, `yes` | `intron_deleted`, `yes` | `intron_present`, `no` | `intron_present`, `yes` | `mapped_elsewhere`, `yes` | `none`, `yes` | `not_in_the_table` | `unclear`, `yes` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| junctions | 10 | 45 | 734 | 133 | 574 | 4 | 1,695 | 1 |
| junctions with rows | 10 | 45 | 734 | 133 | 574 | 4 | 1,695 | 1 |
| `as_now` | 10 | 45 | 0 | 133 | 574 | 4 | 0 | 1 |
| `aligned_1` | 10 | 30 | 0 | 107 | 549 | 4 | 0 | 1 |
| `aligned_5` | 10 | 29 | 0 | 93 | 533 | 4 | 0 | 0 |
| `aligned_10` | 10 | 19 | 0 | 55 | 449 | 3 | 0 | 0 |
| `not_crossed` | 10 | 31 | 0 | 107 | 547 | 4 | 0 | 1 |
| `boundary_aligned` | 10 | 22 | 0 | 105 | 534 | 4 | 0 | 1 |
| `junction_held` | 10 | 19 | 0 | 103 | 529 | 4 | 0 | 0 |
| `aligned_1_and_not_crossed` | 10 | 30 | 0 | 107 | 541 | 4 | 0 | 1 |
| `aligned_5_and_not_crossed` | 10 | 29 | 0 | 92 | 533 | 4 | 0 | 0 |
| `aligned_5_and_boundary_aligned` | 10 | 21 | 0 | 90 | 528 | 4 | 0 | 0 |
| `aligned_5_and_junction_held` | 10 | 18 | 0 | 88 | 523 | 4 | 0 | 0 |

The molecules that count at the junctions of each pair, under each condition (column `molecules`): **[ran]**

|  | `conflicting`, `yes` | `intron_deleted`, `yes` | `intron_present`, `no` | `intron_present`, `yes` | `mapped_elsewhere`, `yes` | `none`, `yes` | `not_in_the_table` | `unclear`, `yes` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 457 | 5,505 | 206 | 13,480 | 106,562 | 612 | 883 | 79 |
| `aligned_1` | 450 | 3,717 | 206 | 11,132 | 101,549 | 610 | 803 | 76 |
| `aligned_5` | 450 | 3,642 | 204 | 9,651 | 97,839 | 609 | 792 | 1 |
| `aligned_10` | 437 | 1,457 | 96 | 5,822 | 76,531 | 434 | 362 | 0 |
| `not_crossed` | 450 | 3,785 | 206 | 11,136 | 100,044 | 593 | 813 | 79 |
| `boundary_aligned` | 442 | 1,765 | 188 | 10,640 | 95,814 | 471 | 688 | 76 |
| `junction_held` | 442 | 1,382 | 179 | 10,177 | 94,874 | 470 | 635 | 5 |
| `aligned_1_and_not_crossed` | 450 | 3,709 | 206 | 11,121 | 99,042 | 593 | 799 | 76 |
| `aligned_5_and_not_crossed` | 450 | 3,634 | 204 | 9,626 | 96,699 | 496 | 790 | 1 |
| `aligned_5_and_boundary_aligned` | 442 | 1,690 | 188 | 9,269 | 93,818 | 452 | 683 | 1 |
| `aligned_5_and_junction_held` | 442 | 1,307 | 179 | 8,806 | 92,845 | 452 | 630 | 1 |

**The rows by where run 011 found their two read bases (`pattern`) and by category** (`long/aligned.by_row_class.tsv`), with the rows that `aligned_1`, `boundary_aligned`, and `aligned_5_and_boundary_aligned` leave. This is a table of rows, and rows are not molecules: **[ran]**

| Pattern of run 011 | Category | Rows | Left by `aligned_1` | Share | Left by `boundary_aligned` | Share | Left by `aligned_5_and_boundary_aligned` | Share |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `between_genes+between_genes` | `elsewhere` | 1,298 | 1,156 | 89.1% | 1,105 | 85.1% | 1,105 | 85.1% |
| `no_place` | `not_aligned` | 26,589 | 17,373 | 65.3% | 13,316 | 50.1% | 6,027 | 22.7% |
| `other_contig` | `elsewhere` | 84,433 | 81,111 | 96.1% | 77,324 | 91.6% | 76,561 | 90.7% |
| `other_contig` | `unclear` | 154 | 147 | 95.5% | 137 | 89.0% | 137 | 89.0% |
| `other_exon+other_exon` | `elsewhere` | 20,268 | 19,066 | 94.1% | 18,346 | 90.5% | 17,966 | 88.6% |
| `other_exon+other_exon` | `unclear` | 360 | 360 | 100.0% | 360 | 100.0% | 360 | 100.0% |
| `other_exon+other_nonexon` | `elsewhere` | 11,693 | 11,649 | 99.6% | 10,001 | 85.5% | 9,637 | 82.4% |
| `other_exon+parent_nonexon` | `parent_with_intron` | 2 | 2 | 100.0% | 2 | 100.0% | 2 | 100.0% |
| `other_nonexon+other_nonexon` | `elsewhere` | 991 | 86 | 8.7% | 84 | 8.5% | 84 | 8.5% |
| `parent_exon+between_genes` | `unclear` | 2 | 2 | 100.0% | 1 | 50.0% | 1 | 50.0% |
| `parent_exon+other_exon` | `parent_with_intron` | 1,245 | 1,245 | 100.0% | 1,088 | 87.4% | 1,088 | 87.4% |
| `parent_exon+other_nonexon` | `unclear` | 1 | 1 | 100.0% | 1 | 100.0% | 1 | 100.0% |
| `parent_exon+parent_exon` | `elsewhere` | 374,566 | 177,897 | 47.5% | 143,655 | 38.4% | 33,930 | 9.1% |
| `parent_exon+parent_exon` | `parent_with_intron` | 6,043 | 6,040 | 100.0% | 6,011 | 99.5% | 6,008 | 99.4% |
| `parent_exon+parent_exon` | `parent_without_intron` | 4,137 | 4,137 | 100.0% | 1,415 | 34.2% | 1,415 | 34.2% |
| `parent_exon+parent_exon` | `unclear` | 37,149 | 27,000 | 72.7% | 21,553 | 58.0% | 18,051 | 48.6% |
| `parent_exon+parent_nonexon` | `elsewhere` | 9,449 | 5,460 | 57.8% | 3,346 | 35.4% | 911 | 9.6% |
| `parent_exon+parent_nonexon` | `parent_with_intron` | 77,895 | 75,453 | 96.9% | 68,968 | 88.5% | 65,601 | 84.2% |
| `parent_exon+parent_nonexon` | `parent_without_intron` | 198 | 198 | 100.0% | 194 | 98.0% | 194 | 98.0% |
| `parent_exon+parent_nonexon` | `unclear` | 3,800 | 2,471 | 65.0% | 2,247 | 59.1% | 1,791 | 47.1% |
| `parent_nonexon+between_genes` | `parent_with_intron` | 1 | 1 | 100.0% | 1 | 100.0% | 1 | 100.0% |
| `parent_nonexon+other_nonexon` | `parent_with_intron` | 159 | 159 | 100.0% | 159 | 100.0% | 159 | 100.0% |
| `parent_nonexon+parent_nonexon` | `elsewhere` | 9,091 | 4,807 | 52.9% | 3,909 | 43.0% | 411 | 4.5% |
| `parent_nonexon+parent_nonexon` | `parent_with_intron` | 1,248 | 118 | 9.5% | 104 | 8.3% | 77 | 6.2% |
| `parent_nonexon+parent_nonexon` | `unclear` | 2,500 | 1,885 | 75.4% | 1,871 | 74.8% | 1,684 | 67.4% |

**What the records do at the junction** (`long/aligned.summary.json` and `long/aligned.kinds.tsv`). `boundary` says whether a read base is aligned to both, one, or neither of the two bases that meet at the junction, and `crossed_by` whether one deletion (`D`) or skip (`N`) covers both: **[ran]**

| Rows | Count | Share of 673,272 |
|---|---:|---:|
| `boundary` `both` | 375,198 | 55.7% |
| `boundary` `one` | 32,703 | 4.9% |
| `boundary` `neither` | 265,371 | 39.4% |
| `crossed_by` `D` | 265,371 | 39.4% |
| `crossed_by` `N` | 0 | 0.0% |
| `crossed_by` empty (not crossed) | 407,901 | 60.6% |
| read bases inserted at the junction | 22,526 | 3.3% |
| no aligned base on a side (`smaller_flank` 0) | 235,448 | 35.0% |

The rows by `boundary` and `crossed_by` together (summed from `aligned.kinds.tsv`): **[ran]**

| `boundary` | `crossed_by` | Rows | Share |
|---|---|---:|---:|
| `both` | not crossed | 375,198 | 55.7% |
| `neither` | `D` | 265,371 | 39.4% |
| `one` | not crossed | 32,703 | 4.9% |

The ten kinds with the most rows, of 196 kinds. `smaller_flank` is the smaller of the aligned bases on the two sides, and `inserted_at_junction` the read bases inserted between the two bases: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | Rows | Share |
|---:|---|---|---:|---|---:|---:|
| 0 | `neither` | `D` | 0 | `elsewhere` | 201,410 | 29.9% |
| 10 | `both` | . | 0 | `elsewhere` | 101,655 | 15.1% |
| 4 | `both` | . | 0 | `elsewhere` | 63,823 | 9.5% |
| 3 | `both` | . | 0 | `elsewhere` | 50,086 | 7.4% |
| 10 | `both` | . | 0 | `parent_with_intron` | 33,441 | 5.0% |
| 5 | `neither` | `D` | 0 | `elsewhere` | 23,374 | 3.5% |
| 9 | `both` | . | 0 | `parent_with_intron` | 16,977 | 2.5% |
| 10 | `both` | . | 0 | `unclear` | 16,239 | 2.4% |
| 9 | `both` | . | 0 | `elsewhere` | 12,669 | 1.9% |
| 0 | `neither` | `D` | 0 | `unclear` | 11,144 | 1.7% |


### The five things known beforehand

`provenance/run-logs/B.known_beforehand.tsv`, from `known_beforehand.py`, which reads the tables of the step. 21 of 21 checks hold: **[ran]**

| Check | Expected | Found | Holds |
|---|---|---|---|
| conditions.tsv: lines on which rows is not 673,272 | 0 | 0 | yes |
| conditions.tsv: rows that aligned_10 leaves | 176868 | 176868 | yes |
| conditions.tsv: rows that aligned_1 rejects | 235448 | 235448 | yes |
| as_now: introns called | 351 | 351 | yes |
| as_now: genes called | 219 | 219 | yes |
| by_class.tsv, as_now: the junctions of the seven pairs, in the order of the table | 10, 45, 734, 133, 574, 4, 1 | 10, 45, 734, 133, 574, 4, 1 | yes |
| by_class.tsv, as_now: the pairs | conflicting/yes, intron_deleted/yes, intron_present/no, intron_present/yes, mapped_elsewhere/yes, none/yes, unclear/yes | conflicting/yes, intron_deleted/yes, intron_present/no, intron_present/yes, mapped_elsewhere/yes, none/yes, unclear/yes | yes |
| by_class.tsv, as_now: junctions under not_in_the_table | 1695 | 1695 | yes |
| by_class.tsv, as_now: pairs with yes whose junctions are not all called | 0 | 0 | yes |
| by_class.tsv, as_now: called junctions of the pairs with yes, together | 767 | 767 | yes |
| by_class.tsv, as_now: called junctions of the pair with no (the 734) | 0 | 0 | yes |
| by_class.tsv, as_now: called junctions under not_in_the_table | 0 | 0 | yes |
| by_row_class.tsv: rows under not_in_the_table | 0 | 0 | yes |
| by_row_class.tsv: pairs of a category and a pattern | 25 | 25 | yes |
| by_row_class.tsv: pairs whose rows are not those of rows_by_category_and_pattern of run 011 | 0 | 0 | yes |
| by_row_class.tsv: rows in all | 673272 | 673272 | yes |
| by_class.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| by_row_class.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| conditions.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| introns.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| junctions.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |


### The tables of step B, whole

`long/aligned.conditions.tsv`, whole (11 lines and the header): **[ran]**

| `condition` | `rows` | `rows_left` | `rows_rejected` | `counting_rows` | `counting_rows_left` | `counting_rows_rejected` | `molecule_introns` | `molecule_introns_left` | `molecule_introns_lost` | `introns_with_a_molecule_lost` | `introns_called` | `introns_called_left` | `introns_called_lost` | `genes_called` | `genes_called_left` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 673,272 | 673,272 | 0 | 586,679 | 586,679 | 0 | 62,217 | 62,217 | 0 | 0 | 351 | 351 | 0 | 219 | 219 |
| `aligned_1` | 673,272 | 437,824 | 235,448 | 586,679 | 354,806 | 231,873 | 62,217 | 58,623 | 3,594 | 66 | 351 | 330 | 21 | 219 | 209 |
| `aligned_5` | 673,272 | 285,966 | 387,306 | 586,679 | 207,253 | 379,426 | 62,217 | 55,245 | 6,972 | 90 | 351 | 317 | 34 | 219 | 202 |
| `aligned_10` | 673,272 | 176,868 | 496,404 | 586,679 | 138,332 | 448,347 | 62,217 | 41,639 | 20,578 | 494 | 351 | 253 | 98 | 219 | 167 |
| `not_crossed` | 673,272 | 407,901 | 265,371 | 586,679 | 325,439 | 261,240 | 62,217 | 57,813 | 4,404 | 78 | 351 | 329 | 22 | 219 | 210 |
| `boundary_aligned` | 673,272 | 375,198 | 298,074 | 586,679 | 298,865 | 287,814 | 62,217 | 54,332 | 7,885 | 190 | 351 | 317 | 34 | 219 | 206 |
| `junction_held` | 673,272 | 352,672 | 320,600 | 586,679 | 282,300 | 304,379 | 62,217 | 52,783 | 9,434 | 244 | 351 | 307 | 44 | 219 | 200 |
| `aligned_1_and_not_crossed` | 673,272 | 397,004 | 276,268 | 586,679 | 314,782 | 271,897 | 62,217 | 57,115 | 5,102 | 84 | 351 | 326 | 25 | 219 | 208 |
| `aligned_5_and_not_crossed` | 673,272 | 255,756 | 417,516 | 586,679 | 177,417 | 409,262 | 62,217 | 54,551 | 7,666 | 96 | 351 | 316 | 35 | 219 | 202 |
| `aligned_5_and_boundary_aligned` | 673,272 | 243,202 | 430,070 | 586,679 | 170,266 | 416,413 | 62,217 | 52,144 | 10,073 | 197 | 351 | 308 | 43 | 219 | 200 |
| `aligned_5_and_junction_held` | 673,272 | 220,782 | 452,490 | 586,679 | 153,807 | 432,872 | 62,217 | 50,633 | 11,584 | 251 | 351 | 299 | 52 | 219 | 194 |

`long/aligned.by_class.tsv`, whole (88 lines and the header): **[ran]**

| `majority_in_run_003` | `still_called` | `condition` | `junctions` | `junctions_with_rows` | `genes` | `called` | `genes_called` | `molecules` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `conflicting` | `yes` | `as_now` | 10 | 10 | 6 | 10 | 6 | 457 |
| `conflicting` | `yes` | `aligned_1` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `aligned_5` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `aligned_10` | 10 | 10 | 6 | 10 | 6 | 437 |
| `conflicting` | `yes` | `not_crossed` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `boundary_aligned` | 10 | 10 | 6 | 10 | 6 | 442 |
| `conflicting` | `yes` | `junction_held` | 10 | 10 | 6 | 10 | 6 | 442 |
| `conflicting` | `yes` | `aligned_1_and_not_crossed` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `aligned_5_and_not_crossed` | 10 | 10 | 6 | 10 | 6 | 450 |
| `conflicting` | `yes` | `aligned_5_and_boundary_aligned` | 10 | 10 | 6 | 10 | 6 | 442 |
| `conflicting` | `yes` | `aligned_5_and_junction_held` | 10 | 10 | 6 | 10 | 6 | 442 |
| `intron_deleted` | `yes` | `as_now` | 45 | 45 | 21 | 45 | 21 | 5,505 |
| `intron_deleted` | `yes` | `aligned_1` | 45 | 45 | 21 | 30 | 17 | 3,717 |
| `intron_deleted` | `yes` | `aligned_5` | 45 | 45 | 21 | 29 | 16 | 3,642 |
| `intron_deleted` | `yes` | `aligned_10` | 45 | 45 | 21 | 19 | 13 | 1,457 |
| `intron_deleted` | `yes` | `not_crossed` | 45 | 45 | 21 | 31 | 18 | 3,785 |
| `intron_deleted` | `yes` | `boundary_aligned` | 45 | 45 | 21 | 22 | 15 | 1,765 |
| `intron_deleted` | `yes` | `junction_held` | 45 | 45 | 21 | 19 | 12 | 1,382 |
| `intron_deleted` | `yes` | `aligned_1_and_not_crossed` | 45 | 45 | 21 | 30 | 17 | 3,709 |
| `intron_deleted` | `yes` | `aligned_5_and_not_crossed` | 45 | 45 | 21 | 29 | 16 | 3,634 |
| `intron_deleted` | `yes` | `aligned_5_and_boundary_aligned` | 45 | 45 | 21 | 21 | 14 | 1,690 |
| `intron_deleted` | `yes` | `aligned_5_and_junction_held` | 45 | 45 | 21 | 18 | 11 | 1,307 |
| `intron_present` | `no` | `as_now` | 734 | 734 | 254 | 0 | 0 | 206 |
| `intron_present` | `no` | `aligned_1` | 734 | 734 | 254 | 0 | 0 | 206 |
| `intron_present` | `no` | `aligned_5` | 734 | 734 | 254 | 0 | 0 | 204 |
| `intron_present` | `no` | `aligned_10` | 734 | 734 | 254 | 0 | 0 | 96 |
| `intron_present` | `no` | `not_crossed` | 734 | 734 | 254 | 0 | 0 | 206 |
| `intron_present` | `no` | `boundary_aligned` | 734 | 734 | 254 | 0 | 0 | 188 |
| `intron_present` | `no` | `junction_held` | 734 | 734 | 254 | 0 | 0 | 179 |
| `intron_present` | `no` | `aligned_1_and_not_crossed` | 734 | 734 | 254 | 0 | 0 | 206 |
| `intron_present` | `no` | `aligned_5_and_not_crossed` | 734 | 734 | 254 | 0 | 0 | 204 |
| `intron_present` | `no` | `aligned_5_and_boundary_aligned` | 734 | 734 | 254 | 0 | 0 | 188 |
| `intron_present` | `no` | `aligned_5_and_junction_held` | 734 | 734 | 254 | 0 | 0 | 179 |
| `intron_present` | `yes` | `as_now` | 133 | 133 | 69 | 133 | 69 | 13,480 |
| `intron_present` | `yes` | `aligned_1` | 133 | 133 | 69 | 107 | 63 | 11,132 |
| `intron_present` | `yes` | `aligned_5` | 133 | 133 | 69 | 93 | 61 | 9,651 |
| `intron_present` | `yes` | `aligned_10` | 133 | 133 | 69 | 55 | 40 | 5,822 |
| `intron_present` | `yes` | `not_crossed` | 133 | 133 | 69 | 107 | 63 | 11,136 |
| `intron_present` | `yes` | `boundary_aligned` | 133 | 133 | 69 | 105 | 62 | 10,640 |
| `intron_present` | `yes` | `junction_held` | 133 | 133 | 69 | 103 | 61 | 10,177 |
| `intron_present` | `yes` | `aligned_1_and_not_crossed` | 133 | 133 | 69 | 107 | 63 | 11,121 |
| `intron_present` | `yes` | `aligned_5_and_not_crossed` | 133 | 133 | 69 | 92 | 60 | 9,626 |
| `intron_present` | `yes` | `aligned_5_and_boundary_aligned` | 133 | 133 | 69 | 90 | 59 | 9,269 |
| `intron_present` | `yes` | `aligned_5_and_junction_held` | 133 | 133 | 69 | 88 | 58 | 8,806 |
| `mapped_elsewhere` | `yes` | `as_now` | 574 | 574 | 130 | 574 | 130 | 106,562 |
| `mapped_elsewhere` | `yes` | `aligned_1` | 574 | 574 | 130 | 549 | 127 | 101,549 |
| `mapped_elsewhere` | `yes` | `aligned_5` | 574 | 574 | 130 | 533 | 123 | 97,839 |
| `mapped_elsewhere` | `yes` | `aligned_10` | 574 | 574 | 130 | 449 | 109 | 76,531 |
| `mapped_elsewhere` | `yes` | `not_crossed` | 574 | 574 | 130 | 547 | 127 | 100,044 |
| `mapped_elsewhere` | `yes` | `boundary_aligned` | 574 | 574 | 130 | 534 | 126 | 95,814 |
| `mapped_elsewhere` | `yes` | `junction_held` | 574 | 574 | 130 | 529 | 124 | 94,874 |
| `mapped_elsewhere` | `yes` | `aligned_1_and_not_crossed` | 574 | 574 | 130 | 541 | 126 | 99,042 |
| `mapped_elsewhere` | `yes` | `aligned_5_and_not_crossed` | 574 | 574 | 130 | 533 | 123 | 96,699 |
| `mapped_elsewhere` | `yes` | `aligned_5_and_boundary_aligned` | 574 | 574 | 130 | 528 | 123 | 93,818 |
| `mapped_elsewhere` | `yes` | `aligned_5_and_junction_held` | 574 | 574 | 130 | 523 | 121 | 92,845 |
| `none` | `yes` | `as_now` | 4 | 4 | 2 | 4 | 2 | 612 |
| `none` | `yes` | `aligned_1` | 4 | 4 | 2 | 4 | 2 | 610 |
| `none` | `yes` | `aligned_5` | 4 | 4 | 2 | 4 | 2 | 609 |
| `none` | `yes` | `aligned_10` | 4 | 4 | 2 | 3 | 2 | 434 |
| `none` | `yes` | `not_crossed` | 4 | 4 | 2 | 4 | 2 | 593 |
| `none` | `yes` | `boundary_aligned` | 4 | 4 | 2 | 4 | 2 | 471 |
| `none` | `yes` | `junction_held` | 4 | 4 | 2 | 4 | 2 | 470 |
| `none` | `yes` | `aligned_1_and_not_crossed` | 4 | 4 | 2 | 4 | 2 | 593 |
| `none` | `yes` | `aligned_5_and_not_crossed` | 4 | 4 | 2 | 4 | 2 | 496 |
| `none` | `yes` | `aligned_5_and_boundary_aligned` | 4 | 4 | 2 | 4 | 2 | 452 |
| `none` | `yes` | `aligned_5_and_junction_held` | 4 | 4 | 2 | 4 | 2 | 452 |
| `not_in_the_table` | `not_in_the_table` | `as_now` | 1,695 | 1,695 | 682 | 0 | 0 | 883 |
| `not_in_the_table` | `not_in_the_table` | `aligned_1` | 1,695 | 1,695 | 682 | 0 | 0 | 803 |
| `not_in_the_table` | `not_in_the_table` | `aligned_5` | 1,695 | 1,695 | 682 | 0 | 0 | 792 |
| `not_in_the_table` | `not_in_the_table` | `aligned_10` | 1,695 | 1,695 | 682 | 0 | 0 | 362 |
| `not_in_the_table` | `not_in_the_table` | `not_crossed` | 1,695 | 1,695 | 682 | 0 | 0 | 813 |
| `not_in_the_table` | `not_in_the_table` | `boundary_aligned` | 1,695 | 1,695 | 682 | 0 | 0 | 688 |
| `not_in_the_table` | `not_in_the_table` | `junction_held` | 1,695 | 1,695 | 682 | 0 | 0 | 635 |
| `not_in_the_table` | `not_in_the_table` | `aligned_1_and_not_crossed` | 1,695 | 1,695 | 682 | 0 | 0 | 799 |
| `not_in_the_table` | `not_in_the_table` | `aligned_5_and_not_crossed` | 1,695 | 1,695 | 682 | 0 | 0 | 790 |
| `not_in_the_table` | `not_in_the_table` | `aligned_5_and_boundary_aligned` | 1,695 | 1,695 | 682 | 0 | 0 | 683 |
| `not_in_the_table` | `not_in_the_table` | `aligned_5_and_junction_held` | 1,695 | 1,695 | 682 | 0 | 0 | 630 |
| `unclear` | `yes` | `as_now` | 1 | 1 | 1 | 1 | 1 | 79 |
| `unclear` | `yes` | `aligned_1` | 1 | 1 | 1 | 1 | 1 | 76 |
| `unclear` | `yes` | `aligned_5` | 1 | 1 | 1 | 0 | 0 | 1 |
| `unclear` | `yes` | `aligned_10` | 1 | 1 | 1 | 0 | 0 | 0 |
| `unclear` | `yes` | `not_crossed` | 1 | 1 | 1 | 1 | 1 | 79 |
| `unclear` | `yes` | `boundary_aligned` | 1 | 1 | 1 | 1 | 1 | 76 |
| `unclear` | `yes` | `junction_held` | 1 | 1 | 1 | 0 | 0 | 5 |
| `unclear` | `yes` | `aligned_1_and_not_crossed` | 1 | 1 | 1 | 1 | 1 | 76 |
| `unclear` | `yes` | `aligned_5_and_not_crossed` | 1 | 1 | 1 | 0 | 0 | 1 |
| `unclear` | `yes` | `aligned_5_and_boundary_aligned` | 1 | 1 | 1 | 0 | 0 | 1 |
| `unclear` | `yes` | `aligned_5_and_junction_held` | 1 | 1 | 1 | 0 | 0 | 1 |

`long/aligned.by_row_class.tsv`, whole (25 lines and the header): **[ran]**

| `pattern` | `category` | `rows` | `left_aligned_1` | `left_aligned_5` | `left_aligned_10` | `left_not_crossed` | `left_boundary_aligned` | `left_junction_held` | `left_aligned_1_and_not_crossed` | `left_aligned_5_and_not_crossed` | `left_aligned_5_and_boundary_aligned` | `left_aligned_5_and_junction_held` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `between_genes+between_genes` | `elsewhere` | 1,298 | 1,156 | 1,108 | 885 | 1,108 | 1,105 | 1,105 | 1,108 | 1,108 | 1,105 | 1,105 |
| `no_place` | `not_aligned` | 26,589 | 17,373 | 8,650 | 5,311 | 15,107 | 13,316 | 12,102 | 14,553 | 6,447 | 6,027 | 4,817 |
| `other_contig` | `elsewhere` | 84,433 | 81,111 | 79,372 | 62,434 | 79,731 | 77,324 | 76,439 | 79,138 | 78,372 | 76,561 | 75,676 |
| `other_contig` | `unclear` | 154 | 147 | 147 | 29 | 147 | 137 | 137 | 147 | 147 | 137 | 137 |
| `other_exon+other_exon` | `elsewhere` | 20,268 | 19,066 | 18,379 | 14,941 | 18,761 | 18,346 | 18,338 | 18,761 | 18,379 | 17,966 | 17,958 |
| `other_exon+other_exon` | `unclear` | 360 | 360 | 360 | 348 | 360 | 360 | 360 | 360 | 360 | 360 | 360 |
| `other_exon+other_nonexon` | `elsewhere` | 11,693 | 11,649 | 10,811 | 4,781 | 11,636 | 10,001 | 9,513 | 11,636 | 10,802 | 9,637 | 9,149 |
| `other_exon+parent_nonexon` | `parent_with_intron` | 2 | 2 | 2 | 0 | 2 | 2 | 2 | 2 | 2 | 2 | 2 |
| `other_nonexon+other_nonexon` | `elsewhere` | 991 | 86 | 86 | 84 | 86 | 84 | 84 | 86 | 86 | 84 | 84 |
| `parent_exon+between_genes` | `unclear` | 2 | 2 | 2 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `parent_exon+other_exon` | `parent_with_intron` | 1,245 | 1,245 | 1,245 | 1,054 | 1,245 | 1,088 | 1,084 | 1,245 | 1,245 | 1,088 | 1,084 |
| `parent_exon+other_nonexon` | `unclear` | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `parent_exon+parent_exon` | `elsewhere` | 374,566 | 177,897 | 55,990 | 28,331 | 157,642 | 143,655 | 133,615 | 149,544 | 34,450 | 33,930 | 23,910 |
| `parent_exon+parent_exon` | `parent_with_intron` | 6,043 | 6,040 | 6,034 | 3,765 | 6,038 | 6,011 | 5,842 | 6,037 | 6,032 | 6,008 | 5,839 |
| `parent_exon+parent_exon` | `parent_without_intron` | 4,137 | 4,137 | 4,137 | 1,374 | 4,113 | 1,415 | 1,041 | 4,113 | 4,113 | 1,415 | 1,041 |
| `parent_exon+parent_exon` | `unclear` | 37,149 | 27,000 | 21,319 | 16,366 | 23,927 | 21,553 | 18,293 | 23,107 | 18,134 | 18,051 | 14,872 |
| `parent_exon+parent_nonexon` | `elsewhere` | 9,449 | 5,460 | 2,325 | 648 | 4,026 | 3,346 | 3,120 | 3,901 | 922 | 911 | 685 |
| `parent_exon+parent_nonexon` | `parent_with_intron` | 77,895 | 75,453 | 71,193 | 33,487 | 74,911 | 68,968 | 63,340 | 74,672 | 70,821 | 65,601 | 59,973 |
| `parent_exon+parent_nonexon` | `parent_without_intron` | 198 | 198 | 198 | 4 | 198 | 194 | 194 | 198 | 198 | 194 | 194 |
| `parent_exon+parent_nonexon` | `unclear` | 3,800 | 2,471 | 1,937 | 1,197 | 2,413 | 2,247 | 2,189 | 2,280 | 1,800 | 1,791 | 1,734 |
| `parent_nonexon+between_genes` | `parent_with_intron` | 1 | 1 | 1 | 1 | 1 | 1 | 0 | 1 | 1 | 1 | 0 |
| `parent_nonexon+other_nonexon` | `parent_with_intron` | 159 | 159 | 159 | 159 | 159 | 159 | 1 | 159 | 159 | 159 | 1 |
| `parent_nonexon+parent_nonexon` | `elsewhere` | 9,091 | 4,807 | 745 | 113 | 4,297 | 3,909 | 3,907 | 3,966 | 413 | 411 | 409 |
| `parent_nonexon+parent_nonexon` | `parent_with_intron` | 1,248 | 118 | 79 | 70 | 106 | 104 | 103 | 106 | 79 | 77 | 76 |
| `parent_nonexon+parent_nonexon` | `unclear` | 2,500 | 1,885 | 1,686 | 1,484 | 1,885 | 1,871 | 1,861 | 1,882 | 1,684 | 1,684 | 1,674 |

`long/aligned.kinds.tsv`, whole (196 lines and the header): **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | `rows` |
|---:|---|---|---:|---|---:|
| 0 | `neither` | `D` | 0 | `elsewhere` | 201,410 |
| 0 | `neither` | `D` | 0 | `not_aligned` | 8,662 |
| 0 | `neither` | `D` | 0 | `unclear` | 11,144 |
| 0 | `neither` | `D` | 0 | `parent_with_intron` | 3,335 |
| 0 | `one` | . | 0 | `unclear` | 956 |
| 0 | `one` | . | 0 | `elsewhere` | 9,147 |
| 0 | `one` | . | 0 | `parent_with_intron` | 240 |
| 0 | `one` | . | 0 | `not_aligned` | 554 |
| 1 | `both` | . | 0 | `elsewhere` | 1,450 |
| 1 | `both` | . | 0 | `unclear` | 14 |
| 1 | `both` | . | 0 | `not_aligned` | 78 |
| 1 | `both` | . | 0 | `parent_with_intron` | 108 |
| 1 | `neither` | `D` | 0 | `unclear` | 8 |
| 1 | `neither` | `D` | 0 | `elsewhere` | 429 |
| 1 | `neither` | `D` | 0 | `parent_with_intron` | 2 |
| 1 | `neither` | `D` | 0 | `not_aligned` | 4 |
| 1 | `one` | . | 0 | `elsewhere` | 965 |
| 1 | `one` | . | 0 | `parent_with_intron` | 266 |
| 1 | `one` | . | 0 | `not_aligned` | 7 |
| 1 | `one` | . | 0 | `unclear` | 17 |
| 2 | `both` | . | 0 | `parent_with_intron` | 42 |
| 2 | `both` | . | 0 | `unclear` | 62 |
| 2 | `both` | . | 0 | `elsewhere` | 1,786 |
| 2 | `both` | . | 0 | `not_aligned` | 90 |
| 2 | `both` | . | 1 | `unclear` | 4 |
| 2 | `both` | . | 1 | `elsewhere` | 13 |
| 2 | `both` | . | 1 | `not_aligned` | 1 |
| 2 | `neither` | `D` | 0 | `elsewhere` | 261 |
| 2 | `neither` | `D` | 0 | `parent_with_intron` | 20 |
| 2 | `neither` | `D` | 0 | `unclear` | 1 |
| 2 | `neither` | `D` | 0 | `not_aligned` | 22 |
| 2 | `one` | . | 0 | `elsewhere` | 893 |
| 2 | `one` | . | 0 | `unclear` | 21 |
| 2 | `one` | . | 0 | `not_aligned` | 245 |
| 2 | `one` | . | 0 | `parent_with_intron` | 5 |
| 3 | `both` | . | 0 | `parent_with_intron` | 2,695 |
| 3 | `both` | . | 0 | `elsewhere` | 50,086 |
| 3 | `both` | . | 0 | `not_aligned` | 4,812 |
| 3 | `both` | . | 0 | `unclear` | 2,143 |
| 3 | `both` | . | 1 | `unclear` | 1 |
| 3 | `neither` | `D` | 0 | `elsewhere` | 7,247 |
| 3 | `neither` | `D` | 0 | `unclear` | 712 |
| 3 | `neither` | `D` | 0 | `not_aligned` | 561 |
| 3 | `neither` | `D` | 0 | `parent_with_intron` | 390 |
| 3 | `one` | . | 0 | `elsewhere` | 525 |
| 3 | `one` | . | 0 | `unclear` | 51 |
| 3 | `one` | . | 0 | `parent_with_intron` | 189 |
| 3 | `one` | . | 0 | `not_aligned` | 41 |
| 4 | `both` | . | 0 | `parent_with_intron` | 552 |
| 4 | `both` | . | 0 | `elsewhere` | 63,823 |
| 4 | `both` | . | 0 | `unclear` | 1,844 |
| 4 | `both` | . | 0 | `not_aligned` | 2,305 |
| 4 | `both` | . | 1 | `elsewhere` | 7 |
| 4 | `both` | . | 1 | `unclear` | 6 |
| 4 | `both` | . | 1 | `not_aligned` | 3 |
| 4 | `both` | . | 2 | `unclear` | 67 |
| 4 | `both` | . | 3 | `unclear` | 4 |
| 4 | `neither` | `D` | 0 | `elsewhere` | 871 |
| 4 | `neither` | `D` | 0 | `unclear` | 42 |
| 4 | `neither` | `D` | 0 | `not_aligned` | 30 |
| 4 | `neither` | `D` | 0 | `parent_with_intron` | 10 |
| 4 | `one` | . | 0 | `parent_with_intron` | 26 |
| 4 | `one` | . | 0 | `unclear` | 1,417 |
| 4 | `one` | . | 0 | `elsewhere` | 4,060 |
| 4 | `one` | . | 0 | `not_aligned` | 524 |
| 5 | `both` | . | 0 | `parent_with_intron` | 221 |
| 5 | `both` | . | 0 | `elsewhere` | 2,660 |
| 5 | `both` | . | 0 | `not_aligned` | 70 |
| 5 | `both` | . | 0 | `unclear` | 1,322 |
| 5 | `both` | . | 4 | `parent_with_intron` | 2 |
| 5 | `neither` | `D` | 0 | `elsewhere` | 23,374 |
| 5 | `neither` | `D` | 0 | `unclear` | 3,223 |
| 5 | `neither` | `D` | 0 | `parent_with_intron` | 250 |
| 5 | `neither` | `D` | 0 | `not_aligned` | 2,176 |
| 5 | `neither` | `D` | 0 | `parent_without_intron` | 12 |
| 5 | `one` | . | 0 | `parent_with_intron` | 112 |
| 5 | `one` | . | 0 | `elsewhere` | 299 |
| 5 | `one` | . | 0 | `not_aligned` | 301 |
| 5 | `one` | . | 0 | `unclear` | 64 |
| 5 | `one` | . | 0 | `parent_without_intron` | 2,264 |
| 6 | `both` | . | 0 | `parent_with_intron` | 2,821 |
| 6 | `both` | . | 0 | `elsewhere` | 2,434 |
| 6 | `both` | . | 0 | `unclear` | 13 |
| 6 | `both` | . | 0 | `not_aligned` | 95 |
| 6 | `both` | . | 1 | `parent_with_intron` | 3 |
| 6 | `both` | . | 2 | `elsewhere` | 3 |
| 6 | `both` | . | 3 | `elsewhere` | 2 |
| 6 | `neither` | `D` | 0 | `elsewhere` | 376 |
| 6 | `neither` | `D` | 0 | `unclear` | 81 |
| 6 | `neither` | `D` | 0 | `not_aligned` | 15 |
| 6 | `neither` | `D` | 0 | `parent_with_intron` | 5 |
| 6 | `one` | . | 0 | `elsewhere` | 427 |
| 6 | `one` | . | 0 | `unclear` | 20 |
| 6 | `one` | . | 0 | `not_aligned` | 18 |
| 6 | `one` | . | 0 | `parent_with_intron` | 241 |
| 7 | `both` | . | 0 | `elsewhere` | 2,277 |
| 7 | `both` | . | 0 | `parent_with_intron` | 4,684 |
| 7 | `both` | . | 0 | `not_aligned` | 45 |
| 7 | `both` | . | 0 | `unclear` | 143 |
| 7 | `both` | . | 1 | `elsewhere` | 40 |
| 7 | `both` | . | 1 | `parent_with_intron` | 192 |
| 7 | `both` | . | 2 | `parent_with_intron` | 1 |
| 7 | `both` | . | 2 | `elsewhere` | 1 |
| 7 | `both` | . | 3 | `elsewhere` | 144 |
| 7 | `both` | . | 6 | `elsewhere` | 4 |
| 7 | `both` | . | 7 | `elsewhere` | 16 |
| 7 | `both` | . | 8 | `elsewhere` | 248 |
| 7 | `neither` | `D` | 0 | `unclear` | 20 |
| 7 | `neither` | `D` | 0 | `elsewhere` | 501 |
| 7 | `neither` | `D` | 0 | `not_aligned` | 11 |
| 7 | `neither` | `D` | 0 | `parent_with_intron` | 11 |
| 7 | `one` | . | 0 | `parent_with_intron` | 1,621 |
| 7 | `one` | . | 0 | `elsewhere` | 430 |
| 7 | `one` | . | 0 | `not_aligned` | 49 |
| 7 | `one` | . | 0 | `parent_without_intron` | 4 |
| 8 | `both` | . | 0 | `parent_with_intron` | 8,831 |
| 8 | `both` | . | 0 | `not_aligned` | 107 |
| 8 | `both` | . | 0 | `elsewhere` | 7,281 |
| 8 | `both` | . | 0 | `unclear` | 248 |
| 8 | `both` | . | 0 | `parent_without_intron` | 4 |
| 8 | `both` | . | 1 | `parent_with_intron` | 5 |
| 8 | `both` | . | 1 | `elsewhere` | 16 |
| 8 | `both` | . | 2 | `parent_with_intron` | 24 |
| 8 | `both` | . | 2 | `elsewhere` | 13 |
| 8 | `both` | . | 3 | `elsewhere` | 5 |
| 8 | `both` | . | 3 | `parent_with_intron` | 1 |
| 8 | `both` | . | 4 | `elsewhere` | 2 |
| 8 | `both` | . | 4 | `parent_with_intron` | 49 |
| 8 | `both` | . | 5 | `parent_with_intron` | 1 |
| 8 | `neither` | `D` | 0 | `parent_with_intron` | 106 |
| 8 | `neither` | `D` | 0 | `elsewhere` | 30 |
| 8 | `neither` | `D` | 0 | `not_aligned` | 1 |
| 8 | `neither` | `D` | 0 | `unclear` | 1 |
| 8 | `neither` | `D` | 0 | `parent_without_intron` | 12 |
| 8 | `one` | . | 0 | `parent_without_intron` | 164 |
| 8 | `one` | . | 0 | `not_aligned` | 24 |
| 8 | `one` | . | 0 | `parent_with_intron` | 1,629 |
| 8 | `one` | . | 0 | `elsewhere` | 403 |
| 8 | `one` | . | 0 | `unclear` | 4 |
| 9 | `both` | . | 0 | `elsewhere` | 12,669 |
| 9 | `both` | . | 0 | `parent_with_intron` | 16,977 |
| 9 | `both` | . | 0 | `parent_without_intron` | 219 |
| 9 | `both` | . | 0 | `not_aligned` | 356 |
| 9 | `both` | . | 0 | `unclear` | 814 |
| 9 | `both` | . | 1 | `elsewhere` | 306 |
| 9 | `both` | . | 1 | `unclear` | 26 |
| 9 | `both` | . | 1 | `not_aligned` | 35 |
| 9 | `both` | . | 1 | `parent_with_intron` | 26 |
| 9 | `both` | . | 1 | `parent_without_intron` | 8 |
| 9 | `both` | . | 2 | `elsewhere` | 129 |
| 9 | `both` | . | 2 | `unclear` | 21 |
| 9 | `both` | . | 2 | `parent_with_intron` | 551 |
| 9 | `both` | . | 2 | `not_aligned` | 6 |
| 9 | `both` | . | 3 | `elsewhere` | 117 |
| 9 | `both` | . | 3 | `not_aligned` | 2 |
| 9 | `both` | . | 3 | `parent_with_intron` | 2 |
| 9 | `both` | . | 4 | `elsewhere` | 19 |
| 9 | `both` | . | 5 | `unclear` | 12 |
| 9 | `both` | . | 5 | `elsewhere` | 1 |
| 9 | `both` | . | 5 | `parent_with_intron` | 9 |
| 9 | `both` | . | 6 | `elsewhere` | 1 |
| 9 | `neither` | `D` | 0 | `parent_with_intron` | 2 |
| 9 | `neither` | `D` | 0 | `elsewhere` | 3 |
| 9 | `one` | . | 0 | `parent_without_intron` | 270 |
| 9 | `one` | . | 0 | `not_aligned` | 28 |
| 9 | `one` | . | 0 | `elsewhere` | 2,368 |
| 9 | `one` | . | 0 | `parent_with_intron` | 1,800 |
| 9 | `one` | . | 0 | `unclear` | 14 |
| 10 | `both` | . | 0 | `parent_with_intron` | 33,441 |
| 10 | `both` | . | 0 | `elsewhere` | 101,655 |
| 10 | `both` | . | 0 | `parent_without_intron` | 1,012 |
| 10 | `both` | . | 0 | `not_aligned` | 4,144 |
| 10 | `both` | . | 0 | `unclear` | 16,239 |
| 10 | `both` | . | 1 | `parent_without_intron` | 365 |
| 10 | `both` | . | 1 | `elsewhere` | 9,596 |
| 10 | `both` | . | 1 | `parent_with_intron` | 556 |
| 10 | `both` | . | 1 | `not_aligned` | 1,151 |
| 10 | `both` | . | 1 | `unclear` | 1,563 |
| 10 | `both` | . | 2 | `parent_with_intron` | 752 |
| 10 | `both` | . | 2 | `elsewhere` | 643 |
| 10 | `both` | . | 2 | `unclear` | 9 |
| 10 | `both` | . | 2 | `not_aligned` | 3 |
| 10 | `both` | . | 2 | `parent_without_intron` | 1 |
| 10 | `both` | . | 3 | `parent_with_intron` | 185 |
| 10 | `both` | . | 3 | `elsewhere` | 152 |
| 10 | `both` | . | 3 | `unclear` | 1,447 |
| 10 | `both` | . | 3 | `not_aligned` | 5 |
| 10 | `both` | . | 4 | `parent_with_intron` | 2,998 |
| 10 | `both` | . | 4 | `elsewhere` | 167 |
| 10 | `both` | . | 4 | `unclear` | 24 |
| 10 | `both` | . | 5 | `unclear` | 139 |
| 10 | `both` | . | 5 | `not_aligned` | 8 |
| 10 | `both` | . | 5 | `parent_with_intron` | 598 |
| 10 | `both` | . | 5 | `elsewhere` | 4 |
| 10 | `both` | . | 6 | `unclear` | 5 |
| 10 | `both` | . | 6 | `parent_with_intron` | 6 |

`long/aligned.summary.json`, whole: **[ran]**

```json
{
  "records": "long/records.tsv",
  "rows": "/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv",
  "introns": "/scratch/rranallo-benavidez/retrodetector-work/run012/RetroDetector/docs/dev/run-reports/009/genome/cli.w10/cli.w10.genome_intron_support.tsv",
  "overhang": 10,
  "aligned": [
    1,
    5,
    10
  ],
  "min_support": 10,
  "junction_support": "/scratch/rranallo-benavidez/retrodetector-work/run012/RetroDetector/docs/dev/run-reports/009/genome/cli.w10/cli.w10.genome_support.tsv",
  "classes": "/scratch/rranallo-benavidez/retrodetector-work/run012/RetroDetector/docs/dev/run-reports/006/compare/probe50.junctions.tsv",
  "class_columns": [
    "majority_in_run_003",
    "still_called"
  ],
  "row_classes": "/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv",
  "row_class_columns": [
    "pattern"
  ],
  "rows_by_boundary": {
    "both": 375198,
    "one": 32703,
    "neither": 265371
  },
  "rows_crossed_by": {
    "D": 265371,
    "N": 0
  },
  "rows_with_read_bases_inserted_at_the_junction": 22526,
  "rows_with_no_aligned_base_on_a_side": 235448,
  "conditions": [
    {
      "condition": "as_now",
      "rows": 673272,
      "rows_left": 673272,
      "rows_rejected": 0,
      "counting_rows": 586679,
      "counting_rows_left": 586679,
      "counting_rows_rejected": 0,
      "molecule_introns": 62217,
      "molecule_introns_left": 62217,
      "molecule_introns_lost": 0,
      "introns_with_a_molecule_lost": 0,
      "introns_called": 351,
      "introns_called_left": 351,
      "introns_called_lost": 0,
      "genes_called": 219,
      "genes_called_left": 219
    },
    {
      "condition": "aligned_1",
      "rows": 673272,
      "rows_left": 437824,
      "rows_rejected": 235448,
      "counting_rows": 586679,
      "counting_rows_left": 354806,
      "counting_rows_rejected": 231873,
      "molecule_introns": 62217,
      "molecule_introns_left": 58623,
      "molecule_introns_lost": 3594,
      "introns_with_a_molecule_lost": 66,
      "introns_called": 351,
      "introns_called_left": 330,
      "introns_called_lost": 21,
      "genes_called": 219,
      "genes_called_left": 209
    },
    {
      "condition": "aligned_5",
      "rows": 673272,
      "rows_left": 285966,
      "rows_rejected": 387306,
      "counting_rows": 586679,
      "counting_rows_left": 207253,
      "counting_rows_rejected": 379426,
      "molecule_introns": 62217,
      "molecule_introns_left": 55245,
      "molecule_introns_lost": 6972,
      "introns_with_a_molecule_lost": 90,
      "introns_called": 351,
      "introns_called_left": 317,
      "introns_called_lost": 34,
      "genes_called": 219,
      "genes_called_left": 202
    },
    {
      "condition": "aligned_10",
      "rows": 673272,
      "rows_left": 176868,
      "rows_rejected": 496404,
      "counting_rows": 586679,
      "counting_rows_left": 138332,
      "counting_rows_rejected": 448347,
      "molecule_introns": 62217,
      "molecule_introns_left": 41639,
      "molecule_introns_lost": 20578,
      "introns_with_a_molecule_lost": 494,
      "introns_called": 351,
      "introns_called_left": 253,
      "introns_called_lost": 98,
      "genes_called": 219,
      "genes_called_left": 167
    },
    {
      "condition": "not_crossed",
      "rows": 673272,
      "rows_left": 407901,
      "rows_rejected": 265371,
      "counting_rows": 586679,
      "counting_rows_left": 325439,
      "counting_rows_rejected": 261240,
      "molecule_introns": 62217,
      "molecule_introns_left": 57813,
      "molecule_introns_lost": 4404,
      "introns_with_a_molecule_lost": 78,
      "introns_called": 351,
      "introns_called_left": 329,
      "introns_called_lost": 22,
      "genes_called": 219,
      "genes_called_left": 210
    },
    {
      "condition": "boundary_aligned",
      "rows": 673272,
      "rows_left": 375198,
      "rows_rejected": 298074,
      "counting_rows": 586679,
      "counting_rows_left": 298865,
      "counting_rows_rejected": 287814,
      "molecule_introns": 62217,
      "molecule_introns_left": 54332,
      "molecule_introns_lost": 7885,
      "introns_with_a_molecule_lost": 190,
      "introns_called": 351,
      "introns_called_left": 317,
      "introns_called_lost": 34,
      "genes_called": 219,
      "genes_called_left": 206
    },
    {
      "condition": "junction_held",
      "rows": 673272,
      "rows_left": 352672,
      "rows_rejected": 320600,
      "counting_rows": 586679,
      "counting_rows_left": 282300,
      "counting_rows_rejected": 304379,
      "molecule_introns": 62217,
      "molecule_introns_left": 52783,
      "molecule_introns_lost": 9434,
      "introns_with_a_molecule_lost": 244,
      "introns_called": 351,
      "introns_called_left": 307,
      "introns_called_lost": 44,
      "genes_called": 219,
      "genes_called_left": 200
    },
    {
      "condition": "aligned_1_and_not_crossed",
      "rows": 673272,
      "rows_left": 397004,
      "rows_rejected": 276268,
      "counting_rows": 586679,
      "counting_rows_left": 314782,
      "counting_rows_rejected": 271897,
      "molecule_introns": 62217,
      "molecule_introns_left": 57115,
      "molecule_introns_lost": 5102,
      "introns_with_a_molecule_lost": 84,
      "introns_called": 351,
      "introns_called_left": 326,
      "introns_called_lost": 25,
      "genes_called": 219,
      "genes_called_left": 208
    },
    {
      "condition": "aligned_5_and_not_crossed",
      "rows": 673272,
      "rows_left": 255756,
      "rows_rejected": 417516,
      "counting_rows": 586679,
      "counting_rows_left": 177417,
      "counting_rows_rejected": 409262,
      "molecule_introns": 62217,
      "molecule_introns_left": 54551,
      "molecule_introns_lost": 7666,
      "introns_with_a_molecule_lost": 96,
      "introns_called": 351,
      "introns_called_left": 316,
      "introns_called_lost": 35,
      "genes_called": 219,
      "genes_called_left": 202
    },
    {
      "condition": "aligned_5_and_boundary_aligned",
      "rows": 673272,
      "rows_left": 243202,
      "rows_rejected": 430070,
      "counting_rows": 586679,
      "counting_rows_left": 170266,
      "counting_rows_rejected": 416413,
      "molecule_introns": 62217,
      "molecule_introns_left": 52144,
      "molecule_introns_lost": 10073,
      "introns_with_a_molecule_lost": 197,
      "introns_called": 351,
      "introns_called_left": 308,
      "introns_called_lost": 43,
      "genes_called": 219,
      "genes_called_left": 200
    },
    {
      "condition": "aligned_5_and_junction_held",
      "rows": 673272,
      "rows_left": 220782,
      "rows_rejected": 452490,
      "counting_rows": 586679,
      "counting_rows_left": 153807,
      "counting_rows_rejected": 432872,
      "molecule_introns": 62217,
      "molecule_introns_left": 50633,
      "molecule_introns_lost": 11584,
      "introns_with_a_molecule_lost": 251,
      "introns_called": 351,
      "introns_called_left": 299,
      "introns_called_lost": 52,
      "genes_called": 219,
      "genes_called_left": 194
    }
  ]
}
```


## 8. Step C: the pairs of ISO1, what every record does at its junction

The step printed (`provenance/run-logs/C.records.txt`): **[ran]**

```
100269 rows of /scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv
```

`short/records.tsv` has 100,270 lines: the header and 100,269 rows. **[ran]**


## 9. Step D: the pairs of ISO1, the conditions

**Conditional on how the genome stage decides at a probe of 10 today** (see the first lines). **[read]**

The step printed (`provenance/run-logs/D.compare.txt`): **[ran]**

```
as_now: 0 of 100269 rows rejected, 0 of 54425 molecules at an intron lost, 184 of 184 introns still called
aligned_1: 2072 of 100269 rows rejected, 1495 of 54425 molecules at an intron lost, 183 of 184 introns still called
aligned_5: 4225 of 100269 rows rejected, 3061 of 54425 molecules at an intron lost, 177 of 184 introns still called
aligned_10: 11448 of 100269 rows rejected, 7143 of 54425 molecules at an intron lost, 168 of 184 introns still called
not_crossed: 3705 of 100269 rows rejected, 2502 of 54425 molecules at an intron lost, 182 of 184 introns still called
boundary_aligned: 5674 of 100269 rows rejected, 3443 of 54425 molecules at an intron lost, 178 of 184 introns still called
junction_held: 7276 of 100269 rows rejected, 4298 of 54425 molecules at an intron lost, 173 of 184 introns still called
aligned_1_and_not_crossed: 3987 of 100269 rows rejected, 2674 of 54425 molecules at an intron lost, 182 of 184 introns still called
aligned_5_and_not_crossed: 6060 of 100269 rows rejected, 4305 of 54425 molecules at an intron lost, 176 of 184 introns still called
aligned_5_and_boundary_aligned: 7020 of 100269 rows rejected, 4569 of 54425 molecules at an intron lost, 173 of 184 introns still called
aligned_5_and_junction_held: 8622 of 100269 rows rejected, 5424 of 54425 molecules at an intron lost, 168 of 184 introns still called
```

**As it is now** (`as_now`): 100,269 rows, 90,582 of them of a category that counts, 54,425 pairs of a molecule and an intron that count, 184 introns called, of 134 genes. The window is 10 bases and the minimum is 10 molecules. **[ran]**

**Each condition** (`short/aligned.conditions.tsv`). A share of rows is of the 100,269 rows, and of rows that count of the 90,582. A molecule is lost at an intron when it loses its last row that qualifies there: **[ran]**

| Condition | Rows rejected | Share | Of them, rows whose category counts | Share | Molecules lost at an intron (`molecule_introns_lost`) | Share | Introns with such a molecule | Introns that keep their call | Genes that keep their call |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 0 | 0.0% | 0 | 0.0% | 0 | 0.0% | 0 | 184 of 184 | 134 of 134 |
| `aligned_1` | 2,072 | 2.1% | 1,972 | 2.2% | 1,495 | 2.7% | 12 | 183 of 184 | 134 of 134 |
| `aligned_5` | 4,225 | 4.2% | 4,060 | 4.5% | 3,061 | 5.6% | 20 | 177 of 184 | 132 of 134 |
| `aligned_10` | 11,448 | 11.4% | 10,405 | 11.5% | 7,143 | 13.1% | 140 | 168 of 184 | 129 of 134 |
| `not_crossed` | 3,705 | 3.7% | 3,637 | 4.0% | 2,502 | 4.6% | 14 | 182 of 184 | 134 of 134 |
| `boundary_aligned` | 5,674 | 5.7% | 5,486 | 6.1% | 3,443 | 6.3% | 46 | 178 of 184 | 133 of 134 |
| `junction_held` | 7,276 | 7.3% | 6,784 | 7.5% | 4,298 | 7.9% | 59 | 173 of 184 | 130 of 134 |
| `aligned_1_and_not_crossed` | 3,987 | 4.0% | 3,855 | 4.3% | 2,674 | 4.9% | 14 | 182 of 184 | 134 of 134 |
| `aligned_5_and_not_crossed` | 6,060 | 6.0% | 5,863 | 6.5% | 4,305 | 7.9% | 22 | 176 of 184 | 132 of 134 |
| `aligned_5_and_boundary_aligned` | 7,020 | 7.0% | 6,818 | 7.5% | 4,569 | 8.4% | 50 | 173 of 184 | 131 of 134 |
| `aligned_5_and_junction_held` | 8,622 | 8.6% | 8,116 | 9.0% | 5,424 | 10.0% | 63 | 168 of 184 | 128 of 134 |

**What the records do at the junction** (`short/aligned.summary.json` and `short/aligned.kinds.tsv`). `boundary` says whether a read base is aligned to both, one, or neither of the two bases that meet at the junction, and `crossed_by` whether one deletion (`D`) or skip (`N`) covers both: **[ran]**

| Rows | Count | Share of 100,269 |
|---|---:|---:|
| `boundary` `both` | 94,595 | 94.3% |
| `boundary` `one` | 1,969 | 2.0% |
| `boundary` `neither` | 3,705 | 3.7% |
| `crossed_by` `D` | 3,705 | 3.7% |
| `crossed_by` `N` | 0 | 0.0% |
| `crossed_by` empty (not crossed) | 96,564 | 96.3% |
| read bases inserted at the junction | 1,602 | 1.6% |
| no aligned base on a side (`smaller_flank` 0) | 2,072 | 2.1% |

The rows by `boundary` and `crossed_by` together (summed from `aligned.kinds.tsv`): **[ran]**

| `boundary` | `crossed_by` | Rows | Share |
|---|---|---:|---:|
| `both` | not crossed | 94,595 | 94.3% |
| `neither` | `D` | 3,705 | 3.7% |
| `one` | not crossed | 1,969 | 2.0% |

The ten kinds with the most rows, of 89 kinds. `smaller_flank` is the smaller of the aligned bases on the two sides, and `inserted_at_junction` the read bases inserted between the two bases: **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | Rows | Share |
|---:|---|---|---:|---|---:|---:|
| 10 | `both` | . | 0 | `elsewhere` | 75,557 | 75.4% |
| 10 | `both` | . | 0 | `parent_with_intron` | 8,340 | 8.3% |
| 10 | `both` | . | 0 | `not_aligned` | 2,730 | 2.7% |
| 9 | `both` | . | 0 | `elsewhere` | 2,169 | 2.2% |
| 0 | `neither` | `D` | 0 | `elsewhere` | 1,676 | 1.7% |
| 5 | `neither` | `D` | 0 | `elsewhere` | 1,461 | 1.5% |
| 10 | `both` | . | 1 | `elsewhere` | 993 | 1.0% |
| 8 | `both` | . | 0 | `elsewhere` | 735 | 0.7% |
| 4 | `both` | . | 0 | `elsewhere` | 617 | 0.6% |
| 4 | `one` | . | 0 | `elsewhere` | 592 | 0.6% |


### The checks of step D

`provenance/run-logs/D.known_beforehand.tsv`, from `known_beforehand.py`, which reads the tables of the step. 5 of 5 checks hold: **[ran]**

| Check | Expected | Found | Holds |
|---|---|---|---|
| as_now: introns called, against introns_meeting_min_support of step E of run 010 | 184 | 184 | yes |
| as_now: genes called, against genes_meeting_min_support_by_an_intron of step E of run 010 | 134 | 134 | yes |
| conditions.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| introns.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |
| junctions.tsv: lines on which a condition has more than as_now | 0 | 0 | yes |


### The tables of step D, whole

`short/aligned.conditions.tsv`, whole (11 lines and the header): **[ran]**

| `condition` | `rows` | `rows_left` | `rows_rejected` | `counting_rows` | `counting_rows_left` | `counting_rows_rejected` | `molecule_introns` | `molecule_introns_left` | `molecule_introns_lost` | `introns_with_a_molecule_lost` | `introns_called` | `introns_called_left` | `introns_called_lost` | `genes_called` | `genes_called_left` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` | 100,269 | 100,269 | 0 | 90,582 | 90,582 | 0 | 54,425 | 54,425 | 0 | 0 | 184 | 184 | 0 | 134 | 134 |
| `aligned_1` | 100,269 | 98,197 | 2,072 | 90,582 | 88,610 | 1,972 | 54,425 | 52,930 | 1,495 | 12 | 184 | 183 | 1 | 134 | 134 |
| `aligned_5` | 100,269 | 96,044 | 4,225 | 90,582 | 86,522 | 4,060 | 54,425 | 51,364 | 3,061 | 20 | 184 | 177 | 7 | 134 | 132 |
| `aligned_10` | 100,269 | 88,821 | 11,448 | 90,582 | 80,177 | 10,405 | 54,425 | 47,282 | 7,143 | 140 | 184 | 168 | 16 | 134 | 129 |
| `not_crossed` | 100,269 | 96,564 | 3,705 | 90,582 | 86,945 | 3,637 | 54,425 | 51,923 | 2,502 | 14 | 184 | 182 | 2 | 134 | 134 |
| `boundary_aligned` | 100,269 | 94,595 | 5,674 | 90,582 | 85,096 | 5,486 | 54,425 | 50,982 | 3,443 | 46 | 184 | 178 | 6 | 134 | 133 |
| `junction_held` | 100,269 | 92,993 | 7,276 | 90,582 | 83,798 | 6,784 | 54,425 | 50,127 | 4,298 | 59 | 184 | 173 | 11 | 134 | 130 |
| `aligned_1_and_not_crossed` | 100,269 | 96,282 | 3,987 | 90,582 | 86,727 | 3,855 | 54,425 | 51,751 | 2,674 | 14 | 184 | 182 | 2 | 134 | 134 |
| `aligned_5_and_not_crossed` | 100,269 | 94,209 | 6,060 | 90,582 | 84,719 | 5,863 | 54,425 | 50,120 | 4,305 | 22 | 184 | 176 | 8 | 134 | 132 |
| `aligned_5_and_boundary_aligned` | 100,269 | 93,249 | 7,020 | 90,582 | 83,764 | 6,818 | 54,425 | 49,856 | 4,569 | 50 | 184 | 173 | 11 | 134 | 131 |
| `aligned_5_and_junction_held` | 100,269 | 91,647 | 8,622 | 90,582 | 82,466 | 8,116 | 54,425 | 49,001 | 5,424 | 63 | 184 | 168 | 16 | 134 | 128 |

`short/aligned.kinds.tsv`, whole (89 lines and the header): **[ran]**

| `smaller_flank` | `boundary` | `crossed_by` | `inserted_at_junction` | `category` | `rows` |
|---:|---|---|---:|---|---:|
| 0 | `neither` | `D` | 0 | `elsewhere` | 1,676 |
| 0 | `neither` | `D` | 0 | `parent_with_intron` | 36 |
| 0 | `neither` | `D` | 0 | `unclear` | 75 |
| 0 | `neither` | `D` | 0 | `not_aligned` | 3 |
| 0 | `one` | . | 0 | `elsewhere` | 218 |
| 0 | `one` | . | 0 | `parent_with_intron` | 64 |
| 1 | `both` | . | 0 | `elsewhere` | 404 |
| 1 | `both` | . | 0 | `not_aligned` | 12 |
| 1 | `both` | . | 0 | `parent_without_intron` | 10 |
| 1 | `neither` | `D` | 0 | `elsewhere` | 27 |
| 1 | `neither` | `D` | 0 | `unclear` | 1 |
| 1 | `one` | . | 0 | `elsewhere` | 44 |
| 2 | `both` | . | 0 | `unclear` | 37 |
| 2 | `both` | . | 0 | `elsewhere` | 9 |
| 2 | `neither` | `D` | 0 | `elsewhere` | 1 |
| 2 | `one` | . | 0 | `elsewhere` | 38 |
| 2 | `one` | . | 0 | `parent_with_intron` | 3 |
| 3 | `both` | . | 0 | `elsewhere` | 233 |
| 3 | `both` | . | 0 | `parent_with_intron` | 8 |
| 3 | `both` | . | 0 | `not_aligned` | 6 |
| 3 | `neither` | `D` | 0 | `elsewhere` | 2 |
| 3 | `one` | . | 0 | `not_aligned` | 1 |
| 4 | `both` | . | 0 | `elsewhere` | 617 |
| 4 | `both` | . | 0 | `parent_with_intron` | 6 |
| 4 | `both` | . | 0 | `not_aligned` | 4 |
| 4 | `neither` | `D` | 0 | `elsewhere` | 49 |
| 4 | `one` | . | 0 | `elsewhere` | 592 |
| 4 | `one` | . | 0 | `parent_with_intron` | 48 |
| 4 | `one` | . | 0 | `not_aligned` | 1 |
| 5 | `both` | . | 0 | `elsewhere` | 109 |
| 5 | `both` | . | 0 | `not_aligned` | 16 |
| 5 | `both` | . | 0 | `parent_with_intron` | 6 |
| 5 | `neither` | `D` | 0 | `elsewhere` | 1,461 |
| 5 | `neither` | `D` | 0 | `parent_with_intron` | 31 |
| 5 | `neither` | `D` | 0 | `not_aligned` | 29 |
| 5 | `one` | . | 0 | `parent_without_intron` | 516 |
| 5 | `one` | . | 0 | `not_aligned` | 140 |
| 5 | `one` | . | 0 | `elsewhere` | 4 |
| 6 | `both` | . | 0 | `elsewhere` | 210 |
| 6 | `both` | . | 0 | `unclear` | 79 |
| 6 | `both` | . | 0 | `not_aligned` | 19 |
| 6 | `both` | . | 0 | `parent_with_intron` | 383 |
| 6 | `neither` | `D` | 0 | `not_aligned` | 1 |
| 6 | `neither` | `D` | 0 | `parent_with_intron` | 1 |
| 6 | `one` | . | 0 | `elsewhere` | 80 |
| 6 | `one` | . | 0 | `not_aligned` | 6 |
| 7 | `both` | . | 0 | `parent_with_intron` | 65 |
| 7 | `both` | . | 0 | `elsewhere` | 3 |
| 7 | `both` | . | 0 | `not_aligned` | 27 |
| 7 | `neither` | `D` | 0 | `elsewhere` | 206 |
| 7 | `neither` | `D` | 0 | `not_aligned` | 6 |
| 7 | `one` | . | 0 | `parent_without_intron` | 5 |
| 7 | `one` | . | 0 | `not_aligned` | 8 |
| 8 | `both` | . | 0 | `elsewhere` | 735 |
| 8 | `both` | . | 0 | `not_aligned` | 97 |
| 8 | `both` | . | 0 | `parent_with_intron` | 22 |
| 8 | `neither` | `D` | 0 | `elsewhere` | 100 |
| 8 | `one` | . | 0 | `not_aligned` | 55 |
| 8 | `one` | . | 0 | `elsewhere` | 3 |
| 8 | `one` | . | 0 | `parent_with_intron` | 4 |
| 9 | `both` | . | 0 | `elsewhere` | 2,169 |
| 9 | `both` | . | 0 | `parent_with_intron` | 365 |
| 9 | `both` | . | 0 | `not_aligned` | 122 |
| 9 | `both` | . | 2 | `elsewhere` | 1 |
| 9 | `one` | . | 0 | `parent_without_intron` | 74 |
| 9 | `one` | . | 0 | `not_aligned` | 62 |
| 9 | `one` | . | 0 | `parent_with_intron` | 1 |
| 9 | `one` | . | 0 | `elsewhere` | 2 |
| 10 | `both` | . | 0 | `elsewhere` | 75,557 |
| 10 | `both` | . | 0 | `parent_with_intron` | 8,340 |
| 10 | `both` | . | 0 | `parent_without_intron` | 495 |
| 10 | `both` | . | 0 | `not_aligned` | 2,730 |
| 10 | `both` | . | 0 | `unclear` | 98 |
| 10 | `both` | . | 1 | `elsewhere` | 993 |
| 10 | `both` | . | 1 | `not_aligned` | 53 |
| 10 | `both` | . | 1 | `unclear` | 63 |
| 10 | `both` | . | 1 | `parent_without_intron` | 45 |
| 10 | `both` | . | 1 | `parent_with_intron` | 105 |
| 10 | `both` | . | 2 | `parent_with_intron` | 157 |
| 10 | `both` | . | 3 | `elsewhere` | 79 |
| 10 | `both` | . | 3 | `parent_without_intron` | 1 |
| 10 | `both` | . | 3 | `not_aligned` | 2 |
| 10 | `both` | . | 4 | `elsewhere` | 45 |
| 10 | `both` | . | 4 | `parent_with_intron` | 39 |
| 10 | `both` | . | 4 | `not_aligned` | 13 |
| 10 | `both` | . | 5 | `parent_with_intron` | 3 |
| 10 | `both` | . | 6 | `elsewhere` | 1 |
| 10 | `both` | . | 6 | `parent_without_intron` | 1 |
| 10 | `both` | . | 6 | `not_aligned` | 1 |

`short/aligned.summary.json`, whole: **[ran]**

```json
{
  "records": "short/records.tsv",
  "rows": "/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv",
  "introns": "/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_intron_support.tsv",
  "overhang": 10,
  "aligned": [
    1,
    5,
    10
  ],
  "min_support": 10,
  "junction_support": "/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_support.tsv",
  "classes": null,
  "class_columns": null,
  "row_classes": null,
  "row_class_columns": null,
  "rows_by_boundary": {
    "both": 94595,
    "one": 1969,
    "neither": 3705
  },
  "rows_crossed_by": {
    "D": 3705,
    "N": 0
  },
  "rows_with_read_bases_inserted_at_the_junction": 1602,
  "rows_with_no_aligned_base_on_a_side": 2072,
  "conditions": [
    {
      "condition": "as_now",
      "rows": 100269,
      "rows_left": 100269,
      "rows_rejected": 0,
      "counting_rows": 90582,
      "counting_rows_left": 90582,
      "counting_rows_rejected": 0,
      "molecule_introns": 54425,
      "molecule_introns_left": 54425,
      "molecule_introns_lost": 0,
      "introns_with_a_molecule_lost": 0,
      "introns_called": 184,
      "introns_called_left": 184,
      "introns_called_lost": 0,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_1",
      "rows": 100269,
      "rows_left": 98197,
      "rows_rejected": 2072,
      "counting_rows": 90582,
      "counting_rows_left": 88610,
      "counting_rows_rejected": 1972,
      "molecule_introns": 54425,
      "molecule_introns_left": 52930,
      "molecule_introns_lost": 1495,
      "introns_with_a_molecule_lost": 12,
      "introns_called": 184,
      "introns_called_left": 183,
      "introns_called_lost": 1,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_5",
      "rows": 100269,
      "rows_left": 96044,
      "rows_rejected": 4225,
      "counting_rows": 90582,
      "counting_rows_left": 86522,
      "counting_rows_rejected": 4060,
      "molecule_introns": 54425,
      "molecule_introns_left": 51364,
      "molecule_introns_lost": 3061,
      "introns_with_a_molecule_lost": 20,
      "introns_called": 184,
      "introns_called_left": 177,
      "introns_called_lost": 7,
      "genes_called": 134,
      "genes_called_left": 132
    },
    {
      "condition": "aligned_10",
      "rows": 100269,
      "rows_left": 88821,
      "rows_rejected": 11448,
      "counting_rows": 90582,
      "counting_rows_left": 80177,
      "counting_rows_rejected": 10405,
      "molecule_introns": 54425,
      "molecule_introns_left": 47282,
      "molecule_introns_lost": 7143,
      "introns_with_a_molecule_lost": 140,
      "introns_called": 184,
      "introns_called_left": 168,
      "introns_called_lost": 16,
      "genes_called": 134,
      "genes_called_left": 129
    },
    {
      "condition": "not_crossed",
      "rows": 100269,
      "rows_left": 96564,
      "rows_rejected": 3705,
      "counting_rows": 90582,
      "counting_rows_left": 86945,
      "counting_rows_rejected": 3637,
      "molecule_introns": 54425,
      "molecule_introns_left": 51923,
      "molecule_introns_lost": 2502,
      "introns_with_a_molecule_lost": 14,
      "introns_called": 184,
      "introns_called_left": 182,
      "introns_called_lost": 2,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "boundary_aligned",
      "rows": 100269,
      "rows_left": 94595,
      "rows_rejected": 5674,
      "counting_rows": 90582,
      "counting_rows_left": 85096,
      "counting_rows_rejected": 5486,
      "molecule_introns": 54425,
      "molecule_introns_left": 50982,
      "molecule_introns_lost": 3443,
      "introns_with_a_molecule_lost": 46,
      "introns_called": 184,
      "introns_called_left": 178,
      "introns_called_lost": 6,
      "genes_called": 134,
      "genes_called_left": 133
    },
    {
      "condition": "junction_held",
      "rows": 100269,
      "rows_left": 92993,
      "rows_rejected": 7276,
      "counting_rows": 90582,
      "counting_rows_left": 83798,
      "counting_rows_rejected": 6784,
      "molecule_introns": 54425,
      "molecule_introns_left": 50127,
      "molecule_introns_lost": 4298,
      "introns_with_a_molecule_lost": 59,
      "introns_called": 184,
      "introns_called_left": 173,
      "introns_called_lost": 11,
      "genes_called": 134,
      "genes_called_left": 130
    },
    {
      "condition": "aligned_1_and_not_crossed",
      "rows": 100269,
      "rows_left": 96282,
      "rows_rejected": 3987,
      "counting_rows": 90582,
      "counting_rows_left": 86727,
      "counting_rows_rejected": 3855,
      "molecule_introns": 54425,
      "molecule_introns_left": 51751,
      "molecule_introns_lost": 2674,
      "introns_with_a_molecule_lost": 14,
      "introns_called": 184,
      "introns_called_left": 182,
      "introns_called_lost": 2,
      "genes_called": 134,
      "genes_called_left": 134
    },
    {
      "condition": "aligned_5_and_not_crossed",
      "rows": 100269,
      "rows_left": 94209,
      "rows_rejected": 6060,
      "counting_rows": 90582,
      "counting_rows_left": 84719,
      "counting_rows_rejected": 5863,
      "molecule_introns": 54425,
      "molecule_introns_left": 50120,
      "molecule_introns_lost": 4305,
      "introns_with_a_molecule_lost": 22,
      "introns_called": 184,
      "introns_called_left": 176,
      "introns_called_lost": 8,
      "genes_called": 134,
      "genes_called_left": 132
    },
    {
      "condition": "aligned_5_and_boundary_aligned",
      "rows": 100269,
      "rows_left": 93249,
      "rows_rejected": 7020,
      "counting_rows": 90582,
      "counting_rows_left": 83764,
      "counting_rows_rejected": 6818,
      "molecule_introns": 54425,
      "molecule_introns_left": 49856,
      "molecule_introns_lost": 4569,
      "introns_with_a_molecule_lost": 50,
      "introns_called": 184,
      "introns_called_left": 173,
      "introns_called_lost": 11,
      "genes_called": 134,
      "genes_called_left": 131
    },
    {
      "condition": "aligned_5_and_junction_held",
      "rows": 100269,
      "rows_left": 91647,
      "rows_rejected": 8622,
      "counting_rows": 90582,
      "counting_rows_left": 82466,
      "counting_rows_rejected": 8116,
      "molecule_introns": 54425,
      "molecule_introns_left": 49001,
      "molecule_introns_lost": 5424,
      "introns_with_a_molecule_lost": 63,
      "introns_called": 184,
      "introns_called_left": 168,
      "introns_called_lost": 16,
      "genes_called": 134,
      "genes_called_left": 128
    }
  ]
}
```


## 10. Resources

Wall time and peak memory of each command (`provenance/time/*.time`, from `/usr/bin/time -v`). The two commands of a pipe ran at the same time, so their wall times are of the same minutes: **[ran]**

| Command | Wall time, seconds | Minutes | User and system time, seconds | Maximum resident set size, kB | The same in GiB | Exit status |
|---|---:|---:|---:|---:|---:|---:|
| A: `samtools view` of `TX_BAM` | 46.0 | 0.8 | 13.8 | 12,672 | 0.01 | 0 |
| A: `aligned_at_junction.py records` | 46.7 | 0.8 | 40.8 | 1,348,884 | 1.29 | 0 |
| B: `aligned_at_junction.py compare` | 20.5 | 0.3 | 20.2 | 3,124,496 | 2.98 | 0 |
| C: `samtools view` of `bam/transcripts.bam` of run 010 | 191.6 | 3.2 | 190.4 | 10,368 | 0.01 | 0 |
| C: `aligned_at_junction.py records` | 191.7 | 3.2 | 84.3 | 243,528 | 0.23 | 0 |
| D: `aligned_at_junction.py compare` | 2.5 | 0.0 | 2.2 | 342,372 | 0.33 | 0 |

The seconds of each step of the job, checks and all (`provenance/run-logs/main.seconds.*.txt`): **[ran]**

```
step checks: 18 seconds
step A: 47 seconds
step B: 20 seconds
step known_L: 1 seconds
step C: 191 seconds
step D: 3 seconds
step known_S: 0 seconds
step left: 3 seconds
```

Every file that the run wrote under `long/` and `short/` (`provenance/run-logs/sizes_and_lines.tsv`): **[ran]**

| File | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `long/aligned.by_class.tsv` | 4,975 | 89 | `48d06b970bda58b8014b2edc937d0dd5a6d165c78c24127c604da71dd21b43da` |
| `long/aligned.by_row_class.tsv` | 2,415 | 26 | `590f32cc13941045def33e476876bc5dc670c9462985447417f555a3c1f9ee84` |
| `long/aligned.conditions.tsv` | 1,347 | 12 | `fb396139149c1cb6be0c2d2aa334a5b106807b90ca4d548076ff84057443fa68` |
| `long/aligned.introns.tsv` | 149,177 | 1,414 | `09157f2ca1c6a48ef230fd59e14c5a2417cb5632476c016cf7641a1cfadfc2a2` |
| `long/aligned.junctions.tsv` | 378,604 | 3,197 | `cd18493640acc341898034762f44d32a0102870f632d4ec1829d0804f9a824a2` |
| `long/aligned.kinds.tsv` | 5,407 | 197 | `10d95647e3ba054ef29738dc98111df6f7bd8fb5f200fa04ae9080824289701c` |
| `long/aligned.summary.json` | 7,149 | 233 | `fea840cb14828c5ada64fcf0b016f0bb98cb3e727f3f896f3d558a921097a219` |
| `long/records.tsv` | 62,188,876 | 673,273 | `70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c` |
| `short/aligned.conditions.tsv` | 1,264 | 12 | `1032b881355547ce5a688cbdd915eb59866535666d7580c2dc76bc63fa83b51a` |
| `short/aligned.introns.tsv` | 109,658 | 1,019 | `555de6ddd20116d461e515c6f75e9e23516030bb31f29e0c8a4c65dac5c657d7` |
| `short/aligned.junctions.tsv` | 223,889 | 2,403 | `59f74d925ad2daf12118611c594f48c6b10d68a293584b762144d223d2a8c833` |
| `short/aligned.kinds.tsv` | 2,494 | 90 | `9f49f1dd19361796b9dc9c749a0f6ac46175560c9c83226df8df99d73975cd2a` |
| `short/aligned.summary.json` | 6,713 | 228 | `80a297f99ff5553a8496cf0e7050331807b3cacc7a47f0c5fa27e9a88acff529` |
| `short/records.tsv` | 8,326,998 | 100,270 | `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763` |


## 11. Anything surprising

- **In part L, the rows without a read base at either of the two bases are the rows crossed by one deletion, and no others.** `boundary` `neither` and `crossed_by` `D` are both 265,371 rows: 0 rows have neither base aligned without one deletion over both, and 0 crossed rows have a base aligned. **[ran]**
- **In part S, the rows without a read base at either of the two bases are the rows crossed by one deletion, and no others.** `boundary` `neither` and `crossed_by` `D` are both 3,705 rows: 0 rows have neither base aligned without one deletion over both, and 0 crossed rows have a base aligned. **[ran]**
- **In part L, most rows without an aligned base on a side are crossed by a deletion:** 224,551 of 235,448 (95.4%). The other 10,897 have no aligned base on a side and no single deletion over both bases. **[ran]**
- **In part L, the pair `intron_deleted` and `yes` loses the largest share of its called junctions under `aligned_1`:** 45 to 30, and to 22 under `boundary_aligned`. The pair `mapped_elsewhere` and `yes` goes from 574 to 549 and 534, and the 10 junctions of `conflicting` keep their call under every condition. The classes are what most examined reads of a junction were in run 003, and no truth. I did not look at which junctions or genes these are. **[ran]**
- **In part L, rows whose two read bases both lie outside exons mostly have no aligned base on a side:** `aligned_1` leaves 118 of the 1,248 rows of `parent_nonexon+parent_nonexon` and `parent_with_intron` (9.5%), and 86 of the 991 rows of `other_nonexon+other_nonexon` and `elsewhere` (8.7%). **[ran]**
- **`aligned_10` is apart from the other conditions in both parts:** it leaves a molecule lost at 494 introns in part L and 140 in part S, against at most 251 and 63 under any other. **[ran]**
- **In part S, `aligned_1` and `not_crossed` take no gene:** 134 and 134 of 134 genes keep a call, and 183 and 182 of 184 introns. This is conditional, as all of part S is. **[ran]**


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

No SAM or BAM file and no records table is in the folder. The files that stay on the cluster, 2 files, 70,515,874 bytes (`left-on-cluster.tsv`): **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv` | 62,188,876 | 673,273 | `70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv` | 8,326,998 | 100,270 | `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763` |


Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these two files go on or after Friday 15 January 2027. The inputs of part L from runs 001, 006, and 009 go from 8 and 15 January 2027, as the specification says. **[read]** (the cluster's policy, as I know it from earlier runs, and the specification)
