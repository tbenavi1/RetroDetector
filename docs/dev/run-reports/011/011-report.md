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

1. **Step A.** The three tables of the opposed readings, made on the cluster from the cluster's copy of the annotation, are the committed ones, byte for byte. **[ran]**

2. **Step B, the comparison made again.** The five files that `read_by_read.py` also wrote for run 006 are those of run 006, byte for byte, and the four checks of `readings_check.py` hold: 179,649 readings, 162,553 the same, 11,309 opposed, and 5,787 neither. Every reading joins the annotation. **[ran]**

3. **The expectation of the specification.** The readings on which both rules say "elsewhere" lie mostly on another contig or far from the gene. `all_examined`: 61,783 readings, 45,905 on another contig (74.3%) and 9,992 on the contig of the gene farther than 100,000 bases from the intron (16.2%), together 90.5%. `capped`: 26,008 readings, 21,804 on another contig (83.8%) and 2,822 on the contig of the gene farther than 100,000 bases from the intron (10.9%), together 94.7%. The opposed readings: 11,309 of 11,309 within 100,000 bases, none on another contig. **[ran]** So the guess holds for most of those readings and not for all: 7,268 of the 87,791 (8.3%) lie within 100,000 bases of the intron, as every opposed reading does. **[inferred]**

4. **The other two kinds of sameness.** Of the 72,381 readings that both rules place at the gene with its intron, 72,354 have the intron between the two bases (distance 0), and the other 27 lie within 100 bases. Of the 2,381 that both place at the gene without its intron, all lie within 100 bases of it, and none is on another contig. **[ran]**

5. **Step C.** Of the 673,272 rows, none falls out: the annotation has every transcript, no row has another gene there, and no intron differs from the annotation's. 3,619 rows are of junctions that the comparison does not have. Of the 1,413 introns, 615 have every junction in the comparison, 12 some, and 786 none. **[ran]**

6. **Rows are not readings, and the two tables look different for that reason** (my addition, section 10). Of the 511,789 rows `elsewhere` of step C, 374,566 (73.2%) have both bases in exons of the gene itself. Of the 100,647 readings `elsewhere` of step B, 5,570 (5.5%) have a written row of that pattern, and those read names have 170,592 rows `elsewhere` for their junctions, 30.6 for a reading. 273,984 rows (40.7%) are of read names that run 003 did not examine, at the 227 junctions where it stopped at 200 reads. **[ran]**

7. **The place of a reading is the place of one row, and for nearly all readings the other rows agree** (my addition). 2,002 of 179,649 readings (1.1%) have rows of their category with more than one pattern. **[ran]**


## 2. Code, tools, and environment

- Commit `8553f73954b99308d33d52514155b5db2a2db97f` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, after the main job, and after the two added jobs (`tracked changes: []` below, and the three `*checkout-status*` files of `provenance/run-logs/` are empty). **[ran]**
- A fresh environment with Python and nothing else: `conda create --override-channels -c conda-forge python=3.12`. Python 3.12.16. The package is not installed in it, as the specification allows, and the setup job says so. **[ran]**
- GNU time 1.9, GNU coreutils 8.32, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package list of the environment is in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit: 8553f73954b99308d33d52514155b5db2a2db97f
tracked changes: []
python: Python 3.12.16
retrodetector installed: no
time: time (GNU Time) 1.9
coreutils: sha256sum (GNU coreutils) 8.32
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 3. Commands and jobs

The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run011/work`, which was new. The names are those of the specification's table of inputs, and `provenance/scripts/common.sh` sets them. The job scripts are in `provenance/scripts/`, and their output in `provenance/slurm/`. **[ran]**

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 11: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41708681 | `rd011_setup` | `provenance/scripts/setup.sbatch`: the environment and the versions | 2 | 8G | 2026-12-11T12:19:31 | 00:01:53 | COMPLETED, 0:0 | 2211152K | `g-c-1-4-20` |
| 41708682 | `rd011_main` | `provenance/scripts/main.sbatch`: the checksum checks, steps A to C, and the files that stay | 1 | 48G | 2026-12-11T12:21:47 | 00:00:54 | COMPLETED, 0:0 | 4773204K | `g-c-1-4-10` |
| 41708725 | `rd011_addition` | `provenance/scripts/addition.sbatch`: the first added tabulation | 1 | 8G | 2026-12-11T12:26:21 | 00:00:05 | COMPLETED, 0:0 | 314800K | `g-c-1-4-20` |
| 41708742 | `rd011_addition2` | `provenance/scripts/addition2.sbatch`: the second added tabulation | 1 | 8G | 2026-12-11T12:27:18 | 00:00:05 | COMPLETED, 0:0 | 543776K | `g-c-1-4-10` |


The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

```
setup=41708681
main=41708682 (checks, steps A to C, and the files that stay; one core)
addition=41708725 (an addition of the HPC agent: the rows of step C by whether their read is a reading of step B; one core)
addition2=41708742 (a second addition of the HPC agent: the other rows of each reading of step B; one core)
```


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

The inputs on scratch, each against the manifest that lists it (`provenance/run-logs/check.run005_work.txt` and `check.run006_work.txt`; the digests asked for are in `run005.expected.sha256` and `run006.expected.sha256`): **[ran]**

| Name | File | Bytes | SHA-256 asked for | Manifest | `sha256sum -c` |
|---|---|---:|---|---|---|
| `J` | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | 11,729,494 | `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` | `left-on-cluster.tsv` of run report 005 | OK |
| `T` | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.transcripts.tsv` | 6,938,040 | `d0e0308cb33fa28cef3c883c6659362462799c7e07c6ed8efbf848254d44f6dc` | `left-on-cluster.tsv` of run report 005 | OK |
| `E` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 110,496,888 | `3f36a76f3e7f015497bc0a12198e1e9566d7aaeed0dec8a480c63b707acd5eaa` | `left-on-cluster.tsv` of run report 006 | OK |
| `G` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam` | 3,147,288,483 | `d60c3f20da9d762a556f764c2354ec6e4f8c75a4b045e73a2f4a41e2b642fe92` | `left-on-cluster.tsv` of run report 006 | OK |
| `ALL` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.tsv` | 142,109,840 | `1411a6b6f5599948fa864ed52dc792cad58ce14cc1149275836a0f43e3a4abb0` | `left-on-cluster.tsv` of run report 006 | OK |

`ALL` has 673,273 lines (`wc -l`, `provenance/run-logs/check.lines_of_ALL.txt`), as the specification gives. **[ran]**

The tables of runs 003 and 006 that the steps read are in the checkout. Every file of the two reports was checked against the report's own `files.sha256` (`provenance/run-logs/check.reports.txt`; every line of `check.report003.txt` and `check.report006.txt` ends with `OK`): **[ran]**

```
report 003: 101 files listed, 101 hold
report 006: 128 files listed, 128 hold
```

The three summaries of `reading_places.py` hold the checksums of what they read (`inputs_sha256`). `junctions` is `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` and `transcripts` is `d0e0308cb33fa28cef3c883c6659362462799c7e07c6ed8efbf848254d44f6dc` in all three, which are the digests of `J` and `T` above, and `calls` is `ea364b6b6e61fc91c2fa4371f2982d0633cbb6db87760da66c5bc202a04a19ac`: the three are the same in the three summaries. **[ran]**


## 5. Deviations from the specification

1. **The `cmp` commands are not under `/usr/bin/time -v`.** The specification says to run each command under it. Each of the five `python` commands is. The eight `cmp` commands and the `mkdir` are not: the job script records the seconds of each whole step instead (section 11), and the longest step took 24 seconds. **[ran]**
2. **`cmp` is wrapped in a function** of the job script, which saves the first forty lines of `diff` before it ends the script when two files differ. No two files differed, so it saved nothing. **[ran]**
3. **Two checks more than the specification names.** The line count of `ALL` (673,273, which the specification gives), and every file of run reports 003 and 006 in the checkout against the `files.sha256` of its report, since the steps read their tables from there. **[ran]**
4. **Two tabulations of my own,** in two jobs after the main job (41708725 and 41708742): the rows of step C by whether their read is a reading of step B, and the other rows of each reading. They read three tables that the main job wrote, change none of its files, decide nothing, and are in section 10 and in `addition/`. I added them because the tables of steps B and C look so different that a reader would ask why, and the summaries of the two steps cannot answer it. **[ran]**
5. **"In the report, whole."** The specification asks for `readings/check.json`, `readings/places.summary.json`, and `all/probe50.summary.json` in the report, whole. The three are in this folder as files, unchanged, and `check.json` is quoted in section 7 as well. The two summaries have 921 and 830 lines, and I did not paste them into this text. Sections 8 and 9 set out every count of their four lists by group. **[ran]**
6. **The memory asked for was far more than was used:** 48 GB for the main job. The largest `python` command used 1.3 GB by `/usr/bin/time`, and `sacct` gives 4.8 GB as `MaxRSS` of the whole batch step (section 3). I did not find out which command that was. The checksum of the 3.1 GB file `G` is among the commands that are not under `/usr/bin/time`. **[ran]**
7. Nothing else differs: the commands, their options, and their order are those of the specification, no command was run twice, and no file of the checkout was changed. **[ran]**

## 6. Step A: the opposed readings, made again

`provenance/run-logs/A.comparison.txt`, what the three `cmp` commands gave: **[ran]**

```
opposed/probe50.rows.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/benchmarks/opposed_readings/probe50.rows.tsv, byte for byte
opposed/probe50.introns.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/benchmarks/opposed_readings/probe50.introns.tsv, byte for byte
opposed/probe50.summary.json is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/benchmarks/opposed_readings/probe50.summary.json, byte for byte
```

The three files, as made on the cluster (`provenance/run-logs/sizes_and_lines.tsv`): **[ran]**

| File | Bytes | Lines |
|---|---:|---:|
| `opposed/probe50.rows.tsv` | 3,149,018 | 11,310 |
| `opposed/probe50.introns.tsv` | 15,880 | 121 |
| `opposed/probe50.summary.json` | 8,680 | 330 |

The summary has 11,309 rows, 4,771 read names, 120 introns, and 94 genes, with 0 rows that the annotation does not have and 0 with another gene there. **[ran]**


**The three files are the committed ones, byte for byte.** The cluster's copy of the annotation gives what was made outside the cluster. **[ran]**

## 7. Step B: every reading that run 006 compared

`provenance/run-logs/B.comparison.txt`, what the five `cmp` commands gave: **[ran]**

```
readings/probe50.junctions.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.junctions.tsv, byte for byte
readings/probe50.cross.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.cross.tsv, byte for byte
readings/probe50.opposed.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.opposed.tsv, byte for byte
readings/probe50.for_review.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.for_review.tsv, byte for byte
readings/probe50.summary.json is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/run-reports/006/reads/probe50.summary.json, byte for byte
```

`readings/check.json`, whole: **[ran]**

```
{
  "readings": 179649,
  "readings_by_kind": {
    "all_examined": {
      "same": 119331,
      "opposed": 9773,
      "other": 5145
    },
    "capped": {
      "same": 43222,
      "opposed": 1536,
      "other": 642
    }
  },
  "by_kind_of_both_groups": {
    "same": 162553,
    "opposed": 11309,
    "other": 5787
  },
  "checks": {
    "a_read_once_for_a_junction": true,
    "the_number_of_readings": true,
    "the_readings_by_kind": true,
    "the_opposed_readings_are_the_published_ones": true
  },
  "same": true
}
```

4 of 4 checks hold, and `same` is `true`. **[ran]**


## 8. Step B: where the readings lie

A reading is one read name at one junction, among the reads that run 003 examined. Its category in run 006 is that of its rows by an order, and its place is the place of the one row that `read_by_read.py` wrote for it (section 10 has the other rows). **[read]** (`docs/dev/run-specs/006/read_by_read.py`)

`readings/places.summary.json` has 179,649 readings of 53,748 read names, at 627 introns of 462 genes. `rows_not_in_the_annotation` is 0 and `rows_with_another_gene_in_the_annotation` is 0. **Every reading joins the annotation,** so no group has a reading without the join, and every share below is of all readings of its line. A group of the summary is `reading/examined/class_in_run_003/majority_in_run_003/still_called`. **[ran]**

The readings by kind and by whether every read of the junction was examined, from the summary of the places and from `readings/check.json`: **[ran]**

| Kind of reading | Junction | Readings in `places.summary.json` | Readings in `check.json` |
|---|---|---:|---:|
| `same` | `all_examined` | 119,331 | 119,331 |
| `same` | `capped` | 43,222 | 43,222 |
| `opposed` | `all_examined` | 9,773 | 9,773 |
| `opposed` | `capped` | 1,536 | 1,536 |
| `other` | `all_examined` | 5,145 | 5,145 |
| `other` | `capped` | 642 | 642 |

### `all_examined`: every read of the junction was examined in run 003

Where the readings lie, by distance. One line for a kind of reading, the class of the read in run 003, and the category of run 006. The distance is the smaller distance of the two bases from the intron, in bases, on the contig of the gene. A reading on another contig or without a place has no distance: **[ran]**

| Kind | Class in run 003 | Category in run 006 | Readings | In the intron | Up to 100 | Up to 1,000 | Up to 10,000 | Up to 100,000 | Farther | Other contig | Share on another contig | No place | Not in the annotation |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 55,924 | 55,897 | 27 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `same` | `intron_deleted` | `parent_without_intron` | 1,624 | 0 | 1,624 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `same` | `mapped_elsewhere` | `elsewhere` | 61,783 | 0 | 0 | 17 | 2,422 | 3,447 | 9,992 | 45,905 | 74.3% | 0 | 0 |
| `opposed` | `intron_present` | `elsewhere` | 9,773 | 0 | 44 | 1,101 | 6,754 | 1,874 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_present` | `unclear` | 682 | 573 | 6 | 16 | 25 | 62 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_present` | `not_aligned` | 1,064 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 1,064 | 0 |
| `other` | `intron_deleted` | `elsewhere` | 1,009 | 0 | 6 | 133 | 870 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_deleted` | `unclear` | 340 | 0 | 336 | 4 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `parent_without_intron` | 11 | 0 | 11 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `unclear` | 376 | 0 | 27 | 0 | 62 | 165 | 0 | 122 | 32.4% | 0 | 0 |
| `other` | `mapped_elsewhere` | `not_aligned` | 388 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 388 | 0 |
| `other` | `conflicting` | `parent_with_intron` | 361 | 361 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `conflicting` | `elsewhere` | 370 | 0 | 83 | 49 | 139 | 99 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `conflicting` | `unclear` | 209 | 1 | 132 | 0 | 21 | 55 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `parent_without_intron` | 136 | 0 | 136 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `elsewhere` | 18 | 0 | 0 | 0 | 14 | 4 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `unclear` | 85 | 0 | 85 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `not_aligned` | 94 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 94 | 0 |
| `other` | `no_genome_alignment` | `not_aligned` | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 2 | 0 |

The same readings by pattern, which is the places of the two bases: **[ran]**

| Kind | Class in run 003 | Category in run 006 | `between_genes+between_genes` | `other_exon+other_exon` | `other_exon+other_nonexon` | `other_nonexon+other_nonexon` | `parent_exon+other_exon` | `parent_exon+parent_exon` | `parent_exon+parent_nonexon` | `parent_nonexon+other_nonexon` | `parent_nonexon+parent_nonexon` | `no_place` | `other_contig` | All |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | . | . | . | . | 1,218 | 3,361 | 51,118 | 159 | 68 | . | . | 55,924 |
| `same` | `intron_deleted` | `parent_without_intron` | . | . | . | . | . | 1,434 | 190 | . | . | . | . | 1,624 |
| `same` | `mapped_elsewhere` | `elsewhere` | 765 | 10,644 | 3,139 | 905 | . | 397 | 28 | . | . | . | 45,905 | 61,783 |
| `opposed` | `intron_present` | `elsewhere` | 224 | 2,718 | 4,474 | . | . | 2,258 | 99 | . | . | . | . | 9,773 |
| `other` | `intron_present` | `unclear` | . | 75 | . | . | . | 45 | 561 | . | 1 | . | . | 682 |
| `other` | `intron_present` | `not_aligned` | . | . | . | . | . | . | . | . | . | 1,064 | . | 1,064 |
| `other` | `intron_deleted` | `elsewhere` | . | . | . | . | . | 1,003 | 6 | . | . | . | . | 1,009 |
| `other` | `intron_deleted` | `unclear` | . | . | . | . | . | 340 | . | . | . | . | . | 340 |
| `other` | `mapped_elsewhere` | `parent_without_intron` | . | . | . | . | . | 11 | . | . | . | . | . | 11 |
| `other` | `mapped_elsewhere` | `unclear` | . | 185 | . | . | . | 69 | . | . | . | . | 122 | 376 |
| `other` | `mapped_elsewhere` | `not_aligned` | . | . | . | . | . | . | . | . | . | 388 | . | 388 |
| `other` | `conflicting` | `parent_with_intron` | . | . | . | . | . | . | 361 | . | . | . | . | 361 |
| `other` | `conflicting` | `elsewhere` | . | 76 | 55 | . | . | 238 | 1 | . | . | . | . | 370 |
| `other` | `conflicting` | `unclear` | . | 76 | . | . | . | 133 | . | . | . | . | . | 209 |
| `other` | `unclear` | `parent_without_intron` | . | . | . | . | . | 128 | 8 | . | . | . | . | 136 |
| `other` | `unclear` | `elsewhere` | 3 | 5 | 5 | . | . | 5 | . | . | . | . | . | 18 |
| `other` | `unclear` | `unclear` | . | . | . | . | . | 85 | . | . | . | . | . | 85 |
| `other` | `unclear` | `not_aligned` | . | . | . | . | . | . | . | . | . | 94 | . | 94 |
| `other` | `no_genome_alignment` | `not_aligned` | . | . | . | . | . | . | . | . | . | 2 | . | 2 |

Of those with an exon of another gene: the readings with an exon and an annotated intron of one other gene, by the length of that intron (`rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length`): **[ran]**

| Kind | Class in run 003 | Category in run 006 | Intron up to 150 bases | Up to 1,000 | Longer | All |
|---|---|---|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 242 | 1,641 | 3,862 | 5,745 |
| `same` | `mapped_elsewhere` | `elsewhere` | 2,959 | 103 | 151 | 3,213 |
| `opposed` | `intron_present` | `elsewhere` | 4,017 | 424 | 151 | 4,592 |
| `other` | `intron_present` | `unclear` | 0 | 11 | 0 | 11 |
| `other` | `intron_deleted` | `elsewhere` | 0 | 77 | 0 | 77 |
| `other` | `conflicting` | `elsewhere` | 55 | 90 | 0 | 145 |
| `other` | `conflicting` | `unclear` | 0 | 1 | 0 | 1 |
| `other` | `unclear` | `elsewhere` | 5 | 0 | 0 | 5 |

And the readings with exons of one other gene at both bases, by whether an annotated intron of that gene lies between the bases (`rows_with_exons_of_one_other_gene_by_category_and_its_introns_between`): **[ran]**

| Kind | Class in run 003 | Category in run 006 | No intron between | One or more | All |
|---|---|---|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 935 | 678 | 1,613 |
| `same` | `intron_deleted` | `parent_without_intron` | 0 | 64 | 64 |
| `same` | `mapped_elsewhere` | `elsewhere` | 10,565 | 85 | 10,650 |
| `opposed` | `intron_present` | `elsewhere` | 2,586 | 160 | 2,746 |
| `other` | `intron_present` | `unclear` | 11 | 75 | 86 |
| `other` | `intron_deleted` | `elsewhere` | 79 | 0 | 79 |
| `other` | `mapped_elsewhere` | `unclear` | 0 | 185 | 185 |
| `other` | `conflicting` | `elsewhere` | 168 | 0 | 168 |
| `other` | `conflicting` | `unclear` | 1 | 76 | 77 |
| `other` | `unclear` | `elsewhere` | 5 | 0 | 5 |

### `capped`: run 003 examined 200 of the reads of the junction

Where the readings lie, by distance. One line for a kind of reading, the class of the read in run 003, and the category of run 006. The distance is the smaller distance of the two bases from the intron, in bases, on the contig of the gene. A reading on another contig or without a place has no distance: **[ran]**

| Kind | Class in run 003 | Category in run 006 | Readings | In the intron | Up to 100 | Up to 1,000 | Up to 10,000 | Up to 100,000 | Farther | Other contig | Share on another contig | No place | Not in the annotation |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 16,457 | 16,457 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `same` | `intron_deleted` | `parent_without_intron` | 757 | 0 | 757 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `same` | `mapped_elsewhere` | `elsewhere` | 26,008 | 0 | 0 | 2 | 309 | 1,071 | 2,822 | 21,804 | 83.8% | 0 | 0 |
| `opposed` | `intron_present` | `parent_without_intron` | 72 | 0 | 72 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `opposed` | `intron_present` | `elsewhere` | 1,464 | 0 | 33 | 84 | 1,035 | 312 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_present` | `unclear` | 7 | 0 | 0 | 0 | 0 | 7 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `intron_present` | `not_aligned` | 70 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 70 | 0 |
| `other` | `intron_deleted` | `elsewhere` | 92 | 0 | 2 | 8 | 72 | 10 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `parent_without_intron` | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `unclear` | 18 | 0 | 0 | 0 | 0 | 18 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `mapped_elsewhere` | `not_aligned` | 180 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 180 | 0 |
| `other` | `conflicting` | `parent_with_intron` | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `conflicting` | `parent_without_intron` | 44 | 0 | 44 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `conflicting` | `elsewhere` | 130 | 0 | 12 | 16 | 98 | 4 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `parent_without_intron` | 26 | 0 | 26 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `unclear` | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0.0% | 0 | 0 |
| `other` | `unclear` | `not_aligned` | 72 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0% | 72 | 0 |

The same readings by pattern, which is the places of the two bases: **[ran]**

| Kind | Class in run 003 | Category in run 006 | `other_exon+other_exon` | `other_exon+other_nonexon` | `other_nonexon+other_nonexon` | `parent_exon+parent_exon` | `parent_exon+parent_nonexon` | `parent_nonexon+parent_nonexon` | `no_place` | `other_contig` | All |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | . | . | . | 1,001 | 15,455 | 1 | . | . | 16,457 |
| `same` | `intron_deleted` | `parent_without_intron` | . | . | . | 757 | . | . | . | . | 757 |
| `same` | `mapped_elsewhere` | `elsewhere` | 2,352 | 852 | 9 | 787 | 107 | 97 | . | 21,804 | 26,008 |
| `opposed` | `intron_present` | `parent_without_intron` | . | . | . | 72 | . | . | . | . | 72 |
| `opposed` | `intron_present` | `elsewhere` | 385 | 228 | . | 661 | 125 | 65 | . | . | 1,464 |
| `other` | `intron_present` | `unclear` | . | . | . | . | . | 7 | . | . | 7 |
| `other` | `intron_present` | `not_aligned` | . | . | . | . | . | . | 70 | . | 70 |
| `other` | `intron_deleted` | `elsewhere` | . | . | . | 92 | . | . | . | . | 92 |
| `other` | `mapped_elsewhere` | `parent_without_intron` | . | . | . | 1 | . | . | . | . | 1 |
| `other` | `mapped_elsewhere` | `unclear` | . | . | . | 16 | . | 2 | . | . | 18 |
| `other` | `mapped_elsewhere` | `not_aligned` | . | . | . | . | . | . | 180 | . | 180 |
| `other` | `conflicting` | `parent_with_intron` | . | . | . | . | . | 1 | . | . | 1 |
| `other` | `conflicting` | `parent_without_intron` | . | . | . | 44 | . | . | . | . | 44 |
| `other` | `conflicting` | `elsewhere` | . | . | . | 129 | . | 1 | . | . | 130 |
| `other` | `unclear` | `parent_without_intron` | . | . | . | 26 | . | . | . | . | 26 |
| `other` | `unclear` | `unclear` | . | . | . | 1 | . | . | . | . | 1 |
| `other` | `unclear` | `not_aligned` | . | . | . | . | . | . | 72 | . | 72 |

Of those with an exon of another gene: the readings with an exon and an annotated intron of one other gene, by the length of that intron (`rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length`): **[ran]**

| Kind | Class in run 003 | Category in run 006 | Intron up to 150 bases | Up to 1,000 | Longer | All |
|---|---|---|---:|---:|---:|---:|
| `same` | `mapped_elsewhere` | `elsewhere` | 852 | 0 | 0 | 852 |
| `opposed` | `intron_present` | `elsewhere` | 228 | 0 | 0 | 228 |

And the readings with exons of one other gene at both bases, by whether an annotated intron of that gene lies between the bases (`rows_with_exons_of_one_other_gene_by_category_and_its_introns_between`): **[ran]**

| Kind | Class in run 003 | Category in run 006 | No intron between | One or more | All |
|---|---|---|---:|---:|---:|
| `same` | `intron_present` | `parent_with_intron` | 200 | 0 | 200 |
| `same` | `mapped_elsewhere` | `elsewhere` | 2,347 | 5 | 2,352 |
| `opposed` | `intron_present` | `elsewhere` | 385 | 0 | 385 |


### The opposed readings of both groups together, beside step A

The opposed readings of both groups together, from `readings/places.summary.json`, beside the summary of step A (`opposed/probe50.summary.json`, which is the committed one): **[ran]**

| Count | Category | Value | Step B, `opposed`, both groups | Step A | The same |
|---|---|---|---:|---:|---|
| By pattern | `elsewhere` | `between_genes+between_genes` | 224 | 224 | yes |
| By pattern | `elsewhere` | `other_exon+other_exon` | 3,103 | 3,103 | yes |
| By pattern | `elsewhere` | `other_exon+other_nonexon` | 4,702 | 4,702 | yes |
| By pattern | `elsewhere` | `parent_exon+parent_exon` | 2,919 | 2,919 | yes |
| By pattern | `elsewhere` | `parent_exon+parent_nonexon` | 224 | 224 | yes |
| By pattern | `elsewhere` | `parent_nonexon+parent_nonexon` | 65 | 65 | yes |
| By pattern | `parent_without_intron` | `parent_exon+parent_exon` | 72 | 72 | yes |
| By distance | `elsewhere` | `up_to_100` | 77 | 77 | yes |
| By distance | `elsewhere` | `up_to_1000` | 1,185 | 1,185 | yes |
| By distance | `elsewhere` | `up_to_10000` | 7,789 | 7,789 | yes |
| By distance | `elsewhere` | `up_to_100000` | 2,186 | 2,186 | yes |
| By distance | `parent_without_intron` | `up_to_100` | 72 | 72 | yes |
| With an exon and an intron of one other gene, by intron length | `elsewhere` | `longer` | 151 | 151 | yes |
| With an exon and an intron of one other gene, by intron length | `elsewhere` | `up_to_1000` | 424 | 424 | yes |
| With an exon and an intron of one other gene, by intron length | `elsewhere` | `up_to_150` | 4,245 | 4,245 | yes |
| With exons of one other gene, by its introns between | `elsewhere` | `none` | 2,971 | 2,971 | yes |
| With exons of one other gene, by its introns between | `elsewhere` | `one_or_more` | 160 | 160 | yes |

**Every count is the same.** **[ran]**


### The expectation of the specification

The specification guesses that the readings on which both rules say "elsewhere" lie mostly on another contig or far from the gene, and so differ from the opposed ones, which all lie within 100,000 bases. **[read]**

| Readings | Junction | Readings | On another contig | Share | On the contig, farther than 100,000 bases | Share | Within 100,000 bases | Share |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| Both rules say elsewhere (`same`, `mapped_elsewhere`, `elsewhere`) | `all_examined` | 61,783 | 45,905 | 74.3% | 9,992 | 16.2% | 5,886 | 9.5% |
| Both rules say elsewhere (`same`, `mapped_elsewhere`, `elsewhere`) | `capped` | 26,008 | 21,804 | 83.8% | 2,822 | 10.9% | 1,382 | 5.3% |
| Opposed | `all_examined` | 9,773 | 0 | 0.0% | 0 | 0.0% | 9,773 | 100.0% |
| Opposed | `capped` | 1,536 | 0 | 0.0% | 0 | 0.0% | 1,536 | 100.0% |


**It is so for nine in ten of them, and not for the rest.** Of the readings on which both rules say "elsewhere", 90.5% (`all_examined`) and 94.7% (`capped`) lie on another contig or farther than 100,000 bases, and no opposed reading does. The other 9.5% and 5.3% lie within 100,000 bases of the intron, where every opposed reading lies. The summary gives the patterns of the readings on the contig of the gene at any distance, and not of those within 100,000 bases alone: of those on the contig, 13,783 of 15,878 (`all_examined`) and 3,204 of 4,204 (`capped`) have an exon of another gene under at least one base (the tables of patterns above). **[ran]** So the distance from the gene separates most of the readings that are the same from the opposed ones, and it does not separate all of them. This is a description of two sets of readings and no rule: no cutoff follows from it, and the specification says that none is chosen from this run. **[inferred]**

### The introns of the readings

The introns of the readings by the one pattern that more than half of their read names have (`introns_by_the_pattern_of_most_read_names` of `readings/places.summary.json`): **[ran]**

| Pattern of most read names | Introns |
|---|---:|
| `between_genes+between_genes` | 6 |
| `no_majority` | 1 |
| `no_place` | 6 |
| `other_contig` | 160 |
| `other_exon+other_exon` | 62 |
| `other_exon+other_nonexon` | 65 |
| `other_nonexon+other_nonexon` | 1 |
| `parent_exon+other_exon` | 5 |
| `parent_exon+parent_exon` | 67 |
| `parent_exon+parent_nonexon` | 250 |
| `parent_nonexon+other_nonexon` | 1 |
| `parent_nonexon+parent_nonexon` | 2 |
| `several` | 1 |

Introns with every junction in the comparison: 627; with some: 0; with none: 0. `readings/places.introns.tsv` has one line for each intron and is in the folder. **[ran]**


## 9. Step C: every row of the evidence, described

**This step compares no readings.** It has every row of every read of every junction with support. A read can have several rows with different categories, run 003 examined a part of the reads of 227 junctions, and the majority of a junction does not say what one read of it is. **[read]** (the specification)

| Count of `all/probe50.summary.json` | Rows |
|---|---:|
| `rows` | 673,272 |
| `rows_not_in_the_annotation`: the annotation does not have the transcript | 0 |
| `rows_with_another_gene_in_the_annotation` | 0 |
| `rows_whose_intron_differs_from_the_annotation` | 0 |

The summary has 60,986 read names, 1,413 introns, and 1,059 genes. 0 rows fall out, of 673,272, which is none. **[ran]**

The rows by group. A group is what most reads of the row's junction were in run 003, and whether the junction is still called after the genome stage of run 006. `no_place` is a row whose read has no genome record that could be used (`not_aligned`). No row is under `not_in_the_annotation`: **[ran]**

| Group: majority in run 003, and run 006 | Rows | With a place | `no_place` | `not_in_the_annotation` |
|---|---:|---:|---:|---:|
| `mapped_elsewhere`, still called | 480,100 | 462,416 | 17,684 | 0 |
| `intron_present`, no longer called | 72,888 | 72,697 | 191 | 0 |
| `intron_present`, still called | 39,131 | 37,047 | 2,084 | 0 |
| `intron_deleted`, still called | 9,795 | 9,323 | 472 | 0 |
| `conflicting`, still called | 856 | 853 | 3 | 0 |
| `none`, still called | 66,804 | 61,045 | 5,759 | 0 |
| `unclear`, still called | 79 | 79 | 0 | 0 |
| `not_in_the_comparison` | 3,619 | 3,223 | 396 | 0 |
| All | 673,272 | 646,683 | 26,589 | 0 |

The rows by group and category. The line `not_in_the_comparison` is the rows of the junctions that run 006 did not compare: **[ran]**

| Group | `parent_with_intron` | `parent_without_intron` | `elsewhere` | `unclear` | `not_aligned` | All |
|---|---:|---:|---:|---:|---:|---:|
| `mapped_elsewhere`, still called | 4,926 | 0 | 427,567 | 29,923 | 17,684 | 480,100 |
| `intron_present`, no longer called | 72,682 | 0 | 0 | 15 | 191 | 72,888 |
| `intron_present`, still called | 4,661 | 0 | 29,159 | 3,227 | 2,084 | 39,131 |
| `intron_deleted`, still called | 53 | 4,335 | 4,070 | 865 | 472 | 9,795 |
| `conflicting`, still called | 209 | 0 | 325 | 319 | 3 | 856 |
| `none`, still called | 1,346 | 0 | 50,240 | 9,459 | 5,759 | 66,804 |
| `unclear`, still called | 0 | 0 | 0 | 79 | 0 | 79 |
| `not_in_the_comparison` | 2,716 | 0 | 428 | 79 | 396 | 3,619 |
| All | 86,593 | 4,335 | 511,789 | 43,966 | 26,589 | 673,272 |

The rows by category, pattern, and group, as the summary has them (`rows_by_category_and_pattern`): **[ran]**

| Category | Pattern | `mapped_elsewhere`, still called | `intron_present`, no longer called | `intron_present`, still called | `intron_deleted`, still called | `conflicting`, still called | `none`, still called | `unclear`, still called | `not_in_the_comparison` | All |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_with_intron` | `other_exon+parent_nonexon` | . | . | . | . | . | . | . | 2 | 2 |
| `parent_with_intron` | `parent_exon+other_exon` | . | 1,218 | . | . | . | . | . | 27 | 1,245 |
| `parent_with_intron` | `parent_exon+parent_exon` | 1 | 3,956 | 1,577 | 53 | 209 | 2 | . | 245 | 6,043 |
| `parent_with_intron` | `parent_exon+parent_nonexon` | 3,755 | 67,281 | 3,081 | . | . | 1,344 | . | 2,434 | 77,895 |
| `parent_with_intron` | `parent_nonexon+between_genes` | . | . | . | . | . | . | . | 1 | 1 |
| `parent_with_intron` | `parent_nonexon+other_nonexon` | . | 159 | . | . | . | . | . | . | 159 |
| `parent_with_intron` | `parent_nonexon+parent_nonexon` | 1,170 | 68 | 3 | . | . | . | . | 7 | 1,248 |
| `parent_without_intron` | `parent_exon+parent_exon` | . | . | . | 4,137 | . | . | . | . | 4,137 |
| `parent_without_intron` | `parent_exon+parent_nonexon` | . | . | . | 198 | . | . | . | . | 198 |
| `elsewhere` | `between_genes+between_genes` | 943 | . | 345 | . | . | . | . | 10 | 1,298 |
| `elsewhere` | `other_contig` | 84,298 | . | 3 | . | . | . | . | 132 | 84,433 |
| `elsewhere` | `other_exon+other_exon` | 16,283 | . | 3,867 | . | 64 | . | . | 54 | 20,268 |
| `elsewhere` | `other_exon+other_nonexon` | 5,614 | . | 5,549 | . | 72 | 280 | . | 178 | 11,693 |
| `elsewhere` | `other_nonexon+other_nonexon` | 989 | . | . | . | . | . | . | 2 | 991 |
| `elsewhere` | `parent_exon+parent_exon` | 304,312 | . | 18,169 | 3,874 | 189 | 48,010 | . | 12 | 374,566 |
| `elsewhere` | `parent_exon+parent_nonexon` | 6,314 | . | 1,032 | 196 | . | 1,885 | . | 22 | 9,449 |
| `elsewhere` | `parent_nonexon+parent_nonexon` | 8,814 | . | 194 | . | . | 65 | . | 18 | 9,091 |
| `unclear` | `other_contig` | 130 | . | . | . | . | . | . | 24 | 154 |
| `unclear` | `other_exon+other_exon` | 259 | . | 10 | . | 91 | . | . | . | 360 |
| `unclear` | `parent_exon+between_genes` | . | . | . | . | . | 2 | . | . | 2 |
| `unclear` | `parent_exon+other_nonexon` | . | . | . | . | . | 1 | . | . | 1 |
| `unclear` | `parent_exon+parent_exon` | 25,057 | . | 2,134 | 865 | 228 | 8,751 | 79 | 35 | 37,149 |
| `unclear` | `parent_exon+parent_nonexon` | 1,989 | 15 | 1,073 | . | . | 705 | . | 18 | 3,800 |
| `unclear` | `parent_nonexon+parent_nonexon` | 2,488 | . | 10 | . | . | . | . | 2 | 2,500 |
| `not_aligned` | `no_place` | 17,684 | 191 | 2,084 | 472 | 3 | 5,759 | . | 396 | 26,589 |

The rows by category, distance from the intron, and group (`rows_by_category_and_distance_from_the_intron`). A row on another contig or without a place has no distance and is not in this table: **[ran]**

| Category | Distance, bases | `mapped_elsewhere`, still called | `intron_present`, no longer called | `intron_present`, still called | `intron_deleted`, still called | `conflicting`, still called | `none`, still called | `unclear`, still called | `not_in_the_comparison` | All |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_with_intron` | In the intron | 4,925 | 72,658 | 4,659 | 53 | 206 | 1,344 | . | 2,707 | 86,552 |
| `parent_with_intron` | Up to 100 | 1 | 24 | 2 | . | 3 | 2 | . | 9 | 41 |
| `parent_without_intron` | Up to 100 | . | . | . | 4,335 | . | . | . | . | 4,335 |
| `elsewhere` | Up to 100 | 2,228 | . | 307 | 128 | 183 | 660 | . | 6 | 3,512 |
| `elsewhere` | Up to 1,000 | 21,847 | . | 3,567 | 487 | 6 | 13,684 | . | 42 | 39,633 |
| `elsewhere` | Up to 10,000 | 178,950 | . | 22,850 | 3,455 | 35 | 35,616 | . | 200 | 241,106 |
| `elsewhere` | Up to 100,000 | 120,854 | . | 2,432 | . | 101 | 280 | . | 6 | 123,673 |
| `elsewhere` | Farther | 19,390 | . | . | . | . | . | . | 42 | 19,432 |
| `unclear` | In the intron | 772 | 15 | 1,046 | 13 | 92 | 198 | . | 16 | 2,152 |
| `unclear` | Up to 100 | 475 | . | 87 | 380 | 136 | 436 | 79 | 29 | 1,622 |
| `unclear` | Up to 1,000 | 1,702 | . | 342 | 437 | . | 2,280 | . | 3 | 4,764 |
| `unclear` | Up to 10,000 | 9,330 | . | 1,742 | 35 | 48 | 6,545 | . | 7 | 17,707 |
| `unclear` | Up to 100,000 | 17,510 | . | 10 | . | 43 | . | . | . | 17,563 |
| `unclear` | Farther | 4 | . | . | . | . | . | . | . | 4 |

The rows with an exon and an annotated intron of one other gene, by category, the length of that intron, and group: **[ran]**

| Category | Length of the intron | `mapped_elsewhere`, still called | `intron_present`, no longer called | `intron_present`, still called | `intron_deleted`, still called | `conflicting`, still called | `none`, still called | `unclear`, still called | `not_in_the_comparison` | All |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_with_intron` | `up_to_150` | . | 242 | . | . | . | . | . | 10 | 252 |
| `parent_with_intron` | `up_to_1000` | . | 1,563 | . | 49 | 206 | . | . | 42 | 1,860 |
| `parent_with_intron` | `longer` | . | 3,862 | . | . | . | . | . | 2 | 3,864 |
| `parent_without_intron` | `up_to_1000` | . | . | . | 79 | . | . | . | . | 79 |
| `elsewhere` | `up_to_150` | 5,477 | . | 5,045 | . | 72 | 280 | . | 177 | 11,051 |
| `elsewhere` | `up_to_1000` | 4 | . | 504 | 285 | 178 | . | . | 4 | 975 |
| `elsewhere` | `longer` | 133 | . | 168 | 7 | 5 | . | . | 1 | 314 |
| `unclear` | `up_to_1000` | . | . | . | 34 | 92 | . | . | . | 126 |
| `unclear` | `longer` | . | . | . | . | . | . | . | 3 | 3 |

The rows with exons of one other gene at both bases, by category, whether an annotated intron of that gene lies between the bases, and group: **[ran]**

| Category | Introns of that gene between the bases | `mapped_elsewhere`, still called | `intron_present`, no longer called | `intron_present`, still called | `intron_deleted`, still called | `conflicting`, still called | `none`, still called | `unclear`, still called | `not_in_the_comparison` | All |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_with_intron` | `none` | . | 1,059 | . | 49 | 206 | . | . | 28 | 1,342 |
| `parent_with_intron` | `one_or_more` | . | 678 | . | . | . | . | . | 1 | 679 |
| `parent_without_intron` | `none` | . | . | . | 79 | . | . | . | . | 79 |
| `parent_without_intron` | `one_or_more` | . | . | . | 64 | . | . | . | . | 64 |
| `elsewhere` | `none` | 16,225 | . | 3,622 | 301 | 253 | . | . | 29 | 20,430 |
| `elsewhere` | `one_or_more` | 58 | . | 245 | . | . | . | . | 25 | 328 |
| `unclear` | `none` | . | . | . | 34 | 92 | . | . | 1 | 127 |
| `unclear` | `one_or_more` | 259 | . | 10 | . | 91 | . | . | . | 360 |

The introns by how many of their junctions are in the comparison (`introns_by_junctions_in_the_comparison`): **[ran]**

| Junctions of the intron in the comparison | Introns |
|---|---:|
| Every one | 615 |
| Some | 12 |
| None | 786 |
| All | 1,413 |

Of the 615 introns with every junction in the comparison, the table of the summary (`introns_with_every_junction_in_the_comparison`), whole. `most_read_names` is the one pattern that more than half of the read names of the intron have: **[ran]**

| `majorities_in_run_003` | `a_junction_still_called` | `most_read_names` | Introns |
|---|---|---|---:|
| `conflicting` | yes | `no_majority` | 1 |
| `conflicting` | yes | `other_exon+other_exon` | 3 |
| `conflicting` | yes | `parent_exon+parent_exon` | 2 |
| `intron_deleted` | yes | `parent_exon+parent_exon` | 21 |
| `intron_deleted` | yes | `parent_exon+parent_nonexon` | 1 |
| `intron_present` | no | `parent_exon+other_exon` | 5 |
| `intron_present` | no | `parent_exon+parent_exon` | 25 |
| `intron_present` | no | `parent_exon+parent_nonexon` | 233 |
| `intron_present` | no | `parent_nonexon+other_nonexon` | 1 |
| `intron_present` | no | `parent_nonexon+parent_nonexon` | 1 |
| `intron_present` | yes | `between_genes+between_genes` | 2 |
| `intron_present` | yes | `no_place` | 4 |
| `intron_present` | yes | `other_exon+other_exon` | 16 |
| `intron_present` | yes | `other_exon+other_nonexon` | 38 |
| `intron_present` | yes | `parent_exon+parent_exon` | 6 |
| `intron_present` | yes | `parent_exon+parent_nonexon` | 6 |
| `intron_present` | yes | `parent_nonexon+parent_nonexon` | 1 |
| `intron_present` | yes | `several` | 3 |
| `intron_present,mapped_elsewhere` | yes | `no_place` | 1 |
| `intron_present,mapped_elsewhere` | yes | `other_exon+other_nonexon` | 1 |
| `mapped_elsewhere` | yes | `between_genes+between_genes` | 4 |
| `mapped_elsewhere` | yes | `no_place` | 1 |
| `mapped_elsewhere` | yes | `other_contig` | 163 |
| `mapped_elsewhere` | yes | `other_exon+other_exon` | 42 |
| `mapped_elsewhere` | yes | `other_exon+other_nonexon` | 21 |
| `mapped_elsewhere` | yes | `other_nonexon+other_nonexon` | 1 |
| `mapped_elsewhere` | yes | `parent_exon+parent_exon` | 4 |
| `mapped_elsewhere` | yes | `several` | 4 |
| `none` | yes | `other_exon+other_nonexon` | 1 |
| `none` | yes | `several` | 2 |
| `unclear` | yes | `parent_exon+parent_exon` | 1 |

All introns by the pattern of most read names, whatever their junctions (`introns_by_the_pattern_of_most_read_names`): **[ran]**

| Pattern of most read names | Introns |
|---|---:|
| `between_genes+between_genes` | 9 |
| `no_majority` | 20 |
| `no_place` | 89 |
| `other_contig` | 186 |
| `other_exon+other_exon` | 76 |
| `other_exon+other_nonexon` | 103 |
| `other_exon+parent_nonexon` | 1 |
| `other_nonexon+other_nonexon` | 2 |
| `parent_exon+other_exon` | 16 |
| `parent_exon+parent_exon` | 152 |
| `parent_exon+parent_nonexon` | 736 |
| `parent_nonexon+between_genes` | 1 |
| `parent_nonexon+other_nonexon` | 1 |
| `parent_nonexon+parent_nonexon` | 12 |
| `several` | 9 |


## 10. Additions: rows beside readings

These two tabulations are mine, and the specification does not ask for them (section 5, deviation 4). They count and decide nothing. **[ran]**

**The rows of step C by whether their read is a reading of step B** (`addition/rows_and_readings.read_names_at_junctions.tsv` and `addition/rows_and_readings.tsv`). A read name at a junction is one read name with one junction of one transcript: **[ran]**

| Junction | Read | Junctions | Read names at junctions | Rows | Share of all rows | Rows for a read name at a junction | Rows `elsewhere` | of them `parent_exon+parent_exon` | of them `other_contig` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `all_examined` | examined by run 003: a reading of step B | 1,274 | 134,249 | 227,016 | 33.7% | 1.69 | 142,425 | 70,020 | 45,929 |
| `capped` | examined by run 003: a reading of step B | 227 | 45,400 | 168,653 | 25.0% | 3.71 | 131,995 | 96,908 | 25,424 |
| `capped` | not examined | 227 | 22,158 | 273,984 | 40.7% | 12.37 | 236,941 | 207,626 | 12,948 |
| `not_in_the_comparison` | not examined | 1,695 | 3,598 | 3,619 | 0.5% | 1.01 | 428 | 12 | 132 |

**The other rows of each reading** (`addition/readings_and_their_rows.tsv`). `read_by_read.py` writes one row for a reading: the first row, in the order of the table, of the category that it gives the reading. Step B says where that row lies. Here are the readings by the rows of that category that the read name has for the junction: one row, several rows that all have the pattern of the written row, or rows of several patterns. The last column is every row of those read names for their junctions, of any category: **[ran]**

| Kind | Junction | Class in run 003 | Category in run 006 | Readings | One row of the category | Several rows, one pattern | Rows of several patterns | All rows of these readings |
|---|---|---|---|---:|---:|---:|---:|---:|
| `same` | `all_examined` | `intron_present` | `parent_with_intron` | 55,924 | 55,490 | 434 | 0 | 56,369 |
| `same` | `all_examined` | `intron_deleted` | `parent_without_intron` | 1,624 | 1,624 | 0 | 0 | 1,624 |
| `same` | `all_examined` | `mapped_elsewhere` | `elsewhere` | 61,783 | 61,160 | 538 | 85 | 66,254 |
| `same` | `capped` | `intron_present` | `parent_with_intron` | 16,457 | 16,226 | 231 | 0 | 16,756 |
| `same` | `capped` | `intron_deleted` | `parent_without_intron` | 757 | 437 | 320 | 0 | 1,157 |
| `same` | `capped` | `mapped_elsewhere` | `elsewhere` | 26,008 | 21,550 | 3,982 | 476 | 62,361 |
| `opposed` | `all_examined` | `intron_present` | `elsewhere` | 9,773 | 8,086 | 1,079 | 608 | 53,959 |
| `opposed` | `capped` | `intron_present` | `parent_without_intron` | 72 | 44 | 28 | 0 | 108 |
| `opposed` | `capped` | `intron_present` | `elsewhere` | 1,464 | 803 | 322 | 339 | 59,856 |
| `other` | `all_examined` | `intron_present` | `unclear` | 682 | 673 | 3 | 6 | 798 |
| `other` | `all_examined` | `intron_present` | `not_aligned` | 1,064 | 806 | 258 | 0 | 1,337 |
| `other` | `all_examined` | `intron_deleted` | `elsewhere` | 1,009 | 262 | 519 | 228 | 12,627 |
| `other` | `all_examined` | `intron_deleted` | `unclear` | 340 | 340 | 0 | 0 | 340 |
| `other` | `all_examined` | `mapped_elsewhere` | `parent_without_intron` | 11 | 11 | 0 | 0 | 11 |
| `other` | `all_examined` | `mapped_elsewhere` | `unclear` | 376 | 367 | 9 | 0 | 394 |
| `other` | `all_examined` | `mapped_elsewhere` | `not_aligned` | 388 | 240 | 148 | 0 | 537 |
| `other` | `all_examined` | `conflicting` | `parent_with_intron` | 361 | 361 | 0 | 0 | 361 |
| `other` | `all_examined` | `conflicting` | `elsewhere` | 370 | 135 | 123 | 112 | 31,487 |
| `other` | `all_examined` | `conflicting` | `unclear` | 209 | 209 | 0 | 0 | 210 |
| `other` | `all_examined` | `unclear` | `parent_without_intron` | 136 | 136 | 0 | 0 | 136 |
| `other` | `all_examined` | `unclear` | `elsewhere` | 18 | 13 | 2 | 3 | 391 |
| `other` | `all_examined` | `unclear` | `unclear` | 85 | 85 | 0 | 0 | 85 |
| `other` | `all_examined` | `unclear` | `not_aligned` | 94 | 94 | 0 | 0 | 94 |
| `other` | `all_examined` | `no_genome_alignment` | `not_aligned` | 2 | 2 | 0 | 0 | 2 |
| `other` | `capped` | `intron_present` | `unclear` | 7 | 7 | 0 | 0 | 7 |
| `other` | `capped` | `intron_present` | `not_aligned` | 70 | 70 | 0 | 0 | 98 |
| `other` | `capped` | `intron_deleted` | `elsewhere` | 92 | 1 | 46 | 45 | 9,313 |
| `other` | `capped` | `mapped_elsewhere` | `parent_without_intron` | 1 | 1 | 0 | 0 | 1 |
| `other` | `capped` | `mapped_elsewhere` | `unclear` | 18 | 4 | 5 | 9 | 228 |
| `other` | `capped` | `mapped_elsewhere` | `not_aligned` | 180 | 180 | 0 | 0 | 180 |
| `other` | `capped` | `conflicting` | `parent_with_intron` | 1 | 1 | 0 | 0 | 1 |
| `other` | `capped` | `conflicting` | `parent_without_intron` | 44 | 0 | 44 | 0 | 116 |
| `other` | `capped` | `conflicting` | `elsewhere` | 130 | 1 | 38 | 91 | 18,312 |
| `other` | `capped` | `unclear` | `parent_without_intron` | 26 | 26 | 0 | 0 | 26 |
| `other` | `capped` | `unclear` | `unclear` | 1 | 1 | 0 | 0 | 1 |
| `other` | `capped` | `unclear` | `not_aligned` | 72 | 12 | 60 | 0 | 132 |
| All |  |  |  | 179,649 | 169,458 | 8,189 | 2,002 | 395,669 |

The readings of the category `elsewhere`, of all three kinds and both groups of junctions, by the pattern of the written row, with the rows `elsewhere` that those read names have for their junctions: **[ran]**

| Pattern of the written row | Readings | Their rows `elsewhere` | Rows for a reading |
|---|---:|---:|---:|
| `between_genes+between_genes` | 992 | 1,287 | 1.30 |
| `other_contig` | 67,709 | 71,353 | 1.05 |
| `other_exon+other_exon` | 16,180 | 16,471 | 1.02 |
| `other_exon+other_nonexon` | 8,753 | 9,338 | 1.07 |
| `other_nonexon+other_nonexon` | 914 | 914 | 1.00 |
| `parent_exon+parent_exon` | 5,570 | 170,592 | 30.63 |
| `parent_exon+parent_nonexon` | 366 | 3,225 | 8.81 |
| `parent_nonexon+parent_nonexon` | 163 | 1,240 | 7.61 |

The 2,002 readings with rows of several patterns, by the patterns that the rows of the category have (`addition/readings_and_their_rows.patterns.tsv`, summed over its other columns): **[ran]**

| Patterns of the rows of the category | Readings |
|---|---:|
| `parent_exon+parent_exon`, `parent_exon+parent_nonexon` | 1,281 |
| `parent_exon+parent_exon`, `parent_exon+parent_nonexon`, `parent_nonexon+parent_nonexon` | 406 |
| `parent_exon+parent_exon`, `parent_nonexon+parent_nonexon` | 292 |
| `other_exon+other_exon`, `other_exon+other_nonexon` | 23 |


What follows from the three tables: **[inferred]**

- **Most rows of step C belong to few read names.** The reads that run 003 did not examine, at the 227 junctions where it stopped, have 12.4 rows for a read name at a junction, and the readings whose written row is `elsewhere` with both bases in exons of the gene have 30.6 rows `elsewhere` each. So a count of rows weighs those read names many times, and the tables of step C must not be read as shares of reads or of molecules. **[inferred]**
- For 98.9% of readings, every row in the selected category has the same annotation pattern. Of the 10,191 readings with several rows in that category, 2,002 (19.6%) have more than one pattern. Where the rows differ, all but 23 readings differ between places inside the gene itself. **[ran]**
- I did not look at what those junctions or genes are, and this run cannot say why a read name has thirty rows for one junction. **[ran]**

## 11. Wall time and peak memory

Every `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`): **[ran]**

| Step | Command | Record | Wall time (m:ss) | Maximum resident set size, kB | GB | Exit status |
|---|---|---|---:|---:|---:|---:|
| A | `python $B/reading_places.py`, the opposed readings | `A.reading_places.time` | 0:01.48 | 248,292 | 0.24 | 0 |
| B | `python $S/006/read_by_read.py --all-readings` | `B.read_by_read.time` | 0:18.38 | 1,366,192 | 1.30 | 0 |
| B | `python $S/011/readings_check.py` | `B.readings_check.time` | 0:00.86 | 247,452 | 0.24 | 0 |
| B | `python $B/reading_places.py`, every reading | `B.reading_places.time` | 0:04.98 | 255,116 | 0.24 | 0 |
| C | `python $B/reading_places.py`, every row | `C.reading_places.time` | 0:17.26 | 256,836 | 0.24 | 0 |
| addition | `python rows_and_readings.py`, added (section 10) | `addition.rows_and_readings.time` | 0:04.68 | 126,376 | 0.12 | 0 |
| addition | `python readings_and_their_rows.py`, added (section 10) | `addition.readings_and_their_rows.time` | 0:04.69 | 547,192 | 0.52 | 0 |

The seconds of each step of the main job (`provenance/run-logs/main.seconds.41708682.txt`): **[ran]**

```
step checks: 9 seconds
step A: 2 seconds
step B: 24 seconds
step C: 17 seconds
step left: 1 seconds
```

Every file that the steps wrote, with its size and lines (`provenance/run-logs/sizes_and_lines.tsv`): **[ran]**

| File | Bytes | Lines |
|---|---:|---:|
| `opposed/probe50.introns.tsv` | 15,880 | 121 |
| `opposed/probe50.rows.tsv` | 3,149,018 | 11,310 |
| `opposed/probe50.summary.json` | 8,680 | 330 |
| `readings/check.json` | 529 | 27 |
| `readings/places.introns.tsv` | 79,231 | 628 |
| `readings/places.rows.tsv` | 48,581,835 | 179,650 |
| `readings/places.summary.json` | 36,124 | 921 |
| `readings/probe50.cross.tsv` | 883 | 19 |
| `readings/probe50.for_review.tsv` | 2,130 | 11 |
| `readings/probe50.junctions.tsv` | 157,099 | 1,502 |
| `readings/probe50.opposed.tsv` | 2,120,140 | 11,310 |
| `readings/probe50.readings.tsv` | 37,515,356 | 179,650 |
| `readings/probe50.summary.json` | 453 | 22 |
| `all/probe50.introns.tsv` | 171,888 | 1,414 |
| `all/probe50.rows.tsv` | 159,393,199 | 673,273 |
| `all/probe50.summary.json` | 22,161 | 830 |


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

What stays on the cluster (3 files, 245,490,390 bytes), from `left-on-cluster.tsv`: **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run011/work/readings/probe50.readings.tsv` | 37,515,356 | 179,650 | `7ef766c8199d0e6e261540475a8d37685c67b738c7118e191dc257f272946410` |
| `/scratch/rranallo-benavidez/retrodetector-work/run011/work/readings/places.rows.tsv` | 48,581,835 | 179,650 | `cb3d4bfcadd4e746f94d82043833505ff1955cecac2e1dd93a082d70b738ad6f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv` | 159,393,199 | 673,273 | `84fcecf158153dbb962e0b316f95ffffe666a2a8fee4a0a8678c608bfeec5a9e` |


The run directory holds 240 MB, and with the environment, the package cache, and the clone the run has 1.3 GB on scratch (`du -sh`). **[ran]** Scratch is purged on Fridays of files older than 30 days, so the first purge that can take these files is that of Friday 15 January 2027. **[inferred]** (from the cluster's policy as I have it noted)
