# Run report 006: the genome evidence stage on the reads of run 001

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 10 December 2026
Specification: `docs/dev/run-specs/006-genome-evidence-on-run-001.md`

Commit: `f0255b45516376c279d43e4085a55defdcf254f9` on `dev`, the merge of pull request 30, in a new clone. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

No check ended the job script. The checksum checks and steps A to G ran once each, in the order of the specification, in one job, and the two controls held: the new evidence table is the table of run 003 with columns added at its end (step A), and 1,501 junctions of 3,196 with support meet the minimum before, at each probe distance (step C). Step E did not stop: its counts of the reads of run 003 equal the table of run 003 for every junction. **[ran]**

This run measures no accuracy. Run 003's classes are labels of junctions by a majority of at most 200 reads each. Neither rule is truth, and agreement between two rules that read the same genome alignments does not show that either is right. Nothing in this report says whether a junction that keeps its support is a copy. **[read]** (the specification)

## 1. Short answers to the four questions

Each answer carries the label of the section that establishes it. **[read]**

1. **Does it run, and what does it cost?** It ran on the reads of 3,196 junctions at the three probe distances without an error. One run of `retrodetector genome-evidence` took 54 to 59 seconds and at most 3.12 GiB (`/usr/bin/time -v`, one core). Pulling the genome records of the 60,986 supporting reads out of the genome BAM took 1 minute 51 seconds, and the evidence table again took 6 minutes 4 seconds. The whole job, with the checksum of the 24 GB BAM, took 13 minutes 58 seconds. **[ran]** (section 6)
2. **What does it leave out?** At probe 50, 767 of the 1,501 junctions still meet the minimum of ten molecules, and 734 no longer do. 739 meet it with the resolved molecules alone. The genes go from 462 to 219. Of 205,405 pairs of a molecule and a junction, 77,621 are `parent_with_intron` and do not count, 120,153 are `elsewhere`, 3,316 `parent_without_intron`, 1,835 `unclear`, and 2,480 `not_aligned`. **[ran]** (section 9)
3. **Does it agree with run 003, read by read?** On the 179,649 readings of the reads that run 003 looked at, 162,553 are the same at probe 50, 11,309 are opposed, and 5,787 are other. Every opposed reading goes one way: run 003 says `intron_present`, and the new stage says `elsewhere` (11,237) or `parent_without_intron` (72). No read that the new stage puts in `parent_with_intron` was called `mapped_elsewhere` or `intron_deleted` in run 003. Of the 85,513 reads that run 003 called `intron_present`, the new stage puts 72,381 in `parent_with_intron`. **[ran]** (section 11) The specification expected few opposed readings. They are 6.3% of the readings and 13.2% of the reads that run 003 called `intron_present`. **[ran]**
4. **Does the probe distance matter?** For the calls, little: 767 junctions meet the minimum at 50, 763 at 25, and 785 at 100, and 763 meet it at all three. For the molecules of which nothing is concluded, more: `unclear` pairs are 1,315 at 25, 1,835 at 50, and 5,134 at 100, and the junctions that meet the minimum with resolved molecules alone are 739, 739, and 704. **[ran]** (sections 9 and 10)

The table of step D, by the majority of run 003, describes and is not a measure of agreement (section 10). At probe 50, 133 of the 867 junctions with the majority `intron_present` still meet the minimum, all 574 with the majority `mapped_elsewhere`, and all 45 with the majority `intron_deleted`. **[ran]**

Step F has ten readings and not twenty. The second set, where the new stage says `parent_with_intron` against run 003, is empty, since there is no such opposed reading. **[ran]** (section 12)

## 2. The checks that can end the job script

| Step | What the specification expects | What was printed | Where |
|---|---|---|---|
| Before A | `TX_BAM` and `GENOME_BAM` are the files of run report 001 | `OK` for both, and for the index of `GENOME_BAM` | `provenance/run-logs/check.merged_bams.txt` |
| Before A | `OLD` and `J` are the files of `not-copied.tsv` of run report 003 | `OK` twice | `provenance/run-logs/check.run003_work.txt` |
| Before A | The two tables of run report 003 in the checkout are those of its `files.sha256` | `OK` twice | `provenance/run-logs/check.run003_report.txt` |
| A | The new evidence table is the old one with columns added at its end | `the evidence table is that of run 003 in its first 23 columns` | `provenance/run-logs/A.comparison.txt` |
| C | 1,501 and 3,196 before, as in run 003 | `as in run 003` for each of the three probe distances | `provenance/run-logs/C.check.txt` |
| E | The counts of the reads of run 003, made again, equal its table for every junction | The script did not stop, three times | `provenance/slurm/` |
| G | The reach table equals the committed one from its header line on | `the reach table equals the committed one` | `provenance/slurm/` |

Exit code of every job: 0. **[ran]** (`sacct`, section 5)

## 3. Code, tools, and environment

- Commit `f0255b45516376c279d43e4085a55defdcf254f9` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run006/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job and after the main job (`provenance/run-logs/main.checkout-status.*.txt` is empty). **[ran]**
- That commit holds the specification, the `genome-evidence` command, and the three scripts of `docs/dev/run-specs/006/`. **[read]**
- A fresh environment: `conda create --override-channels -c conda-forge python=3.12 pip`, then `python -m pip install -e .` in the checkout. Python 3.12.16, `retrodetector 0.2.0.dev0`. **[ran]**
- samtools 1.16.1 with htslib 1.21, in an environment of its own (`conda create --override-channels -c conda-forge -c bioconda samtools=1.16.1`). **[ran]**
- GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package lists are in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 4. Inputs and their checksum checks

Every input was checked before step A, in the main job, with `sha256sum -c` against the list that the specification names. All seven lines are `OK`. **[ran]**

<!--FILE:work/logs/check.merged_bams.txt-->

<!--FILE:work/logs/check.run003_work.txt-->

<!--FILE:work/logs/check.run003_report.txt-->

The inputs, with their sizes and the digests that were found to hold: **[ran]**

<!--INPUTS-->

The sizes of the two BAM files, of `J`, and of `OLD` are those that the notes for this run list. **[ran]** (`provenance/run-logs/inputs.ls.txt`)

## 5. Commands, Slurm jobs, and deviations

### 5.1 Jobs

<!--INCLUDE:jobs-->

The standard output and standard error of each job are in `provenance/slurm/`. `set -x` is on, so the standard error file shows every command as it ran, with its time. **[ran]**

### 5.2 Commands

The commands are those of the specification, in `provenance/scripts/main.sbatch`, one shell function per step, called in the order of the specification under `set -euo pipefail`. `provenance/scripts/common.sh` holds the paths. **[ran]**

### 5.3 Deviations from the specification

1. **One job for the checks and steps A to G.** The specification leaves the split open. The job had 4 cores and 64 GB. No command of the specification takes a number of threads, and none was added. **[ran]**
2. **Two conda environments in place of one,** so that samtools 1.16.1 is solved apart from Python, as in runs 003 to 005. **[ran]**
3. **`/usr/bin/time -v` also stands around the five Python scripts of steps D to G.** The specification asks for it around `retrodetector` and `samtools`. In step A the two halves of the pipe are timed apart. **[ran]**
4. **Lines added to the job script that measure and change nothing:** `mkdir -p logs`, a line that says which step starts, the seconds of each step, and the counts that the specification asks to be reported (the rows and empty fields of step A, the records and flags of step B, the read groups). The counting commands are in the script as they ran. **[ran]**
5. **The check of step C is a few lines of Python that I wrote.** The specification states it in words: 1,501 and 3,196, or stop. The lines read the two numbers from each summary and end the script when one differs. **[ran]**
6. **The index of `GENOME_BAM` was checked too,** since the list of run report 001 holds it and run 003 checked it. No command of this run uses the index. **[ran]**
7. **A small job, `rd006_sha`,** computed the sizes, line counts, and checksums of the files that stay on the cluster, after the main job. **[ran]**
8. **Tables that the specification does not ask for** are marked "not asked for" where they stand: the fields in which the summary of step A differs from run 003's (section 7), the junctions that meet the minimum at the three probe distances set against each other (section 9), the lines for the group `none` and for all junctions and the 82 junctions that the specification names (section 10), the cross tables of probes 25 and 100 and where the opposed readings lie (section 11). **[ran]**
9. **The step A summary and the logs have other names in this folder than in the run directory.** The run directories `evidence/ont_run001/` and `genome/ont_run001.probeN/` are flattened to `evidence/` and `genome/`. The `.gitignore` of the repository leaves out every folder named `logs`, so `logs/` of the run directory is `provenance/run-logs/` here, and its `*.time` files are in `provenance/time/`. **[ran]**
10. **What I read outside the directories that rule 4 names.** Rule 4 says to read only from the checkouts and work directories of runs 001 and 003. I also read my own job scripts and report scripts of run 005 (`run005/hpc/scripts/`) as models for the scripts of this run, and copied `build_report.py` from there. No data file of another run was read. **[ran]**
11. **Rule 5.** No setting was chosen from a table of this run. The three probe distances, the slack of 10, and the minimum of 10 are those of the specification and of the defaults. **[ran]**

## 6. Time and memory

From `/usr/bin/time -v`, one file per command. **[ran]**

<!--INCLUDE:times-->

- The main job as Slurm saw it: 13 minutes 58 seconds, 4 cores, `MaxRSS` 31,051,060 kB (29.6 GiB). The largest resident set that `/usr/bin/time -v` saw for one command is 3.12 GiB. **[ran]** Slurm counts the file cache of the job, here of a 24 GB BAM read twice, and `/usr/bin/time` does not. **[inferred]**
- The 98 seconds of the step `checks` are the checksums, most of them of the 24 GB `GENOME_BAM`. **[ran]**
- Step B read `GENOME_BAM` once, without an index and with one thread, in 1 minute 51 seconds. The notes for this run said that the cost of this step was not measured. **[ran]**
- `retrodetector genome-evidence` holds the genome records of the supporting reads in memory: 3.0 to 3.1 GiB for 69,643 records that it used, from a SAM file of 3.15 GB. **[ran]** for the numbers, **[inferred]** for the cause

## 7. Step A: the evidence table again

<!--INCLUDE:A-->

- The new table is the old one in its first 23 columns, byte for byte (`cmp`), and has four more: `left_exon_length`, `right_exon_length`, `read_base_before`, and `read_base_after`. **[ran]**
- It has 673,272 rows. No row has an empty `read_base_before` or `read_base_after`. **[ran]**
- `junction-evidence` printed: `Read 16783462 alignment records. 532079 records from 60986 molecules cross a junction. Junctions with at least 10 supporting molecules: 1501, in 462 genes.` That is the line of run 003 (its report, section 6). **[ran]**
- The evidence table has one read group, the empty one, on all 673,272 rows. So a read name stands for one molecule here, and step E, which names a read by its name alone, counts no two molecules as one. **[ran]**

## 8. Step B: the genome records of the supporting reads

<!--INCLUDE:B-->

- 60,986 names, and 83,467 records in `genome/supporting.sam`: 60,985 primary records, 13,824 secondary (flag 256), and 8,658 supplementary (flag 2048). 60,985 names have a record, so one read has none. `GENOME_BAM` holds mapped records only (`samtools view -F 4` in its header), and no record here is unmapped. **[ran]**
- **The supplementary records are hard-clipped.** All 8,658 have `H` in their CIGAR and none has `S`. The minimap2 command of run 001 was `minimap2 -x map-hifi -t 31 -a`, without `-Y`. No primary record has a hard clip. **[ran]**
- All 13,824 secondary records have `*` as their sequence. The stage does not use secondary records. **[ran]** for the count, **[read]** for the second sentence (the specification)
- **`genome_records_of_another_length` is 0** at each of the three probe distances (section 9), so no record lacks its clipped bases altogether. **[ran]**

## 9. Step C: the genome evidence, at three probe distances

<!--INCLUDE:C-->

What the stage printed for probe 50, 25, and 100, in that order (`provenance/slurm/`, the standard error of the main job): **[ran]**

```
Looked up 673272 evidence rows of 60986 molecules in 69643 genome alignment records. 77621 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 767, of 1501 before. 739 of them meet it with the molecules that are shown to lack the intron there.
Warning: 1 of 60986 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
Looked up 673272 evidence rows of 60986 molecules in 69643 genome alignment records. 78345 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 763, of 1501 before. 739 of them meet it with the molecules that are shown to lack the intron there.
Warning: 1 of 60986 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
Looked up 673272 evidence rows of 60986 molecules in 69643 genome alignment records. 75872 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 785, of 1501 before. 704 of them meet it with the molecules that are shown to lack the intron there.
Warning: 1 of 60986 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

- **The two numbers of run 003 hold:** `junctions_meeting_min_support_before` is 1,501 and `junctions_with_support_before` is 3,196, at each probe distance. **[ran]**
- The records: 83,467 read, 69,643 used, 13,824 secondary, 0 of other reads, 0 of another length, the same at the three distances. 60,985 of 60,986 molecules have a genome record. **[ran]**
- Probe 50: 767 junctions meet the minimum, 734 no longer do, and 739 meet it with the resolved molecules alone. 219 genes have such a junction, of 462 before. **[ran]**
- Probe 25: 763, 738, and 739, in 215 genes. Probe 100: 785, 716, and 704, in 226 genes. **[ran]**
- The rows that two records explain are 592 at probe 50 (589 at 25, 856 at 100). The rows with two records that do not fit are 22 (10, 38), the rows with explanations that disagree 23 (9, 51), and no row has too many records. **[ran]**
- From 25 to 100, the pairs that are `unclear` go from 1,315 to 5,134 and those that are `not_aligned` from 1,999 to 3,775, while `elsewhere` goes from 120,430 to 117,308 and `parent_with_intron` from 78,345 to 75,872. `parent_without_intron` is 3,316 at all three. **[ran]**
- The 767 junctions of probe 50 are the 763 of probe 25 and four more, and the 785 of probe 100 are those 767 and eighteen more. **[ran]** (the table "not asked for" above)

## 10. Step D: which junctions keep their call, by the majority of run 003

**This table describes. It is not a measure of agreement.** A junction that run 003 called `intron_present` can keep its call while the two rules agree on every one of its reads, and the specification gives CG32744 junction 1 as the example. A kept call among the 867 is not counted as a disagreement here, and a lost call of a junction that run 003 labeled `conflicting`, `unclear`, or `none` is not either. **[read]** (the specification)

<!--INCLUDE:D-->

- The majorities and groups have the sizes that the specification names: 867, 574, and 45, and 952 and 542. **[ran]**
- **Majority `intron_present`, 867 junctions:** 133 still meet the minimum at probe 50, 115 of them with the resolved molecules alone and 18 only with molecules of which nothing is known. At 25 it is 130, 115, and 15, and at 100 it is 151, 104, and 47. **[ran]**
- **Majority `mapped_elsewhere`, 574:** all 574 still meet it at the three distances, 570 with the resolved molecules alone at 50 and at 25 (4 only with unresolved ones), and 546 at 100 (28). **[ran]**
- **Majority `intron_deleted`, 45:** all 45, 41 with the resolved molecules alone and 4 only with unresolved ones, the same at the three distances. **[ran]**
- **Group `parent_only`, 952:** 221 at probe 50 (199 and 22), 217 at 25 (199 and 18), 239 at 100 (188 and 51). **Group `distant`, 542:** 539 at each distance, 538 with the resolved molecules alone at 50 and 25 and 514 at 100. **[ran]**
- The specification expected most of the 867 to stop meeting the minimum and most of the others to keep meeting it. 734 of the 867 stop at probe 50, and all 634 others keep it. At probe 25 one junction with the majority `conflicting` loses it. **[ran]**
- Not asked for: the 82 junctions that the specification names (majority `intron_present`, every read examined, ten or more reads `mapped_elsewhere` or `intron_deleted` in the table of run 003) all still meet the minimum, at the three distances. Of the 697 with fewer than ten such reads, 42 still meet it at probe 50, and of the 88 where run 003 stopped at 200 reads, 9. **[ran]**

## 11. Step E: the two rules on the same reads

The script made run 003's choice of reads again, classed each chosen read with the functions of run 003, and compared its counts with the table of run 003 for every junction before it compared anything. It did not stop, at any of the three probe distances. **[ran]**

<!--INCLUDE:E-->

- The table of run 003 has 1,274 junctions of which every read was examined and 227 where it stopped at 200, and the script found the same two numbers. 179,649 readings are compared. **[ran]**
- **Probe 50.** Every read examined: 119,331 same, 9,773 opposed, 5,145 other. Stopped at 200: 43,222 same, 1,536 opposed, 642 other. For a junction of the second group the reads compared are a part of its reads, and the call of the new stage rests on all of them. **[ran]** for the numbers, **[read]** for the last sentence (the specification)
- **Probe 25:** 119,779, 9,907, and 4,563, and 43,257, 1,543, and 600. **Probe 100:** 116,166, 8,991, and 9,092, and 43,106, 1,534, and 760. **[ran]**
- **Of the 85,513 reads that run 003 called `intron_present`,** the new stage at probe 50 puts 72,381 in `parent_with_intron`, 11,237 in `elsewhere`, 72 in `parent_without_intron`, 689 in `unclear`, and 1,134 in `not_aligned`. At 25: 72,764, 11,378, 72, 359, and 940. At 100: 71,002, 10,453, 72, 2,225, and 1,761. **[ran]**
- **Of the reads that the new stage puts in `parent_with_intron`** (72,743 at probe 50), run 003 called 72,381 `intron_present` and 362 `conflicting`, and none anything else. At 25 it is 73,214, 72,764, and 450, and at 100 it is 71,358, 71,002, and 356. **[ran]**
- **Every opposed reading goes one way.** `opposed_new_stage_says_parent_with_intron` is 0 at the three distances: no read that run 003 called `mapped_elsewhere` or `intron_deleted` is in `parent_with_intron`. The 11,309 opposed readings of probe 50 are 11,237 of `intron_present` beside `elsewhere` and 72 of `intron_present` beside `parent_without_intron`. **[ran]**
- The specification expected few opposed readings. At probe 50 they are 6.30% of all readings, 7.28% where every read was examined, and 13.2% of the reads that run 003 called `intron_present`. I do not say here why the two rules differ on these reads. **[ran]**
- Other readings of the same kind, where one rule concludes and the other does not, are in the cross table and not counted as opposed: for example 1,101 reads that run 003 called `intron_deleted` are `elsewhere` in the new stage, and 12 that it called `mapped_elsewhere` are `parent_without_intron`. Those pairs differ about the place and not about the intron, by the definition in the script. **[ran]** for the numbers, **[read]** for the definition

### 11.1 Not asked for: where the opposed readings of probe 50 lie

These tables describe the 11,309 opposed readings by columns of `reads/probe50.opposed.tsv` and `reads/probe50.junctions.tsv`. They do not say which rule is right. **[ran]**

<!--INCLUDE:E_extra-->

- In every opposed reading, the two read bases that the stage looked up lie on the contig of the intron, and within 100,000 bases of it. None lies inside the intron. For 9,123 of the 11,309 the nearer read base is within 10,000 bases. **[ran]**
- For all 11,237 readings in `elsewhere`, one genome record holds both read bases. The 72 in `parent_without_intron` have two records. **[ran]**
- The opposed readings are in 221 of the 1,501 junctions, of 94 genes, and 160 junctions have ten or more. `CG33196` alone holds 2,017 of them, in 36 junctions. **[ran]**
- Of the 133 junctions with the majority `intron_present` that still meet the minimum at probe 50, 108 have ten or more opposed readings among the reads that run 003 examined, 9 have one to nine, and 16 have none. None of the 734 that no longer meet it has an opposed reading. **[ran]**

## 12. Step F: the opposed readings for review, by hand

`reads/probe50.for_review.tsv` holds **ten** readings and not twenty. The first set, where run 003 says `intron_present`, has its ten. The second set, where the new stage says `parent_with_intron`, is empty, because no opposed reading is of that kind (section 11). The ten were taken by the script in its fixed order. I chose none and changed no result. **[ran]**

<!--INCLUDE:F-->

What I see in the records, reading by reading. In each, "the two read bases" are `probe_before` and `probe_after`, 50 read bases out from the junction on either side, and the positions are those of `genome_before` and `genome_after`. The output shows the operations near the two ends of the intron and near the two read bases, so what a record does elsewhere is not said here. **[ran]** for all ten: each statement is read off the output above

1. **CG40813, `NM_001110601.3` junction 1, read `SRR10238607.123667`.** Intron `NC_004354.4:22143418-22143490`. Record 16029, the primary one, holds both read bases in one operation of 526 aligned bases, at 22192655 and 22192756, with no intron base between them. That is 49,165 bases after the intron, and the record starts at 22174207, so it does not reach the intron. Record 14952, a secondary one, covers the whole intron inside an operation of 841 aligned bases (22142991 to 22143831), with read bases 16683 to 17523, which are other bases of the read than those of the junction (4064 to 4165). The same secondary record holds the two read bases at a third place, near 22158300. **[ran]**
2. **CG41562, `NM_001110620.3` junction 1, read `SRR10238607.28028`.** Intron `NC_004354.4:22251942-22252014`. Record 15181, the primary one, holds both read bases in one operation of 1,899 aligned bases, at 22158269 and 22158370. It ends at 22168784, 83,158 bases before the intron. Four secondary records hold the same read bases at four other places. One of them, 17368, also covers the whole intron inside an operation of 566 aligned bases (22251756 to 22252321), with read bases 17799 to 18364. **[ran]**
3. **CG12047, `NM_001272615.2` junction 6, read `SRR10238607.1017088`.** Intron `NC_004354.4:14252876-14252935`, 60 bases. The read has one record, 8752. It holds the two read bases at 14253063 and 14253163, both after the intron: the nearer is 128 bases past its last base. The same record covers the whole intron inside an operation of 358 aligned bases (14252734 to 14253091), so the bases of the intron are aligned, to read bases before those of the junction. No base of the intron lies between the two read bases. **[ran]**
4. **CG12047, `NM_001272616.1` junction 6, read `SRR10238607.15031`.** Intron `NC_004354.4:14252876-14253061`, 186 bases. One record, 8682. It holds the two read bases at 14252699 and 14252798, both before the intron: the nearer is 78 bases before its first base. The same record has aligned bases over the first 34 bases of the intron (an operation of 66 to 14252909) and over its last 79 (an operation of 125 from 14252983). What it does in the 73 bases between is not in the output. No base of the intron lies between the two read bases. **[ran]**
5. **CG32744, `NM_001298008.1` junction 1, read `SRR10238607.1008832`.** Intron `NC_004354.4:6278754-6279135`. One record, 4305. It holds both read bases in one operation of 1,444 aligned bases, at 6283508 and 6283407, 4,272 bases after the intron. The same record has aligned bases over both ends of the intron (operations of 781 and 233 aligned bases, with read bases 7299 to 8454). So one record of this read has the intron of the gene aligned, and has the read bases of the junction 4,272 bases away with no intron base between them. **[ran]**
6. **CG3458, `NM_001298009.1` junction 3, read `SRR10238607.101819`.** Intron `NC_004354.4:6285368-6285431`. One record, 4360. It holds both read bases in one operation of 379 aligned bases, at 6280613 and 6280512, 4,755 bases before the intron. The same record covers the intron with aligned bases (operations of 156 and 182, 6285261 to 6285598, with read bases 15414 to 15752). **[ran]**
7. **CG15645, `NM_001298349.1` junction 1, read `SRR10238607.1009427`.** Intron `NC_004354.4:15577766-15577810`. One record, 9750. It holds both read bases in one operation of 1,528 aligned bases, at 15555971 and 15555870, 21,795 bases before the intron. The same record covers the whole intron inside an operation of 1,111 aligned bases (15576901 to 15578011), with read bases 22802 to 23912. **[ran]**
8. **CG33497, `NM_001298551.2` junction 4, read `SRR10238607.1803`.** Intron `NC_004354.4:20182692-20182758`. Record 13714, the primary one, holds both read bases in one operation of 435 aligned bases, at 20213602 and 20213501, 30,743 bases after the intron. It starts at 20193095 and does not reach the intron. Record 13684, a secondary one, covers the whole intron inside an operation of 959 aligned bases (20182399 to 20183357), with read bases 17373 to 18331, and holds the read bases of the junction near 20198100. Three more secondary records hold them at three other places and start after the intron. **[ran]**
9. **CG33497, `NM_001298552.2` junction 4, read `SRR10238607.25993`.** The same intron. Record 13730, the primary one, holds the two read bases at 20213606 and 20213504, in two operations of 916 and 1,750 aligned bases with one reference base between them that the read lacks. That is 30,746 bases after the intron, and the record starts at 20199450. Record 13683, a secondary one, covers the whole intron inside an operation of 1,423 aligned bases (20182399 to 20183821), with read bases 20538 to 21960. Three more secondary records hold the read bases of the junction at other places. **[ran]**
10. **CG32823, `NM_001298553.2` junction 4, read `SRR10238607.28692`.** Intron `NC_004354.4:20190416-20190482`. One record, 13666. It holds both read bases in one operation of 380 aligned bases, at 20174982 and 20174881, 15,434 bases before the intron. The same record covers the whole intron inside an operation of 1,042 aligned bases (20189911 to 20190952), with read bases 24105 to 25146. **[ran]**

The ten together. **[ran]** for each count

- In all ten, one record that is not secondary holds both read bases, and they run straight on in the genome (`extra` is -2 to 1), away from the intron. **[ran]**
- In six (3, 4, 5, 6, 7, and 10) that same record also has the bases of the intron aligned, to other bases of the read. In two of those (3 and 4, both CG12047) the read bases lie 128 and 78 bases from the intron, and in the other four 4,272 to 21,795 bases. **[ran]**
- In four (1, 2, 8, and 9) the record with the read bases does not reach the intron, and a secondary record of the read covers the intron with aligned bases, again with other bases of the read. **[ran]**
- In none of the ten do the read bases of the junction lie at the intron. **[ran]**

These ten are the first ten of 11,309 by transcript, junction, and read name, and all lie on the X chromosome (`NC_004354.4`). They are not a sample of the opposed readings. **[ran]** for the first sentence, **[inferred]** for the second

## 13. Step G: the reach rules, made again

`the reach table equals the committed one`: from its header line on, `reach/run003_reach_rules.tsv` is `docs/dev/benchmarks/parent_reads/run003_reach_rules.tsv`. There is no `reach/difference.txt`. **[ran]**

<!--INCLUDE:G-->

The second line names the evidence table of this run, whose checksum is another than that of run 003 since it has more columns. **[ran]** for the checksum, **[read]** for the reason (the specification)

## 14. Anything surprising

1. **The opposed readings are not few, and all go one way.** 11,309 of 179,649 readings at probe 50, every one a read that run 003 called `intron_present` and that the new stage does not put at the intron. No reading is opposed the other way. In all of them the read bases of the junction lie on the contig of the intron and within 100,000 bases of it, and for 11,237 one record holds both (section 11.1). In the ten that I looked at, a record of the read does have the intron aligned, with other bases of the read (section 12). **[ran]**
2. **The junctions with the majority `intron_present` that keep their call are mostly the ones with those readings.** 108 of the 133 have ten or more opposed readings among the reads that run 003 examined, and none of the 734 that lose their call has one. **[ran]**
3. **Step F has ten readings,** since one of its two sets is empty. **[ran]**
4. **The stage is cheap on this sample:** under a minute and 3.1 GiB for 673,272 evidence rows, after 1 minute 51 seconds to pull the records out of the 24 GB BAM. **[ran]**
5. **The probe distance moves few calls and many `unclear` molecules.** 763 junctions meet the minimum at all three distances, 4 more at 50, and 18 more again at 100. At 100, 81 junctions meet it only with molecules of which nothing is known, against 28 at 50 and 24 at 25. **[ran]**
6. **`elsewhere` can be close.** In readings 3 and 4 of step F the read bases lie 128 and 78 bases from the intron, in a record that has the intron's bases aligned. 241 of the opposed readings have the nearer read base within 200 bases of the intron, and 1,334 within 1,000. **[ran]**
7. **One read of 60,986 has no record in `GENOME_BAM`.** Its rows are `not_aligned` and count as support. Run 003 had two readings of the class `no_genome_alignment`, and the cross table shows both in `not_aligned`. **[ran]**
8. **The summary of step A differs from that of run 003 in two fields only,** the schema version and the path of the junction table. **[ran]**

**[proposed]** Before the stage is scored anywhere, someone other than me should look at a sample of the opposed readings that is drawn across genes, since the ten of step F are the first by name and all from one chromosome. `reads/probe50.opposed.tsv` is in this folder, and `genome/supporting.sam` stays on scratch for it.

## 15. Files

In this folder: **[ran]**

| Path | What |
|---|---|
| `006-report.md` | this report |
| `evidence/ont_run001.junction_evidence.summary.json` | the summary of step A |
| `genome/ont_run001.probe{50,25,100}.genome_evidence.summary.json` | the three summaries of step C |
| `genome/ont_run001.probe{50,25,100}.genome_support.tsv` | the three support tables of step C, each under 0.3 MB |
| `compare/probe{50,25,100}.by_class.tsv`, `.junctions.tsv` | step D |
| `reads/probe{50,25,100}.cross.tsv`, `.junctions.tsv`, `.summary.json`, `.for_review.tsv`, `.opposed.tsv` | step E. Each `.opposed.tsv` is about 2 MB |
| `reads/probe50.for_review.records.txt` | step F |
| `reach/run003_reach_rules.tsv` | step G |
| `provenance/scripts/` | the job scripts, and the scripts that made the tables and this report |
| `provenance/slurm/` | standard output and standard error of each job |
| `provenance/run-logs/`, `provenance/time/` | `logs/` of the run directory |
| `provenance/environment/` | versions and package lists |
| `provenance/report/` | the template of this report and the generated tables |
| `provenance/jobids.txt`, `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv` | the jobs |
| `left-on-cluster.tsv` | the files that stay on the cluster |
| `files.sha256` | SHA-256 of every file in this folder but itself |

No BAM file, no SAM file, and no evidence table is in this folder. **[ran]**

The files that stay on cluster storage (<!--LEFT_COUNT-->), with path, size, line count, and SHA-256, as in `left-on-cluster.tsv`. They are the evidence table, the support table of step A, `genome/supporting.sam`, `genome/read_names.txt`, and the three `genome_evidence.tsv` files. With `genome/supporting.sam` and the evidence table, a repeat of steps C to F needs neither BAM file. **[ran]** for the list, **[read]** for the last sentence (the notes for this run)

<!--LEFT_TABLE-->

The files of this run date from 10 December 2026. Scratch is purged of files older than 30 days on Fridays, so they are safe until the purge of Friday 15 January 2027. **[inferred]**
