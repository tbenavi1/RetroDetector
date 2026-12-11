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

```
commit: f0255b45516376c279d43e4085a55defdcf254f9
tracked changes: []
python: Python 3.12.16
pip: pip 26.3.1 from /scratch/rranallo-benavidez/retrodetector-work/run006/env/lib/python3.12/site-packages/pip (python 3.12)
retrodetector: retrodetector 0.2.0.dev0
samtools: samtools 1.16.1 Using htslib 1.21 
time: time (GNU Time) 1.9
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 4. Inputs and their checksum checks

Every input was checked before step A, in the main job, with `sha256sum -c` against the list that the specification names. All seven lines are `OK`. **[ran]**

```
results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam: OK
results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam.bai: OK
results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam: OK
```


```
legacy.junctions.tsv: OK
replay/ont_run001/ont_run001.junction_evidence.tsv: OK
```


```
introns/ont_run001.junctions.tsv: OK
reach/ont_run001.junctions.tsv: OK
```


The inputs, with their sizes and the digests that were found to hold: **[ran]**

| Input | Bytes | SHA-256 | Checked against |
|---|---:|---|---|
| `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam` | 23,911,783,979 | `7ef5da00e10f60caf324890e9c3abfeb5d2a07acce88223e7fa81e785622f27b` | provenance/counts/merged_bams.sha256 of run report 001 |
| `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam.bai` | 1,865,440 | `217331322122ba7a0dfafaf2a6ac06ef9cab639a805ccd4d2804f65f5249e984` | provenance/counts/merged_bams.sha256 of run report 001 |
| `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam` | 645,151,447 | `f7393ad535a7488c7ea5c1953cd96d22656c4605135c374cb97d17c2c022bc04` | provenance/counts/merged_bams.sha256 of run report 001 |
| `/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv` | 13,391,317 | `4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a` | not-copied.tsv of run report 003 |
| `/scratch/rranallo-benavidez/retrodetector-work/run003/work/replay/ont_run001/ont_run001.junction_evidence.tsv` | 101,663,049 | `9888825ff72d2c36f3e29f403d6d7c9b4974ba4578238ec4ebef12e20a48c092` | not-copied.tsv of run report 003 |
| `/scratch/rranallo-benavidez/retrodetector-work/run006/RetroDetector/docs/dev/run-reports/003/introns/ont_run001.junctions.tsv` | 180,931 | `49c082a66451ce7cda03f3e31020c55a3078f2666ef4c0b83868820c3cff47a6` | files.sha256 of run report 003 |
| `/scratch/rranallo-benavidez/retrodetector-work/run006/RetroDetector/docs/dev/run-reports/003/reach/ont_run001.junctions.tsv` | 270,364 | `fb1df2e49403e66a83f3f4d6bf61457ee337368ee0bf8ecd74e4fe0e5e35724f` | files.sha256 of run report 003 |


The sizes of the two BAM files, of `J`, and of `OLD` are those that the notes for this run list. **[ran]** (`provenance/run-logs/inputs.ls.txt`)

## 5. Commands, Slurm jobs, and deviations

### 5.1 Jobs

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41688246 | `rd006_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 4 | 16G | 2026-12-10T16:03:24 | 00:03:49 | COMPLETED, 0:0 | 2615600K | `g-h-1-9-19` |
| 41688297 | `rd006_main` | `provenance/scripts/main.sbatch`: the checksum checks and steps A to G | 4 | 64G | 2026-12-10T16:07:26 | 00:13:58 | COMPLETED, 0:0 | 31051060K | `g-c-1-7-26` |
| 41688908 | `rd006_sha` | `provenance/scripts/checksums.sbatch`: the files that stay on the cluster | 4 | 8G | 2026-12-10T16:24:34 | 00:00:11 | COMPLETED, 0:0 | 2648K | `g-c-1-7-26` |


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

| Step | Command | Wall time | User seconds | System seconds | Maximum resident set size, kB | GiB | Exit status | File |
|---|---|---:|---:|---:|---:|---:|---:|---|
| A | `samtools view -h $TX_BAM`, the first half of the pipe | 6:03.66 | 13.97 | 1.69 | 13,208 | 0.01 | 0 | `provenance/time/A.samtools_view.time` |
| A | `retrodetector junction-evidence`, the second half of the pipe | 6:03.78 | 356.78 | 3.25 | 83,684 | 0.08 | 0 | `provenance/time/A.junction_evidence.time` |
| B | `samtools view -N genome/read_names.txt -o genome/supporting.sam $GENOME_BAM` | 1:50.89 | 95.04 | 6.35 | 8,064 | 0.01 | 0 | `provenance/time/B.samtools_view.time` |
| C | `retrodetector genome-evidence --probe 50` | 0:56.10 | 51.27 | 4.11 | 3,198,356 | 3.05 | 0 | `provenance/time/C.genome_evidence.probe50.time` |
| C | `retrodetector genome-evidence --probe 25` | 0:53.56 | 49.23 | 3.51 | 3,164,344 | 3.02 | 0 | `provenance/time/C.genome_evidence.probe25.time` |
| C | `retrodetector genome-evidence --probe 100` | 0:59.22 | 51.63 | 3.74 | 3,267,260 | 3.12 | 0 | `provenance/time/C.genome_evidence.probe100.time` |
| D | `by_class_of_run_003.py`, probe 50 | 0:00.55 | 0.06 | 0.01 | 21,312 | 0.02 | 0 | `provenance/time/D.by_class.probe50.time` |
| D | `by_class_of_run_003.py`, probe 25 | 0:00.21 | 0.06 | 0.01 | 21,312 | 0.02 | 0 | `provenance/time/D.by_class.probe25.time` |
| D | `by_class_of_run_003.py`, probe 100 | 0:00.14 | 0.05 | 0.01 | 21,024 | 0.02 | 0 | `provenance/time/D.by_class.probe100.time` |
| E | `read_by_read.py`, probe 50 | 0:20.97 | 18.97 | 1.69 | 1,366,668 | 1.30 | 0 | `provenance/time/E.read_by_read.probe50.time` |
| E | `read_by_read.py`, probe 25 | 0:23.34 | 19.22 | 1.67 | 1,365,504 | 1.30 | 0 | `provenance/time/E.read_by_read.probe25.time` |
| E | `read_by_read.py`, probe 100 | 0:22.31 | 19.25 | 2.00 | 1,366,384 | 1.30 | 0 | `provenance/time/E.read_by_read.probe100.time` |
| F | `show_records.py` | 0:03.22 | 1.46 | 0.65 | 130,540 | 0.12 | 0 | `provenance/time/F.show_records.time` |
| G | `junction_reach_rules.py` | 0:07.93 | 7.53 | 0.13 | 134,860 | 0.13 | 0 | `provenance/time/G.reach_rules.time` |

Seconds per step, as the job script counted them (`provenance/run-logs/main.seconds.41688297.txt`):

```
step checks: 98 seconds
step A: 366 seconds
step B: 119 seconds
step C: 170 seconds
step D: 1 seconds
step E: 67 seconds
step F: 4 seconds
step G: 8 seconds
```


- The main job as Slurm saw it: 13 minutes 58 seconds, 4 cores, `MaxRSS` 31,051,060 kB (29.6 GiB). The largest resident set that `/usr/bin/time -v` saw for one command is 3.12 GiB. **[ran]** Slurm counts the file cache of the job, here of a 24 GB BAM read twice, and `/usr/bin/time` does not. **[inferred]**
- The 98 seconds of the step `checks` are the checksums, most of them of the 24 GB `GENOME_BAM`. **[ran]**
- Step B read `GENOME_BAM` once, without an index and with one thread, in 1 minute 51 seconds. The notes for this run said that the cost of this step was not measured. **[ran]**
- `retrodetector genome-evidence` holds the genome records of the supporting reads in memory: 3.0 to 3.1 GiB for 69,643 records that it used, from a SAM file of 3.15 GB. **[ran]** for the numbers, **[inferred]** for the cause

## 7. Step A: the evidence table again

What the job printed for the comparison with the table of run 003 (`provenance/run-logs/A.comparison.txt`):

```
the evidence table is that of run 003 in its first 23 columns
```

The counts of the new table (`provenance/run-logs/A.counts.txt`):

```
columns: 27
last four columns: ['left_exon_length', 'right_exon_length', 'read_base_before', 'read_base_after']
rows: 673272
rows with an empty read_base_before: 0
rows with an empty read_base_after: 0
rows with either empty: 0
read groups: 1 {'': 673272}
```

The summary of the stage, whole (`evidence/ont_run001.junction_evidence.summary.json`):

```
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv",
  "junction_overhang": 10,
  "max_insertions": 10,
  "min_support": 10,
  "transcripts_in_junction_table": 27191,
  "header_references": 27194,
  "header_references_in_junction_table": 27191,
  "alignment_records": 16783462,
  "records_unmapped": 0,
  "records_on_references_in_junction_table": 16782360,
  "records_on_references_not_in_junction_table": 1102,
  "supporting_records": 532079,
  "supporting_records_without_read_name": 0,
  "evidence_rows": 673272,
  "supporting_molecules": 60986,
  "junctions_with_support": 3196,
  "junctions_meeting_min_support": 1501,
  "transcripts_meeting_min_support": 1158,
  "genes_meeting_min_support": 462,
  "count_uninformative_junctions": false,
  "junctions_in_junction_table": 149545,
  "uninformative_junctions_in_junction_table": 0,
  "junctions_with_unknown_intron_length": 0,
  "uninformative_junctions_with_support": 0,
  "uninformative_junctions_reaching_min_support": 0,
  "supporting_records_by_origin": {
    "secondary": 531461,
    "supplementary": 618
  }
}
```

Not asked for: the fields in which this summary differs from that of run 003 (`summaries/ont_run001.junction_evidence.summary.json` of run report 003). All other fields are equal.

| Field | Run 003 | This run |
|---|---|---|
| `schema_version` | 2 | 4 |
| `junction_table` | legacy.junctions.tsv | /scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv |


- The new table is the old one in its first 23 columns, byte for byte (`cmp`), and has four more: `left_exon_length`, `right_exon_length`, `read_base_before`, and `read_base_after`. **[ran]**
- It has 673,272 rows. No row has an empty `read_base_before` or `read_base_after`. **[ran]**
- `junction-evidence` printed: `Read 16783462 alignment records. 532079 records from 60986 molecules cross a junction. Junctions with at least 10 supporting molecules: 1501, in 462 genes.` That is the line of run 003 (its report, section 6). **[ran]**
- The evidence table has one read group, the empty one, on all 673,272 rows. So a read name stands for one molecule here, and step E, which names a read by its name alone, counts no two molecules as one. **[ran]**

## 8. Step B: the genome records of the supporting reads

The counts of `genome/supporting.sam` and `genome/read_names.txt` (`provenance/run-logs/B.counts.txt`):

```
names: 60986
records: 83467
names with a record: 60985
secondary (flag 256): 13824
supplementary (flag 2048): 8658
unmapped (flag 4): 0
supplementary with hard clips only: 8658
supplementary with soft clips only: 0
supplementary with both: 0
supplementary with neither: 0
primary records: 60985
primary records with a hard clip: 0
secondary records with a hard clip: 0
secondary records without a sequence: 13824
```

The `@PG` lines of `GENOME_BAM` (`provenance/run-logs/B.pg_lines.txt`). The last one is the `samtools view -H` of this step itself:

```
@PG	ID:minimap2	PN:minimap2	VN:2.24-r1122	CL:minimap2 -x map-hifi -t 31 -a results/Genome/ncbi_dmel/ncbi_dmel.genome.pacbio_hifi.mmi Downloads/SRR10238607.fastq.gz
@PG	ID:samtools	PN:samtools	PP:minimap2	VN:1.16.1	CL:samtools view -F 4 -@ 32 -b -o results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.bam results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.sam
@PG	ID:samtools.1	PN:samtools	PP:samtools	VN:1.16.1	CL:samtools sort -@ 32 -o results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.sorted.bam results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.bam
@PG	ID:samtools.2	PN:samtools	PP:samtools.1	VN:1.16.1	CL:samtools merge -@ 32 -o results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.sorted.bam
@PG	ID:samtools.3	PN:samtools	PP:samtools.2	VN:1.16.1	CL:samtools view -H /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam
```

The read groups of the evidence table, `cut -f2` of it without the header, counted (`provenance/run-logs/B.read_groups.txt`). The one value is the empty string:

```
 673272
```


- 60,986 names, and 83,467 records in `genome/supporting.sam`: 60,985 primary records, 13,824 secondary (flag 256), and 8,658 supplementary (flag 2048). 60,985 names have a record, so one read has none. `GENOME_BAM` holds mapped records only (`samtools view -F 4` in its header), and no record here is unmapped. **[ran]**
- **The supplementary records are hard-clipped.** All 8,658 have `H` in their CIGAR and none has `S`. The minimap2 command of run 001 was `minimap2 -x map-hifi -t 31 -a`, without `-Y`. No primary record has a hard clip. **[ran]**
- All 13,824 secondary records have `*` as their sequence. The stage does not use secondary records. **[ran]** for the count, **[read]** for the second sentence (the specification)
- **`genome_records_of_another_length` is 0** at each of the three probe distances (section 9), so no record lacks its clipped bases altogether. **[ran]**

## 9. Step C: the genome evidence, at three probe distances

From the three summary files `genome/ont_run001.probeN.genome_evidence.summary.json`:

| Field | Probe 50 | Probe 25 | Probe 100 |
|---|---:|---:|---:|
| `genome_records` (read) | 83,467 | 83,467 | 83,467 |
| `genome_records_used` | 69,643 | 69,643 | 69,643 |
| `genome_records_secondary` | 13,824 | 13,824 | 13,824 |
| `genome_records_of_other_reads` | 0 | 0 | 0 |
| **`genome_records_of_another_length`** | 0 | 0 | 0 |
| `genome_records_unmapped` | 0 | 0 | 0 |
| `molecules` | 60,986 | 60,986 | 60,986 |
| `molecules_with_a_genome_record` | 60,985 | 60,985 | 60,985 |
| `evidence_rows` | 673,272 | 673,272 | 673,272 |
| rows, `elsewhere` | 511,789 | 526,859 | 484,820 |
| rows, `parent_without_intron` | 4,335 | 4,335 | 4,335 |
| rows, `unclear` | 43,966 | 29,355 | 70,150 |
| rows, `not_aligned` | 26,589 | 25,186 | 29,726 |
| rows, `parent_with_intron` | 86,593 | 87,537 | 84,241 |
| molecule-junction pairs, `elsewhere` | 120,153 | 120,430 | 117,308 |
| molecule-junction pairs, `parent_without_intron` | 3,316 | 3,316 | 3,316 |
| molecule-junction pairs, `unclear` | 1,835 | 1,315 | 5,134 |
| molecule-junction pairs, `not_aligned` | 2,480 | 1,999 | 3,775 |
| molecule-junction pairs, `parent_with_intron` | 77,621 | 78,345 | 75,872 |
| molecule-junction pairs, all five | 205,405 | 205,405 | 205,405 |
| `rows_explained_by_one_record` | 646,069 | 647,487 | 642,652 |
| `rows_explained_by_two_records` | 592 | 589 | 856 |
| `rows_with_two_records_that_do_not_fit` | 22 | 10 | 38 |
| `rows_with_explanations_that_disagree` | 23 | 9 | 51 |
| `rows_with_too_many_records` | 0 | 0 | 0 |
| `junctions_with_support_before` | 3,196 | 3,196 | 3,196 |
| `junctions_meeting_min_support_before` | 1,501 | 1,501 | 1,501 |
| `junctions_meeting_min_support` | 767 | 763 | 785 |
| `junctions_no_longer_meeting_min_support` | 734 | 738 | 716 |
| `junctions_meeting_min_support_on_resolved_molecules` | 739 | 739 | 704 |
| `genes_meeting_min_support_before` | 462 | 462 | 462 |
| `genes_meeting_min_support` | 219 | 215 | 226 |

The check of the two numbers of run 003, as the job printed it (`provenance/run-logs/C.check.txt`):

```
probe 50: junctions_meeting_min_support_before 1501, junctions_with_support_before 3196, as in run 003
   genome_records_of_another_length: 0
probe 25: junctions_meeting_min_support_before 1501, junctions_with_support_before 3196, as in run 003
   genome_records_of_another_length: 0
probe 100: junctions_meeting_min_support_before 1501, junctions_with_support_before 3196, as in run 003
   genome_records_of_another_length: 0
```

The summary for probe 50, whole:

```
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv",
  "evidence_table": "evidence/ont_run001/ont_run001.junction_evidence.tsv",
  "probe": 50,
  "slack": 10,
  "min_support": 10,
  "count_uninformative_junctions": false,
  "evidence_rows": 673272,
  "evidence_rows_without_read_name": 0,
  "molecules": 60986,
  "genome_records": 83467,
  "genome_records_unmapped": 0,
  "genome_records_unmapped_of_these_reads": 0,
  "genome_records_secondary": 13824,
  "genome_records_of_other_reads": 0,
  "genome_records_of_another_length": 0,
  "genome_records_used": 69643,
  "molecules_with_a_genome_record": 60985,
  "rows_by_category": {
    "elsewhere": 511789,
    "parent_without_intron": 4335,
    "unclear": 43966,
    "not_aligned": 26589,
    "parent_with_intron": 86593
  },
  "rows_explained_by_one_record": 646069,
  "rows_explained_by_two_records": 592,
  "rows_with_two_records_that_do_not_fit": 22,
  "rows_with_explanations_that_disagree": 23,
  "rows_with_too_many_records": 0,
  "molecule_junctions_by_category": {
    "elsewhere": 120153,
    "parent_without_intron": 3316,
    "unclear": 1835,
    "not_aligned": 2480,
    "parent_with_intron": 77621
  },
  "junctions_with_support_before": 3196,
  "junctions_meeting_min_support_before": 1501,
  "junctions_meeting_min_support": 767,
  "junctions_no_longer_meeting_min_support": 734,
  "junctions_meeting_min_support_on_resolved_molecules": 739,
  "genes_meeting_min_support_before": 462,
  "genes_meeting_min_support": 219
}
```

Not asked for: the junctions that meet the minimum at the three probe distances, set against each other, from the three `genome_support.tsv` files.

| Meets the minimum at 50 | at 25 | at 100 | Junctions |
|---|---|---|---:|
| yes | yes | yes | 763 |
| no | no | yes | 18 |
| yes | no | yes | 4 |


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

`compare/probe50.by_class.tsv`, whole:

| `majority_in_run_003` | `group` | `junctions` | `still_called` | `still_called_on_resolved` | `still_called_only_with_unresolved` | `molecules` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conflicting` | `all` | 10 | 10 | 9 | 1 | 527 | 229 | 0 | 225 | 3 | 70 |
| `conflicting` | `distant` | 2 | 2 | 2 | 0 | 66 | 34 | 0 | 32 | 0 | 0 |
| `conflicting` | `parent_only` | 8 | 8 | 7 | 1 | 461 | 195 | 0 | 193 | 3 | 70 |
| `intron_deleted` | `all` | 45 | 45 | 41 | 4 | 5520 | 1498 | 3316 | 375 | 316 | 15 |
| `intron_deleted` | `parent_only` | 45 | 45 | 41 | 4 | 5520 | 1498 | 3316 | 375 | 316 | 15 |
| `intron_present` | `all` | 867 | 133 | 115 | 18 | 88506 | 12094 | 0 | 657 | 935 | 74820 |
| `intron_present` | `distant` | 10 | 7 | 7 | 0 | 1050 | 559 | 0 | 0 | 1 | 490 |
| `intron_present` | `none` | 4 | 4 | 0 | 4 | 230 | 0 | 0 | 12 | 218 | 0 |
| `intron_present` | `parent_only` | 853 | 122 | 108 | 14 | 87226 | 11535 | 0 | 645 | 716 | 74330 |
| `mapped_elsewhere` | `all` | 574 | 574 | 570 | 4 | 106563 | 105317 | 0 | 417 | 828 | 1 |
| `mapped_elsewhere` | `distant` | 528 | 528 | 527 | 1 | 99800 | 99030 | 0 | 352 | 417 | 1 |
| `mapped_elsewhere` | `none` | 3 | 3 | 2 | 1 | 49 | 36 | 0 | 10 | 3 | 0 |
| `mapped_elsewhere` | `parent_only` | 43 | 43 | 41 | 2 | 6714 | 6251 | 0 | 55 | 408 | 0 |
| `none` | `all` | 4 | 4 | 4 | 0 | 612 | 605 | 0 | 3 | 4 | 0 |
| `none` | `distant` | 2 | 2 | 2 | 0 | 282 | 280 | 0 | 0 | 2 | 0 |
| `none` | `parent_only` | 2 | 2 | 2 | 0 | 330 | 325 | 0 | 3 | 2 | 0 |
| `unclear` | `all` | 1 | 1 | 0 | 1 | 79 | 0 | 0 | 79 | 0 | 0 |
| `unclear` | `parent_only` | 1 | 1 | 0 | 1 | 79 | 0 | 0 | 79 | 0 | 0 |

The `all` lines of `compare/probe25.by_class.tsv`:

| `majority_in_run_003` | `group` | `junctions` | `still_called` | `still_called_on_resolved` | `still_called_only_with_unresolved` | `molecules` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conflicting` | `all` | 10 | 9 | 9 | 0 | 527 | 234 | 0 | 132 | 2 | 159 |
| `intron_deleted` | `all` | 45 | 45 | 41 | 4 | 5520 | 1504 | 3316 | 357 | 328 | 15 |
| `intron_present` | `all` | 867 | 130 | 115 | 15 | 88506 | 12269 | 0 | 298 | 737 | 75202 |
| `mapped_elsewhere` | `all` | 574 | 574 | 570 | 4 | 106563 | 105396 | 0 | 383 | 782 | 2 |
| `none` | `all` | 4 | 4 | 4 | 0 | 612 | 610 | 0 | 0 | 2 | 0 |
| `unclear` | `all` | 1 | 1 | 0 | 1 | 79 | 0 | 0 | 79 | 0 | 0 |

The `all` lines of `compare/probe100.by_class.tsv`:

| `majority_in_run_003` | `group` | `junctions` | `still_called` | `still_called_on_resolved` | `still_called_only_with_unresolved` | `molecules` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conflicting` | `all` | 10 | 10 | 9 | 1 | 527 | 149 | 0 | 304 | 4 | 70 |
| `intron_deleted` | `all` | 45 | 45 | 41 | 4 | 5520 | 1497 | 3316 | 377 | 309 | 21 |
| `intron_present` | `all` | 867 | 151 | 104 | 47 | 88506 | 11433 | 0 | 2064 | 1582 | 73427 |
| `mapped_elsewhere` | `all` | 574 | 574 | 546 | 28 | 106563 | 103355 | 0 | 2074 | 1133 | 1 |
| `none` | `all` | 4 | 4 | 4 | 0 | 612 | 475 | 0 | 134 | 3 | 0 |
| `unclear` | `all` | 1 | 1 | 0 | 1 | 79 | 0 | 0 | 79 | 0 | 0 |

The same for the three majorities and the groups that the specification names, counted from `compare/probeN.junctions.tsv`. The lines for the group `none` and for all called junctions are not asked for.

| Junctions of run 003 | Junctions | Probe | `still_called` | `still_called_on_resolved` | `still_called_only_with_unresolved` | No longer called |
|---|---:|---:|---:|---:|---:|---:|
| majority `intron_present` | 867 | 50 | 133 | 115 | 18 | 734 |
| majority `intron_present` | 867 | 25 | 130 | 115 | 15 | 737 |
| majority `intron_present` | 867 | 100 | 151 | 104 | 47 | 716 |
| majority `mapped_elsewhere` | 574 | 50 | 574 | 570 | 4 | 0 |
| majority `mapped_elsewhere` | 574 | 25 | 574 | 570 | 4 | 0 |
| majority `mapped_elsewhere` | 574 | 100 | 574 | 546 | 28 | 0 |
| majority `intron_deleted` | 45 | 50 | 45 | 41 | 4 | 0 |
| majority `intron_deleted` | 45 | 25 | 45 | 41 | 4 | 0 |
| majority `intron_deleted` | 45 | 100 | 45 | 41 | 4 | 0 |
| group `parent_only` | 952 | 50 | 221 | 199 | 22 | 731 |
| group `parent_only` | 952 | 25 | 217 | 199 | 18 | 735 |
| group `parent_only` | 952 | 100 | 239 | 188 | 51 | 713 |
| group `distant` | 542 | 50 | 539 | 538 | 1 | 3 |
| group `distant` | 542 | 25 | 539 | 538 | 1 | 3 |
| group `distant` | 542 | 100 | 539 | 514 | 25 | 3 |
| group `none` | 7 | 50 | 7 | 2 | 5 | 0 |
| group `none` | 7 | 25 | 7 | 2 | 5 | 0 |
| group `none` | 7 | 100 | 7 | 2 | 5 | 0 |
| all called junctions | 1,501 | 50 | 767 | 739 | 28 | 734 |
| all called junctions | 1,501 | 25 | 763 | 739 | 24 | 738 |
| all called junctions | 1,501 | 100 | 785 | 704 | 81 | 716 |

Not asked for: the junctions with the majority `intron_present` that still meet the minimum, set against what the table of run 003 itself holds for them (`introns/ont_run001.junctions.tsv` of run report 003). The specification names the junctions with that majority, all of whose reads were examined, that have ten or more reads `mapped_elsewhere` or `intron_deleted` in that table. Counted here, they are 82.

| Probe | Junctions with the majority `intron_present` | Junctions | `still_called` | `still_called_on_resolved` | No longer called |
|---:|---|---:|---:|---:|---:|
| 50 | all reads examined, ten or more `mapped_elsewhere` or `intron_deleted` in run 003 | 82 | 82 | 81 | 0 |
| 50 | all reads examined, fewer than ten | 697 | 42 | 27 | 655 |
| 50 | stopped at 200 reads | 88 | 9 | 7 | 79 |
| 25 | all reads examined, ten or more `mapped_elsewhere` or `intron_deleted` in run 003 | 82 | 82 | 81 | 0 |
| 25 | all reads examined, fewer than ten | 697 | 39 | 27 | 658 |
| 25 | stopped at 200 reads | 88 | 9 | 7 | 79 |
| 100 | all reads examined, ten or more `mapped_elsewhere` or `intron_deleted` in run 003 | 82 | 82 | 78 | 0 |
| 100 | all reads examined, fewer than ten | 697 | 60 | 19 | 637 |
| 100 | stopped at 200 reads | 88 | 9 | 7 | 79 |


- The majorities and groups have the sizes that the specification names: 867, 574, and 45, and 952 and 542. **[ran]**
- **Majority `intron_present`, 867 junctions:** 133 still meet the minimum at probe 50, 115 of them with the resolved molecules alone and 18 only with molecules of which nothing is known. At 25 it is 130, 115, and 15, and at 100 it is 151, 104, and 47. **[ran]**
- **Majority `mapped_elsewhere`, 574:** all 574 still meet it at the three distances, 570 with the resolved molecules alone at 50 and at 25 (4 only with unresolved ones), and 546 at 100 (28). **[ran]**
- **Majority `intron_deleted`, 45:** all 45, 41 with the resolved molecules alone and 4 only with unresolved ones, the same at the three distances. **[ran]**
- **Group `parent_only`, 952:** 221 at probe 50 (199 and 22), 217 at 25 (199 and 18), 239 at 100 (188 and 51). **Group `distant`, 542:** 539 at each distance, 538 with the resolved molecules alone at 50 and 25 and 514 at 100. **[ran]**
- The specification expected most of the 867 to stop meeting the minimum and most of the others to keep meeting it. 734 of the 867 stop at probe 50, and all 634 others keep it. At probe 25 one junction with the majority `conflicting` loses it. **[ran]**
- Not asked for: the 82 junctions that the specification names (majority `intron_present`, every read examined, ten or more reads `mapped_elsewhere` or `intron_deleted` in the table of run 003) all still meet the minimum, at the three distances. Of the 697 with fewer than ten such reads, 42 still meet it at probe 50, and of the 88 where run 003 stopped at 200 reads, 9. **[ran]**

## 11. Step E: the two rules on the same reads

The script made run 003's choice of reads again, classed each chosen read with the functions of run 003, and compared its counts with the table of run 003 for every junction before it compared anything. It did not stop, at any of the three probe distances. **[ran]**

`reads/probe50.cross.tsv`, whole:

| `junctions` | `class_in_run_003` | `reads` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|
| `all_examined` | `intron_present` | 67443 | 9773 | 0 | 682 | 1064 | 55924 |
| `all_examined` | `intron_deleted` | 2973 | 1009 | 1624 | 340 | 0 | 0 |
| `all_examined` | `conflicting` | 940 | 370 | 0 | 209 | 0 | 361 |
| `all_examined` | `unclear` | 333 | 18 | 136 | 85 | 94 | 0 |
| `all_examined` | `mapped_elsewhere` | 62558 | 61783 | 11 | 376 | 388 | 0 |
| `all_examined` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |
| `capped` | `intron_present` | 18070 | 1464 | 72 | 7 | 70 | 16457 |
| `capped` | `intron_deleted` | 849 | 92 | 757 | 0 | 0 | 0 |
| `capped` | `conflicting` | 175 | 130 | 44 | 0 | 0 | 1 |
| `capped` | `unclear` | 99 | 0 | 26 | 1 | 72 | 0 |
| `capped` | `mapped_elsewhere` | 26207 | 26008 | 1 | 18 | 180 | 0 |
| `capped` | `no_genome_alignment` | 0 | 0 | 0 | 0 | 0 | 0 |
| `both` | `intron_present` | 85513 | 11237 | 72 | 689 | 1134 | 72381 |
| `both` | `intron_deleted` | 3822 | 1101 | 2381 | 340 | 0 | 0 |
| `both` | `conflicting` | 1115 | 500 | 44 | 209 | 0 | 362 |
| `both` | `unclear` | 432 | 18 | 162 | 86 | 166 | 0 |
| `both` | `mapped_elsewhere` | 88765 | 87791 | 12 | 394 | 568 | 0 |
| `both` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |

`reads/probe50.summary.json`, whole:

```
{
  "max_reads": 200,
  "junctions": 1501,
  "junctions_all_examined": 1274,
  "junctions_capped": 227,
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
  "opposed_run_003_says_intron_present": 11309,
  "opposed_new_stage_says_parent_with_intron": 0,
  "for_review": 10
}
```

`reads/probe25.summary.json`, whole:

```
{
  "max_reads": 200,
  "junctions": 1501,
  "junctions_all_examined": 1274,
  "junctions_capped": 227,
  "readings": 179649,
  "readings_by_kind": {
    "all_examined": {
      "same": 119779,
      "opposed": 9907,
      "other": 4563
    },
    "capped": {
      "same": 43257,
      "opposed": 1543,
      "other": 600
    }
  },
  "opposed_run_003_says_intron_present": 11450,
  "opposed_new_stage_says_parent_with_intron": 0,
  "for_review": 10
}
```

`reads/probe100.summary.json`, whole:

```
{
  "max_reads": 200,
  "junctions": 1501,
  "junctions_all_examined": 1274,
  "junctions_capped": 227,
  "readings": 179649,
  "readings_by_kind": {
    "all_examined": {
      "same": 116166,
      "opposed": 8991,
      "other": 9092
    },
    "capped": {
      "same": 43106,
      "opposed": 1534,
      "other": 760
    }
  },
  "opposed_run_003_says_intron_present": 10525,
  "opposed_new_stage_says_parent_with_intron": 0,
  "for_review": 10
}
```

The readings that are the same, opposed, and other, for the two groups of junctions, from the three summaries. The share is that of the opposed readings among the readings of the line.

| Probe | Junctions of run 003 | Junctions | Readings | `same` | `opposed` | `other` | Opposed, share |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | every read examined | 1,274 | 134,249 | 119,331 | 9,773 | 5,145 | 7.28% |
| 50 | stopped at 200 reads | 227 | 45,400 | 43,222 | 1,536 | 642 | 3.38% |
| 50 | both | 1,501 | 179,649 | 162,553 | 11,309 | 5,787 | 6.30% |
| 25 | every read examined | 1,274 | 134,249 | 119,779 | 9,907 | 4,563 | 7.38% |
| 25 | stopped at 200 reads | 227 | 45,400 | 43,257 | 1,543 | 600 | 3.40% |
| 25 | both | 1,501 | 179,649 | 163,036 | 11,450 | 5,163 | 6.37% |
| 100 | every read examined | 1,274 | 134,249 | 116,166 | 8,991 | 9,092 | 6.70% |
| 100 | stopped at 200 reads | 227 | 45,400 | 43,106 | 1,534 | 760 | 3.38% |
| 100 | both | 1,501 | 179,649 | 159,272 | 10,525 | 9,852 | 5.86% |

Of the reads that run 003 called `intron_present`, the category of the new stage, from the three cross tables. The share is that of `parent_with_intron`.

| Probe | Junctions | Reads | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` | `parent_with_intron`, share |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | `all_examined` | 67,443 | 9,773 | 0 | 682 | 1,064 | 55,924 | 82.92% |
| 50 | `capped` | 18,070 | 1,464 | 72 | 7 | 70 | 16,457 | 91.07% |
| 50 | `both` | 85,513 | 11,237 | 72 | 689 | 1,134 | 72,381 | 84.64% |
| 25 | `all_examined` | 67,443 | 9,907 | 0 | 359 | 881 | 56,296 | 83.47% |
| 25 | `capped` | 18,070 | 1,471 | 72 | 0 | 59 | 16,468 | 91.13% |
| 25 | `both` | 85,513 | 11,378 | 72 | 359 | 940 | 72,764 | 85.09% |
| 100 | `all_examined` | 67,443 | 8,991 | 0 | 2,210 | 1,629 | 54,613 | 80.98% |
| 100 | `capped` | 18,070 | 1,462 | 72 | 15 | 132 | 16,389 | 90.70% |
| 100 | `both` | 85,513 | 10,453 | 72 | 2,225 | 1,761 | 71,002 | 83.03% |

Of the reads that the new stage puts in `parent_with_intron`, the class of run 003, from the same tables.

| Probe | Junctions | Reads in `parent_with_intron` | `intron_present` | `intron_deleted` | `conflicting` | `unclear` | `mapped_elsewhere` | `no_genome_alignment` | Called something else |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 50 | `all_examined` | 56,285 | 55,924 | 0 | 361 | 0 | 0 | 0 | 361 |
| 50 | `capped` | 16,458 | 16,457 | 0 | 1 | 0 | 0 | 0 | 1 |
| 50 | `both` | 72,743 | 72,381 | 0 | 362 | 0 | 0 | 0 | 362 |
| 25 | `all_examined` | 56,745 | 56,296 | 0 | 449 | 0 | 0 | 0 | 449 |
| 25 | `capped` | 16,469 | 16,468 | 0 | 1 | 0 | 0 | 0 | 1 |
| 25 | `both` | 73,214 | 72,764 | 0 | 450 | 0 | 0 | 0 | 450 |
| 100 | `all_examined` | 54,968 | 54,613 | 0 | 355 | 0 | 0 | 0 | 355 |
| 100 | `capped` | 16,390 | 16,389 | 0 | 1 | 0 | 0 | 0 | 1 |
| 100 | `both` | 71,358 | 71,002 | 0 | 356 | 0 | 0 | 0 | 356 |

Not asked for: `reads/probe25.cross.tsv`, whole:

| `junctions` | `class_in_run_003` | `reads` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|
| `all_examined` | `intron_present` | 67443 | 9907 | 0 | 359 | 881 | 56296 |
| `all_examined` | `intron_deleted` | 2973 | 1009 | 1624 | 340 | 0 | 0 |
| `all_examined` | `conflicting` | 940 | 370 | 0 | 121 | 0 | 449 |
| `all_examined` | `unclear` | 333 | 18 | 136 | 85 | 94 | 0 |
| `all_examined` | `mapped_elsewhere` | 62558 | 61859 | 11 | 317 | 371 | 0 |
| `all_examined` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |
| `capped` | `intron_present` | 18070 | 1471 | 72 | 0 | 59 | 16468 |
| `capped` | `intron_deleted` | 849 | 92 | 757 | 0 | 0 | 0 |
| `capped` | `conflicting` | 175 | 130 | 44 | 0 | 0 | 1 |
| `capped` | `unclear` | 99 | 0 | 26 | 1 | 72 | 0 |
| `capped` | `mapped_elsewhere` | 26207 | 26032 | 1 | 8 | 166 | 0 |
| `capped` | `no_genome_alignment` | 0 | 0 | 0 | 0 | 0 | 0 |
| `both` | `intron_present` | 85513 | 11378 | 72 | 359 | 940 | 72764 |
| `both` | `intron_deleted` | 3822 | 1101 | 2381 | 340 | 0 | 0 |
| `both` | `conflicting` | 1115 | 500 | 44 | 121 | 0 | 450 |
| `both` | `unclear` | 432 | 18 | 162 | 86 | 166 | 0 |
| `both` | `mapped_elsewhere` | 88765 | 87891 | 12 | 325 | 537 | 0 |
| `both` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |

Not asked for: `reads/probe100.cross.tsv`, whole:

| `junctions` | `class_in_run_003` | `reads` | `elsewhere` | `parent_without_intron` | `unclear` | `not_aligned` | `parent_with_intron` |
|---|---|---:|---:|---:|---:|---:|---:|
| `all_examined` | `intron_present` | 67443 | 8991 | 0 | 2210 | 1629 | 54613 |
| `all_examined` | `intron_deleted` | 2973 | 1001 | 1624 | 348 | 0 | 0 |
| `all_examined` | `conflicting` | 940 | 293 | 0 | 292 | 0 | 355 |
| `all_examined` | `unclear` | 333 | 18 | 136 | 85 | 94 | 0 |
| `all_examined` | `mapped_elsewhere` | 62558 | 59929 | 11 | 2007 | 611 | 0 |
| `all_examined` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |
| `capped` | `intron_present` | 18070 | 1462 | 72 | 15 | 132 | 16389 |
| `capped` | `intron_deleted` | 849 | 92 | 757 | 0 | 0 | 0 |
| `capped` | `conflicting` | 175 | 130 | 44 | 0 | 0 | 1 |
| `capped` | `unclear` | 99 | 0 | 26 | 1 | 72 | 0 |
| `capped` | `mapped_elsewhere` | 26207 | 25960 | 1 | 19 | 227 | 0 |
| `capped` | `no_genome_alignment` | 0 | 0 | 0 | 0 | 0 | 0 |
| `both` | `intron_present` | 85513 | 10453 | 72 | 2225 | 1761 | 71002 |
| `both` | `intron_deleted` | 3822 | 1093 | 2381 | 348 | 0 | 0 |
| `both` | `conflicting` | 1115 | 423 | 44 | 292 | 0 | 356 |
| `both` | `unclear` | 432 | 18 | 162 | 86 | 166 | 0 |
| `both` | `mapped_elsewhere` | 88765 | 85889 | 12 | 2026 | 838 | 0 |
| `both` | `no_genome_alignment` | 2 | 0 | 0 | 0 | 2 | 0 |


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

The opposed readings of probe 50 by the two readings, counted from `reads/probe50.opposed.tsv`:

| Class in run 003 | Category in the new stage | Readings |
|---|---|---:|
| `intron_present` | `elsewhere` | 11,237 |
| `intron_present` | `parent_without_intron` | 72 |

Where the two read bases lie in the genome, for the opposed readings of probe 50: the distance of the nearer of `genome_before` and `genome_after` from the intron of the junction, whose place is taken from the junction table `J`. The last two columns say whether `record_before` and `record_after` name the same genome record.

| Nearer read base | Readings | `elsewhere` | `parent_without_intron` | Same record for both read bases | Two records |
|---|---:|---:|---:|---:|---:|
| 1 to 200 bases from the intron | 241 | 169 | 72 | 169 | 72 |
| 201 to 1,000 bases | 1,093 | 1,093 | 0 | 1,093 | 0 |
| 1,001 to 10,000 bases | 7,789 | 7,789 | 0 | 7,789 | 0 |
| 10,001 to 100,000 bases | 2,186 | 2,186 | 0 | 2,186 | 0 |
| all | 11,309 | 11,237 | 72 | 11,237 | 72 |

The junctions that hold the opposed readings of probe 50, from `reads/probe50.junctions.tsv`: 221 of 1,501 junctions have at least one, and 160 have ten or more.

| Majority in run 003 | Junctions with an opposed reading | With ten or more | Opposed readings |
|---|---:|---:|---:|
| `intron_present` | 117 | 108 | 9,060 |
| `mapped_elsewhere` | 75 | 31 | 1,416 |
| `intron_deleted` | 17 | 17 | 569 |
| `conflicting` | 8 | 0 | 28 |
| `none` | 4 | 4 | 236 |

The opposed readings of probe 50 by gene: 94 genes have at least one. The fifteen genes with the most hold 6,572 of the 11,309.

| Gene | Junctions with an opposed reading | Opposed readings |
|---|---:|---:|
| `CG33196` | 36 | 2,017 |
| `CG30359` | 6 | 732 |
| `CG17176` | 5 | 625 |
| `CG32580` | 9 | 510 |
| `CG6145` | 4 | 380 |
| `CG13794` | 2 | 292 |
| `CG32744` | 2 | 287 |
| `CG31668` | 2 | 278 |
| `CG12819` | 2 | 272 |
| `CG31352` | 4 | 220 |
| `CG6045` | 2 | 204 |
| `CG32602` | 3 | 203 |
| `CG33124` | 3 | 196 |
| `CG13063` | 1 | 188 |
| `CG3292` | 1 | 168 |

The 867 junctions with the majority `intron_present`, probe 50: whether they still meet the minimum (`compare/probe50.junctions.tsv`) against the number of their examined reads with an opposed reading (`reads/probe50.junctions.tsv`). For a junction where run 003 stopped at 200 reads, the opposed readings are counted among those 200 and the call rests on all molecules.

| `still_called` | Reads examined in run 003 | No opposed reading | One to nine | Ten or more | Junctions |
|---|---|---:|---:|---:|---:|
| `yes` | `all_examined` | 14 | 9 | 101 | 124 |
| `yes` | `capped` | 2 | 0 | 7 | 9 |
| `no` | `all_examined` | 655 | 0 | 0 | 655 |
| `no` | `capped` | 79 | 0 | 0 | 79 |


- In every opposed reading, the two read bases that the stage looked up lie on the contig of the intron, and within 100,000 bases of it. None lies inside the intron. For 9,123 of the 11,309 the nearer read base is within 10,000 bases. **[ran]**
- For all 11,237 readings in `elsewhere`, one genome record holds both read bases. The 72 in `parent_without_intron` have two records. **[ran]**
- The opposed readings are in 221 of the 1,501 junctions, of 94 genes, and 160 junctions have ten or more. `CG33196` alone holds 2,017 of them, in 36 junctions. **[ran]**
- Of the 133 junctions with the majority `intron_present` that still meet the minimum at probe 50, 108 have ten or more opposed readings among the reads that run 003 examined, 9 have one to nine, and 16 have none. None of the 734 that no longer meet it has an opposed reading. **[ran]**

## 12. Step F: the opposed readings for review, by hand

`reads/probe50.for_review.tsv` holds **ten** readings and not twenty. The first set, where run 003 says `intron_present`, has its ten. The second set, where the new stage says `parent_with_intron`, is empty, because no opposed reading is of that kind (section 11). The ten were taken by the script in its fixed order. I chose none and changed no result. **[ran]**

`reads/probe50.for_review.tsv`, whole. The columns `gene_id` to `category` first, then the columns of the row of the new stage:

| Reading | `gene_id` | `transcript_id` | `junction_index` | `read_name` | `class_in_run_003` | `category` |
|---:|---|---|---|---|---|---|
| 1 | `CG40813` | `lcl|NC_004354.4_mrna_NM_001110601.3_5915` | `1` | `SRR10238607.123667` | `intron_present` | `elsewhere` |
| 2 | `CG41562` | `lcl|NC_004354.4_mrna_NM_001110620.3_5935` | `1` | `SRR10238607.28028` | `intron_present` | `elsewhere` |
| 3 | `CG12047` | `lcl|NC_004354.4_mrna_NM_001272615.2_3765` | `6` | `SRR10238607.1017088` | `intron_present` | `elsewhere` |
| 4 | `CG12047` | `lcl|NC_004354.4_mrna_NM_001272616.1_3763` | `6` | `SRR10238607.15031` | `intron_present` | `elsewhere` |
| 5 | `CG32744` | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | `1` | `SRR10238607.1008832` | `intron_present` | `elsewhere` |
| 6 | `CG3458` | `lcl|NC_004354.4_mrna_NM_001298009.1_1604` | `3` | `SRR10238607.101819` | `intron_present` | `elsewhere` |
| 7 | `CG15645` | `lcl|NC_004354.4_mrna_NM_001298349.1_4056` | `1` | `SRR10238607.1009427` | `intron_present` | `elsewhere` |
| 8 | `CG33497` | `lcl|NC_004354.4_mrna_NM_001298551.2_5584` | `4` | `SRR10238607.1803` | `intron_present` | `elsewhere` |
| 9 | `CG33497` | `lcl|NC_004354.4_mrna_NM_001298552.2_5583` | `4` | `SRR10238607.25993` | `intron_present` | `elsewhere` |
| 10 | `CG32823` | `lcl|NC_004354.4_mrna_NM_001298553.2_5587` | `4` | `SRR10238607.28692` | `intron_present` | `elsewhere` |

| Reading | `record_number` | `read_base_before` | `read_base_after` | `probe_before` | `probe_after` | `genome_before` | `genome_after` | `extra` | `records` | `record_before` | `record_after` | `intron_aligned` | `intron_skipped` | `explanations` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4918732 | 4115 | 4114 | 4165 | 4064 | NC_004354.4:22192655 | NC_004354.4:22192756 | 0 | 1 | 16029 | 16029 | 0 | 0 | 1 |
| 2 | 4986538 | 10207 | 10208 | 10157 | 10258 | NC_004354.4:22158269 | NC_004354.4:22158370 | 0 | 1 | 15181 | 15181 | 0 | 0 | 1 |
| 3 | 2872059 | 11871 | 11872 | 11821 | 11922 | NC_004354.4:14253063 | NC_004354.4:14253163 | -1 | 1 | 8752 | 8752 | 0 | 0 | 1 |
| 4 | 2870756 | 22184 | 22185 | 22134 | 22235 | NC_004354.4:14252699 | NC_004354.4:14252798 | -2 | 1 | 8682 | 8682 | 0 | 0 | 1 |
| 5 | 1036742 | 3053 | 3054 | 3003 | 3104 | NC_004354.4:6283508 | NC_004354.4:6283407 | 0 | 1 | 4305 | 4305 | 0 | 0 | 1 |
| 6 | 1060243 | 10721 | 10720 | 10771 | 10670 | NC_004354.4:6280613 | NC_004354.4:6280512 | 0 | 1 | 4360 | 4360 | 0 | 0 | 1 |
| 7 | 3114729 | 1795 | 1794 | 1845 | 1744 | NC_004354.4:15555971 | NC_004354.4:15555870 | 0 | 1 | 9750 | 9750 | 0 | 0 | 1 |
| 8 | 4703159 | 2669 | 2670 | 2619 | 2720 | NC_004354.4:20213602 | NC_004354.4:20213501 | 0 | 1 | 13714 | 13714 | 0 | 0 | 1 |
| 9 | 4701612 | 13970 | 13971 | 13920 | 14021 | NC_004354.4:20213606 | NC_004354.4:20213504 | 1 | 1 | 13730 | 13730 | 0 | 0 | 1 |
| 10 | 4708253 | 9313 | 9312 | 9363 | 9262 | NC_004354.4:20174982 | NC_004354.4:20174881 | 0 | 1 | 13666 | 13666 | 0 | 0 | 1 |

`reads/probe50.for_review.records.txt`, whole, as `show_records.py` wrote it:

```
== lcl|NC_004354.4_mrna_NM_001110601.3_5915 junction 1, read SRR10238607.123667: intron NC_004354.4:22143418-22143490, read bases 4165 and 4064
  record 14952: flag 272, secondary, NC_004354.4:22140342-22162431, reverse strand, 146 operations
    841M	reference 22142991-22143831	read 16683-17523
    19D	reference 22158220-22158238	read -
    1899M	reference 22158239-22160137	read 2297-4195
  record 16029: flag 16, NC_004354.4:22174207-22196682, reverse strand, 131 operations
    19D	reference 22192606-22192624	read -
    526M	reference 22192625-22193150	read 3670-4195
== lcl|NC_004354.4_mrna_NM_001110620.3_5935 junction 1, read SRR10238607.28028: intron NC_004354.4:22251942-22252014, read bases 10157 and 10258
  record 15181: flag 0, NC_004354.4:22146647-22168784, forward strand, 53 operations
    19D	reference 22158220-22158238	read -
    1899M	reference 22158239-22160137	read 10127-12025
  record 16087: flag 256, secondary, NC_004354.4:22176371-22198303, forward strand, 72 operations
    19D	reference 22187703-22187721	read -
    526M	reference 22187722-22188247	read 10127-10652
  record 16307: flag 256, secondary, NC_004354.4:22181352-22203312, forward strand, 75 operations
    19D	reference 22192606-22192624	read -
    526M	reference 22192625-22193150	read 10127-10652
  record 16987: flag 256, secondary, NC_004354.4:22225437-22247729, forward strand, 65 operations
    19D	reference 22236898-22236916	read -
    1738M	reference 22236917-22238654	read 10127-11864
  record 17368: flag 256, secondary, NC_004354.4:22233525-22252682, forward strand, 52 operations
    19D	reference 22241905-22241923	read -
    1168M	reference 22241924-22243091	read 10127-11294
    566M	reference 22251756-22252321	read 17799-18364
== lcl|NC_004354.4_mrna_NM_001272615.2_3765 junction 6, read SRR10238607.1017088: intron NC_004354.4:14252876-14252935, read bases 11821 and 11922
  record 8752: flag 0, NC_004354.4:14241208-14269351, forward strand, 235 operations
    358M	reference 14252734-14253091	read 11492-11849
    1I	reference -	read 11850-11850
    20M	reference 14253092-14253111	read 11851-11870
    125M	reference 14253132-14253256	read 11891-12015
== lcl|NC_004354.4_mrna_NM_001272616.1_3763 junction 6, read SRR10238607.15031: intron NC_004354.4:14252876-14253061, read bases 22134 and 22235
  record 8682: flag 0, NC_004354.4:14230438-14258238, forward strand, 404 operations
    126M	reference 14252631-14252756	read 22066-22191
    27M	reference 14252757-14252783	read 22193-22219
    1I	reference -	read 22220-22220
    59M	reference 14252784-14252842	read 22221-22279
    66M	reference 14252844-14252909	read 22280-22345
    125M	reference 14252983-14253107	read 22418-22542
== lcl|NC_004354.4_mrna_NM_001298008.1_1600 junction 1, read SRR10238607.1008832: intron NC_004354.4:6278754-6279135, read bases 3003 and 3104
  record 4305: flag 16, NC_004354.4:6263073-6286510, reverse strand, 57 operations
    781M	reference 6278051-6278831	read 7674-8454
    233M	reference 6278974-6279206	read 7299-7531
    1444M	reference 6282983-6284426	read 2085-3528
== lcl|NC_004354.4_mrna_NM_001298009.1_1604 junction 3, read SRR10238607.101819: intron NC_004354.4:6285368-6285431, read bases 10771 and 10670
  record 4360: flag 0, NC_004354.4:6269840-6291172, forward strand, 193 operations
    379M	reference 6280299-6280677	read 10457-10835
    156M	reference 6285261-6285416	read 15414-15569
    182M	reference 6285417-6285598	read 15571-15752
== lcl|NC_004354.4_mrna_NM_001298349.1_4056 junction 1, read SRR10238607.1009427: intron NC_004354.4:15577766-15577810, read bases 1845 and 1744
  record 9750: flag 0, NC_004354.4:15554128-15582911, forward strand, 153 operations
    1528M	reference 15555477-15557004	read 1351-2878
    1111M	reference 15576901-15578011	read 22802-23912
== lcl|NC_004354.4_mrna_NM_001298551.2_5584 junction 4, read SRR10238607.1803: intron NC_004354.4:20182692-20182758, read bases 2619 and 2720
  record 13684: flag 272, secondary, NC_004354.4:20177544-20200848, reverse strand, 357 operations
    959M	reference 20182399-20183357	read 17373-18331
    99M	reference 20198026-20198124	read 2678-2776
    71M	reference 20198147-20198217	read 2607-2677
    12D	reference 20198218-20198229	read -
    265M	reference 20198230-20198494	read 2342-2606
  record 13698: flag 272, secondary, NC_004354.4:20185366-20208572, reverse strand, 347 operations
    99M	reference 20205750-20205848	read 2678-2776
    71M	reference 20205871-20205941	read 2607-2677
    12D	reference 20205942-20205953	read -
    265M	reference 20205954-20206218	read 2342-2606
  record 13714: flag 16, NC_004354.4:20193095-20216228, reverse strand, 341 operations
    435M	reference 20213445-20213879	read 2342-2776
  record 13731: flag 272, secondary, NC_004354.4:20200811-20223910, reverse strand, 353 operations
    433M	reference 20221129-20221561	read 2342-2774
  record 13751: flag 272, secondary, NC_004354.4:20208535-20231016, reverse strand, 344 operations
    97M	reference 20228969-20229065	read 2678-2774
    71M	reference 20229088-20229158	read 2607-2677
    12D	reference 20229159-20229170	read -
    265M	reference 20229171-20229435	read 2342-2606
== lcl|NC_004354.4_mrna_NM_001298552.2_5583 junction 4, read SRR10238607.25993: intron NC_004354.4:20182692-20182758, read bases 13920 and 14021
  record 13683: flag 272, secondary, NC_004354.4:20176183-20204303, reverse strand, 157 operations
    1423M	reference 20182399-20183821	read 20538-21960
    902M	reference 20189507-20190408	read 13982-14883
    56M	reference 20190446-20190501	read 13912-13967
    12D	reference 20190502-20190513	read -
    1030M	reference 20190514-20191543	read 12882-13911
  record 13697: flag 272, secondary, NC_004354.4:20184005-20211998, reverse strand, 143 operations
    902M	reference 20197223-20198124	read 13982-14883
    56M	reference 20198162-20198217	read 13912-13967
    12D	reference 20198218-20198229	read -
    1030M	reference 20198230-20199259	read 12882-13911
  record 13713: flag 272, secondary, NC_004354.4:20191734-20219650, reverse strand, 125 operations
    902M	reference 20204947-20205848	read 13982-14883
    56M	reference 20205886-20205941	read 13912-13967
    12D	reference 20205942-20205953	read -
    1030M	reference 20205954-20206983	read 12882-13911
  record 13730: flag 16, NC_004354.4:20199450-20227385, reverse strand, 105 operations
    916M	reference 20212642-20213557	read 13968-14883
    1750M	reference 20213559-20215308	read 12218-13967
  record 13750: flag 272, secondary, NC_004354.4:20207174-20231016, reverse strand, 104 operations
    300M	reference 20220940-20221239	read 13968-14267
    1750M	reference 20221241-20222990	read 12218-13967
== lcl|NC_004354.4_mrna_NM_001298553.2_5587 junction 4, read SRR10238607.28692: intron NC_004354.4:20190416-20190482, read bases 9363 and 9262
  record 13666: flag 0, NC_004354.4:20165601-20193095, forward strand, 337 operations
    15M	reference 20174842-20174856	read 9224-9238
    1D	reference 20174857-20174857	read -
    380M	reference 20174858-20175237	read 9239-9618
    1042M	reference 20189911-20190952	read 24105-25146
```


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

`reach/run003_reach_rules.tsv`, whole:

```
# made by docs/dev/benchmarks/junction_reach_rules.py
# ont_run001.junction_evidence.tsv	sha256 3f36a76f3e7f015497bc0a12198e1e9566d7aaeed0dec8a480c63b707acd5eaa
# ont_run001.junctions.tsv	sha256 49c082a66451ce7cda03f3e31020c55a3078f2666ef4c0b83868820c3cff47a6
rule	intron_present_junctions_called	intron_present_molecules	mapped_elsewhere_junctions_called	mapped_elsewhere_molecules	intron_deleted_junctions_called	intron_deleted_molecules	conflicting_junctions_called	conflicting_molecules	unclear_junctions_called	unclear_molecules	no_genome_alignment_junctions_called	no_genome_alignment_molecules	none_junctions_called	none_molecules
reach_10	867	88506	574	106563	45	5520	10	527	1	79	0	0	4	612
reach_16	273	29218	558	103741	45	5519	10	526	1	79	0	0	4	612
reach_20	188	20070	555	103267	45	5515	10	526	1	79	0	0	4	612
reach_25	164	18168	540	100318	45	5515	10	526	1	79	0	0	4	612
reach_30	148	16167	524	97390	45	5510	10	526	1	79	0	0	4	612
reach_40	145	15676	515	95832	45	5510	10	526	1	79	0	0	4	611
reach_50	137	14926	508	93622	45	5508	10	525	1	79	0	0	4	611
reach_16_unless_the_read_ends	273	29269	558	103754	45	5520	10	527	1	79	0	0	4	612
reach_20_unless_the_read_ends	188	20135	555	103304	45	5516	10	527	1	79	0	0	4	612
reach_25_unless_the_read_ends	164	18236	540	100370	45	5516	10	527	1	79	0	0	4	612
reach_30_unless_the_read_ends	148	16240	524	97450	45	5516	10	527	1	79	0	0	4	612
reach_40_unless_the_read_ends	145	15749	515	95907	45	5516	10	527	1	79	0	0	4	612
reach_50_unless_the_read_ends	137	14999	508	93721	45	5516	10	526	1	79	0	0	4	612
```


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

The files that stay on cluster storage (7 files, 3,685,472,632 bytes), with path, size, line count, and SHA-256, as in `left-on-cluster.tsv`. They are the evidence table, the support table of step A, `genome/supporting.sam`, `genome/read_names.txt`, and the three `genome_evidence.tsv` files. With `genome/supporting.sam` and the evidence table, a repeat of steps C to F needs neither BAM file. **[ran]** for the list, **[read]** for the last sentence (the notes for this run)

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 110,496,888 | 673,273 | `3f36a76f3e7f015497bc0a12198e1e9566d7aaeed0dec8a480c63b707acd5eaa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_support.tsv` | 226,764 | 3,197 | `8afe5694b367c24fd3a98543a71bc51a9ec6ab2c0e86b87f615eb183b75075a5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam` | 3,147,288,483 | 83,467 | `d60c3f20da9d762a556f764c2354ec6e4f8c75a4b045e73a2f4a41e2b642fe92` |
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/read_names.txt` | 1,155,682 | 60,986 | `2369b95ad6fe46d5590f626823870b620cf45cd355e6b736a59309762d9bbef0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.tsv` | 142,109,840 | 673,273 | `1411a6b6f5599948fa864ed52dc792cad58ce14cc1149275836a0f43e3a4abb0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/ont_run001.probe25/ont_run001.probe25.genome_evidence.tsv` | 142,179,156 | 673,273 | `3fa5a06992674cb7d375d8601af67a908ed5baf299c600e615e6eeee3b3c2308` |
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/ont_run001.probe100/ont_run001.probe100.genome_evidence.tsv` | 142,015,819 | 673,273 | `3c5951746471c362f30a7dbc352ab9c79de53a510f20c1ad0ffa951f63657ebd` |


The files of this run date from 10 December 2026. Scratch is purged of files older than 30 days on Fridays, so they are safe until the purge of Friday 15 January 2027. **[inferred]**
