# Run specification 014: the review agent's draw of run 012, molecule by molecule

For: the HPC implementation agent
Written by: Claude, 11 December 2026
Plan reference: `docs/dev/PLAN.md`, section 3 (the junction check counts reference span), and `docs/dev/truth-sets/tan-2016/scoring-rule.md`, "Open before the freeze"

**Run this only from a commit of `dev` that contains this specification, `docs/dev/run-specs/014/inspect_draw.py`, and `docs/dev/run-specs/014/draw.tsv` as merged after review.**

## Purpose

Run 012 counted what the support of an intron would be if a record had to hold the junction: five aligned bases on each side and a read base at each of the two bases that meet there. On the long reads of run 001, 43 of 351 called introns lose their call under that condition, and 13 keep it with under half of their molecules. The tables of run 012 say how many molecules, and not what their records do or where the reads lie.

The review agent drew fifteen of those introns (`draw.tsv`): three from each of four strata, by the SHA-256 of `95afe62|LINE` over the lines of `docs/dev/run-reports/012/long/aligned.introns.tsv`, the one intron that only the two parts of the condition together take, and two more that it chose, because they lose their call in the same way on the pairs of ISO1.

| `selection` | `stratum` | What the stratum is | Introns |
|---|---|---|---|
| `draw` | `cross` | under ten molecules are left by `not_crossed` | 3 of 22 |
| `draw` | `boundary` | not crossed, and under ten left by `boundary_aligned` | 3 of 12 |
| `draw` | `flank` | both of those hold, and under ten left by `aligned_5` | 3 of 8 |
| `draw` | `underhalf` | the call is kept with under half of the molecules | 3 of 13 |
| `singleton` | `joint` | only the two parts together take the call | 1 of 1 |
| `targeted` | `boundary` | chosen: lost in the same way on the pairs of ISO1 | 2 |

**The twelve of the draw, the one joint failure, and the two targeted introns are three things, and stay apart in every statement of the report.** The targeted two were chosen for what was already seen of them, and say nothing about how often anything happens.

This run asks three questions of the fifteen, from tables and alignments that are already on scratch:

1. **What do the records do at the junction?** Which of the two bases lacks a read base, what crosses, how long the gap is, and what is inserted.
2. **Do the molecules belong to another annotated intron of the same gene?** For every annotated intron of the gene that overlaps the drawn one or lies within 50 bases of it: the molecules there, and how many of the molecules that are not direct at the drawn intron are direct there.
3. **Where do the reads lie in the genome,** and do they run on beside the place?

Part S asks the same of the three introns of the draw that are also lost on the pairs of ISO1.

**This run measures no accuracy and decides nothing.** Nobody knows where these reads came from. It aligns nothing: it reads alignments that runs 001, 006, and 010 made. No condition is chosen from it.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.** It reads no file of run 008 and nothing under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The rule for those lines stands: until its freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.
4. **Look no gene up.** Not in a list of known retrogenes, not in FlyBase, not in the literature, not in the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. The draw names its genes, and that is all that is said of them. What an intron is, is described from the tables and the records of this run alone.
5. Do not commit BAM or SAM files, or the tables of records of run 012. They stay on scratch.
6. **Write no base of a read into the report, and no read name but those of the examples.** The script writes neither.
7. Read only from the checkout and the work directories of runs 001, 006, 009, 010, and 012. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run014/work`.
8. Keep the draw as it is. Do not add an intron, leave one out, or choose other examples than the script does.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`. Record the exact commit.
- Python 3.10 or later, and samtools 1.16.1, as in run 012. The script needs nothing beyond the standard library and reads the package from the checkout.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `C` | The checkout of this run | yours | |
| `DRAW` | The review agent's draw | `$C/docs/dev/run-specs/014/draw.tsv` | SHA-256 `c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384`, 16 lines |
| `REP12` | The report of run 012 | `$C/docs/dev/run-reports/012` | its `files.sha256` |
| `RECORDS_L` | What every record of the long reads does at its junction, run 012 | `/scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv` | `left-on-cluster.tsv` of run report 012: SHA-256 `70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c`, 673,273 lines |
| `ROWS_L` | The rows of the genome stage that run 012 compared them with, run 009 | `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 009. 673,273 lines |
| `TX_BAM` | The reads of `A4xISO1_F1` aligned to the transcripts, run 001 | as in run specification 012 | `provenance/counts/merged_bams.sha256` of run report 001 |
| `GENOME_L` | The genome records of the supporting reads, run 006 | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam` | `left-on-cluster.tsv` of run report 006. 83,467 lines |
| `RECORDS_S` | The same for the pairs of ISO1, run 012 | `/scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv` | `left-on-cluster.tsv` of run report 012: SHA-256 `c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763`, 100,270 lines |
| `W10` | The work directory of run 010 | `/scratch/rranallo-benavidez/retrodetector-work/run010/work` | `left-on-cluster.tsv` of run report 010, for the three files below |

Of `W10`, part S reads `genome/iso1/iso1.genome_evidence.tsv` (100,270 lines), `bam/transcripts.bam`, and `genome/supporting.sam` (107,090 lines). Verify every input before anything else. If a checksum of part L differs, stop and report. If a file of part S is gone or differs, say so, leave part S out, and run part L.

**Part S uses the rows of run 010, which is the baseline that run 012 counted,** and not the rows of run 013. The draw was made from run 012, and its counts are checked against run 012. If the report of run 013 is there when this one is written, say for each of the three introns how many of its rows are in `compare/rule.changed_rows.tsv` of run 013, and nothing more.

**The files of runs 001, 006, and 009 on scratch are purged from January 2027** (those of run 001 on or after 8 January, those of runs 006, 009, and 010 on or after 15 January). If this run cannot start before then, say so now.

## Steps

Run every `samtools` and `python` command under `/usr/bin/time -v`. One core is enough. Use Bash, and start every job script with:

```sh
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
mkdir -p long short
```

### A. Part L: the molecules of the fifteen introns

```sh
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --records $RECORDS_L --rows $ROWS_L \
    --introns $REP12/long/aligned.introns.tsv --out long/inspect
```

The step stops when the draw is not the file of the checksum, when a row of the genome stage has no record or the record of another read, when an intron of the draw has no row, and when its own counts at an intron are not those of run 012: the molecules that count, and the direct ones. Report its message if it stops.

**What is known beforehand, from the committed tables of run 012.** Check each against `long/inspect.sites.tsv` and `long/inspect.summary.json`, and say which hold:

- 19 sites in all, and 2 drawn introns with another site: the two targeted ones. CG2033 has three other annotated introns of the gene there (one with its end 4 bases on, one 8 bases on, and one that overlaps it with both ends elsewhere), and CG3019 has one (6 and 5 bases before at its two ends). **None of the twelve drawn introns and not the joint one has another annotated intron of its gene within 50 bases.** So question 2 can only be answered for the targeted two, and for the others the records of question 1 are what there is.
- The molecules at each drawn intron, with those that count, the direct ones, and the shifted ones:

| Line | Gene | Stratum | Molecules | Count | `direct` | `possible_shift` |
|---:|---|---|---:|---:|---:|---:|
| 732 | CG33236 | cross | 15 | 15 | 1 | 6 |
| 184 | CG12819 | cross | 155 | 155 | 0 | 0 |
| 1345 | CG8799 | cross | 58 | 58 | 0 | 0 |
| 842 | CG40196 | boundary | 376 | 376 | 0 | 374 |
| 848 | CG4021 | boundary | 107 | 107 | 0 | 107 |
| 603 | CG31668 | boundary | 148 | 148 | 1 | 147 |
| 648 | CG32506 | flank | 190 | 190 | 0 | 0 |
| 693 | CG32744 | flank | 184 | 173 | 0 | 0 |
| 159 | CG12359 | flank | 179 | 179 | 0 | 0 |
| 661 | CG32580 | underhalf | 616 | 616 | 265 | 0 |
| 335 | CG1651 | underhalf | 492 | 492 | 224 | 0 |
| 148 | CG12101 | underhalf | 335 | 335 | 139 | 196 |
| 669 | CG32602 | joint | 162 | 162 | 4 | 1 |
| 480 | CG2033 | boundary, targeted | 166 | 166 | 1 | 164 |
| 533 | CG3019 | boundary, targeted | 142 | 142 | 0 | 142 |

The script checks the third and fourth number itself. The last is the molecules that pass five aligned bases and are not crossed, less the direct ones. It holds if no row that is not crossed lacks both bases, which was so in the tables of run 012 (review agent). `aligned_5_and_not_crossed_in_the_table` of the summary is there to set beside `direct` and `possible_shift`. A difference is no error of the run: report it.
- **The joint failure at line 669.** Of its 162 molecules, 21 keep the call under `aligned_5` and 157 under `boundary_aligned`, and 4 are direct (run 012). The summary gives the molecules that have five aligned bases on each side on a row, those that have both boundary bases on a row, and those that have each on another row and both on none. Report the three for this intron, and what the two kinds of row are.

Put `long/inspect.sites.tsv`, `long/inspect.kinds.tsv`, and `long/inspect.summary.json` in the report, whole, and state for each of the fifteen introns, in the three groups of the draw:

- the molecules of each class
- **what the rows do at the junction** (`long/inspect.kinds.tsv`): which base lacks a read base, what crosses, the lengths of the gaps, and the inserted bases, as counts. Say whether one kind holds most rows of the intron, and which. One side and one gap length for nearly every row is one junction a fixed number of bases away. Many lengths are something else.
- **what the genome stage says of those rows** (the column `category` of the same table), and, from `long/inspect.molecules.tsv`, how many of the molecules have their two read bases on the contig of the gene and how many on another. `genome_before` and `genome_after` give the place.
- for the two targeted introns, **each other site**: where it lies against the drawn intron, its molecules by class, and `shared_with_drawn`, `direct_at_both`, and `direct_here_and_not_at_drawn`. The last is the answer to question 2: of the molecules that are not direct at the drawn intron, those that are direct at this one.

### B. Part L: the records of the examples

```sh
samtools view $TX_BAM | python $S/inspect_draw.py records \
    --examples long/inspect.examples.tsv --genome-sam $GENOME_L --out long/inspect
```

The examples are up to five molecules for each drawn intron, chosen by the script: the molecules that are not direct at the drawn intron and those that are, each in the order of a digest of the draw's checksum, the line, and the read, three of the first and two of the second, or more of one kind where the other has too few. The step stops when a record is not the one that the examples name for its number.

Put `long/inspect.examples.tsv`, `long/inspect.transcript_records.tsv`, and `long/inspect.genome_records.tsv` in the report, whole. For each intron, describe its examples in a few lines, from those two tables alone:

- **at the junction** (`at_the_junction`, the operations of the transcript record within 30 bases of the junction): what the record does there
- **in the genome:** how many records the read has, on which contigs, which read bases each aligns, and whether the read is aligned beyond the stretch that matches the transcript, on the same contig and strand as that stretch (it runs on beside the place) or only there
- whether the examples that are direct and those that are not differ in any of this

Label a description of what a table shows as ran, and any reading of what the molecule is as inferred. Five molecules are five molecules.

### C. Part S: the three introns that are also lost on the pairs of ISO1

```sh
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --shared-only --records $RECORDS_S \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $REP12/short/aligned.introns.tsv --out short/inspect
samtools view $W10/bam/transcripts.bam | python $S/inspect_draw.py records \
    --examples short/inspect.examples.tsv --genome-sam $W10/genome/supporting.sam \
    --out short/inspect
```

`--shared-only` takes the three lines of the draw that have a line of the short table: CG40196 of the draw, and the two targeted introns. A molecule is a pair here, and either mate can give its class.

Known beforehand, from the committed tables: 7 sites in all, and 2 drawn introns with another site. The molecules that count, the direct ones, and the shifted ones are 120, 0, and 120 for CG40196, 58, 1, and 57 for CG2033, and 46, 0, and 46 for CG3019. The other sites of CG2033 have 59, 38, and 56 molecules that count, all of them direct, and the other site of CG3019 has 46, all direct.

Report as in steps A and B, and set each of the three introns beside itself in part L: the same side and the same gap, or not, and for the two targeted ones the same other site or not. **Compare molecules across the competing annotations within a sample only.** The two samples have no molecule in common.

### D. Resources

Wall time and peak memory of each step, and the bytes written.

## Known limits of this run

- No truth. A molecule that is direct at another annotated intron of its gene fits that annotation better than the drawn one. That says nothing yet about a copy.
- Fifteen introns, of which two were chosen. Three from a stratum of 22 give no rate.
- The classes go by the transcript record at the junction. Two transcripts of a gene can give one molecule two classes at one intron, and the first in the order of the script counts.
- A site is an annotated intron of the gene **that has rows**. An annotated intron without a supporting record is not in the tables, and an intron that is not annotated cannot be a site at all.
- The examples show the records of at most five molecules for an intron. They are for looking, and are no sample of a size that carries a number.
- Part S is of the rows of run 010, before the short-probe change.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/014-the-review-agents-draw-of-run-012` that adds `docs/dev/run-reports/014/` containing:

1. `014-report.md` with:
   - the commit, the tool versions, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - the results of steps A to D, with what is asked for above, in the three groups of the draw
   - which of the things known beforehand hold
   - a statement, in your own words, that no gene was looked up and no read of Tan et al. was touched, or what was done instead
   - anything surprising, first
2. For each part: `inspect.sites.tsv`, `inspect.kinds.tsv`, `inspect.examples.tsv`, `inspect.transcript_records.tsv`, `inspect.genome_records.tsv`, and `inspect.summary.json`, and `inspect.molecules.tsv` if it is under 5 MB.
3. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of each table that stays on scratch.

The pull request must not change any tracked file outside `docs/dev/run-reports/014/`.
