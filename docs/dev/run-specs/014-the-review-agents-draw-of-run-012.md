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

**The twelve of the draw, the one joint failure, and the two targeted introns are three things, and stay apart in every statement of the report.** The targeted two were chosen for what was already seen of them, and say nothing about how often anything happens. The draw file is frozen: step D takes one of its lines again for another sample, and adds none.

This run asks three questions of the fifteen, from tables and alignments that are already on scratch:

1. **What do the records do at the junction?** Which of the two bases lacks a read base, what crosses, how long the gap is, and what is inserted, counted by molecule and by row.
2. **Do the molecules also meet the direct criterion at another annotated boundary of the same intron?** A **candidate** is another annotated intron of the gene that overlaps the drawn one, with its start within 50 bases of the drawn start and its end within 50 bases of the drawn end. Any other annotated intron of the gene that overlaps the drawn one or lies within 50 bases of it is a neighbor, and is **context**: one read can lie across two neighboring introns, so a molecule that the two share says nothing about the drawn boundary.
3. **Where do the records of the reads lie,** on the transcripts and in the genome? The run gives spans and CIGARs, and nothing more.

Part S asks the same of the three introns of the draw that are also lost on the pairs of ISO1. After run 013 the review agent added one more comparison, apart from those three: the joint intron on the pairs of ISO1 (step D).

**This run measures no accuracy and decides nothing.** Nobody knows where these reads came from, and the script assigns no origin to a molecule. It aligns nothing: it reads alignments that runs 001, 006, and 010 made. No condition is chosen from it.

**Words of the report.** A molecule that is direct at a candidate *also meets the direct criterion there*. It does not "belong to" that intron, and the candidate does not "fit better". A row of the class `possible_shift` is *an alignment pattern that is consistent with a possible shift*. Name no junction that a pattern would imply. Where a drawn intron has no candidate, say that there is *no other qualifying site with rows in these tables*, which is not the same as no other annotated intron.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.** It reads no file of run 008 and nothing under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The rule for those lines stands: until its freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.
4. **Look no gene up.** Not in a list of known retrogenes, not in FlyBase, not in the literature, not in the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. The draw names its genes, and that is all that is said of them. What an intron is, is described from the tables and the records of this run alone.
5. Do not commit BAM or SAM files, or the tables of records of run 012. They stay on scratch.
6. **Write no base of a read into the report, and no read name but those of the examples.** `inspect.molecules.tsv` of each part, and `joint.molecules.tsv` of step D, hold every read name of their introns. They stay on scratch at any size, and go into `left-on-cluster.tsv`.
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

**Part S uses the rows of run 010, which is the baseline that run 012 counted,** and not the rows of run 013. The draw was made from run 012, and its counts are checked against run 012. What run 013 changed is set beside it, and only when `docs/dev/run-reports/013/compare/rule.changed_rows.tsv` is in the checkout of this run: steps C and D count its rows at each of their introns, by gene, contig, and both ends of the intron. If the table is not in the checkout, write that the comparison is pending, and take no number from this specification in its place.

**The files of runs 001, 006, and 009 on scratch are purged from January 2027** (those of run 001 on or after 8 January, those of runs 006, 009, and 010 on or after 15 January). If this run cannot start before then, say so now.

## Steps

Run every `samtools` and `python` command under `/usr/bin/time -v`. One core is enough. Use Bash, and start every job script with:

```sh
set -euo pipefail
S=$C/docs/dev/run-specs/014
REP12=$C/docs/dev/run-reports/012
DRAW_SUM=c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384
CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv
mkdir -p long short
```

`CHANGED` is the table of the rows that run 013 changed. Steps C and D read it if it is in the checkout, and each works in a job script of its own.

### A. Part L: the molecules of the fifteen introns

```sh
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --records $RECORDS_L --rows $ROWS_L \
    --introns $REP12/long/aligned.introns.tsv --out long/inspect
```

The step stops when the draw is not the file of the checksum, when a row of the genome stage has no record or the record of another read, when an intron of the draw has no row, when the table of run 012 lacks one of the four columns that are checked, and when its own counts at a site are not those of run 012: the molecules that count, the direct ones, and the direct ones without an inserted base. Report its message if it stops. The order of the rows of `$ROWS_L` changes none of its tables.

**What is known beforehand, from the committed tables of run 012.** Check each against `long/inspect.sites.tsv`, `long/inspect.candidates.tsv`, and `long/inspect.summary.json`, and say which hold:

- 19 sites in all, 2 drawn introns with a candidate, and 1 with a context site. The two with a candidate are the targeted ones:
  - **CG2033** has two candidates, with the same start as the drawn intron and their ends 4 and 8 bases on. Each has 166 molecules in the table of run 012, all of them direct. **At the one 4 bases on, all 166 are direct without an inserted base. At the one 8 bases on, 1 is, and the other 165 are direct only by a record with read bases inserted between the two bases** (review agent). The drawn intron has 166 molecules too, and the table does not say whether they are the same ones, or whether one molecule is direct at both candidates. It also has one context site: an intron of the gene that ends before the drawn one begins, with 35 bases between the two. That one shares no base with the drawn intron and is no other boundary for it.
  - **CG3019** has one candidate, 6 and 5 bases before at its two ends, with 77 molecules, all direct, and all without an inserted base. The drawn intron has 142.
- **None of the twelve drawn introns and not the joint one has another site.** For those thirteen there is no other qualifying site with rows in these tables, question 2 has no answer, and the patterns of question 1 are what there is.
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

The script checks the third and fourth number itself. The last is the molecules that pass five aligned bases and are not crossed, less the direct ones. It holds if no row that is not crossed lacks both bases, which was so in the tables of run 012 (review agent). `aligned_5_and_not_crossed_in_the_table` of the summary is there to set beside `direct` and `possible_shift`. A difference is no error of the run: report it. **A molecule that does not count is `left_out`, and is reported apart from the support:** line 693 has 184 molecules, of which 173 count.
- **The joint failure at line 669.** Of its 162 molecules, 21 keep the call under `aligned_5` and 157 under `boundary_aligned`, and 4 are direct (run 012). The summary gives the molecules that have five aligned bases on each side on a row, those that have both boundary bases on a row, and those that have each on another row and both on none. `long/inspect.row_pairs.tsv` has, for the last, the pattern of the one kind of row beside the pattern of the other, by molecule. Report the three numbers and that table for this intron.

Put `long/inspect.sites.tsv`, `long/inspect.candidates.tsv`, `long/inspect.patterns.tsv`, `long/inspect.kinds.tsv`, `long/inspect.placement.tsv`, `long/inspect.row_pairs.tsv`, and `long/inspect.summary.json` in the report, whole. **`long/inspect.molecules.tsv` stays on scratch.** State for each of the fifteen introns, in the three groups of the draw:

- the molecules of each class, with those that are left out apart from those that count
- **what the records do at the junction, by molecule** (`long/inspect.patterns.tsv`): which base lacks a read base, what crosses, the gap, the inserted bases, and the smaller flank. A molecule whose rows of its class have more than one pattern is `mixed`, and is counted apart. Give the rows too (`long/inspect.kinds.tsv`, which also has what the genome stage says of each kind of row). Say whether one pattern holds most molecules of the intron, and which. The base that is missing is named on the transcript, and the gap is the longest deletion or skip that touches either base. **Where nearly every molecule has one pattern of the class `possible_shift`, that is a recurring alignment pattern that is consistent with a possible shift. It names no junction, and neither does the report.** A common pattern of another class, crossed or direct, is no sign of a shift.
- **where the two read bases lie, by molecule** (`long/inspect.placement.tsv`): both on the contig of the gene, both on another contig, one of each, no place, or rows that do not agree. The placement is taken from every row of the molecule's class. A row that is shown beside a molecule anywhere is an example and no more.
- for the two targeted introns, **each other site, by its relation** (`long/inspect.sites.tsv`): where it lies against the drawn intron, its molecules by class, and `shared_with_drawn`, `direct_at_both`, and `direct_here_and_not_at_drawn`, with how many of the last are direct without an inserted base. Then, from `long/inspect.candidates.tsv`, **the distinct molecules** that are not direct at the drawn intron and also meet the direct criterion at a candidate, at a candidate without an inserted base, at more than one candidate, and at a context site only. **A molecule that is direct at two candidates is a tie. The script does not break it, and neither does the report:** say how many there are, and choose no "best" site for them. Report a context site as context.

### B. Part L: the records of the examples

```sh
samtools view $TX_BAM | python $S/inspect_draw.py records \
    --examples long/inspect.examples.tsv --genome-sam $GENOME_L --out long/inspect
```

The examples are up to five molecules for each drawn intron, chosen by the script in the order of a digest of the draw's checksum, the line, the read group, and the read name: one molecule each of `possible_shift`, `crossed`, and `other` where the intron has one, then two that are direct, then whatever is next in that order until there are five. No molecule that is left out is taken. The step stops when a record is not the one that the examples name by its number, read group, read name, mate, and transcript.

Put `long/inspect.examples.tsv`, `long/inspect.transcript_records.tsv`, and `long/inspect.genome_records.tsv` in the report, whole. The second has, for every row of an example, the whole CIGAR of its transcript record, its strand, its first and last base on the transcript, the first and last read base that it aligns, and the operations within 30 bases of the junction. The third has every genome record of those molecules, found by read group and read name: its number in the file, its mate, contig, first and last base, strand, the read bases that it aligns, its mapping quality, its kind, and its CIGAR. Read bases are counted in the read as it was sequenced, and an inserted or clipped base is not an aligned one.

For each intron, describe its examples in a few lines, from those two tables alone:

- **at the junction** (`at_the_junction`): what the transcript record does there
- **in the genome:** how many records each mate has, on which contigs and strands, and which read bases each aligns
- whether the examples that are direct and those that are not differ in any of this

**The tables give spans. Do not say that a read runs on beside a place, or that it does not.** Whoever reads the report can say it from the CIGARs, mate by mate, and this run does not. Label a description of what a table shows as ran, and any reading of what the molecule is as inferred. Five molecules are five molecules.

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

`--shared-only` takes the three lines of the draw that have a line of the short table: CG40196 of the draw, and the two targeted introns. A molecule is a pair here, and either mate can give its class. `direct_here_and_not_at_drawn_by_a_mate_with_a_row_at_drawn` of `short/inspect.sites.tsv` tells the pairs that are direct at a candidate by a mate that also has a row at the drawn intron from those that are direct there by the other mate only. Report both numbers. The genome records of an example are those of both mates, each with its mate.

Known beforehand, from the committed tables: 7 sites in all, 2 drawn introns with a candidate, and 1 with a context site. The molecules that count, the direct ones, and the shifted ones are 120, 0, and 120 for CG40196, 58, 1, and 57 for CG2033, and 46, 0, and 46 for CG3019. The two candidates of CG2033 have 59 and 38 molecules that count and its context site has 56, all of them direct, and the candidate of CG3019 has 46, all direct. Without an inserted base, the direct molecules are 59 of the 59 at the candidate 4 bases on and 1 of the 38 at the one 8 bases on.

Report as in steps A and B, and set each of the three introns beside itself in part L: the same pattern or not, and for the two targeted ones the same candidates or not. **Compare molecules across the candidates within a sample only.** The two samples have no molecule in common.

```sh
if [ -f $CHANGED ]; then
    python $S/inspect_draw.py changed --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
        --shared-only --changed-rows $CHANGED --out short/inspect
fi
```

`short/inspect.changed_rows.tsv` has one line for each of the three introns. In the report of run 013 as it was proposed (pull request 53), none of the 37 changed rows is at one of them (implementation and review agent). Report what the table of your checkout gives.

### D. Part S, added after run 013: the joint intron on the pairs of ISO1

**This is one more targeted comparison, apart from the three of step C** (review agent, 11 December 2026). The intron of line 669, CG32602 at 14,282,191 to 14,282,248, is line 439 of the short table. It is in neither group of step C, because on the pairs it loses its call in another way. Run 013 changed rows of the genome stage at it.

```sh
python $S/inspect_draw.py molecules --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
    --lines 669 --records $RECORDS_S \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $REP12/short/aligned.introns.tsv --out short/joint
samtools view $W10/bam/transcripts.bam | python $S/inspect_draw.py records \
    --examples short/joint.examples.tsv --genome-sam $W10/genome/supporting.sam \
    --out short/joint
if [ -f $CHANGED ]; then
    python $S/inspect_draw.py changed --draw $S/draw.tsv --draw-sha256 $DRAW_SUM \
        --lines 669 --changed-rows $CHANGED --out short/joint
fi
```

Known beforehand, from the committed table of run 012: on the pairs the intron has 599 molecules, of which 585 count. None is direct. `aligned_5` leaves 0, `boundary_aligned` 161, and `not_crossed` 208, so no molecule can be of the class `possible_shift` either. There is no other site. On the long reads the same intron has 162 molecules that count and 4 direct ones (step A). In the report of run 013 as it was proposed, 13 changed rows of 13 molecules are at this intron, all from `parent_with_intron` to `unclear`, and its support goes from 585 to 595.

Report as in steps A and B, in a section of its own: the molecules by class, the patterns by molecule and by row, the placement, `short/joint.row_pairs.tsv`, and the examples. Set the patterns beside those of the same intron in part L, **within each sample, and without pairing a molecule of one sample with a molecule of the other.** The tables of this step are of the rows of run 010. Say what `short/joint.changed_rows.tsv` gives beside them, and do not count the support of run 013 again.

### E. Resources

Wall time and peak memory of each step, and the bytes written.

## Known limits of this run

- No truth. A molecule that is not direct at the drawn intron and also meets the direct criterion at a candidate has a record that meets the direct criterion at that other annotated junction. That says nothing about where the molecule came from, and nothing yet about a copy.
- Fifteen introns, of which two were chosen. Three from a stratum of 22 give no rate.
- The classes go by the transcript record at the junction. Two transcripts of a gene, or the two mates of a pair, can give one molecule two classes at one intron, and the first in the order of the script counts. Direct evidence comes first.
- A site is an annotated intron of the gene **that has rows**. An annotated intron without a supporting record is not in the tables, and an intron that is not annotated cannot be a site at all. The 50 bases are for finding sites, and are no claim about how far a junction can shift.
- A molecule that is direct at two candidates is counted at each, and once among the distinct molecules. The run does not say which of the two it supports.
- The gap of a pattern is the longest deletion or skip that touches either of the two bases. It is not a distance to another junction.
- The examples show the records of at most five molecules for an intron. They are for looking, and are no sample of a size that carries a number. Step B gives spans, and makes no statement on whether a read continues beside a place.
- Part S is of the rows of run 010, before the short-probe change.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/014-the-review-agents-draw-of-run-012` that adds `docs/dev/run-reports/014/` containing:

1. `014-report.md` with:
   - the commit, the tool versions, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - the results of steps A to E, with what is asked for above, in the three groups of the draw, and step D apart from all three
   - which of the things known beforehand hold
   - a statement, in your own words, that no gene was looked up and no read of Tan et al. was touched, or what was done instead
   - anything surprising, first
2. For each part: `inspect.sites.tsv`, `inspect.candidates.tsv`, `inspect.patterns.tsv`, `inspect.kinds.tsv`, `inspect.placement.tsv`, `inspect.row_pairs.tsv`, `inspect.examples.tsv`, `inspect.transcript_records.tsv`, `inspect.genome_records.tsv`, and `inspect.summary.json`, and the same ten of step D under `short/joint`. `inspect.changed_rows.tsv` and `joint.changed_rows.tsv` of part S, if step C and step D wrote them. Every table has the `selection`, the `stratum`, and the line of the draw.
3. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of each table that stays on scratch. **`inspect.molecules.tsv` of each part and `joint.molecules.tsv` of step D are three of them, at any size:** they hold the read names of every molecule of their introns.

The pull request must not change any tracked file outside `docs/dev/run-reports/014/`.
