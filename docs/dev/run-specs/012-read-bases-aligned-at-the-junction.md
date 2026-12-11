# Run specification 012: read bases aligned at the junction

For: the HPC implementation agent
Written by: Claude, 11 December 2026
Plan reference: `docs/dev/PLAN.md`, Section 3 (the junction check counts reference span) and Phase 6 (the freeze of the rule for Tan et al. is held for this), and the review of run 009

**Run this only from a commit of `dev` that contains this specification and `docs/dev/benchmarks/aligned_at_junction.py` as merged after review.** If the pull request that brings them is still in review, wait.

## Purpose

`retrodetector junction-evidence` counts a record for a junction when the record covers ten transcript bases on each side of it, with at most ten read bases inserted there. It does not ask that a read base is aligned to any of them. Run 009 counted the rows: of the 673,272 rows of the long reads of run 001, 235,448 have no aligned base on one side of the junction, and 176,868 have every base of the window aligned on both. Those are rows. A molecule can have another row, and nobody has counted what a condition on the rows would do to molecules, introns, and calls.

`docs/dev/benchmarks/aligned_at_junction.py` counts that. It applies each of eleven conditions to the rows of the genome stage, row by row, and then counts the molecules of every intron again. The conditions and what they do on simulated pairs of known origin are in `docs/dev/benchmarks/anchored_support/`. This run applies the same script to two real samples, where nobody knows the origin of a read.

1. **Part L, the long reads of run 001,** with the rows that run 009 made with the window of 10 and a probe of 50. The junctions are set beside what runs 003 and 006 said of them. This part can run at once.
2. **Part S, the pairs of ISO1,** with the tables that run 010 leaves. This part waits for run 010. It is the sample that the review asked for before the rule for Tan et al. is frozen.

**This run measures no accuracy, changes no call, and chooses nothing.** It aligns nothing. A junction that loses its call under a condition is not thereby shown to be wrong, and one that keeps it is not shown to be right.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.** It reads no file of run 008. The rule for those lines stands: until its freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.
4. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. Do not look up single genes of the output in any list of known retrogenes.
5. Read only from the checkout and from the work directories of runs 001, 006, 009, 010, and 011. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run012/work`.
6. Choose no setting from what a table of this run shows. The conditions are those of the script's defaults.
7. Do not commit SAM or BAM files, or the records tables. They stay on cluster storage.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification. Record the exact commit.
- Python 3.10 or later, and samtools 1.16.1, as in run 001. The script needs nothing beyond the standard library and reads the package from the checkout, so the package need not be installed.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `C` | The checkout of this run | yours | |
| `TX_BAM` | The reads of `A4xISO1_F1` aligned to the transcripts, run 001 | as in run specification 006 | `provenance/counts/merged_bams.sha256` of run report 001 |
| `E` | The evidence table of run 006, window of 10 | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | `left-on-cluster.tsv` of run report 006. 673,273 lines |
| `ROWS` | The rows of the genome stage that run 009 made from it, probe of 50 | `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 009. 673,273 lines |
| `PLACES` | Where the two read bases of every row lie, run 011 | `/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv` | `left-on-cluster.tsv` of run report 011: SHA-256 `84fcecf158153dbb962e0b316f95ffffe666a2a8fee4a0a8678c608bfeec5a9e`, 159,393,199 bytes, 673,273 lines. That manifest is in the checkout if the report is merged, and otherwise in commit `9b10162875fb18ab66636fa4fc5939c002facfc3` of its pull request (44) |
| `W10` | The work directory of run 010 | `/scratch/rranallo-benavidez/retrodetector-work/run010/work` | see part S |

The support tables of run 009 and the table of junctions of run 006 that part L reads from `$REP9` and `$REP6` are in the checkout. Verify them against the `files.sha256` of their reports, and `TX_BAM`, `E`, `ROWS`, and `PLACES` against the manifests named above, before anything else. If a checksum differs, stop and report.

**The files of runs 001, 006, and 009 on scratch are purged from January 2027** (run report 009: those of run 001 on or after 8 January, those of runs 006 and 009 on or after 15 January). Part L needs three of them, and the table of run 011, which is younger. If this run cannot start before then, say so now, so that they can be kept.

## Steps

Run each command under `/usr/bin/time -v`, and record wall time and maximum resident set size. One core is enough. Use Bash, and start every job script with:

```sh
set -euo pipefail
B=$C/docs/dev/benchmarks
REP6=$C/docs/dev/run-reports/006
REP9=$C/docs/dev/run-reports/009
mkdir -p long short
```

### A. The long reads of run 001: what every record does at its junction

```sh
samtools view $TX_BAM | python $B/aligned_at_junction.py records \
    --evidence $E --out long/records.tsv
```

The step reads the alignments in the order in which run 006 read them, and stops when a record is not the one that the evidence table gives for its number, or when its count of aligned bases in the window is not the table's. It writes one line for each of the 673,272 rows. Report the line that it prints, and the number of lines of `long/records.tsv`.

### B. The long reads of run 001: the conditions

```sh
python $B/aligned_at_junction.py compare --records long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --classes $REP6/compare/probe50.junctions.tsv \
    --class-columns majority_in_run_003 still_called \
    --row-classes $PLACES --row-class-columns pattern \
    --out long/aligned
```

The step stops when the molecules of an intron or of a junction that it counts under `as_now` are not those of the two tables of run 009. **Five things are known beforehand, from the reports of runs 006, 009, and 011. If one of them is not so, report it and stop.**

- `long/aligned.conditions.tsv`: `rows` is 673,272 on every line. `aligned_10` leaves 176,868 rows, and `aligned_1` rejects 235,448.
- `as_now` calls 351 introns, of 219 genes.
- `long/aligned.by_class.tsv`, on the lines of `as_now`: the junctions are 10, 45, 734, 133, 574, 4, and 1 for the seven pairs of `majority_in_run_003` and `still_called`, with 1,695 under `not_in_the_table`. The called junctions are all of each pair with `yes`, 767 together, and none of the 734 and none of the 1,695.
- No condition has more rows, molecules, or calls than `as_now`, on any line of any table.
- `long/aligned.by_row_class.tsv` has no row under `not_in_the_table`, and its rows of each pattern and category are those of `rows_by_category_and_pattern` in the summary of step C of run 011.

`long/aligned.by_row_class.tsv` sets the rows beside where run 011 found their two read bases (`pattern`). Run 011 was made from the rows of run 006 at the same probe, and the rows of runs 006 and 009 have one checksum, so every row has a line there. The step itself stops when a line of that table is of another read or another category than the row. **This table is the reason for the last option.** Run 011 found 374,566 rows that the genome stage calls `elsewhere` and whose two read bases both lie in exons of the gene itself. A record with a deletion over a junction has its two nearest read bases in two exons that the transcript does not join there, which is one way to get such a row. Whether those rows are these is what the table says. I do not know.

Put `long/aligned.conditions.tsv`, `long/aligned.by_class.tsv`, `long/aligned.by_row_class.tsv`, `long/aligned.kinds.tsv`, and `long/aligned.summary.json` in the report, whole. State from them, for each condition:

- the rows rejected, and those of them whose category counts
- the molecules that lose their last row that qualifies at an intron (`molecule_introns_lost`), and the introns with such a molecule
- the introns and the genes that keep their call
- for each pair of `majority_in_run_003` and `still_called`, the junctions that keep their call
- for each pattern of run 011 and each category, the rows, and the rows that `aligned_1`, `boundary_aligned`, and `aligned_5_and_boundary_aligned` leave

and from `long/aligned.kinds.tsv`, the rows by `boundary` and `crossed_by`, the rows with read bases inserted at the junction, and the ten kinds with the most rows.

**I have no number to offer for the calls.** Run 009 found rows without an aligned base on a side at the junctions of every class that keeps its call, also 4,757 of the 9,795 rows at the junctions whose reads lack the intron at the gene by run 003, and none at the 734 junctions that the genome stage drops. Rows do not say what molecules do.

### C. The pairs of ISO1: what every record does at its junction

**This part waits for run 010.** Its four tables and its alignment are read from `$W10`. Verify each of the five files against the manifest of run report 010 that lists it (`left-on-cluster.tsv` or `files.sha256`), in the checkout if that report is merged, and otherwise in the commit of its pull request, which the report of this run then names. If run 010 ended with an error in its step D or E, do not run this part, and say so.

```sh
samtools view $W10/bam/transcripts.bam | python $B/aligned_at_junction.py records \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv --out short/records.tsv
```

`bam/transcripts.bam` is in the order in which `bwa` wrote it, which is the order in which step D of run 010 read it. Report the line that the step prints, and the number of lines of `short/records.tsv`.

### D. The pairs of ISO1: the conditions

```sh
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $W10/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $W10/genome/iso1/iso1.genome_support.tsv \
    --out short/aligned
```

The probe of these rows is 10, as the rule for Tan et al. has it. **Report this part as conditional on how the genome stage decides at a short probe today.** The dev code review of 11 December 2026 found that one intron base between the probes leaves a read out at a probe of 10. A condition on rows cannot bring back a molecule that the stage left out as a read of the parent. When that is fixed, the rows of the genome stage are made again from the same alignments and this step is repeated, before anything is frozen. Check that `as_now` calls the introns and the genes that the summary of step E of run 010 gives (`introns_meeting_min_support` and `genes_meeting_min_support_by_an_intron`), and that no condition has more than `as_now` anywhere. Put `short/aligned.conditions.tsv`, `short/aligned.kinds.tsv`, and `short/aligned.summary.json` in the report, whole, and state what step B asks for, without the classes.

**I have no number to offer here either.** On simulated pairs without other forms of a gene, a minimum of 1 or 5 aligned bases and `not_crossed` took no molecule from a copy, and `boundary_aligned` took 76 of 19,278 (`docs/dev/benchmarks/anchored_support/README.md`). A real annotation has other forms of most genes, and a real genome has gene families.

## Known limits of this run

- No truth. The classes of part L are what most examined reads of a junction were in run 003 and whether the genome stage of run 006 kept the call. Neither is truth.
- Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did. The two parts are two samples of two technologies and are not compared with each other.
- Part S rests on the genome stage as it decides at a probe of 10 today, which is to change (see step D). Its numbers are for the comparison with what comes after.
- The conditions are applied after the genome stage, to its rows. A stage that left such records out before the genome stage would give the same molecules, since the genome stage decides row by row.
- A condition is no rule of the package. Which one, if any, becomes one is decided on the controls of known origin, and not from a table of this run.
- `junction_held` and `aligned_5_and_junction_held` do not leave the insertion allowance as it is. They are measured beside the others and are named apart.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/012-read-bases-aligned-at-the-junction` that adds `docs/dev/run-reports/012/` containing:

1. `012-report.md` with:
   - the commit, the tool versions, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - wall time and peak memory of each step
   - the results of steps A to D, with what is asked for above, and the five checks of step B
   - anything surprising
2. Of part L: `long/aligned.conditions.tsv`, `long/aligned.by_class.tsv`, `long/aligned.by_row_class.tsv`, `long/aligned.kinds.tsv`, `long/aligned.summary.json`, `long/aligned.introns.tsv`, and `long/aligned.junctions.tsv`.
3. Of part S: `short/aligned.conditions.tsv`, `short/aligned.kinds.tsv`, `short/aligned.summary.json`, and `short/aligned.introns.tsv` and `short/aligned.junctions.tsv`, each if it is under 5 MB. Otherwise its size, line count, and checksum.
4. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of `long/records.tsv`, `short/records.tsv`, and any table of point 3 that is not in the folder.

If part S has to wait, open the pull request with part L, say that part S is outstanding, and add part S to the same branch when run 010 is done.

The pull request must not change any tracked file outside `docs/dev/run-reports/012/`.
