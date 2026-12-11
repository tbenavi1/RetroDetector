# Run specification 009: a wider window around the junction, on the reads of run 001

For: the HPC implementation agent
Written by: Claude, 11 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 3 (fix evidence loss), and the review of run 006

**Run this only from a commit of `dev` that contains this specification and the folder `review/` in the report of run 006 (pull request 39), which holds the draw.** If either is still in review, wait.

## Purpose

`retrodetector junction-evidence` counts a record for a junction when it covers 10 transcript bases on each side and has at most 10 read bases inserted inside those 20. The review agent's draw from run 006 showed what gets through: in five of ten readings, the supporting record has an insertion of 40 to 115 read bases that lies 10 to 20 transcript bases from the junction. The read is of a neighboring gene of the same family, which holds an intron of its own there. The genome stage then says, rightly, that those read bases are not at the parent's intron, and the junction keeps its call.

A wider window would leave such records out. On simulated reads a window of 25 or 50 bases costs little on true copies, also on diverged ones, and a window of 100 costs much (`docs/dev/benchmarks/junction_window/`). The simulation has no gene families, so it cannot show what a wider window removes of the readings that prompted this. This run measures that on the real reads, where the truth is not known. It answers four questions.

1. Of the supporting records of run 001, how many still pass with a window of 25, 50, and 100 bases, and what stops the others: too little of the record on one side, or inserted bases?
2. Which of the 1,501 junctions that run 003 called keep their call, by what run 003 said of most of their reads and by whether the genome stage of run 006 kept them?
3. How many entries of the Bai et al. panel does the detector still find with each window? That is development-panel recovery.
4. What happens to the twelve readings of the review agent's draw?

**No default is changed by this run.** It describes. Neither the majority of run 003 nor the stage of run 006 is truth, and a junction that loses its call with a wider window is not thereby shown to be wrong.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. No new alignment. Every step reads the alignments of run 001 and the files that runs 003 and 006 left on scratch.
4. Do not look into single entries of the Bai et al. panel. Step F gives counts, and the protocol for looking further is `docs/dev/truth-sets/bai-panel-development-protocol.md`.
5. This run has nothing to do with the reads of Tan et al., and touches none of them.
6. Write everything under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run009/work`.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification. Record the exact commit.
- A fresh environment as in run 006, with `python -m pip install -e ".[dev]"` in the checkout. `samtools` as in run 006. Record the versions.

## Inputs

| Name below | What | Where |
|---|---|---|
| `TX_BAM` | The reads of `A4xISO1_F1` aligned to the transcripts, run 001 | as in run specification 006 |
| `R3` | The work directory of run 003 | `/scratch/rranallo-benavidez/retrodetector-work/run003/work` |
| `J` | The junction table of run 003 | `$R3/legacy.junctions.tsv` |
| `R6` | The work directory of run 006 | `/scratch/rranallo-benavidez/retrodetector-work/run006/work` |
| `BASE` | The evidence table of run 006, window of 10 | `$R6/evidence/ont_run001/ont_run001.junction_evidence.tsv` |
| `GENOME` | The genome records of the supporting reads, run 006 | `$R6/genome/supporting.sam` |
| `C` | The checkout of this run | yours |
| `REP6` | The report of run 006 in the checkout | `$C/docs/dev/run-reports/006` |
| `REP7` | The report of run 007 in the checkout | `$C/docs/dev/run-reports/007` |
| `T` | The truth-set folder in the checkout | `$C/docs/dev/truth-sets` |

Before anything else:

- Verify `TX_BAM` against `provenance/counts/merged_bams.sha256` of run report 001, and `J` against `not-copied.tsv` of run report 003, as run 006 did.
- Verify `BASE` and `GENOME` against `$REP6/left-on-cluster.tsv`.
- Verify the files of `$REP6` and `$REP7` in the checkout against their `files.sha256`.

If a checksum differs, stop and report.

## Steps

Run every `retrodetector`, `samtools`, and `python` command under `/usr/bin/time -v`, and record wall time and maximum resident set size. Use Bash, and start every job script with:

```sh
set -euo pipefail
S=$C/docs/dev/run-specs/009
mkdir -p evidence windows genome compare panel
```

### A. The window of 10 bases, made again

```sh
samtools view -h $TX_BAM | retrodetector junction-evidence \
    --junctions $J --outdir evidence --prefix w10
cmp evidence/w10/w10.junction_evidence.tsv $BASE
```

The table must be that of run 006, byte for byte. If it is not, stop and report the first lines that differ. Everything below is counted against this table.

### B. The windows of 25, 50, and 100 bases

```sh
for W in 25 50 100; do
    samtools view -h $TX_BAM | retrodetector junction-evidence \
        --junctions $J --outdir evidence --prefix w$W --junction-overhang $W
done
```

The insertion allowance stays at its default of 10. Put the four summaries (`evidence/w*/w*.junction_evidence.summary.json`) and the four support tables (`w*.junction_support.tsv`) in the report. State the rows and the junctions that meet the minimum for each window.

### C. Every supporting record, with each window

```sh
samtools view -h $TX_BAM | python $S/window_records.py \
    --evidence evidence/w10/w10.junction_evidence.tsv --out windows/records \
    --package 25=evidence/w25/w25.junction_evidence.tsv \
    --package 50=evidence/w50/w50.junction_evidence.tsv \
    --package 100=evidence/w100/w100.junction_evidence.tsv \
    --draw $REP6/review/draw.tsv
```

The script holds the evidence table in memory. Ask for 24 GB.

It finds every row of the table again by the number of its record, and stops if a record is not the one that the table names. For each row and each window it says whether the record covers the window, how many bases of it are aligned on each side, how many are inserted, and the longest single insertion with its place. The columns are explained at the top of the script.

**It checks itself against the package.** The rows that pass here with a window must be exactly the rows of the package's table for that window. If they are not, the script ends with an error after writing `windows/records.summary.json`. Report that file and stop.

Put `windows/records.summary.tsv`, `windows/records.summary.json`, and `windows/records.draw.tsv` in the report, whole. `windows/records.rows.tsv` and the three `span_only` tables stay on the cluster.

From `windows/records.rows.tsv`, state for each window of 25, 50, and 100:

- the rows that cover the window, and of those, how many are over the allowance,
- of the rows over the allowance, how many have a single insertion of 20 bases or more, and the distribution of its distance from the junction in steps of 10 bases (`largest_insertion_offset`, as an absolute value),
- of the rows that cover the window and pass, how many have fewer aligned bases than the window on a side (`aligned_left`, `aligned_right`): a deletion or a skip covers the window without an aligned base, and the stage does not ask for one.

### D. The genome stage on each

Seven evidence tables go through the genome stage, with the probe of 50 that run 006 reported: the four of the package, and the three of the rule "span alone", which keeps a row of the window of 10 when its record covers the wider window, with the insertion test left as it was.

```sh
for W in 10 25 50 100; do
    retrodetector genome-evidence --junctions $J \
        --evidence evidence/w$W/w$W.junction_evidence.tsv \
        --sam $GENOME --outdir genome --prefix cli.w$W --probe 50
done
for W in 25 50 100; do
    retrodetector genome-evidence --junctions $J \
        --evidence windows/records.span_only.w$W.junction_evidence.tsv \
        --sam $GENOME --outdir genome --prefix span_only.w$W --probe 50 --max-insertions 10
done
cmp genome/cli.w10/cli.w10.genome_support.tsv $REP6/genome/ont_run001.probe50.genome_support.tsv \
    || echo "the support table of the window of 10 is not that of run 006" >&2
```

`GENOME` holds the records of every read of the window of 10. A wider window only takes rows away, so it holds every read that is needed. The stage chooses the category of a molecule again from the rows that are left, so a molecule that loses one record can keep its place by another.

The support table of the window of 10 must be that of run 006, byte for byte. If it is not, report the lines that differ, and go on: the stage has changed since run 006 in what it writes for introns, and a difference in this table would be a finding.

Put the seven `genome_support.tsv`, `genome_intron_support.tsv`, and summaries in the report.

### E. Which junctions keep their call

```sh
python $S/by_window.py --classes $REP6/compare/probe50.junctions.tsv --out compare/windows \
    --support cli:10=genome/cli.w10/cli.w10.genome_support.tsv \
              cli:25=genome/cli.w25/cli.w25.genome_support.tsv \
              cli:50=genome/cli.w50/cli.w50.genome_support.tsv \
              cli:100=genome/cli.w100/cli.w100.genome_support.tsv \
              span_only:25=genome/span_only.w25/span_only.w25.genome_support.tsv \
              span_only:50=genome/span_only.w50/span_only.w50.genome_support.tsv \
              span_only:100=genome/span_only.w100/span_only.w100.genome_support.tsv
```

The script follows all 1,501 junctions. A junction with no line in a table counts as not called, with zero. It ends with an error when the window of 10 does not say what run 006 said, or when a table calls a junction that run 003 did not.

Put `compare/windows.by_class.tsv` and `compare/windows.junctions.tsv` in the report, whole. In the text, give the table by class for the window of 10 and for each wider window, with the classes of run 003 and what run 006 kept in columns of their own: the 574 whose reads align elsewhere, the 867 whose reads mostly hold the intron (133 kept by run 006 and 734 dropped), the 45 whose reads lack the intron at the gene, the 10 conflicting, the 4 without a majority, and the 1 unclear. They are 1,501 together.

Also state, from the summaries of step D, the introns of genes and the genes that meet the minimum with each table.

### F. The panel of Bai et al., as development-panel recovery

Two kinds of table for each window: the support of `junction-evidence`, which is what run 007 scored for the window of 10, and the support after the genome stage.

```sh
for W in 10 25 50 100; do
    python $T/bai_panel_match.py support evidence/w$W/w$W.junction_support.tsv $J panel/evidence.w$W
    python $T/bai_panel_match.py support genome/cli.w$W/cli.w$W.genome_support.tsv $J panel/genome.w$W
done
```

`panel/evidence.w10.summary.json` must give what run 007 gave for the detector of run 003 (`$REP7/panel/detector.run003.summary.json`): compare the two files apart from the paths they name, and stop if a count differs.

Put the eight summaries and the tables for entries and junctions in the report. State, for the 65 verified entries and each table, how many have `parent_detected` `yes`, and for their junctions how many are called. Say with the numbers that these are development-panel recovery, that the panel was used once before for the detector, and that no entry was looked into.

### G. The twelve readings of the draw

`windows/records.draw.tsv` has the twelve readings in the order of the draw. For each reading and each window, state whether the record covers the window, the inserted bases, the longest insertion with its place, and whether it passes.

The review agent predicted, from the published records, that at a window of 50 six of the twelve records are over the allowance and three more do not cover the window. Say what came out, record by record. A prediction that does not hold is a result.

## Known limits of this run

- **The truth is not known.** The classes of run 003 are majorities of at most 200 examined reads, and the stage of run 006 answers whether a read holds the parent's intron at the junction. A reading of a neighboring gene is `elsewhere` to both.
- **One sample, one aligner, one preset.** The reads of run 001 were mapped with minimap2 2.24 and `map-ont`, with every chain kept and no primary record.
- **The panel has been used before.** Its counts here cannot support a held-out claim.
- **The allowance is not varied.** A window of 50 with an allowance of 10 is stricter in two ways than a window of 10 with an allowance of 10: it asks for more of the record, and it adds up more insertions. Step C tells the two apart for each row. Diverged copies with many small insertions can be lost by the second, and the simulation suggests that this is small up to 50 bases.

## Deliverables

A pull request against `dev` that adds `docs/dev/run-reports/009/`:

1. `009-report.md`, with the answers to the four questions first, then the checks of steps A, C, D, E, and F and what each gave, then the tables.
2. `evidence/`, `genome/`, `compare/`, and `panel/` as named in the steps, without the evidence tables themselves.
3. `windows/records.summary.tsv`, `windows/records.summary.json`, `windows/records.draw.tsv`, and the tabulations of step C as files.
4. `provenance/`: the commit, the versions, the job scripts, their output, and the `time` records.
5. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of each file that stays on the cluster: the four evidence tables, `windows/records.rows.tsv`, the three `span_only` tables, and the seven row tables of the genome stage.
