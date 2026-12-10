# Run specification 006: the genome evidence stage on the reads of run 001

For: the HPC implementation agent
Written by: Claude, 10 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 3 (the parent-read defect)

## Purpose

`retrodetector genome-evidence` is new. It looks up each read that supports a junction in the alignment of that read to the genome, and leaves out the reads that hold the intron there. On simulated reads it left out every read of a parent gene and kept every read of a copy, and it agrees with run 003 on the twenty reads that run looked at by hand (`docs/dev/benchmarks/parent_reads/`). It has not been run on a whole real sample.

Run 001 left the alignments of the public fly HiFi sample on cluster storage, to the transcripts and to the genome. Run 003 classed the reads of each of the 1,501 called junctions by their genome alignments, with another rule. This run puts the new stage on the same reads and answers four questions.

1. **Does it run, and what does it cost?** Wall time and peak memory on the reads of 3,196 junctions.
2. **What does it leave out?** How many junctions meet the minimum support before and after, and how many molecules are in each category.
3. **Does it agree with run 003?** Run 003 found 867 called junctions whose reads hold the intron, 574 whose reads align elsewhere, and 45 whose reads lack the intron at the gene. If the two rules agree, the new stage leaves out the 867 and keeps the others. The junctions where they disagree are listed.
4. **Does the probe distance matter?** The stage looks 50 read bases out from the junction, and that distance is not calibrated. The same step is repeated at 25 and at 100.

**This run does not measure accuracy.** Run 003's classes are labels of junctions by a majority of at most 200 reads each. Neither rule is truth. Nothing here is compared with the Bai et al. panel, and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. Do not commit BAM or SAM files, or the evidence tables. They stay on cluster storage. List their paths, sizes, line counts, and checksums.
4. Read only from the checkouts and work directories of runs 001 and 003. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run006/work`.
5. Choose no setting from what a table of this run shows. The settings are those written here.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification and the `genome-evidence` command. Record the exact commit.
- Install with `python -m pip install -e .` in a fresh environment with Python 3.10 or later. The scripts need nothing beyond the standard library.
- samtools 1.16.1, as in runs 001 and 003. Record what you use.

## Inputs

| Name below | What | Where |
|---|---|---|
| `TX_BAM` | The reads aligned to the transcripts, run 001 | `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam` |
| `GENOME_BAM` | The same reads aligned to the genome, run 001 | `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam` |
| `R3` | The work directory of run 003 | `/scratch/rranallo-benavidez/retrodetector-work/run003/work` |
| `J` | The junction table of run 003, step A, with the place of each intron | `$R3/legacy.junctions.tsv` |
| `OLD` | The evidence table of run 003 for these alignments | `$R3/replay/ont_run001/ont_run001.junction_evidence.tsv` |
| `C` | The checkout of this run | yours |
| `REP3` | The report of run 003 in the checkout | `$C/docs/dev/run-reports/003` |

Before anything else:

- Verify `TX_BAM` and `GENOME_BAM` against `provenance/counts/merged_bams.sha256` of run report 001, as run 003 did.
- Verify `OLD` and `J` against `$REP3/not-copied.tsv`.
- `$REP3/introns/ont_run001.junctions.tsv` and `$REP3/reach/ont_run001.junctions.tsv` are in the checkout. Verify them against `$REP3/files.sha256`.

If a checksum differs, stop and report.

## Steps

Run every `retrodetector` and `samtools` command under `/usr/bin/time -v`, and record wall time and maximum resident set size. Use Bash, and start every job script with:

```sh
set -euo pipefail
S=$C/docs/dev/run-specs/006
B=$C/docs/dev/benchmarks
mkdir -p evidence genome compare reach
```

### A. The evidence table again, with the place of the junction in each read

The evidence table has two new columns at its end, `read_base_before` and `read_base_after`. The table of run 003 does not have them, and it was made before the two columns of exon lengths as well, so the stage is run again on the same alignments.

```sh
samtools view -h $TX_BAM | retrodetector junction-evidence \
    --junctions $J --outdir evidence --prefix ont_run001
```

The new table must be the old one with columns added at its end. Check it:

```sh
N=$(head -1 $OLD | awk -F'\t' '{print NF}')
if ! cmp <(cut -f1-$N evidence/ont_run001/ont_run001.junction_evidence.tsv) $OLD; then
    echo "the evidence table differs from that of run 003" >&2
    exit 1
fi
```

If it differs, stop and report the first lines that differ. Report the number of rows, and how many have an empty `read_base_before` or `read_base_after`.

### B. The genome records of the supporting reads

```sh
cut -f3 evidence/ont_run001/ont_run001.junction_evidence.tsv | tail -n +2 | sort -u > genome/read_names.txt
samtools view -N genome/read_names.txt -o genome/supporting.sam $GENOME_BAM
```

Report the number of names, the number of records, and how many records are secondary (flag 256) and supplementary (flag 2048). The file has no header, which the stage does not need.

Then look at how run 001 wrote its supplementary records, because the stage needs the whole length of each read. Report the header line of `GENOME_BAM` that holds the minimap2 command (`samtools view -H $GENOME_BAM | grep '^@PG'`), and whether supplementary records are hard-clipped or soft-clipped. Either is fine for the stage. A record that lacks its clipped bases altogether is not, and step C counts those.

### C. The genome evidence, at three probe distances

```sh
for probe in 50 25 100; do
    retrodetector genome-evidence --junctions $J \
        --evidence evidence/ont_run001/ont_run001.junction_evidence.tsv \
        --sam genome/supporting.sam --outdir genome --prefix ont_run001.probe$probe \
        --probe $probe
done
```

50 is the default and the main result. For each of the three, report from the summary JSON:

- the genome records read, used, secondary, of other reads, and **of another length**. That last count should be zero. If it is not, report ten such records beside the `read_length` of their reads in the evidence table, and go on.
- the molecules, and the molecules with a genome record
- the rows and the molecule-junction pairs in each of the five categories
- the junctions and genes that meet the minimum support before and after

`junctions_meeting_min_support_before` must be 1,501 and `junctions_with_support_before` 3,196, as in run 003. If not, stop and report.

### D. Beside the classes of run 003

```sh
for probe in 50 25 100; do
    python $S/by_class_of_run_003.py genome/ont_run001.probe$probe/ont_run001.probe$probe.genome_support.tsv \
        $REP3/introns/ont_run001.junctions.tsv $REP3/reach/ont_run001.junctions.tsv \
        compare/probe$probe
done
```

Put `compare/probe50.by_class.tsv` in the report, whole. For 25 and 100, give the `all` lines. State for each probe distance:

- of the 867 junctions that run 003 called `intron_present`, how many still meet the minimum
- of the 574 `mapped_elsewhere` and the 45 `intron_deleted`, how many no longer do
- the same for the groups `parent_only` (952 junctions) and `distant` (542)

**I expect** nearly all of the 867 to stop meeting the minimum, and nearly all of the others to keep meeting it, and I have no number to offer. Run 003 counted a read as `intron_present` when any of its genome alignments had intron bases aligned. The new stage asks it of the read bases that give the evidence. So the two can differ for a read that holds both a copy and the gene, and I expect the new stage to keep some junctions of the 867 for that reason. Report what you find and do not explain a difference away.

### E. Twenty junctions where the two disagree, by hand

From `compare/probe50.disagree.tsv`, take the ten junctions with the most molecules among those that run 003 called `intron_present` and that still meet the minimum, and the ten with the most molecules among the others that no longer do. If a set has fewer than ten, take all of it. For each junction, show five rows of `genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.tsv` in the category that decided it, with the genome records of those reads (name, flag, contig, position, and the CIGAR shortened to its first and last five operations). Say for each junction what you see. Do not change a result.

### F. The reach rules, made again

```sh
python $B/junction_reach_rules.py evidence/ont_run001/ont_run001.junction_evidence.tsv \
    $REP3/introns/ont_run001.junctions.tsv --out reach/run003_reach_rules.tsv
tail -n +4 reach/run003_reach_rules.tsv | cmp - <(tail -n +4 $B/parent_reads/run003_reach_rules.tsv)
```

The table must equal the committed one from its header line on. The three lines above it name the inputs, and the evidence table of this run has another checksum than that of run 003, since it has more columns. If the tables differ, report the difference and go on.

## Known limits of this run

- One sample, one technology, and the alignments of run 001: minimap2 2.24, `map-ont` for the transcripts.
- Run 003's classes are labels and not truth. Agreement between two rules that read the same genome alignments does not show that either is right.
- The stage does not use secondary genome records.
- A read without a genome record is `not_aligned` and counts. `GENOME_BAM` holds mapped records only.
- Nothing here says whether a junction that keeps its support is a copy.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/006-genome-evidence-on-run-001` that adds `docs/dev/run-reports/006/` containing:

1. `006-report.md` with:
   - the commit, tool versions, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - wall time and peak memory of each step
   - the results of steps A to F, with the tables asked for above
   - the twenty junctions of step E
   - anything surprising
2. The summary JSON of step A and the three of step C.
3. The three `genome_support.tsv` files of step C, if each is under 5 MB. Otherwise their sizes, line counts, and checksums.
4. `compare/probe{50,25,100}.by_class.tsv` and `.disagree.tsv`.
5. `reach/run003_reach_rules.tsv`.
6. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of each file that stays on the cluster: the evidence table, `genome/supporting.sam`, `genome/read_names.txt`, and the three `genome_evidence.tsv` files.

The pull request must not change any tracked file outside `docs/dev/run-reports/006/`.
