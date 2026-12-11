# Run specification 011: where the readings of run 006 lie

For: the HPC implementation agent
Written by: Claude, 11 December 2026
Plan reference: `docs/dev/PLAN.md`, Section 3 (reads from the parent gene that count as junction support) and Phase 3, and the review of run 006

**Run this only from a commit of `dev` that contains this specification and `docs/dev/benchmarks/reading_places.py` as merged after review.** If the pull request that brings them is still in review, wait.

## Purpose

`retrodetector genome-evidence` calls a read `elsewhere` when the read bases at a junction are not at the intron of the gene. It does not say where they are. `docs/dev/benchmarks/reading_places.py` says where, by the annotation that run 005 prepared.

For the 11,309 readings on which run 003 and run 006 disagree, the answer is in the repository (`docs/dev/benchmarks/opposed_readings/`, made outside the cluster): every one lies on the contig of its gene within 100,000 bases of the intron, and for 95% the two bases lie at a neighboring gene with an exon under at least one of them, or in exons of the gene itself. Those readings are chosen, and there is nothing to set them against. This run does two things.

1. **It makes those tables again on the cluster,** from the cluster's own copy of the annotation.
2. **It does the same for every reading of run 006,** so that the readings on which the two rules agree can be set beside the others. The question it answers is: where do the read bases lie for the junctions that keep their call and whose reads mostly map elsewhere, and where for those whose reads mostly hold the intron?

**This run measures no accuracy and changes no call.** It reads tables that exist and aligns nothing. A gene at a place is not thereby a paralog, and nothing here says where a read came from.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.**
4. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. Do not look up single genes of the output in any list of known retrogenes.
5. Read only from the checkout and from the work directories of runs 005 and 006. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run011/work`.
6. Choose no setting from what a table of this run shows.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification. Record the exact commit.
- Python 3.10 or later. The script needs nothing beyond the standard library, and the package need not be installed.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `C` | The checkout of this run | yours | |
| `J` | The junction table of the annotation of run 005 | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | `left-on-cluster.tsv` of run report 005 |
| `T` | The transcript table of the same annotation | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.transcripts.tsv` | the same |
| `ALL` | Every reading of run 006 at a probe of 50 | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 006. 673,273 lines |

The two tables of run 006 that step A reads are in the checkout. Verify every input before anything else. If a checksum differs, stop and report.

## Steps

Run each command under `/usr/bin/time -v`, and record wall time and maximum resident set size. One core is enough. Use Bash, and start the job script with:

```sh
set -euo pipefail
B=$C/docs/dev/benchmarks
R6=$C/docs/dev/run-reports/006
mkdir -p opposed all
```

### A. The opposed readings, made again

```sh
python $B/reading_places.py --rows $R6/reads/probe50.opposed.tsv \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --out opposed/probe50
for end in rows.tsv introns.tsv summary.json; do
    cmp opposed/probe50.$end $B/opposed_readings/probe50.$end
done
```

The three files must be the committed ones, byte for byte. If one differs, stop and report the difference. The summary holds the checksums of the inputs, so a different copy of the annotation shows there first.

### B. Every reading of run 006

```sh
python $B/reading_places.py --rows $ALL \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --out all/probe50
```

The table of rows has 673,272 readings and stays on the cluster. Put `all/probe50.summary.json` in the report, whole, and state from it:

- the rows, and the rows that the annotation does not have, that have another gene there, and whose intron differs from the annotation's. **I expect** all three to be zero or few: the transcripts of run 001 are of the same annotation release under other names. If more than one row in a hundred falls out, say so at the top of the report.
- for the rows in `elsewhere`, by what most reads of the junction were in run 003 (`intron_present`, `mapped_elsewhere`, and the others) and whether the junction is still called: how many lie on another contig than the intron, and for those on its contig the distance from the intron, in the bins of the summary
- the same division for the patterns: exons of another gene, an exon and an intron of one other gene, the gene itself, and no gene
- for the rows with an exon and an intron of one other gene, the lengths of those introns, in the bins of the summary
- the rows in each of the other categories by pattern, without comment

**I have one expectation, and it is a guess:** the readings of junctions whose reads mostly map elsewhere lie mostly on another contig or far from the gene, as the reads of a simulated retrocopy do, and the readings of junctions whose reads mostly hold the intron lie mostly within 100,000 bases. If it is not so, that is a finding, and the report says what it is.

Then, from `all/probe50.introns.tsv`:

- the introns, and how many have a junction that is still called
- of the introns with a still-called junction, how many have most of their read names in each pattern, for introns whose junctions are all of the majority `intron_present` and for those all of `mapped_elsewhere`

## Known limits of this run

- **The annotation decides the names.** A place in no annotated gene is "no gene", and an exon of one transcript counts as an exon of the gene. A copy that the annotation has as a gene of its own, for example a retrogene, shows as "exons of another gene", exactly as a neighboring paralog does. This run cannot tell the two apart.
- **One probe distance,** 50 bases, and one sample.
- **Where bases lie is not where a read came from.** Attributing an insertion in a read to a neighbor's intron needs the read bases of the insertion followed into the genome, which this run does not do.
- **No truth.** Run 003's majority is a label by at most 200 reads for a junction, and no measure of what a junction is.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/011-where-the-readings-lie` that adds `docs/dev/run-reports/011/` containing:

1. `011-report.md` with the commit, the Python version, the checksum checks of the inputs, the exact commands, the Slurm script, every deviation from this specification, wall time and peak memory of each step, the result of the comparison of step A, what step B asks for, and anything surprising.
2. `all/probe50.summary.json`, and `all/probe50.introns.tsv` if it is under 5 MB. Otherwise its size, line count, and checksum.
3. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of `all/probe50.rows.tsv` and of any table of point 2 that is not in the folder.

The pull request must not change any tracked file outside `docs/dev/run-reports/011/`.
