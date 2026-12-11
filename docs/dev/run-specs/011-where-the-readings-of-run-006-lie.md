# Run specification 011: where the readings of run 006 lie

For: the HPC implementation agent
Written by: Claude, 11 December 2026
Plan reference: `docs/dev/PLAN.md`, Section 3 (reads from the parent gene that count as junction support) and Phase 3, and the review of run 006

**Run this only from a commit of `dev` that contains this specification, `docs/dev/benchmarks/reading_places.py`, and `docs/dev/run-specs/011/readings_check.py` as merged after review.** If the pull request that brings them is still in review, wait.

## Purpose

`retrodetector genome-evidence` calls a read `elsewhere` when the read bases at a junction are not at the intron of the gene. It does not say where they are. `docs/dev/benchmarks/reading_places.py` says where, by the annotation that run 005 prepared.

For the 11,309 readings on which run 003 and run 006 disagree, the answer is in the repository (`docs/dev/benchmarks/opposed_readings/`, made outside the cluster): every one lies on the contig of its gene within 100,000 bases of the intron, and for 95% the two bases lie at another gene with an exon under at least one of them, or in exons of the gene itself. Those readings are chosen, and there is nothing to set them against. This run does three things, and keeps them apart.

1. **It makes those tables again on the cluster,** from the cluster's own copy of the annotation.
2. **It sets the readings on which the two rules agree beside those on which they disagree, reading by reading.** Run 006 compared 179,649 readings: for each of 1,501 junctions the reads that run 003 examined, at most 200, each with one row of the genome stage. 162,553 are the same by both rules, 11,309 are opposed, and 5,787 are neither. Run 006 wrote out the opposed ones only. This run makes its comparison again with every reading written out, checks it against what run 006 published, and says where each reading lies. That is the matched comparison.
3. **It describes every row of the evidence of run 006,** all 673,272, by what most reads of the row's junction were in run 003. That is a description of rows and no comparison of readings: a read can have several rows with different categories, run 003 examined a part of the reads of 227 junctions, 1,695 of the 3,196 junctions with support are not in the comparison at all, and the majority of a junction does not say what one read of it is.

**This run measures no accuracy and changes no call.** It reads tables that exist and aligns nothing. A gene at a place is not thereby a paralog, and nothing here says where a read came from.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.**
4. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. Do not look up single genes of the output in any list of known retrogenes.
5. Read only from the checkout and from the work directories of runs 005 and 006. This run needs nothing of run 009. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run011/work`.
6. Choose no setting from what a table of this run shows.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification. Record the exact commit.
- Python 3.10 or later. The scripts need nothing beyond the standard library, and the package need not be installed.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `C` | The checkout of this run | yours | |
| `J` | The junction table of the annotation of run 005 | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | `left-on-cluster.tsv` of run report 005 |
| `T` | The transcript table of the same annotation | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.transcripts.tsv` | the same |
| `E` | The evidence table of run 006 | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | `left-on-cluster.tsv` of run report 006 |
| `G` | The genome records of the supporting reads | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam` | the same |
| `ALL` | Every row of the genome stage of run 006 at a probe of 50 | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.tsv` | the same. 673,273 lines |

The tables of runs 003 and 006 that the steps read from `$R3` and `$R6` are in the checkout. Verify every input before anything else. If a checksum differs, stop and report.

## Steps

Run each command under `/usr/bin/time -v`, and record wall time and maximum resident set size. One core is enough. Use Bash, and start the job script with:

```sh
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs
R3=$C/docs/dev/run-reports/003
R6=$C/docs/dev/run-reports/006
mkdir -p opposed readings all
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

### B. Every reading that run 006 compared

```sh
python $S/006/read_by_read.py $R3/introns/ont_run001.junctions.tsv $E $G $ALL \
    readings/probe50 --all-readings
for end in junctions.tsv cross.tsv opposed.tsv for_review.tsv summary.json; do
    cmp readings/probe50.$end $R6/reads/probe50.$end
done
python $S/011/readings_check.py --readings readings/probe50.readings.tsv \
    --opposed $R6/reads/probe50.opposed.tsv --summary $R6/reads/probe50.summary.json \
    --out readings/check.json
python $B/reading_places.py --rows readings/probe50.readings.tsv \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --group-by reading,examined,class_in_run_003 --out readings/places
```

The first command is step E of run 006 with one option more, which writes every reading and changes no other file. So its five other files must be those of run 006, byte for byte, and `readings_check.py` asks that the table of readings has a read once for a junction, 179,649 readings, the published counts by kind, and the published opposed readings in their order. If a comparison or the check ends with an error, stop and report it.

`readings/probe50.readings.tsv` and `readings/places.rows.tsv` stay on the cluster. Put `readings/check.json` and `readings/places.summary.json` in the report, whole. A group there is the kind of the reading (`same`, `opposed`, `other`), whether every read of its junction was examined (`all_examined`, `capped`), the class of the read in run 003, and what the junction is. A reading that does not join the annotation has no place and is counted in its group under the pattern `not_in_the_annotation`. State, **for `all_examined` and `capped` apart**:

- if any reading does not join the annotation: for each group, the readings with a place and those without, so that every share is of a stated number

- for the readings that are the same by both rules, by class: where they lie, by pattern and by distance, and how many are on another contig. The three kinds of sameness are the read at the gene with its intron, at the gene without it, and elsewhere.
- the same for the opposed readings, which for both groups together must be what step A gave
- the same for the readings that are neither
- for the patterns with an exon of another gene, the readings with an exon and an annotated intron of one other gene, by the bins of intron length, and those with exons of one other gene, by whether an annotated intron of it lies between the bases

**I have one expectation, and it is a guess:** the readings on which both rules say "elsewhere" lie mostly on another contig or far from the gene, as the reads of a simulated retrocopy do, and so differ from the opposed ones, which all lie within 100,000 bases. If it is not so, that is a finding, and the report says what it is.

### C. Every row of the evidence, described

```sh
python $B/reading_places.py --rows $ALL \
    --junctions $J --transcripts $T --calls $R6/compare/probe50.junctions.tsv \
    --out all/probe50
```

**This step compares no readings.** It has every row of every read of every junction with support, 673,272 rows of 3,196 junctions, and the comparison of run 006 has 1,501 of those junctions. A row of another junction is in the group `not_in_the_comparison`. The table of rows stays on the cluster. Put `all/probe50.summary.json` in the report, whole, and state from it:

- the rows, and the rows that the annotation does not have, that have another gene there, and whose intron differs from the annotation's. **I expect** all three to be zero or few: the transcripts of run 001 are of the same annotation release under other names. If more than one row in a hundred falls out, say so at the top of the report.
- the rows in the group `not_in_the_comparison`, by category
- the rows under the pattern `not_in_the_annotation`, by group, beside the rows of the group that have a place
- the rows by category, pattern, and group, as the summary has them, without a reading of your own
- the introns by how many of their junctions are in the comparison: every one, some, and none
- of the introns with every junction in the comparison, the table of the summary: by what their junctions are, whether one is still called, and the one pattern that more than half of their read names have, with `no_majority` and `several` as they come out. An intron with a junction outside the comparison is in none of those groups.

## Known limits of this run

- **The annotation decides the names.** A place in no annotated gene is "no gene", and an exon of one transcript counts as an exon of the gene. A copy that the annotation has as a gene of its own, for example a retrogene, shows as "exons of another gene", exactly as a neighboring paralog does. This run cannot tell the two apart.
- **One probe distance,** 50 bases, and one sample.
- **The reach of the transcript record is not joined here.** Run 009 has it for every supporting record. Setting it beside the places, and the coverage of the parent's intron by the same read, the other records of a read that support the junction, and the projection of an insertion onto another gene's intron, are for a run after 009 and this one. No cutoff is chosen from this run.
- **Where bases lie is not where a read came from.** Attributing an insertion in a read to a neighbor's intron needs the read bases of the insertion followed into the genome, which this run does not do.
- **No truth.** Run 003's majority is a label by at most 200 reads for a junction, and no measure of what a junction is.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/011-where-the-readings-lie` that adds `docs/dev/run-reports/011/` containing:

1. `011-report.md` with the commit, the Python version, the checksum checks of the inputs, the exact commands, the Slurm script, every deviation from this specification, wall time and peak memory of each step, the result of the comparison of step A, what steps B and C ask for, and anything surprising.
2. `readings/check.json`, `readings/places.summary.json`, and `readings/places.introns.tsv` if it is under 5 MB.
3. `all/probe50.summary.json`, and `all/probe50.introns.tsv` if it is under 5 MB. Otherwise its size, line count, and checksum.
4. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of `readings/probe50.readings.tsv`, `readings/places.rows.tsv`, `all/probe50.rows.tsv`, and of any table of points 2 and 3 that is not in the folder.

The pull request must not change any tracked file outside `docs/dev/run-reports/011/`.
