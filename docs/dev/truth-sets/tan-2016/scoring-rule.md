# How the retrocopies of Tan et al. 2016 are scored

**Status: version 0, proposed by Claude on 10 December 2026 for review. Not frozen.**

Rhyker decided on 10 December 2026, after the review agent's recommendation, that these data are the held-out test for short reads:

1. The nine lines are scored in one run, with the rule frozen beforehand. The pool of 250-base pairs is a separate and later question.
2. Ten distinct molecules stays the primary cutoff. A secondary table at five and at two is fixed beforehand.
3. The scoring rule and the list of runs are written and reviewed before anyone looks at a result.

This document is that rule. The events, the runs, and the junctions are in the tables beside it (`README.md`).

## The order of things

1. **Now:** this rule and the tables are reviewed. They can still change.
2. **A preflight on the cluster** downloads the runs, checks them against the archive's checksums, and measures the lengths of the mates and the depth of each line. It maps nothing to the transcripts and runs no step of RetroDetector on these reads.
3. **The freeze record** is written, with the commit of the code, the checksums of this folder, and the settings below. From then on nothing of the rule changes.
4. **One run** on all nine lines, scored once by a fixed script.

**Until the freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of these nine lines.** That includes a pilot on one line. A change of this rule before the freeze may rest on simulations, on the fly sample of runs 001 to 007, and on the panel of Bai et al. It may not rest on these lines.

## What is scored

The ten events of `events.tsv`: a retrocopy and the one line in which PCR confirmed it. The same primary rule is applied to all ten.

## Which reads

- **Used:** the paired Illumina runs of `runs.tsv` that say `yes`, all runs of a line together.
- **SRR018591 of line 380** is used if the preflight shows all of the following, and is left out otherwise: the archive gives two files of mates, the two files have the same number of records, the names of the records agree in order, and every mate has the same length in both files. The decision is written into the freeze record with what was measured.
- **Not used:** the 454 runs, the single reads of 36 bases of DPGP, the mate-pair library of line 437, and the pool of six lines. Each is another question.
- Every run is its own read group, so that a molecule is a read group and a read name, and the two mates of a pair are one molecule.

## Reference, annotation, and mapping

- Release 6 with its NCBI annotation, as run 005 prepared it. The checksums of the junction table and of the spliced transcripts are in `README.md`.
- The pairs are mapped as the workflow maps short reads: `bwa mem` to the spliced transcripts with the workflow's options, and to the genome with the defaults. The versions are those of the freeze record.
- `retrodetector junction-evidence` with its defaults (10 bases on each side of a junction, at most 10 inserted bases there).
- `retrodetector genome-evidence` with `--probe 10`. The probe was chosen without these data: on simulated pairs of 150, 76, and 45 bases the stage left out no pair of a copy at a probe of 5, 10, 20, or 50, and a third of them at 0 (`docs/dev/benchmarks/short_read_genome_evidence/`). Ten is twice the smallest distance that lost nothing, and a mate of 45 bases still has room for it. The simulation had no pair of an intact gene that passed the junction stage, so it does not show how well this probe removes such pairs. That is why the count before the stage is reported beside the count after it.

## Which junctions

For each event, the **assay introns** of `assay_events.tsv`: the annotated introns between the two primers of its PCR assay, named by contig, first base, and last base on Release 6. They are what the assay established in that line. Nine events have one or two. Event T10, the chimera, has none.

A junction of the detector belongs to an assay intron when it is a junction of a transcript of the event's parent gene and its intron has those three coordinates.

## The count

For one assay intron, the **molecules** are the distinct molecules over all rows of the evidence table that lie at a junction of that intron, in any transcript of the parent gene. A pair counts once, whichever mate crosses the junction and however many transcripts it is reported for.

Three counts are reported for every assay intron:

- `before`: the molecules of `junction-evidence`.
- `supporting`: of those, the molecules that `genome-evidence` does not put in `parent_with_intron`. **This is the count of the primary result.**
- `resolved`: of those, the molecules in `elsewhere` or `parent_without_intron`. The simulation says that few short pairs are resolved, so this count is reported and decides nothing.

The counts are made by a scoring script from the evidence tables, and not read from the support tables. The support tables count for each transcript apart, and a gene such as CG33957 has twelve transcripts that share its assay intron.

## The result of an event

At a cutoff C, an event is

- `found`: one of its assay introns has C or more supporting molecules.
- `below_the_cutoff`: the most that an assay intron has is between 1 and C - 1.
- `zero`: no assay intron has a supporting molecule.
- `not_assessable`: the event has no assay intron, or its line has no usable run.

Low depth is no reason for `not_assessable`. It is reported beside the result.

**Primary result:** C = 10. The number of events that are `found`, out of ten, and out of those that are assessable. The result of every event is listed with the three counts of each of its assay introns, and with the depth and the lengths of the mates of its line.

**Secondary table, fixed here:** the same at C = 5 and at C = 2.

**A weaker table, reported apart and never added to the above:** for each parent gene, the most supporting molecules at any junction of the gene, and whether that reaches 10, 5, or 2. A junction outside the assay is weak evidence for this copy, since a copy can be partial and the same gene can have copies in other places. For T10 the two genes are listed apart.

## Event T10, the chimera of CG4799 and CG11924

Its primers lie in two genes, so that the assay shows the fusion and no junction of either gene. In the primary result it is `not_assessable`. Its two genes appear in the weaker table. Recovery of the fusion would need evidence of the breakpoint, which the package does not produce. This follows the review agent's advice to keep a claim of the fusion for breakpoint evidence.

## What the result can and cannot say

- It is the recovery of published positives that PCR supports: so many of ten, with the result of each.
- The labels come from candidates that were found in sequencing data of the same lines, so the ten are not a sample of all retrocopies.
- A line and gene that are not in the list are not known to lack a copy. Nothing here gives specificity, and nothing is scored for a pair that is not listed.
- Six of the nine lines have about 16x to 19x of paired reads. A result at the cutoff of ten measures the depth as much as the detector, which is why the counts below it are published.
- An insertion site is not scored. The sites of Table S6 are another question, and one of its coordinates is not usable as printed (`3L:230088887`).

## Open before the freeze

These are not settled, and each is settled before the freeze without these lines.

1. **Pairs that span a junction by no mate.** The fragment spans the junction and neither mate has ten bases on each side of it. The package does not count such pairs. With pairs of 45 to 76 bases they are most of the evidence in simulation. The review agent advised on 10 December 2026, in its review of pull request 31, to report them apart: the cutoff of ten stays a cutoff of direct molecules, a molecule counts once at a junction and as direct when either mate qualifies, and a mate that reads a few bases across is told apart from a junction wholly in the part that is not sequenced. If the detector has that kind of evidence at the freeze, this rule gets a column for it, and it decides nothing in the primary result.
2. **Counting for an intron and not for a transcript.** The package counts the molecules of each transcript apart, and it does not read the other places that `bwa` gives for a read in its `XA` tag (read). With several transcripts that share an intron, the molecules of one intron may be divided among the rows (inferred, and not measured: the simulation has no gene with several transcripts). The scoring script counts for the intron, so the score does not depend on it, but the detector's own calls do.
3. **When the run is made.** The frozen run can be made once. I recommend making it after points 1 and 2 are built and reviewed, so that the held-out data are spent on the detector that will be published.
4. **The scoring script and the run specification** are not written yet. They come as the next pull request, with the preflight.
