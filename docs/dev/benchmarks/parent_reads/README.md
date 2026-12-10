# Reads of the parent gene that support a junction

A read of a gene still holds every intron. It should support no junction of the spliced transcript. With `map-ont`, minimap2 can extend the alignment of one exon a few bases past a junction, and the read then passes the rule of the junction stage (10 transcript bases covered on each side, and at most 10 bases inserted there). Runs 001 and 003 found this on real reads of a fly: of 1,501 called junctions, 867 are supported by reads whose genome alignments hold the intron (`docs/dev/run-reports/003/`).

This folder holds what was measured before the fix was chosen, and what the fix does on simulated reads.

## A longer reach does not solve it on real reads (ran)

`run003_reach_rules.tsv`, made by `docs/dev/benchmarks/junction_reach_rules.py` from two tables of run 003: the evidence table of the junction stage for the run 001 reads (on the cluster, checksum in the head of the table and in `docs/dev/run-reports/003/not-copied.tsv`), and the class of every called junction by the genome alignments of its reads (`docs/dev/run-reports/003/introns/ont_run001.junctions.tsv`).

| Transcript bases asked on each side | Junctions still called whose reads hold the intron | Junctions still called whose reads align elsewhere |
|---|---|---|
| 10 (the rule now) | 867 | 574 |
| 16 | 273 | 558 |
| 20 | 188 | 555 |
| 25 | 164 | 540 |
| 30 | 148 | 524 |
| 50 | 137 | 508 |

The 45 junctions whose reads lack the intron at the gene stay called under every rule, and so do the 15 of the three small classes.

- At 16 bases, the length that the plan carried from run 001, 273 junctions of reads of the gene are still called.
- At 50 bases 137 are, and 66 junctions of reads that align elsewhere are lost. Those are the candidates for copies, and many are old and diverged, so that their alignments also end soon after a junction.
- Accepting a short reach where the read ends there changes none of these numbers, because a real read of many thousands of bases almost never ends beside a junction.

The classes are labels of junctions by a majority of at most 200 reads each, from another script. They are not labels of reads, and a junction whose reads align elsewhere is not thereby a copy.

## On simulated reads (ran)

`rules.tsv`, made by `docs/dev/benchmarks/parent_reads.py` with seeds 11 to 20 and mappy 2.31. Totals over the ten samples:

| Rule | Reads counted of 6,726 that span a junction of a copy | Junctions called of 269 with ten such reads | Reads counted for a junction they do not span | Junctions whose call needs those reads |
|---|---|---|---|---|
| The rule now | 6,713 | 268 | 120 | 3 |
| 16 bases on each side | 6,682 | 268 | 74 | 2 |
| 25 bases on each side | 6,632 | 268 | 0 | 0 |
| 25 bases, or the read ends there | 6,713 | 268 | 0 | 0 |
| `genome-evidence`, genome with `map-ont` | 6,713 | 268 | 0 | 0 |
| `genome-evidence`, genome with `map-hifi` | 6,713 | 268 | 0 | 0 |

With six diverged copies added to each sample (99% to 75% identity, a fifth of the changes insertions or deletions), the rule now counts 11,404 of 12,221 spanning reads. `genome-evidence` counts the same 11,404 with either preset, and 25 bases on each side counts 11,279.

On these reads two rules are perfect: the reach of 25 bases that forgives a read which ends, and the genome evidence. The first one is the rule that the table above shows to fail on real reads, where it is the same as a plain reach of 25. The simulation could not show that: its reads are a few thousand bases long, its genome is random sequence, and its copies are whole.

## What the fix is, and what is not known

`retrodetector genome-evidence` looks up, in the genome alignment of each supporting read, two read bases 50 bases out on either side of the place where the transcript alignment has the junction. A read that has the intron aligned between those two, where the junction is, and no more of it skipped than a small allowance, holds the intron and does not count. Everything else counts (`docs/source/genome_evidence.rst`). The support table also says how many of the molecules that count are shown to lack the intron there, and how many are unknown.

- **The rule was revised after its first review (10 December 2026).** The first version went by the distance between the two bases alone, and paired a base from one genome record with a base from any other. The review showed a read that deletes exon bases and aligns the intron counted as lacking it, a read that skips the intron beside an insertion left out as holding it, and a parent read counted because a supplementary record elsewhere covered one of the two bases. The stage now reads what the record covers between the two bases, prefers one record that holds both, and takes two records together only when they lie in the genome as the read does. A second review showed four more single reads: ten bases of an intron of eleven counted as a lost intron, one base of the intron beside an insertion at the junction counted as a held one, two records far from a junction that neither aligned counted as resolved, and a record elsewhere stood against two records that fit. The allowance now goes by the length of the intron, the intron must be held where the junction is, two records must meet in the read, and a pair that does not fit is no explanation. A third review showed that read bases which a record inserts still counted as covered, so that two records met across an insertion that held the junction. What counts now is the read bases that a record aligns. A fourth review showed a second record that lay back in the genome behind the end of the first while the two outer bases were still apart by the intron, and two overlapping records whose shared intron bases were counted twice. The order is now asked where the two records meet, and each base of the intron is counted once. The table above was made again with the rule as it is now.
- **On real reads, twenty so far (ran).** Run 003 looked at twenty reads of the run 001 sample by hand: ten at junctions of genes whose best cluster is at the parent, and ten at junctions of genes with a distant cluster. Their alignments are in `tests/data/run003_hand_reads/`. The stage puts the first ten in `parent_with_intron`, each with its two probe bases on either side of an end of the intron, and the other ten in `elsewhere`. That is what run 003 found read by read.
- **Not yet run on the whole sample.** The 867 junctions above were labeled by another script with another rule, from the same genome alignments. That the new stage leaves them out, and keeps the others, is expected and not measured. Run specification 006 (`docs/dev/run-specs/006-genome-evidence-on-run-001.md`) asks for it on the cluster.
- **The distance of 50 bases is not calibrated.** It was chosen to lie beyond the bases that an aligner adds past the point where it should stop. On the simulated reads it works with either genome preset. The first version of the stage looked at the two bases right at the junction, and on the first two samples it left out 84 of 1,549 spanning reads, because the genome aligner makes the same small extension: it carries a read of a copy that the reference lacks a few bases into the intron of the gene.
- **Short reads.** A read of fewer bases than the probes need on both sides of a junction is `not_aligned` and counts. For paired short reads the stage changes little as it is.
- **A copy close to its parent** is judged by the part of the read that gives the evidence, so a read that holds both is not lost. A copy inside the intron of its own parent would be taken for the gene.
