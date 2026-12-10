# RetroDetector consolidated plan

Approved by Rhyker on 4 December 2026
Merges Claude's review, the independent review agent's review, and its written responses.

Baseline: `main` at `cb37dbe` (original code) and `dev` at `a3e3945` (review agent fixes, tests, and docs).

## 1. Decisions

| Topic | Decision | Status |
|---|---|---|
| Scope | Organism-independent caller. Validate in fly and human first, and publish which event classes are supported in each. Old copies that have diverged from their parent are in scope (Rhyker, 7 December 2026). In the fly example, 76 of the 96 genes of the legacy final table are supported by reads that match the parent transcript at a median of 0.81 of aligned bases, with insertions and deletions not counted. They are candidates for such copies, not confirmed ones. | Both agents agree |
| Claims | Two separate claims, scored separately: (1) detecting the parent gene of a retrocopy from genomic DNA, and (2) placing the copy at a locus. | Both agree |
| Technology | Long reads are the core. Short reads share the same evidence code and ship as full or "experimental" depending on benchmark results. | Both agree |
| Priority | Fix the two places where evidence is lost (parent filter and projection) before changing aligners. | Both agree |
| Packaging | Installable Python package with a command-line tool (pysam for alignment access). A thin, optional Snakemake workflow handles FASTQ mapping and calls the same command-line tool. No Slurm assumption. | Both agree |
| Inputs | Genome FASTA plus GTF or GFF3. Reads as FASTQ, or as a genome BAM or CRAM. | Both agree |
| BAM-first candidate selection | Build it, but keep the full transcriptome pass as the sensitivity comparator and fallback until measurements show what the shortcut misses. | Claude proposed, review agent qualified |
| Aligners | Keep the legacy settings as a reproducibility arm. Choose new defaults from measured results, not from release notes. | Both agree |
| Order of work | Truth sets come first. The mapping settings for minimap2 and bwa mem are then chosen against them. Until then the workflow keeps the original settings, with `map-ont` for the transcripts. Reads that look anomalous keep being examined, and defects are fixed as they are found. | Rhyker, 7 December 2026, after run 003 |
| Next block of work | The confirmed evidence losses of the detector (Phase 3) come next, each against the test that already fails for it. In parallel, the places of the fly assemblies are made again with the new rule for short exons and compared with the Bai et al. panel. More real data follows once the fixed detector exists: the PCR-confirmed pairs of Tan et al. in the DGRP short reads, and HG002. | Rhyker, 10 December 2026 |
| Use of the Bai et al. panel | The detector may be scored on the panel while it is developed, and what that shows may be fixed, so that the tool works as well as it can on all the data that have been seen. The detector is scored first as it stands, and that result is kept. Each score records the revision and the settings and is reported as "development-panel recovery". A claim of held-out accuracy is reserved for data that had no part in choosing the detector or the matching rule, which is still to be found. The panel has no part in choosing the settings of the assembly truth method. | Rhyker, 10 December 2026. The review agent supports it and advised keeping the whole panel for development, with no part put aside. |

Terminology: "non-reference" means present in the sample and absent from the reference. "Segregating" means variable among individuals, which a single sample cannot show. The docs will use each term only where it applies.

## 2. Placement tiers

Every placed call is reported in one of three tiers, fixed before any benchmarking:

1. **Unique site.** Supported by genomic flanks outside any mobile element, ideally on both sides.
2. **Bounded.** An interval or an explicit set of indistinguishable sites.
3. **Parent only.** Junction evidence with no usable placement.

Parent recovery is scored separately, including for truncated and chimeric copies.

## 3. Confirmed defects

"Ran" means a fixture was executed. "Read" means code inspection only.

| Defect | Found by | Evidence | Phase |
|---|---|---|---|
| Short-read parent filter removes every read name with any genome alignment in the parent's span, which discards the expected evidence for non-reference copies. Simulation, 5 seeds at 30x, for parents with no copy in the reference: with the filter, 0 of 74 junctions of non-reference copies are called and 0 of their 1,576 spanning pairs are reported. Without it, 72 of 74 and 1,567. All 43 junctions of reference copies are called either way. When the reference already has a copy of the same parent, the pairs of a second, non-reference copy map to that copy and get through the filter (296 of 304), and the call cannot tell the two copies apart. | Both | Ran (review agent fixture, and simulation through the legacy stage with bwa 0.7.17 and samtools 1.16.1, in `tests/test_simulated_short_reads.py` with a strict expected-failure test, and tables per seed in `docs/dev/benchmarks/short_read_simulation/`). The simulated genome has no repeats or gene families, so what the filter removes in a real genome is not measured. **The package has no such filter, measured on the same simulated pairs:** `junction-evidence` counts a pair only when the alignment of one mate crosses the junction. With pairs of 150, 76, and 45 bases it counts every such pair of a copy that the reference lacks (1,234, 995, and 834) and no pair for a junction that no mate of it spans, and `genome-evidence` leaves out none of them at a probe of 5 bases or more (`docs/dev/benchmarks/short_read_genome_evidence/`). It calls 69, 57, and 45 of the 74 junctions, which are those with ten such pairs. The legacy stage without its filter calls 72, 74, and 74, because it also counts pairs whose fragment spans the junction while no mate has 10 bases on each side of it. That kind of evidence is not in the package yet. With its filter the legacy stage calls none of the 74 at any read length, and at 45 bases 116 pairs of such copies still get through it. No pair of an intact gene passed the junction stage in this panel, so what the package would wrongly count on real short reads is not measured. Real short reads have not been tried. | 3, in the package for pairs in which a mate crosses the junction |
| Short-read pairs are counted for a junction from the start and end of the two alignments alone. A pair whose mate is clipped at that junction, because the mate holds the intron, still counts. Its strength is the sum of the introns of every junction the pair spans, so it can be strong because of a neighboring junction. Without the parent filter, parent pairs that hold an intron of 67 to 213 bases are reported this way (349 pairs that do not span in 5 simulations, 344 of them with a mate clipped within 4 bases of the junction, 343 of them weak). | Claude | Ran (simulation without the parent filter: one junction called that no pair spans, in 5 seeds. With the filter the case is hidden, apart from 3 pairs that bwa placed at a reference copy.) | 3 |
| Long-read anchors inside an insertion or clip project to a single base and are dropped. Split alignments are never joined. | Both | Ran (expected-failure test available) | 3 |
| Clusters within 10 kb of the parent are discarded, and parent hits can use up a read's support before that happens | Claude (rule), review agent (support starvation) | Read | 3 |
| Junction check counts reference span, so a deletion or skip across the junction still counts as support | Review agent | Read | 3 |
| Reads from the parent gene, which still contain the intron, count as junction support when the aligner extends one exon about ten bases past the junction with a small insertion or deletion. Simulation with `map-ont`: 6 junctions in 5 simulations of 24 genes, with 1 to 40 such reads, and 2 of the 6 called. Simulation with `map-hifi`: none. Run 001 (fly HiFi mapped with `map-ont`): 952 of 1,501 called junctions are in genes whose best cluster is only at the parent, and for 598 of them the supporting alignments reach a median of 15 bases or fewer past the junction, against 14 of the 542 junctions of genes with a distant cluster. | Claude | Ran (simulation with minimap2 2.31 at 30x, saved alignments in `tests/data/parent_read_artifact`, a strict expected-failure test, and the reach of the run 001 alignments). Run 003 on the real reads: 592 of the 598 junctions have a majority of reads whose genome alignment holds the parent intron, and 10 reads checked base by base all do. `map-hifi` removes the artifact (1 of 598 still called) and also most of the other calls: 146 of 542 junctions with a distant cluster and 20 of the 96 genes of the final table remain. For the 370 lost junctions with a distant cluster and longer reach, the supporting reads match the transcript at a median of 0.82 of aligned bases, with insertions and deletions not counted, and most have no `map-hifi` record on the transcript. They are candidates for old, diverged copies. That is not confirmed, and the cause of the mismatches is open. The workflow is back on `map-ont` for the transcripts. Counting only molecules that reach more than 15 bases would keep 530 of 542 and 95 of 96, and remove the 598. Counted by the class of each junction's reads, that rule still calls 273 of the 867 junctions whose reads hold the intron, and a reach of 50 bases still calls 137 while losing 66 of the 574 whose reads align elsewhere (`docs/dev/benchmarks/parent_reads/`). No rule on the transcript alignment was found that tells the two apart. **Fixed in the package, on simulated reads:** `retrodetector genome-evidence` looks up each supporting read in its genome alignment, 50 bases out on either side of the junction, and leaves out a read that holds the intron between those two read bases, where the junction is. It goes by what the genome record covers there, prefers one record that holds both bases, and takes two records together only when they lie in the genome as the read does and meet in the read (revised four times on 10 December 2026 after the reviews of pull request 29). It reports the molecules that are shown to lack the intron apart from those of which nothing is known. On ten simulated samples it left out all 120 such reads and kept all 6,713 reads of copies, and on the twenty real reads that run 003 examined by hand it agrees for all twenty. Not yet run on a whole real sample (run specification 006), and the workflow does not call it yet. | 3, in the package |
| Annotations contain introns no longer than the insertion allowance (37 of 10 bases or fewer in GENCODE v50, 243 in NCBI human, 28 in *Arabidopsis*, 2 in the NCBI fly GFF3). A read that still holds such an intron passes the junction rule. | HPC run 002 (counts), Claude (consequence), review agent (boundary) | Ran (boundary tests at 10 and 11 bases, and at other allowances). `junction-evidence` now sets these junctions aside. The legacy scripts still count them. | 1, done in the package |
| Greedy read assignment is order-dependent and does not rescore, and set ordering makes output nondeterministic | Review agent | Read | 3 |
| Read identity relies on read-name strings (`_` suffixes, `lcl\|`), with no read group or mate number | Both | Read | 1 and 3 |
| Code depends on bwa-specific tags and flags (`XA`, `SA`, `MC`, proper pair, `M`-only CIGAR counting) | Both | Read | 3 and 4 |
| Score tag changed from `ms` (by position) to `AS` (by name), which can reverse cluster ranking | Both | Ran (two-read fixture). Real-data effect unmeasured. | 5 |
| Annotation parser is tied to NCBI and FlyBase FASTA headers and has Drosophila special cases | Both | Read | 1 |
| Undeclared outputs, unchecked subprocesses, parsing `needle` output by line number, and rules that consume their own inputs | Both | Read | 1 |
| Per-transcript `samtools view` loop will not scale to human | Both | Read. Review agent's cost estimate is illustrative. | 4 |
| Fixed thresholds (fragment window, 1 kb clustering, 1,000 bp "strong" pairs) are library- and organism-specific | Both | Read | 3 |
| Matched-sample reports and plots are not exercised by any test or example, and lack declared dependencies | Both | Ran (dry run only) | 6 |

## 4. Phases

**Phase 0. Baseline (done).** Branch `dev`, commit identity, and push.

**Phase 1. Package skeleton and annotation input.**
- Create the `retrodetector` package and command-line entry point. Move existing logic in one stage at a time, and compare evidence rows against the legacy scripts on fixtures.
- Annotation preparation from genome FASTA plus GTF or GFF3: transcript-to-gene table, strand-aware exon intervals, derived spliced sequences, and validation before any output is written.
- Explicit evidence schema: molecule, mate, read group, transcript, evidence class, and origin as separate fields.
- Housekeeping: `.gitignore`, remove built HTML and dead scripts, move manuscript-only analysis out of the tool, continuous integration with lint and tests, and add the insertion expected-failure test.

**Phase 2. Simulation harness.**
- Diploid truth manifests with both alleles and exact junctions.
- Event classes: reference-present, homozygous and heterozygous non-reference, both strands, 5' and 3' truncation, near-parent, repeat-flanked, multiple copies per parent, paralogs, and chimeras.
- Negative controls: parent only, intron-bearing DNA duplication, intron deletion at the parent, close paralog, and cDNA contamination.
- Copies that have diverged from their parent, at several levels of identity. Run 003 showed that a mapping preset can lose reads that differ from the transcript, and the first simulations could not show it, because their copies are identical to their parents. Done (`--diverged-copies`, and `--diverged-indels` for insertions and deletions inside a copy).
- For short reads, asked for by the review agent on 10 December 2026: a gene alone with an intact short intron that one mate can read through, on either side of the allowance of ten inserted bases, and a close paralog that shares the flanks of a junction, in a sample with a true copy. Not simulated yet.
- Small cases run in continuous integration. Large cases run on the HPC.

**Phase 3. Fix evidence loss.**
- Replace the parent veto with evidence categories: intact parent, parent alignment consistent with intron loss, ambiguous, and distant insertion. Started for long reads: `genome-evidence` gives every supporting read one of five categories from its genome alignment (`parent_with_intron`, `parent_without_intron`, `elsewhere`, `unclear`, `not_aligned`), and only the first does not count. Still to do: a run on a whole real sample (run specification 006), and the workflow. For paired short reads the package has no parent filter and, in the one simulation so far, needs none (`docs/dev/benchmarks/short_read_genome_evidence/`). Still to do there: the cases that the simulation lacks (below, Phase 2), pairs whose fragment spans a junction while no mate crosses it by 10 bases, as a separate kind of evidence that is reported apart from the direct molecules, and real short reads.
- Reconstruct each molecule once across primary and supplementary records, identify transcript evidence and left and right flanks separately, and emit breakpoint records.
- Turn parent proximity into an annotation instead of a filter.
- Count aligned query bases on each side of a junction.
- Make read assignment deterministic and keep tied explanations.
- Estimate fragment size per library, with an override.

**Phase 4. BAM and CRAM input, and scale.**
- Input contract: matching reference, `@SQ` dictionary, read groups, full sequence for each read, and supplementary records. `MC`, `SA`, `XA`, and `AS` become optional because the tool recomputes what it needs.
- Candidate-first path, measured against the full transcriptome pass on the same molecules.
- Single-pass interval join to replace the per-transcript loop.

**Phase 5. HPC runs (implementation agent, from written run specifications).**
1. Legacy baseline on the public fly example, with versions, checksums, wall time, memory, and scratch recorded.
2. Replay the same alignments with `ms` and with `AS`, and report rank changes and read reassignment.
3. Aligner matrix on the simulation suite and on the Phase 6 truth sets, once those exist: bwa 0.7.17 legacy and default, bwa 0.7.19, bwa-mem2, and minibwa for short reads. minimap2 2.24 legacy and 2.31 with per-technology presets for long reads.
4. Human-scale resource measurements.

**Phase 6. Truth sets and accuracy.**
- **Fly, parent detection.** PCR-confirmed line and gene pairs from Tan et al. 2016, matched to public DGRP short reads. Every one of the nine lines has paired Illumina reads in the DGRP study at ENA (SRP000694), mostly pairs of 45 to 75 bases, and six of the nine lines have about 16x to 19x of them (read, from Table S1 and the ENA run table). **Recommended by the review agent on 10 December 2026, and not decided:** the nine lines as the primary short-read test, in one frozen run, with the pool of 250-base pairs as a separate question. Ten molecules as the primary cutoff, with the counts below it published and a secondary table at two and five. The scoring rule, the runs, the eligible junctions, and the probe for short reads fixed before any result is looked at, so that the result can be reported as held out. Nothing of RetroDetector has been run on these lines.
- **Fly, non-reference placement.** A4-specific copies in the A4 x ISO1 F1 HiFi run, with truth built from the published A4 assembly by a method independent of RetroDetector.
- **Design of the first truth set.** Fly first (Rhyker, 7 December 2026). The design after the review agent's reviews is `docs/dev/truth-sets/DESIGN.md`. The review agent supports it, and Rhyker confirmed it on 8 December 2026. Its two main rules: a copy in a strain assembly predicts that the F1 inherited it and does not show it, and a search that finds nothing leaves a junction unknown.
- **Status.** Two scripts, run on simulated genomes only. `docs/dev/truth-sets/assembly_junctions.py` reports where an assembly holds each junction with and without its intron. On ten held-out seeds it found every junction of copies at 85% identity and above, 330 of 333 at 80%, and 294 of 315 at 75%, and reported nothing wrong. `docs/dev/truth-sets/locus_alleles.py` says what another assembly holds at each such place: the place too, an empty site, the introns, or unknown. It asks that the size between the flanks, the sequence there, and the junction rows of the other assembly agree, and it calls a site empty only when the other assembly is the first one with exactly the place left out. On ten further held-out seeds, the 977 places for which it stated something were all right in state and in place, and 423 were unknown, because a flank lay at the end of a short simulated contig or did not lie once in the genome.
- **First run on real assemblies (run 004, done, report in pull request 22).** Release 6, a newer ISO1 assembly, and two A4 assemblies. On the annotated assembly, 99.58% of 154,743 junctions came out with their intron at their gene. 530 of the 651 others lie next to an exon of fewer than 20 bases, which an aligner cannot place by itself. `-k 13 -w 5` gave nearly the same control as `-k 11 -w 3` (99.575% against 99.579%) at less than a hundredth of the CPU time. Most places are repeats or gene families: five groups of genes hold 59% to 76% of them. Between ISO1 and A4, no coding-gene place came out with an empty site in the other strain, so this F1 gives no recall for coding retrocopies private to one parent. 31 places of A4 have joined exons where ISO1 has an annotated intron, 21 of them with introns of three recurring lengths, which suggests insertions in ISO1 and is not verified.
- **After run 004 (Rhyker, 9 December 2026).** Junctions next to an exon of fewer than 20 bases are set aside in both scripts, with their rows kept and every count given with and without them. The junction table of `prepare-annotation` and the tables of `junction-evidence` carry the two exon lengths, and nothing is left out of the read evidence for them. Three benchmark questions are kept apart: copies shared by the assemblies, two classes of candidate structural contrast between the parents that still have to be verified, and coding retrocopies private to one parent, which stay in simulation. Run specification 005 for what run 004 leaves open is `docs/dev/run-specs/005-short-exons-strata-and-follow-ups.md`. It reuses the alignments of run 004. After its review (9 December 2026) every step counts with the same evidence as the comparison of the assemblies: the alleles table lists the rows that were counted and the stretch they were counted in, and the steps that follow read them from there. The protocol for a fresh agent to curate the Bai et al. panel without sight of any result is `docs/dev/truth-sets/bai-panel-curation-protocol.md`.
- **Run 005 (done, report in `docs/dev/run-reports/005/`).** The control by exon length: with 20 bases for every exon, 664 junctions are set aside and 121 of the others are not right. The rule set 62 to 64 places aside in each table and changed no other place. The comparison identified no high-confidence parent-private coding retrocopy, and the many unknown places limit any claim that there is none. The 31 places of A4 with joined exons where Release 6 has an annotated intron are reference intron intervals with strong matches to transposable-element sequence. Which strain changed is open, so that contrast stays provisional.
- **Short exons since 10 December 2026.** An internal exon is short below 22 bases and a terminal exon below 20, each exon of a junction asked by its own kind. On the control of run 005 that sets aside 892 junctions and leaves 93 that are not right (81 with `-k 13 -w 5`), which is what 22 for every exon leaves while setting aside 90 junctions more, all of them right. One annotation of one reference, chosen without the Bai et al. panel. The earlier runs stay as made: run 004 set nothing aside, and run 005 was the first to, with 20 bases for every exon. To make either again, use its revision (`bcfa2d1` and `1c97213`).
- **The Bai et al. panel, version one (`docs/dev/truth-sets/bai-panel-curation/`).** Curated by a fresh agent from the protocol, frozen with checksums, and checked by the review agent. Of 97 entries, 65 are verified, 13 are ambiguous, 19 are not assessable, and zero were classified as `intron_present`. Entry 36 is verified because one junction is joined and passes its control, while a second junction keeps an intron of 57 bases. It has been compared with nothing yet. Before the comparison, the rule for matching an entry to a place or a call is written and reviewed.
- **Human.** HG002, with the processed-pseudogene catalogue from Feng and Li 2021.
- Freeze each truth table before looking at calls, hold out samples, and report denominators and the unresolved fraction.
- The Rech et al. Raleigh strains are set aside as truth for now. The review agent found only one of the eight in Tan's discovery set and none among the PCR-confirmed pairs.

**Phase 7. Comparison, docs, release, and manuscript.**
- Compare with sideRETRO (short reads) and an assembly-based approach on the same data, after a literature check for newer tools.
- Rewrite docs for the package, tag a release with a DOI, and limit claims to what the held-out evaluation supports.

## 5. Roles and working rules

| Who | Role |
|---|---|
| Rhyker | Decisions, co-author communication, and merges into `dev` and `main` |
| Claude | Implementation on feature branches, run specifications, and plan upkeep |
| Review agent | Independent review of each change before merge, and truth-table curation checks |
| HPC implementation agent | Heavy runs from written specifications, returning results and logs |

- All work lands on `dev` through reviewed feature branches. `main` moves only at release points.
- One writer per checkout at a time. Each agent should work from its own clone where possible.
- Every claim in a report is labeled as ran, read, inferred, or proposed.

## 6. Open items

1. **`ms` versus `AS`.** Rhyker to recall whether the original column choice was deliberate. The HPC replay will show how much it matters.
2. **Claims not yet independently verified by Claude.** All come from the review agent with sources cited: the meaning of the four legacy `bwa mem` options, minibwa v0.7 not being flag-compatible with that command, HG002 being among Feng and Li's samples, and the `SRR10238607` to BioSample link. The ten Tan et al. PCR pairs and their line numbers are checked (Claude, 10 December 2026, from the supplemental tables: Table S4 has the ten pairs, and all nine lines are among the 40 of Table S1).
3. **Reference-present copies.** These could be annotated once per reference by aligning spliced transcripts to the genome, with reads used only to confirm presence and genotype. This is a proposal to evaluate in Phase 4.
4. **Co-authors.** Scope and authorship to be confirmed by Rhyker.
5. **Truth set design.** Confirmed by Rhyker on 8 December 2026, with the three points of its last section decided, three more on 9 December 2026 after run 004, and three on 10 December 2026 after run 005 and the curation. The rule for matching an entry of the Bai et al. panel to a place or a call is written and in review (`docs/dev/truth-sets/bai-panel-matching.md`, with the fixed script `bai_panel_match.py`), and run specification 007 asks the cluster agent for the places of the fly assemblies with the rule of 22 and 20 bases and for the first comparison. Open: the review of the rule, the run, and the checks that run 005 left for a later run (an independent check of junctions for which nothing was found, a blind sample of the places that only one seed setting finds, and masks).
6. **Held-out real data.** The Bai et al. panel is development data for the detector from now on. What a manuscript can claim as held out is open: the pairs of Tan et al., or HG002 with the catalogue of Feng and Li. The review agent advised against putting a part of the panel aside, since 65 verified entries leave too few.
