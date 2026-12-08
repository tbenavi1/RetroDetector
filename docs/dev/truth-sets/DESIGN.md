# Design of the first truth set

**Status: proposed, 7 December 2026. Rhyker has not confirmed it yet.** No run on a real assembly is specified until he has.

This records the design after the review agent's review of the proposal (`Claude outputs/RetroDetector truth set proposal review 2026-12-07.md` on Rhyker's computer). Rhyker chose the fly as the first truth set on 7 December 2026. Everything else here is the proposal with the review's changes.

Labels, as in the plan: **ran** means run here, **read** means read in a source, and **proposed** means not done.

## 1. What the truth set is for

The mapping settings for minimap2 and bwa mem are to be chosen against a truth that does not come from RetroDetector's own reads. The truth set answers one question for each annotated junction: where does a given genome hold this junction without its intron?

Three observations are kept apart, because each can be true without the others:

1. **Exon adjacency at a place.** Two exons of a transcript lie side by side on an assembly.
2. **Source gene.** Which gene, or which family of genes, the copy came from.
3. **Mechanism.** That the copy arose by retroposition. An intron can also be lost at the gene itself, and a gene can be duplicated as DNA.

The truth set states the first, stores what is known about the second, and does not state the third.

## 2. Sample, assemblies, and reads

All accessions in this section are **read** from the review, which checked NCBI and ENA metadata. They are checked again when the run specification is written.

| Role | What | Accession |
|---|---|---|
| Caller reference and annotation coordinates | ISO1 Release 6 | `GCF_000001215.4` |
| A4 strain, primary | Shukla HiFi A4 | `GCA_042606465.1` |
| ISO1 strain | Shukla HiFi ISO-1 | `GCA_042606445.1` |
| A4 strain, cross-check | Chakraborty A4 | `GCA_002300595.1` |
| Evaluated long reads | F1 HiFi, run 001 and run 003 | `SRR10238607` |
| Long reads for a blinded check | F1 CLR, same BioSample | `SRR9969843` |
| Short reads, first | A4, PCR-free 2 x 150 | `SRR29479670` |
| Short reads, control | ISO1, same study | `SRR29479671` |
| Short reads, second stock | Older A4 founder | `SRR457665`, `SRR457666`, `SRR457707` |

Facts that shape the rules (**read**):

- The F1 is female, with an A4 mother and an ISO1 father. The exact parents were not sequenced. Y is masked for this sample.
- Both HiFi assemblies and the A4 short reads came from males.
- The newer A4 assembly was scaffolded against the newer ISO1 assembly. So a scaffold join is not evidence that two places are the same locus.
- The F1 BioSample has PacBio runs only. There are no short reads of the F1.
- The A4 short reads were also used by their study to assess the A4 assembly. This goes into the provenance.

## 3. Records

Three linked tables, the same for fly and human.

**Junction.** Annotation release, gene, transcript IDs that share the junction, strand, coordinates, and the candidate parent family. Junctions shared by isoforms are stored once per parent interval and strand, with every transcript ID kept. There is an entry for every assessed junction, also when no place was found.

**Locus allele.** Assembly, haplotype or strain, contig interval, the two oriented flanks or the breakpoint of the empty site, synteny, and a quality mask. One junction can have several, for two haplotypes and for several insertions.

**Evidence.** Sample, method, source accession, whether it is independent of the evaluated reads, confidence, a reason code, and the version of the benchmark.

The coordinate convention is declared in the file header: 1-based, inclusive, as in the junction table of `prepare-annotation`.

## 4. Rules

**Presence.** A junction is present without its intron at a place when both exon ends align there in order and orientation, with the thresholds of section 5. An alignment that crosses the junction in the transcript is not enough, because a spliced alignment crosses it at the gene too.

**Absence.** A search that finds nothing leaves the junction **unknown**. Absence is stated only at a known candidate site, when two unique flanks are joined across a well-assembled empty allele, and only for that site. Another copy of the same parent elsewhere stays possible. Gaps, contig ends, repeats, likely collapse, and conflicts between assemblies get reason codes.

**The F1.** A copy in a strain assembly predicts that the F1 inherited it. It does not show it. The assembly observation, the predicted F1 state, and evidence from the sample are three columns. An example is "A4 occupied, ISO1 empty, predicted one copy in the F1". When either site is unresolved the predicted state is left open.

**The same locus in two assemblies.** Matched by both unique flanks and their order along a continuous contig. A coordinate, a distance from the parent, or a scaffold join does not match loci. Presence in Release 6, in A4, and in ISO1 are three columns.

**Parents.** All plausible parents are stored with their score margins. A single parent is named only when sequence that tells the candidates apart supports it. Otherwise the event is scored at the level of the family, and exact-parent accuracy is reported on the part that can be resolved.

**Scoring.** Short reads are scored per junction and parent. Long-read placement needs a one-to-one match to the insertion locus. When a parent has a reference copy and a further copy, a correct parent call is no evidence that the further copy was found.

**Denominators.** Sensitivity is reported on independently supported positives. False positives are reported among tested empty sites. The number of cases that cannot be assessed is always reported. Junctions for which nothing was found are not counted as negatives.

## 5. Thresholds

What must be observed follows from the question. The numbers are trial settings, chosen on simulated genomes (**ran**, `docs/dev/benchmarks/truth_alignment_settings.py`).

| Setting | Trial value | What the simulation showed |
|---|---|---|
| Seeds of the alignment | `-k 9 -w 3` | The default seeds of the splice preset miss junctions of copies at 90% identity and below. `-k 11 -w 3` misses some at 80% once the copies have insertions and deletions. |
| Aligned bases per side | 20 of 30 | 30 loses most junctions of diverged copies with insertions and deletions (99 of 285 found at an indel share of 0.4). 10 finds no more than 20. |
| Largest gap that is no intron | 10 | 3 loses a few junctions next to a deletion. 0 is unusable, because any small deletion near the junction then counts as a gap. |
| Lowest identity of a flank | 0.5 | Every true junction in seeds 11 to 15 and 21 to 40 had at least 0.55. 0.7 loses junctions of copies at 80% and 75%. |
| Largest shift of the gap | 10 bases | The largest shift seen was 6. Without the rule, an intron that the aligner placed 2 or 3 bases to the side was reported as missing at the gene itself. |

Identity is measured with insertions and deletions counted. It measures divergence. It does not date a copy.

A junction whose annotated intron is no longer than the allowed gap is marked, because a small gap cannot show that such an intron is missing. Both exon lengths are in the table, so that short exons can be judged.

## 6. Freeze and split

Before any call is scored, these are frozen with a checksum: the candidate set, the rules of adjudication, the masks, the primary thresholds, and the split into a development part and a held-out part. All isoforms, copies, and competing paralogs of one family go into the same part. Mapping settings are tuned on the development part only. Final performance is reported on the held-out part or on an independent line.

The CLR run of the same F1 is reserved for a blinded check of a panel that is chosen before looking: unique occupied and empty flanks, with support, contradiction, or insufficient coverage recorded in a separate versioned column. Disagreements with the frozen benchmark are published.

## 7. Independence

Sharing the annotation with the caller is appropriate, since the claim is about annotated junctions. The search method should not be the caller's. Two additions (**proposed**):

- An independent nucleotide search of the joined exon ends against both assemblies, with local realignment to the candidate sequence and to the alternative that keeps the intron. It is applied to a sample of no-hits chosen in advance, and to positives and disagreements.
- External positives: the 97 candidate retrogenes of Bai et al., remapped to Release 6, with the junction and flanks verified. They are biased toward copies that kept their coding sequence. miniprot serves as supporting evidence for coding exons.

The PCR-supported events of Tan et al. stay reserved for the DGRP lines they were tested in.

## 8. Run 003 groups

The groups of run 003 are kept as a named retrospective analysis: the 542 junctions with a distant cluster, the 370 of them that lost all support under `map-hifi`, and the 45 apparent intron losses at the parent. They are candidates. They are not used as labels, and they are not used to choose thresholds, because that would bias the comparison of presets they came from.

## 9. Acceptance check before a run on real assemblies

The review asks that the discovery script be given only the annotation, the reference, and the simulated haplotype assemblies, and that a separate scorer opens the simulation's own truth afterward. That is how the tests and the benchmark work (**ran**): `tests/assembly_truth.py` gives `assembly_junctions.py` the junction table and the alignments, and compares its output with the simulation afterward.

| Check | Status |
|---|---|
| An ectopic copy is told apart from an intron lost at the parent | **Partly.** On the annotated assembly the script says which alignments lie at the gene. On any other assembly the two are told apart by the rest of the alignment, which holds the gene's other introns. That fails for a gene with one intron. Matching the locus by its flanks is not built. |
| The junctions of a truncated copy are the right ones | **Yes.** |
| Two insertions of one parent are two places | **Yes.** |
| Unknown when a needed flank is missing | **Partly.** A junction with one exon end missing gets no row, a line of zeros in the per-junction table, and a count in the summary. Genomic flanks of a locus are not built. |
| Misses published by identity band | **Yes**, in three tables. |
| Held-out fixtures | **Yes.** Seeds 41 to 50 were run once, after the last change of the script. |

Results at the trial settings, as junctions found of those the simulation holds, summed over the reference and both haplotypes:

| Seeds | Role | 99% to 85% | 80% | 75% | Exact copies | With intron | Wrong rows | Unresolved rows |
|---|---|---|---|---|---|---|---|---|
| 11 to 15 | Used to choose the settings | 531 of 531 | 162 of 162 | 162 of 162 | 918 of 918 | 3,867 of 3,867 | 0 | 0 |
| 21 to 40 | Led to three changes of the script | 2,547 of 2,547 | 642 of 648 | 624 of 639 | 2,907 of 2,907 | 14,700 of 14,703 | 3 | 3 |
| 41 to 50 | Held out | 1,242 of 1,242 | 252 of 261 | 207 of 216 | 1,464 of 1,464 | 7,269 of 7,269 | 0 | 0 |

Each row adds up three shares of insertions and deletions (0, 0.2, and 0.4 of the differences).

What the later seeds showed, and what was done:

- **An intron placed beside the junction** (seeds 22 and 23). The aligner moved an intron 2 or 3 bases to where the sequence looked more like a splice site, at the price of mismatches. The script read that as a junction without its intron at the gene itself. This would have been a false positive of the truth set. Fixed with the shift rule.
- **An alignment that runs on past the end of a copy** into sequence that only resembles the transcript (seed 28, and seed 11 when only 10 aligned bases are asked for). It was reported as a junction that the copy does not hold. Two rules now keep it out: a flank needs a minimum identity, and a flank ends at a large skip that belongs to no junction.
- **Exons of the gene joined with a nearby copy** (seeds 21 and 40). The aligner chained exons at the gene with a truncated copy 9,000 and 58,000 bases away on the same strand. A flank now ends at such a jump, so the copy's junction is still found. In seed 21 one junction at the gene is left `other_gap`, and its row with the intron is missing. This is not fixed.
- **An intron split in two** (seed 34). Fixed by adding the pieces up.
- **A junction found 4 bases to the side** in a copy at 75% with insertions and deletions (seed 37). The comparison allows 3 bases, so this counts as one miss and one wrong row in each assembly. Not changed.
- **Whole copies not found.** Every miss in the held-out seeds, and every other miss at 80% and 75% but the one just named, is a copy for which the aligner reported no alignment at all. They were transcripts of 281 to 905 bases, at 71% to 82% identity as simulated. This is the floor of the search with these seeds of the alignment.

What the simulation cannot show: the simulated genome is random sequence with no repeats and no gene families. Time, memory, the number of chains with `-k 9 -w 3 -P`, and the number of paralogous hits have to be measured on the real assemblies.

## 10. Not built yet

1. Joining the tables of two assemblies into locus alleles, with flanks, synteny, and reason codes. This is the step that turns "no place found" into "empty site" or "unknown".
2. Storing all plausible parents of a place, and scoring at the level of the family.
3. The independent nucleotide search of section 7.
4. The run specification for the real assemblies. It follows this design once Rhyker has confirmed it.

## 11. For Rhyker to decide

1. Whether this design stands, with the two rule changes of the review: a strain assembly predicts the F1, and a no-hit is unknown.
2. Whether the older A4 assembly and the older A4 short reads are in the first run, or held for a second.
3. Whether the Bai et al. retrogenes are added as external positives in the first version.
