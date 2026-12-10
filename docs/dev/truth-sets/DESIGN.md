# Design of the first truth set

**Status: confirmed by Rhyker on 8 December 2026**, with the review agent's answers to the three points of section 12. Loci can be matched between assemblies (section 10), and run specification 004 is the first run of the two scripts on real assemblies.

This records the design after two reviews by the review agent, both on Rhyker's computer under `Claude outputs/`: the review of the proposal (`RetroDetector truth set proposal review 2026-12-07.md`), and the review of pull requests 15 to 19 (`RetroDetector PR15 through PR19 review and truth set decisions.md`), which supports the design and answers the three points of section 12. Rhyker chose the fly as the first truth set on 7 December 2026. Everything else here is the proposal with the reviews' changes.

Labels, as in the plan: **ran** means run here, **read** means read in a source, and **proposed** means not done.

## 1. What the truth set is for

The mapping settings for minimap2 and bwa mem are to be chosen against a truth that does not come from RetroDetector's own reads. The truth set answers one question for each annotated junction: where does a given genome hold this junction without its intron?

Three observations are kept apart, because each can be true without the others:

1. **Exon adjacency at a place.** Two exons of a transcript lie side by side on an assembly.
2. **Source gene.** Which gene, or which family of genes, the copy came from.
3. **Mechanism.** That the copy arose by retroposition. An intron can also be lost at the gene itself, and a gene can be duplicated as DNA.

The truth set states the first, stores what is known about the second, and does not state the third.

## 2. Sample, assemblies, and reads

All accessions in this section are **read** from the review, which checked NCBI and ENA metadata. They could not be checked again when run specification 004 was written, so that specification has the cluster agent check each assembly report before anything else.

| Role | What | Accession |
|---|---|---|
| Caller reference and annotation coordinates | ISO1 Release 6 | `GCF_000001215.4` |
| A4 strain, primary | Shukla HiFi A4 | `GCA_042606465.1` |
| ISO1 strain | Shukla HiFi ISO-1 | `GCA_042606445.1` |
| A4 strain, cross-check on a panel chosen in advance | Chakraborty A4 | `GCA_002300595.1` |
| Evaluated long reads | F1 HiFi, run 001 and run 003 | `SRR10238607` |
| Long reads for a blinded check | F1 CLR, same BioSample | `SRR9969843` |
| Short reads, first | A4, PCR-free 2 x 150 | `SRR29479670` |
| Short reads, control | ISO1, same study | `SRR29479671` |
| Short reads, second stock, in a second run | Older A4 founder | `SRR457665`, `SRR457666`, `SRR457707` |

Facts that shape the rules (**read**):

- The F1 is female, with an A4 mother and an ISO1 father. The exact parents were not sequenced. Y is masked for this sample.
- Both HiFi assemblies and the A4 short reads came from males. The older A4 assembly came from a female, so it has no counterpart for a Y-linked place (**read**, from the review agent's check of NCBI on 8 December 2026).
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
| Seeds of the alignment | `-k 9 -w 3` | The default seeds of the splice preset miss junctions of copies at 90% identity and below. On seeds 11 to 15, `-k 11 -w 3` finds as many as `-k 9 -w 3`. Which of the two a real genome allows depends on time and on the number of chains, and neither is measured. |
| Aligned bases per side | 20 of 30 | 30 loses most junctions of diverged copies with insertions and deletions (102 of 285 found at an indel share of 0.4). 10 finds no more than 20. |
| Aligned bases in each exon at the junction | The same share, so 4 of 5 for a 5-base exon | Without it, an alignment that leaves a short exon out shows both of its junctions without their introns. From a constructed case of the review agent. The simulated exons are too long to test it. |
| Largest gap that is no intron | 10 | 3 loses a few junctions next to a deletion. 0 is unusable, because any small deletion near the junction then counts as a gap. |
| Lowest identity of a flank | 0.6 | Flank bases beyond a jump of the alignment count against it. With 0.5, an alignment that ran on past the end of a truncated copy was reported as one more junction of that copy in 2 of 50 seeds. In those seeds 18 of 1,620 true junctions of copies at 75% had a flank under 0.6, and none at 80% and above. 0.7 loses junctions of copies at 80% and 75%. |
| Shortest exon next to a junction that is counted | 20 bases | From run 004, on a real genome. See "Short exons" below. |
| Largest shift of the gap | 10 bases | The largest shift seen was 6. Without the rule, an intron that the aligner placed 2 or 3 bases to the side was reported as missing at the gene itself. |

Identity is measured with insertions and deletions counted. It measures divergence. It does not date a copy.

A junction whose annotated intron is no longer than the allowed gap gets a state of its own, `uninformative`, because a small gap cannot show that such an intron is missing. It is counted apart in the rows, in the table per junction, and in the summary.

**Short exons.** Run 004 aligned the fly transcripts to the assembly they are annotated on, where every junction should come out with its intron at its gene (**ran**, by the cluster agent, and its counts recomputed from the committed tables). 651 of 154,743 junctions did not. 530 of the 651 lie next to an exon of fewer than 20 bases, and only 664 junctions have such an exon. The aligner cannot place a few bases by themselves. It leaves them out, or it lays them directly beside a neighboring exon, inside the intron. One junction of the short exon then shows no gap, and the gene looks as if it had lost an intron. 117 of the 139 junctions reported without their intron at their own gene are of this kind. The same error is made in every assembly, so such a place also comes out as shared between assemblies.

The rule, as the review agent recommended (9 December 2026): a junction with an exon of fewer than 20 bases on either side is **set aside**. Its rows are written as the alignment shows them, with `set_aside` filled, and with whether the short exon is an internal one or the first or last of the transcript. A row that is set aside is not evidence for a copy and not evidence against one. A place is made by the rows that are not set aside, and by those alone: its ends, its flanks, and its strand come from them. A place of which every junction is set aside is still compared, and marked, and is in none of the counts that leave such places out. Whether a junction is set aside follows from the annotation alone, so it is the same junction in every assembly and does not depend on whether a row is right.

The length of 20 was fixed from that one observation, before anything else was looked at. It was provisional (review agent, 9 December 2026): run 005 was to report, by exon length and for internal and terminal exons apart, how many junctions there are and how many come out wrong.

**After run 005 (10 December 2026): 22 bases for an internal exon, 20 for a terminal one.** Run 005 counted it (**ran**, by the cluster agent, recounted from the committed tables). With 20 for every exon, 664 junctions are set aside and 121 of the others are not right. Among the junctions whose shorter exon has 20 or 21 bases, those at an internal exon were not right 28 times in 228, and those at a terminal exon never in 90. Each exon of a junction is now asked by its own kind. Counted that way with the function of the junction script (**ran**, `docs/dev/benchmarks/short_exon_rules.py`, on the tables of run 005), the rule sets aside 892 junctions and leaves 93 that are not right, the same 93 that 22 for every exon leaves while setting aside 982. With `-k 13 -w 5` it leaves 81. The review agent recommended the rule as the next one to validate, and Rhyker decided it. It rests on one annotation of one reference, which both seed settings share, and it was chosen without the Bai et al. panel. The earlier runs stay as they were made. Run 004 set nothing aside: it found the problem and counted these junctions after the fact, and its places hold their evidence. Run 005 was the first to set junctions aside, with 20 for every exon. `--short-exon 20` alone still gives that rule, since one length given alone holds for every exon. To make either run again, its revision is the safe way: `bcfa2d1` for run 004 and `1c97213` for run 005, because the recipe of run 005 takes the default of the checkout.

A constructed case suggests that 20 is not a sharp edge (**ran**, `docs/dev/benchmarks/short_exons.py`, mappy 2.31). One gene with an exon of a given length between two exons of 200 bases, in random sequence, 40 genomes for each line. The table counts the genomes in which both junctions came out with their intron at exactly the two bases where it was put, on the right strand, with `-k 11 -w 3`:

| Length of the exon | 12 | 16 | 18 | 19 | 20 | 21 | 22 | 24 | 26 | 28 | 30 | 40 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Introns of 50 to 150 bases, GTAAGT and TTTTCTTTTCAG at their ends | 0 | 4 | 16 | 26 | 35 | 34 | 37 | 39 | 39 | 40 | 40 | 40 |
| The same introns with GT and AG only | 0 | 0 | 0 | 1 | 5 | 12 | 18 | 29 | 38 | 37 | 40 | 40 |
| Introns of 300 to 900 bases, GTAAGT and TTTTCTTTTCAG | 0 | 5 | 18 | 25 | 33 | 34 | 37 | 39 | 40 | 40 | 40 | 40 |
| The same introns with GT and AG only | 0 | 0 | 0 | 5 | 5 | 14 | 14 | 32 | 38 | 37 | 39 | 40 |

What this supports, and no more: in these runs, the outcome moved with the length of the exon between about 16 and 28 bases, and with the 14 bases at the ends of the introns, which are all that differs between a line and the one below it. `-k 13 -w 5` gave the same counts on every line. Whenever both junctions had a row with an intron, both were exact. It is one design of 40 genomes a line, in random sequence, and says nothing about how often any of this occurs in an annotation. In run 004, exons of 20 to 29 bases account for 30 more of the 651 junctions, and how many junctions have such an exon was not counted. `--short-exon` changes the length, and the two exon lengths are on every row, so another length needs no new alignment.

For reads, nothing has been measured. `prepare-annotation` writes the two exon lengths into the junction table and `junction-evidence` copies them into its tables, so that read evidence can be looked at by exon length. No row is left out and no call is changed for them.

## 6. Freeze and split

Before any call is scored, these are frozen with a checksum: the candidate set, the rules of adjudication, the masks, the primary thresholds, and the split into a development part and a held-out part. All isoforms, copies, and competing paralogs of one family go into the same part. Mapping settings are tuned on the development part only. Final performance is reported on the held-out part or on an independent line.

The CLR run of the same F1 is reserved for a blinded check of a panel that is chosen before looking: unique occupied and empty flanks, with support, contradiction, or insufficient coverage recorded in a separate versioned column. Disagreements with the frozen benchmark are published.

## 7. Independence

Sharing the annotation with the caller is appropriate, since the claim is about annotated junctions. The search method should not be the caller's. Two additions (**proposed**):

- An independent nucleotide search of the joined exon ends against both assemblies, with local realignment to the candidate sequence and to the alternative that keeps the intron. It is applied to a sample of no-hits chosen in advance, and to positives and disagreements.
- External candidates: all 97 candidate retrogenes of Bai et al., as a panel that is frozen with its original IDs and an outcome for every entry. An entry becomes a positive that can be scored only after its Release 6 locus, its mapped parent, its annotated junction, and its flanks are verified. The numbers verified, ambiguous, and not assessable are published next to recovery among the verified ones. The panel is biased toward functional copies that kept their coding sequence, so recovery on it describes that subset. It has no part in choosing the settings of the assembly truth method. For the detector it is development data since 10 December 2026, as a whole and without a split (decision 9 in section 12). miniprot serves as supporting evidence for coding exons.
- The older A4 assembly is used in the first run on a panel chosen in advance: difficult or discordant sites, and a sample of concordant ones. Disagreement and a flank that cannot be assessed are recorded. It shares stock history with the newer assembly, so agreement corroborates and does not prove that the F1 inherited a copy.

The PCR-supported events of Tan et al. stay reserved for the DGRP lines they were tested in.

## 8. Run 003 groups

The groups of run 003 are kept as a named retrospective analysis: the 542 junctions with a distant cluster, the 370 of them that lost all support under `map-hifi`, and the 45 apparent intron losses at the parent. They are candidates. They are not used as labels, and they are not used to choose thresholds, because that would bias the comparison of presets they came from.

## 9. Acceptance check before a run on real assemblies

The review asks that the discovery script be given only the annotation, the reference, and the simulated haplotype assemblies, and that a separate scorer opens the simulation's own truth afterward. That is how the tests and the benchmark work (**ran**): `tests/assembly_truth.py` gives `assembly_junctions.py` the junction table and the alignments, and compares its output with the simulation afterward.

| Check | Status |
|---|---|
| An ectopic copy is told apart from an intron lost at the parent | **Yes**, by the flanks (section 10). The test deletes the only intron of a gene from the reference: the alignment shows one junction without its intron and nothing else, as for a copy, and the flanks place it at the annotated gene with the intron between them. |
| The junctions of a truncated copy are the right ones | **Yes.** |
| Two insertions of one parent are two places | **Yes.** |
| Unknown when a needed flank is missing | **Yes.** A junction with one exon end missing, or next to an exon that is not aligned, gets no row and a line of zeros in the per-junction table. A place whose flank lies at a contig end, holds a gap, cannot be placed, or can be placed twice is `unknown`, with the reason, and so is a place with an N between its flanks in either assembly. |
| Misses published by identity band | **Yes**, in three tables. |
| Held-out fixtures | **Yes.** Seeds 71 to 80 were run once after the last change of the junction script, and seeds 101 to 110 once after the last change of the locus script. The junction script changed once more after its held-out seeds, in which of several alignments of one junction gives the row, and in keeping rows on the two strands apart. Its three tables came out the same, byte for byte. |

Results at the trial settings, as junctions found of those the simulation holds, summed over the reference and both haplotypes and over three shares of insertions and deletions (0, 0.2, and 0.4 of the changes). "Found" is within 3 bases of where the simulation holds the junction. Rows and expected junctions are matched one to one.

| Seeds | Role | 99% to 85% | 80% | 75% | Found 4 to 10 bases aside | Exact copies | With intron | Wrong rows | Unresolved rows |
|---|---|---|---|---|---|---|---|---|---|
| 11 to 15 | Used to choose the settings | 531 of 531 | 159 of 162 | 162 of 162 | 3 | 918 of 918 | 3,867 of 3,867 | 0 | 0 |
| 21 to 70 | Run while the script was being changed | 6,126 of 6,129 | 1,647 of 1,665 | 1,440 of 1,521 | 9 | 7,152 of 7,152 | 37,230 of 37,233 | 0 | 0 |
| 71 to 80 | Held out, run once after the last change | 1,197 of 1,197 | 330 of 333 | 294 of 315 | 0 | 1,470 of 1,470 | 7,485 of 7,485 | 0 | 0 |

In the held-out seeds every miss is at 80% or 75%: 3 of 333 and 21 of 315 junctions. In seed 80 a copy with one junction is not found at all. In the others, one or two junctions of a copy are missing and the rest of the copy is found. The cause of each was not looked up.

**Two earlier versions.** Seeds 41 to 50 were held out for the version at commit `9262b5c`: 1,242 of 1,242 at 99% to 85%, 252 of 261 at 80%, 207 of 216 at 75%, and no wrong row. Seeds 51 to 60 were held out for the version at `74bcf8f`, after the second review: 1,248 of 1,251, 378 of 378, 324 of 333, and no wrong row. Those numbers belong to those versions. Each time the script, the simulator, or the comparison changed afterward, the seeds joined the later seeds and fresh ones were held out.

What the later seeds showed, and what was done:

- **An intron placed beside the junction** (seeds 22 and 23). The aligner moved an intron 2 or 3 bases to where the sequence looked more like a splice site, at the price of mismatches. The script read that as a junction without its intron at the gene itself. This would have been a false positive of the truth set. Fixed with the shift rule.
- **An alignment that runs on past the end of a copy** into sequence that only resembles the transcript (seed 28, and seed 11 when only 10 aligned bases are asked for). It was reported as a junction that the copy does not hold. Two rules now keep it out: a flank needs a minimum identity, and a flank ends at a large skip that belongs to no junction.
- **Exons of the gene joined with a nearby copy** (seeds 21 and 40). The aligner chained exons at the gene with a truncated copy 9,000 and 58,000 bases away on the same strand. A flank now ends at such a jump, so the copy's junction is still found. In seed 21 one junction at the gene gets no row, so its row with the intron is missing. This is not fixed.
- **An intron split in two** (seed 34). Fixed by adding the pieces up.
- **A junction found a few bases to the side** in a diverged copy with insertions and deletions (seeds 14, 27, and 56, and seed 37 in the earlier version). An insertion or deletion next to a junction can be written on either side of it. The comparison counts a junction found 4 to 10 bases aside in a column of its own, and no longer as a miss and a wrong row.
- **Whole copies not found.** Nearly every miss at 80% and 75% is a copy for which the aligner reported no alignment at all: short transcripts, of 281 to 905 bases in the cases looked at. This is the floor of the search with these seeds of the alignment. In one case (seed 39) the alignment of a copy stopped short of its last junction.

What the second review found, on constructed cases:

- **A short exon that the alignment leaves out.** With exons of 50, 5, and 50 bases and the middle one not aligned, both junctions were reported without their introns. Each exon at a junction must now itself be aligned.
- **A tiny intron counted as missing.** An intact intron of 6 bases was `no_intron` in the table per junction and in the summary. It is `uninformative` everywhere now.
- **The comparison let one row count twice.** It is one to one now. The first one-to-one version made the nearest pairs first, which could leave a junction without a partner that a better pairing would have given it, as the review agent showed in its second review. The comparison now takes the pairing with the most pairs within 3 bases, then the most pairs 4 to 10 bases apart, then the smallest sum of distances. All published tables came out the same with each of the three versions of the matching.
- **The identity of copies with insertions and deletions was higher than asked for**, by 0.6 of a percentage point at 75% with a share of 0.4. The simulator is corrected, and every table with insertions and deletions is made again.

What the held-out seeds of the locus script found (seeds 61 to 70, 8 December 2026):

- **One more junction at the end of a truncated copy** (seeds 67 and 70). The copy ends within some 30 bases of an annotated junction. The alignment ran on past the end of the copy, in one seed directly and in the other after a jump of 10,000 bases, into a few tens of bases that resemble the transcript by chance, with identities of 0.50 to 0.66 in the two flanks. That passed the identity of 0.5, and the junction beyond the end of the copy was reported without its intron. Seeds 51 to 60, which were held out for that version, had no such case. Two changes: the identity asked of a flank is 0.6, and flank bases beyond a jump count against it. This costs junctions of copies at 75% (about 1 in 100 in the seeds looked at). Real copies are often truncated, so the case matters.

What the simulation cannot show: the simulated genome is random sequence with no repeats and no gene families. Its exons are 80 to 400 bases long and its introns 60 to 1,500, so the rules for short exons and tiny introns are tested on constructed alignments only. Time, memory, the number of chains with `-k 9 -w 3 -P`, and the number of paralogous hits have to be measured on the real assemblies.

## 10. Matching loci between assemblies

`locus_alleles.py` (**ran**, on simulated genomes only) takes the places where one assembly holds junctions without their introns, and says what another assembly holds there. A place is the stretch around such junctions that an alignment covers without a jump. Its two flanks, 500 bases each and 150 bases away from the place, are aligned to their own assembly and to the other one, with every chain kept.

The state rests on several things together. Two reviews of PR 20 showed with constructed cases what goes wrong otherwise. With the number of bases alone: a gap of Ns was an empty site, a copy beside a deletion of its own size was empty, other sequence of the same size was the place, and a small intron in a large place fitted two states. With shared words of sequence added: a copy that had diverged, beside a deletion, was still empty, because none of its words were found. With one stretch left out: where the source holds the same sequence twice side by side and the other assembly holds it once, the first copy was called empty, although either copy can be the missing one.

| Evidence | What is asked |
|---|---|
| Size | The number of bases between the flanks in the other assembly, against the number in the source. It only proposes states, and can propose two. The proposals are a column of their own (`size_fits`). |
| Sequence | The share of the place's 15-base words that lie between the flanks in the other assembly. |
| Junctions | The rows of `assembly_junctions.py` for the other assembly, where the place would lie there: as far from each flank as in the source, and on the strand the flanks give. A row elsewhere between the flanks, as of the parent gene next to a copy, does not count for the place. |
| One stretch left out | For an empty site only: the other assembly between the flanks must be the source between the flanks with one stretch left out, and that stretch must be the place, however it is laid. Every way of laying it that scores about as well must take away at least half of the place. Beside a second copy of the same sequence that fails, and the place is `unresolved`. A breakpoint that can be written in several ways, as at a duplicated target site, passes. |

| State in the other assembly | When |
|---|---|
| `occupied` | The size fits, the place's sequence is there, and the other assembly has junctions of the place without their introns where the place would lie, and none with. |
| `empty` | The size fits, no word of the place is found, the other assembly has no row of the junction script for the place anywhere between the flanks, no place of its own, and no gap there, and it is the source with one stretch left out, which is the place. This is the evidence of absence that section 4 asks for, for this one site. |
| `with_introns` | The size fits, the sequence is there, and the other assembly has junctions of the place with their introns where the place would lie, and none without. With the annotation, the script also says whether one of those introns lies exactly where it is annotated, on the annotated strand. That is how an intron lost at the gene is told from a copy elsewhere, also from a copy that lies next to its parent gene. |
| `unresolved` | Both flanks are placed, and the evidence does not agree, or the two placements do not fit each other. The reason says which. A copy that has diverged between the two assemblies ends here, since its words are not shared and it is not left out either. |
| `unknown` | A flank is at a contig end, holds a gap, cannot be placed, or can be placed more than once, in the other assembly or in its own. Or an N lies between the flanks: missing sequence is not an empty site. |

Every transcript and junction that aligns to a place is stored with it, so all candidate parents of a place are kept.

Junctions that are set aside for a short exon (section 5) stay in the places table, named in a column of their own, and decide nothing about a place that counts. The review of pull request 23 showed what happens otherwise: a row that was set aside joined two places into one, and lent a place its strand, so that a row on the wrong strand in the other assembly was counted. Now only rows that are not set aside make a place and give it its ends, its flanks, and its strand. A row that is set aside and overlaps such a place is named with it. Rows that are set aside and overlap no such place make places among themselves, which are marked, compared with all of their junctions, and left out of the counts.

The size with introns is tried for each transcript by itself. A second review showed why: the introns of two junctions of another gene, both set aside, were taken for the size, while the row with an intron was of the transcript that counts, and a place came out `with_introns` that was 800 bases too long for it. Now a transcript is tried only if it has a junction in the place that is not set aside. A junction of the same transcript that is set aside may lack its intron in the source or only seem to, so its intron is tried both added and left out. And the size must fit a transcript that has a row with its intron in the other assembly.

The other assembly is asked about the junctions that are not set aside, and about each on the strand that this junction has in the source, turned if the flanks lie reversed. A row of a junction that is set aside can still keep a site from being called `empty`, with a reason of its own so that it can be counted how often that happens.

**What "placed once" means.** Once among the alignments that minimap2 writes. With `-P` it writes every chain. Without it, it drops an alignment that scores under 0.8 of the best one, and a second copy of half a flank is not seen (**ran**, minimap2 2.31 and its Python module). A second copy is written only when the seeds of the `asm20` preset find it and its alignment scores 100, which is about 250 bases at 88% identity or 500 at 84%. A shorter or more diverged second copy is not seen, and the place is judged as if the flank lay once.

The comparison with the simulation checks the place as well as the state: the stretch of the other assembly that the script names must be where the simulation put the event in that assembly, or where the copy would be, on the same strand. The tests use every other place of the same state as a decoy.

Results, as places of one assembly looked up in another, over all six pairs of the reference and the two haplotypes and two shares of insertions and deletions:

| Seeds | Role | Stated, and right in state and place | Stated and wrong | Unresolved | Unknown |
|---|---|---|---|---|---|
| 11 to 15, 21 to 40, and 61 to 100 | Used while the script was written and changed | 5,754 | 0 | 0 | 3,286 |
| 101 to 110 | Held out, run once after the last change (commit `3ecc4a8`) | 977 | 0 | 0 | 423 |

In the held-out seeds the stated places are 772 occupied, 167 empty, and 38 with introns. Of the 423 unknown ones, 108 have a flank at a contig end, 64 a flank that could not be placed, and 251 a flank that does not lie once (206 of them in its own assembly). The last group appeared when every chain was kept. Most simulated events lie a few hundred bases after a gene, so a flank often covers the last exon of a gene that has a copy elsewhere. Those second copies are real, and the earlier alignments did not show them. The simulated contigs are short and crowded, and the share of unknown places says little about a real genome.

Earlier held-out seeds, each run once for the version of its time:

- **Seeds 61 to 70** were held out first. They found no wrong state, and they found the wrong junction rows described in section 9, so they became seeds of development.
- **Seeds 71 to 80**, for commit `c46305a`, which looked at the size only: 1,394 places, 1,092 stated and all right, none unresolved, and 302 unknown (182 with a flank at a contig end and 120 with a flank that could not be placed). The first review of PR 20 then found four wrong states with constructed cases.
- **Seeds 81 to 90**, for commit `330a95b`, which added the sequence and the junction rows: 1,388 places, 1,148 stated and all right in state and place, none unresolved, and 240 unknown (142 and 98). The second review then found the diverged copy beside a deletion, the parent gene in the margin, and the second copies of a flank that the aligner did not write.
- **Seeds 91 to 100**, for commit `07d3bf1`, which asked for one stretch left out and kept every chain of the flanks: 1,394 places, 910 stated and all right, none unresolved, and 484 unknown (126, 60, and 298 with a flank that does not lie once). The third review then found the two copies side by side. The change for it altered no result in any seed run so far.

The rule for short exons came after these seeds were run. The simulated exons are 80 to 400 bases long, so nothing in the simulation is set aside, and all five published tables came out the same to the byte when they were made again with the changed scripts (**ran**). No new seeds were held out for it. It is tested on constructed alignments, and on a constructed gene with a real aligner (`tests/test_truth_short_exons.py`).

None of the cases of the three reviews occurs in the simulation, which is why held-out seeds did not find them. They are covered by constructed tests, and they are the reason not to read "no wrong state" as more than it is.

What the simulation does not show: gaps, deletions beside a copy, other sequence in place of a copy, a copy that differs between the two assemblies, and repeats. The two haplotypes of the simulation differ by the events only, so the rules about sequence have not met ordinary differences between strains. On a real genome many flanks will lie in repeats or duplications and come out `unknown`, and the share has to be measured.

## 11. Not built yet

1. The three linked tables of section 3, put together from these outputs for more than two assemblies, with one ID for a locus across assemblies.
2. Scoring at the level of the gene family when several parents fit a place.
3. The independent nucleotide search of section 7.
4. The follow-up to the first run on real assemblies. Run 004 (`docs/dev/run-specs/004-truth-scripts-on-fly-assemblies.md`) is done, and its report is in pull request 22. What it leaves open is in run specification 005 (`docs/dev/run-specs/005-short-exons-strata-and-follow-ups.md`): the control by exon length, both seed settings carried through the matching with the rule for short exons, each place by what makes it hard to judge, why flanks do not lie once in their own assembly, what the alignments held at places without a junction row in the other assembly and what a second alignment close up shows there, and the introns that A4 lacks against a library of transposable elements, for the places of the new run and for the 31 of run 004. An independent check of junctions for which nothing was found, and a blind sample of the places that only one seed setting finds, wait for a later run. Run 005 is done, and its report is in `docs/dev/run-reports/005/`. In the wording that its review supports (10 December 2026): the rule for short exons set 62 to 64 places aside in each table and changed no other place. The comparison identified no high-confidence parent-private coding retrocopy, and the many unknown places limit any claim that there is none. The 31 places of A4 with joined exons where Release 6 has an annotated intron are reference intron intervals with strong matches to transposable-element sequence (each of the 32 intervals has 90% or more of its bases opposite one record of a library), and the contrast between the strains stays provisional, since which strain changed is open. The 25 places of A4 without a junction row in Release 6 stay `unresolved`.

## 12. Decisions

Rhyker decided these three points on 8 December 2026, as the review agent recommended.

1. **The design stands**, with the two rule changes of the first review: a strain assembly predicts the F1, and a no-hit is unknown. Confirmation in the sample is kept in its own evidence column. Rules, masks, candidate list, and the whole-family holdout are frozen before tuning.
2. **The older A4 assembly is in the first run**, as a cross-check on a panel chosen in advance. **The older A4 short reads are in a second run**, for robustness across stocks and library preparations. The first short-read comparison uses the newer A4 library and its ISO1 control.
3. **All 97 Bai et al. retrogenes are a frozen panel of candidates.** Each is scored only after it is verified, and the panel is kept out of the choice of mapping settings.

Rhyker decided these on 9 December 2026, after run 004 and its review.

4. **Junctions next to a short exon are set aside**, with their rows kept, as described in section 5.
5. **Three benchmark questions, kept apart**, as the review agent framed them. Copies shared by the assemblies. Two classes that one parent has and the other lacks, as candidate structural contrasts that still have to be verified: the `lncRNA:CR46482` segments, and the joined exons of A4 where ISO1 has an annotated intron. And coding retrocopies private to one parent, for which this F1 gives no recall ("not estimable"), since run 004 found no callable coding-gene place with an empty site in the other strain. That class stays in simulation.
6. **The Bai et al. panel is curated by a fresh agent** that has seen none of the results, from a protocol of its own, with a method that does not use the two scripts here.

Rhyker decided these on 10 December 2026, after run 005, the curation, and their review.

7. **An internal exon is short below 22 bases and a terminal exon below 20**, as the review agent recommended and as described in section 5.
8. **The curation of the Bai et al. panel stands as version one**, as the curator froze it (`bai-panel-curation/`), with the curator's resolution of the four parental symbols that FlyBase does not hold. The review agent checked it. A revised protocol would be a second curation.
9. **The detector may be scored on the panel while it is developed, and what that shows may be fixed.** The tool should work as well as it can on all the data that have been seen. The review agent supports this (10 December 2026), with these terms. The curated labels and the rule for matching an entry to a place or a call are frozen before the first comparison. The detector is scored first as it stands, and that result is kept. Each score records the revision and the settings of the detector and is labeled "development-panel recovery", among the 65 verified entries and beside the status of all 97. A claim of held-out accuracy is reserved for data that had no part in choosing the detector or the matching rule, which is still to be found. The whole panel is development data, with no part put aside. The panel still has no part in choosing the settings of the assembly truth method. This replaces, for the detector, the last clause of decision 3.

Proposed, and not decided: **the panel is matched by places on Release 6, with one fixed script** (Claude, 10 December 2026, in review). A junction is the panel's junction when its intron has the same contig, first base, and last base, and a row lies at a junction of the panel when it is on the strand of the retrogene and within 10 bases of where the panel has it. The rule is `bai-panel-matching.md`, the script is `bai_panel_match.py`, and both are fixed before the first comparison, which is run specification 007.
