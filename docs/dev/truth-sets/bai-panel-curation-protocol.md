# Curation protocol: the Bai et al. retrogene panel in *Drosophila melanogaster* Release 6

For: a curator that has seen no result of the RetroDetector project
Written by: Claude, 9 December 2026, and revised three times the same day after the review agent's reviews
Status: draft, to be checked by the review agent before it is used

This file is all you get, and all you need. Please read it to the end before you start.

## 1. What this is for

Bai and others published 97 pairs of a candidate functional retrogene and its parental gene in *D. melanogaster* in 2007 (Genome Biology 8:R11, `https://link.springer.com/article/10.1186/gb-2007-8-1-r11`, Additional data file 1). They count 94 retroposition events, because three retrogenes were duplicated in tandem afterward. A project called RetroDetector will use the list once, as an outside check: does a method that the project built find these genes in the reference assembly?

For that check to mean anything, two things must hold.

1. Someone must first establish, entry by entry, what the current reference assembly and annotation hold: where the retrogene is, which gene is its parent, and which exon junctions of the parent the retrogene carries without their introns. The list is from 2007 and an older annotation. Genes have been renamed, merged, split, and withdrawn since.
2. That someone must not know what the project's method found. Otherwise the list of "verified" entries can drift toward the entries the method happens to find.

You are that someone. Your result is a table with one line for each of the 97 entries and an outcome for every line. It is frozen with checksums before anyone compares it with anything.

The work concerns Release 6 only. Whether these genes are in other assemblies of the species is a later, separate question, and not yours.

## 2. Rules

These rules are the point of the exercise. If one of them cannot be kept, stop and tell Rhyker. Do not work around it.

1. **Work in your own folder only.** Rhyker starts you in a new, empty folder. Write everything there. Do not read any other folder under `/scratch/rranallo-benavidez/`, and in particular nothing under `retrodetector-work/`.
2. **Do not open the RetroDetector repository**, in any form: no clone, no download, no page of `github.com/tbenavi1/RetroDetector`, no pull request, no report, and no file that someone copied from it, other than this one.
3. **Do not run RetroDetector or any script of that project.**
4. **Do not align transcript, cDNA, or coding nucleotide sequences to a genome**, with any program. The project's method does that, and your check must not repeat it. Your evidence for junctions comes from proteins and from the annotation, as described below. Nucleotide alignment is allowed for the flanks in step 8 only.
5. **Do not change a threshold of this protocol**, and do not add a criterion, whatever the results look like. If a rule gives a result that looks wrong to you, apply the rule, and describe the case in your report. The thresholds were fixed before any entry was looked at, and that is their whole value.
6. **Every one of the published entries gets a line and an outcome.** Never drop an entry, and never add one.
7. **Keep a log** (`log.md`) of every command you run, every file you download or open, with its path or address, and every judgment that the protocol leaves to you, with your reason. Keep every script you write.
8. **Say what you knew beforehand.** At the top of the log, before any work, state whether anything about RetroDetector, its results, or this panel is in your context, your memory, or your instructions, other than this file. If something is, stop and tell Rhyker.
9. Label every statement in your report as **ran** (you ran it and saw the result), **read** (you read it in a source that you name), **inferred**, or **proposed**.
10. You may read the paper of Bai and others and its additional files, FlyBase, NCBI, and later papers about these genes. Name every source you use for a decision.

**About the numbers in this protocol.** Three of them are taken from the project, so that your table can later be laid beside its tables: a gap of more than 10 bases counts as an intron, and a flank is 500 bases long and starts 150 bases away from the gene. The rest are choices made for this protocol. None of them is calibrated, and none is to be tuned. Wherever a threshold is applied, also record the number it was applied to (an identity, a coverage, a distance in bases, a margin), so that someone else can draw a different line later without repeating your work.

## 3. Inputs

Download these yourself, into `inputs/`, and record the address, the date, the size, and the SHA-256 of each file.

| Input | What it is | Check |
|---|---|---|
| Additional data file 1 of Bai and others 2007 | The table of retrogenes and parental genes. A PDF of four pages (**read**, from the review agent, who opened it): `https://media.springernature.com/original/springer-static/esm/art%3A10.1186%2Fgb-2007-8-1-r11/MediaObjects/13059_2006_1493_MOESM1_ESM.pdf` | It holds gene symbols as well as CG identifiers. See step 1. |
| Additional data file 2 of the same paper | Presence of the genes in other *Drosophila* genomes | For reference only. Nothing below depends on it. |
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz` | The Release 6 reference genome, from NCBI RefSeq | SHA-256 must be `e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d` |
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` | Its RefSeq annotation | SHA-256 must be `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` |
| The protein FASTA of the same RefSeq assembly (`..._protein.faa.gz`) | Proteins, named by the `protein_id` of the GTF | Every `protein_id` of a `CDS` line of the GTF must be in it. Report how many are not. |
| FlyBase tables that list, for every gene, its current annotation ID (the CG or CR number), its FBgn ID, its current symbol, and its earlier IDs and symbols | For entries whose ID or symbol changed | Record the FlyBase release. |

If a checksum does not match, stop and report. The project works on exactly these two files, and coordinates from any other version would be useless to it.

I could not reach NCBI or FlyBase from where I wrote this, so I give no addresses for them. The two checksums are **read** from the project's own records of its inputs.

## 4. Tools

Use what the cluster has, and record the exact version of each program and every option. Choose once, before step 4, and use the same program with the same options for all entries.

- **Protein against protein:** BLAST+ (`blastp`), or DIAMOND in a sensitive mode if BLAST+ cannot be had. Use the program's default scoring, and write down every option before step 4. The alignments of this search are used as they are written, in steps 4 and 5. Do not align a pair again with another program.
- **Protein against genome, with introns:** miniprot. If it cannot be had, exonerate (`protein2genome`). **If neither can be had, stop and tell Rhyker.** A program that does not model introns, such as `tblastn`, cannot do the control of step 6, and nothing in step 6 may rest on it.
- **Flanks:** BLAST+ (`blastn`), with the low-complexity filter turned off (`-dust no`), so that a flank is not hidden from its own search.
- Python or R for the tables.

If you want a program that is not listed here, describe why in the log first. A program that aligns transcripts to a genome is not allowed (rule 4).

## 5. Steps

Write each step as a script that reads the inputs and writes a table, so that the whole curation can be run again from the inputs. Where the protocol asks for a judgment, make it in a table of its own (`judgments.tsv`: entry, question, answer, reason, source), which the scripts read. Do not edit a computed table by hand.

### Step 1. The entries as published

Write `original_entries.tsv`: one line for each entry of Additional data file 1, in the order of the file, with a number from 1 (`entry`), the page of the PDF and the row on that page, and every column of the file unchanged, as text. Nothing is corrected here, also no obvious typing error. This table is the anchor for everything else.

The file is a PDF, and text taken out of a PDF can be wrong in ways that are hard to see. Check the extraction against the pages themselves:

- Count the rows on each page by eye or from a rendering of the page, and compare with what was extracted.
- Look at the last row of each page and the first row of the next. A row that wraps across a page break is one entry.
- Look for cells whose text runs over two lines, and for columns that slipped.

Record what you checked in the log.

**Stop rule for the panel.** The paper gives 97 pairs. If the file holds another number of entries, do not choose among them. Take every row that names a retrogene as an entry, say at the top of your report how many there are and how the count differs, and go on. Entries that are tandem copies of another entry stay entries of their own.

### Step 2. Which genes are meant today

For the retrogene and for the parental gene of each entry, find the gene of the Release 6 RefSeq annotation that the published name means. The file gives CG identifiers for some genes and symbols for others. Keep the published string, and record which kind it is.

1. A published CG identifier that is the current annotation ID of exactly one gene means that gene (`current`).
2. Otherwise, if FlyBase lists it as an earlier ID of exactly one current gene, that gene is meant (`renamed`).
3. A published symbol is resolved the same way, through FlyBase's current symbols and then its earlier symbols and synonyms (`current_symbol`, `earlier_symbol`). If a symbol fits more than one gene, it is `ambiguous_symbol`, and the entry is not resolved by guessing. Use the chromosome location or the other columns of the published row to decide only if they single out one gene, and record that as a judgment.
4. If the published name now belongs to more than one gene (`split`), to a gene that also took in another gene (`merged`), or to none (`withdrawn` or `not_found`), record which, and name all current genes involved.
5. Then find the gene in the GTF. Record its `gene_id` exactly as the GTF writes it, its FBgn ID, its symbol, and its `gene_biotype`. A gene that FlyBase has and the RefSeq GTF lacks is `not_in_this_annotation`.

### Step 3. Where the genes are and how they are built

For each resolved gene, from the GTF: contig, strand, first and last base of the gene, and for each of its protein-coding transcripts the `transcript_id`, the `protein_id`, every exon, every coding segment (`CDS` line), and the introns between coding segments, with their coordinates and lengths. Coordinates are 1-based and inclusive, as in the GTF.

Also record, for the retrogene, the number of introns between its coding segments, and the number of introns between any of its exons. A retrogene can have gained an intron, or have one in an untranslated region. That is recorded here and judged in step 6, not here.

### Step 4. Does the published pair still hold, and which other genes come close

Search every protein of the retrogene against all proteins of the annotation.

**How a pair of proteins is measured.** By its best-scoring single local alignment in that search, and by nothing else:

- `identity`: the percentage of alignment columns with identical amino acids, as the program reports it.
- `coverage_query` and `coverage_subject`: the stretch of each protein that the alignment spans, from its first to its last aligned amino acid, as a share of that protein's length.
- `further_alignments`: how many more alignments the program reports for the same pair. They are recorded and not used.

**A pair qualifies** when the identity is 50% or more and **both** coverages are 0.70 or more. Bai and others required 50% identity and 70% coverage of each protein (**read**, by the review agent, in their methods). Their identities came from another program and an older annotation, so a published pair can fall short here without anything being wrong with it.

**A gene qualifies** when at least one pair of one of its proteins with one of the retrogene's proteins qualifies. Its **representative pair** is the qualifying pair with the highest identity. On a tie, the higher bit score, then the longer alignment, then the pair whose two `protein_id` values sort first.

Record:

- `published_pair_reproduced`: whether the stated parent qualifies. If not, also record its best pair that does not qualify, with identity and both coverages.
- `family_members.tsv`: one line for every gene that qualifies, other than the retrogene itself, with its representative pair, identity, both coverages, and bit score.
- `tandem_copies`: qualifying genes within 20,000 bases of the retrogene on the same contig whose representative pair has no intron of that gene between its coding segments inside the aligned stretch.

Give every entry a `family`: entries belong to one family when their retrogenes, stated parents, tandem copies, or family members share a gene. Number the families in the order of their first entry. The project will keep the entries of one family together when it splits the panel.

An entry whose stated parent does not qualify stops here. Steps 5 and 6 need a qualifying pair.

### Step 5. Which junctions of the parent the retrogene's protein spans

Take the representative pair of the stated parent, and its alignment as the search of step 4 wrote it.

From the parent's coding segments, compute where each intron of the parent falls in its protein: after amino acid `p` when it lies between two codons (phase 0), or inside the codon of amino acid `p + 1` (phase 1 or 2). The two **anchors** of an intron are the last amino acid whose codon lies wholly before it and the first whose codon lies wholly after it. For phase 0 these are `p` and `p + 1`. For phase 1 or 2 they are `p` and `p + 2`, and the split codon between them belongs to neither side.

A parent intron is **spanned** when, in the alignment, at least 10 of the 15 parent amino acids up to and including the first anchor are aligned to an amino acid of the retrogene, and at least 10 of the 15 from the second anchor on. For each spanned intron write one line in `junctions.tsv` (columns in section 6).

**The pair of amino acids that is compared.** For each side, the anchor and the retrogene amino acid that the alignment pairs it with. If the anchor faces a gap, take the nearest parent amino acid on the far side of it that is paired, up to 5 amino acids away, and record how far you went (`fallback_before`, `fallback_after`, 0 when the anchor itself is paired). If there is none within 5, the junction has no pair on that side, and step 6 gives it `not_aligned`. The two parent amino acids and the two retrogene amino acids of this pair are used in every later step. Do not choose them again.

**Where the junction lies on the retrogene.** Everything about the retrogene is written in one system of coordinates, so that junctions found through different proteins of the retrogene can be compared: the genome coordinates of its codons, from the coding segments of the protein in question.

- `expected_before` and `expected_after`: the genome coordinates of the codons of the two retrogene amino acids of the pair.
- `junction_interval`: the genome bases between those two codons. With the anchors of a phase-0 intron both paired and nothing between them in the retrogene, the interval is empty, and the junction lies between two neighboring codons. With a split codon, a fallback, or amino acids that the retrogene has and the parent lacks, it is longer, and the junction lies somewhere in it. Record its first and last base, or the two bases it lies between when it is empty, and its length.
- `expected_between`: how many **coding** bases of the retrogene lie between the two codons, which is three for each retrogene amino acid between the two of the pair. Where the retrogene has an intron of its own between the two codons, this is smaller than the length of the interval, and the difference is that intron.
- The phase of the parent's intron.

An entry with no spanned intron has nothing that could show a retrocopy.

### Step 6. Is the genome continuous there

Step 5 compared proteins, and a protein says nothing about introns in the gene that encodes it. This step looks at the genome, with the protein-to-genome program of section 4, for the parent's protein of the representative pair.

**Part 1. The control, at the parent.** Align the protein to the parent gene with 2,000 bases on each side. For each spanned junction, compare the intron that the alignment shows with the annotated one:

- `exact`: the alignment has an intron whose first and last base are the annotated ones.
- `shifted`: it has an intron whose first base and last base each lie within 3 bases of the annotated ones. Record both shifts.
- `missing`: neither.

A junction **passes its control** when it is `exact` or `shifted`. A junction whose control is `missing` can show nothing in part 2, whatever the alignment looks like there, because the method has not shown that it can see this intron.

**Part 2. At the retrogene.** Align the same protein to the retrogene, with 2,000 bases on each side, cut out of the genome as its own target. The window can hold a neighboring gene that resembles the parent too, so an alignment counts for a junction only when it is **on target**:

- It lies on the strand of the retrogene.
- The codons it gives to the two parent amino acids of the pair of step 5 both lie inside coding segments of the retrogene's protein of the representative pair.
- Each lies within 30 bases of where step 5 expects it (`expected_before`, `expected_after`). Record both distances with their sign, in the direction of the transcript.

The amino acids looked at are the two parent amino acids of the pair of step 5, fallbacks included, and no others. If the protein-to-genome alignment leaves one of them unaligned, the junction is `not_aligned`.

Between the codons that the alignment gives to those two amino acids, two things are read:

- `between_found`: the number of genome bases between the two codons, and `extra_bases`: that number minus `expected_between` of step 5. A retrogene that has amino acids the parent lacks holds their codons there, and those bases are expected and are no intron.
- `intron_operation`: whether the program's alignment has an intron between the two codons. miniprot and exonerate both write an intron as an operation of its own, apart from codons that are inserted or deleted and from frameshifts. Read it from the alignment as the program wrote it, and do not infer it from a length.

For each spanned junction, the state at the retrogene is the first of these that fits:

| State | When |
|---|---|
| `not_aligned` | No alignment in the window has at least 10 aligned amino acids among the 15 up to the first anchor and at least 10 among the 15 from the second anchor on, or it leaves one of the two amino acids of the pair unaligned. |
| `off_target` | Such an alignment exists, and none is on target. Record where it lies, and the gene there if there is one. |
| `conflicting_chains` | Two or more alignments are on target and do not give the same answer to the next lines. An alignment that is ambiguous stays so, also when all of it lies inside the window. |
| `joined` | On target, no intron operation between the two codons, and `extra_bases` from -10 to 10. |
| `intron_there` | On target, an intron operation between the two codons, and `extra_bases` of more than 10. |
| `unclear_between_anchors` | On target, and anything else: an intron operation with few extra bases, many extra bases without one, or fewer bases than the coding sequence needs. The alignment and the annotation of the retrogene do not tell the same story, and this protocol does not pick one. |

Record `between_found`, `extra_bases`, `intron_operation`, and the two signed distances of the codons from where step 5 expects them, for every state from `conflicting_chains` on.

**What one junction shows.** The two parts are combined for each junction by itself, never across junctions:

| `junction_shows` | When |
|---|---|
| `retrocopy` | The junction passes its control at the parent **and** is `joined` at the retrogene. |
| `intron` | It passes its control and is `intron_there` at the retrogene. |
| `nothing` | Anything else. `why_nothing` is the control (`control_missing`) or the state at the retrogene. |

**A check on the method as a whole.** Count, over all spanned junctions of all entries, how many controls are `exact`, `shifted`, and `missing`. If fewer than 90% are `exact` or `shifted`, the method is not doing what this protocol assumes. Finish the tables, say so at the top of the report, and mark the whole result `control_rate_below_90_percent`. Rhyker and the review agent then look at it before any label is used.

### Step 7. Whose junction is it

A joined junction says that the retrogene derives from a spliced transcript of some gene with an intron at that position. If a second gene qualifies and has an intron at the same position, the junction cannot say which of the two is the parent. This is asked for each junction that shows `retrocopy`.

The comparison is made on the retrogene, in the coordinates of step 5, and never by the number of an amino acid. Two genes can have their representative pairs with different proteins of the retrogene, and the same codon is then amino acid 100 of one protein and 112 of the other.

For every gene of `family_members.tsv` other than the stated parent and the tandem copies, apply step 5 to its own representative pair, and write its spanned introns with their `junction_interval` on the retrogene and their phase.

**How far apart two junctions are.** The genome coordinates are kept for every interval, so that everything can be traced. The distance between two intervals is counted along the coding sequence of the retrogene, and not along the genome, because the retrogene can have an intron of its own between them: two junctions on either side of such an intron are far apart in the genome and can be a few bases apart in the protein.

- `coding_distance`: the number of coding bases between the two intervals on a **common coding path**, which is the coding segments of one protein of the retrogene that hold the codons of both intervals. It is 0 when the intervals overlap or touch. Take the protein of the stated parent's representative pair if it holds both, and otherwise the first protein of the retrogene by `protein_id` that does.
- If no protein of the retrogene holds the codons of both, there is `no_common_path`. Then count the bases between the two intervals that are coding in at least one protein of the retrogene, and record that this was done.
- `crosses_retrogene_intron`: whether an intron of that coding path lies between the two intervals.
- `genome_offset`: the distance between the two intervals in the genome, with its sign in the direction of the retrogene's transcript, and 0 when they overlap. It is recorded and decides nothing.

The projection of one intron onto the retrogene is **uncertain** when its interval holds more than 30 coding bases, when a fallback was used on either side, or when an intron of the retrogene lies inside the interval.

For each spanned intron of each such gene, against the stated parent's junction, the first line that fits:

| The gene's intron is | When |
|---|---|
| `far` | The coding distance is more than 30 bases. It plays no part at this junction. |
| `uncertain_rival` | The coding distance is 30 bases or less, and its projection is uncertain, or the two intervals have no common path, or an intron of the retrogene lies between them. It cannot be counted as a competitor and cannot be ruled out. |
| `competitor` | The coding distance is 9 bases or less, which is three amino acids. |
| `near` | Anything else: 10 to 30 coding bases away, with both projections clear and no intron between. It plays no part. |

For every intron that is not `far`, record the gene, the identity of its pair, the phase of its intron, the coding distance, the genome offset, and which of the lines it is.

**An example, with its one answer.** The retrogene lies on the forward strand and has an intron of its own at bases 1003 to 1202. The stated parent's junction is of phase 0, both anchors are paired, and it projects between bases 999 and 1000. A second qualifying gene has a junction of phase 0, both anchors paired, that projects between bases 1205 and 1206. Bases 1000 to 1002 and 1203 to 1205 are coding, so the two junctions are 206 bases apart in the genome and 6 coding bases apart. The coding distance is under 30, and an intron of the retrogene lies between them: the second gene's intron is an `uncertain_rival`, and `parent_here` is `uncertain`. It is not `only_candidate`, although the two are far apart in the genome, and the second gene is not a `competitor`, although 6 is less than 9.

- `margin`: the identity of the stated parent's representative pair minus the highest identity among the competitors at this junction, in percentage points. A dot when there is no competitor.
- `parent_here`, the first that fits:
  - `not_assessable` when a qualifying gene could not be examined, for example because its coding segments are missing from the GTF. Say which gene.
  - `uncertain` when the projection of the stated parent's junction is uncertain, or when a qualifying gene has an intron that is an `uncertain_rival` at this junction.
  - `only_candidate` when there is no competitor.
  - `clear` when the margin is more than 10 points.
  - `family` when it is 10 points or less, which includes a tie and a competitor that is closer than the stated parent.

Ten points, three amino acids, the 30 coding bases here, and the 30 bases of step 6 are lines drawn beforehand. None of them has been calibrated on independent evidence, and none proves that a parent is the only one.

### Step 8. What lies around the gene, and the flanks

Record what could make the entry hard to place, without deciding anything from it:

- Other genes whose exons overlap the retrogene on either strand.
- Whether the retrogene lies on one of the chromosome arms (`2L`, `2R`, `3L`, `3R`, `4`, `X`, `Y`) or on another sequence of the assembly. Give the RefSeq name of the contig as it is in the genome file.
- For every junction of `junctions.tsv`: the length of the parent's intron, the lengths of the two **exons** that meet there as the transcript has them, and the lengths of the two **coding segments** that meet there, all in the order of the transcript. The two pairs differ when an exon is partly untranslated: an exon of 100 bases can hold 18 coding bases. Record all of them, and decide nothing from them.

**Flanks.** Take 500 bases on each side of the retrogene, starting 150 bases away from the first and from the last base of the gene as the GTF gives it (the whole gene, with untranslated regions). Search each against the Release 6 genome with `blastn`. Keep every alignment of 100 bases or more, with its place, length, and identity, in `alignments/`.

| Flank | When |
|---|---|
| `gap` | The flank holds an N. |
| `contig_end` | Fewer than 300 bases are left before the end of the contig. |
| `self_hit_missing` | The search does not return the flank's own place at 200 bases or more and 99% identity or more. Then the search cannot say whether the flank is unique. |
| `not_unique` | Besides its own place, another alignment of 100 bases or more at 80% identity or more covers half of the flank's bases or more. Record where. |
| `unique` | None of the above. |

### Step 9. The outcome of each entry

Three questions are answered apart, because an entry can be good for one and not for another. Each has its own column and, in the report, its own count of entries that could be assessed.

**`junction_evidence`**, from step 6, with the first line that fits:

| Value | When |
|---|---|
| `not_assessable` | A reason from this list, the first that fits: `retrogene_not_resolved`, `parent_not_resolved` (step 2), `no_protein` (the retrogene or the parent has no protein in the annotation), `published_pair_not_reproduced` (step 4), `no_spanned_junction` (step 5). |
| `joined` | At least one junction shows `retrocopy`. |
| `intron_present` | No junction shows `retrocopy`, at least one shows `intron`, and every junction that passes its control shows `intron`. A junction that passes its control and is `unclear_between_anchors` shows nothing, so an entry with one is not `intron_present`. A junction whose control is missing does not enter into this, whatever its state at the retrogene. |
| `not_assessable` | Anything else. The reason is `passing_junctions_do_not_agree` when at least one junction shows `intron` and another junction that passes its control shows nothing, and `no_junction_shows_anything` when no junction shows `intron`. In `more_reasons`, every `why_nothing` that occurs. |

`published_pair_not_reproduced` says that the proteins of today's annotation, measured as in step 4, do not reach the published thresholds. It does not say that the published pair is wrong.

**`parent`**, for entries with `joined`, and a dot for all others:

| Value | When |
|---|---|
| `clear` | At least one junction that shows `retrocopy` has `parent_here` of `only_candidate` or `clear`. |
| `family` | Otherwise, when at least one such junction has `family`. The entry can be scored for the family, and not for one parent. |
| `uncertain` | Otherwise, when at least one such junction has `uncertain`. Nothing is said about the parent. |
| `not_assessable` | Otherwise. |

**`placement`**, for entries with `joined`, and a dot for all others, with the first line that fits:

| Value | When |
|---|---|
| `not_assessable` | A flank is `gap`, `contig_end`, or `self_hit_missing`. |
| `tandem_copies` | The retrogene has a tandem copy (step 4). |
| `flank_not_unique` | A flank is `not_unique`. |
| `unique` | Both flanks are `unique`, and there is no tandem copy. |

**`outcome`**, one word that sums the three up:

| Outcome | When |
|---|---|
| `verified` | `joined`, `clear`, and `unique`. |
| `ambiguous` | `joined`, and the parent or the placement is something else. |
| `intron_present` | `junction_evidence` is `intron_present`. |
| `not_assessable` | `junction_evidence` is `not_assessable`. |

`verified` means: in Release 6, this gene carries at least one exon junction of this parent without its intron, shown at a junction where the method was shown to see the parent's intron, no other gene comes close as a parent at that junction, and the place is unique. It does not mean that the gene arose by retroposition, that it is functional, or that Bai and others were right or wrong about it.

An `ambiguous` entry is a retrocopy by the same evidence, and something about its parent or its place is not unique. Those entries are valuable to the project. Do not try to resolve them.

### Step 10. Freeze

In this order:

1. Check that `entries.tsv` has one line for every line of `original_entries.tsv`, in the same order, and that every line has all four columns of step 9.
2. Finish the report (section 7) and the log. Nothing is written into the folder after this point but the checksums.
3. Write `SHA256SUMS` over every file of the deliverables other than `SHA256SUMS` itself.
4. Check the list against the files (`sha256sum -c SHA256SUMS`), and count that every file is in it.
5. Tell Rhyker that the curation is frozen, and give him the SHA-256 of `SHA256SUMS`.

After that, change nothing. If you find an error later, say so, and leave the frozen files as they are. A corrected version is a new folder with a new name, and its report says what changed and why.

## 6. Deliverables

One folder, `bai-panel-curation/`, with:

| File | Content |
|---|---|
| `original_entries.tsv` | Step 1. |
| `entries.tsv` | One line per entry: `entry`, the published names of the retrogene and the parent and what kind each is, the resolved `gene_id`, FBgn, and symbol of each with how it was resolved (step 2), `family`, the retrogene's contig, strand, start, and end, its numbers of introns (step 3), `published_pair_reproduced` with the identity and both coverages of the stated parent's pair, the proteins of the representative pair, `tandem_copies` (step 4), the numbers of junctions that are spanned, that pass their control, and that show `retrocopy`, `intron`, and `nothing`, the columns of step 8 that concern the entry, the two flanks with their coordinates and state, and `junction_evidence`, `parent`, `placement`, `outcome`, `reason`, and `more_reasons` (step 9). |
| `junctions.tsv` | One line per entry and spanned parent intron: `entry`, the parent's `gene_id`, `transcript_id`, and `protein_id`, the intron's contig, strand, first base, last base, and length, the lengths of the two exons and of the two coding segments that meet there (step 8), the position in the protein, the phase, the two anchors, the aligned amino acids on each side, the pair that is compared with any fallbacks, `expected_before`, `expected_after`, `junction_interval`, and `expected_between` (step 5), the control with any shifts, the state at the retrogene with the codons found, their signed distances from the expected ones, `between_found`, `extra_bases`, and `intron_operation`, `junction_shows` and `why_nothing` (step 6), and `margin` and `parent_here` with every intron of another gene that is not `far`: the gene, its identity, phase, coding distance, genome offset, and which kind it is (step 7). |
| `family_members.tsv` | One line per entry and qualifying gene (step 4). |
| `family_junctions.tsv` | One line per entry, qualifying gene, and spanned intron of that gene, with its interval on the retrogene, its phase, whether its projection is uncertain, and for each junction of the stated parent the coding distance, the coding path that was used or `no_common_path`, `crosses_retrogene_intron`, and the genome offset (step 7). |
| `judgments.tsv` | Every judgment the protocol left to you. |
| `inputs.tsv` | Every input: address, date, size, SHA-256, and for FlyBase the release. |
| `versions.txt` | Every program with its exact version, and the command lines with all options. |
| `scripts/` | Every script, in the order it is run. |
| `alignments/` | The search results of steps 4 and 8 and the protein-to-genome alignments of step 6, as the programs wrote them. |
| `log.md` | Rule 7 and rule 8. |
| `report.md` | Section 7. |
| `SHA256SUMS` | Step 10. |

Missing values are a dot. Several values in one field are joined by a comma. Tables are tab-separated with one header line.

Do not open a pull request, and do not put the folder into any repository. Rhyker passes it on.

## 7. The report

Short. In this order:

1. The statement of rule 8, and whether every rule of section 2 was kept. If one was not, which one, when, and what you saw.
2. Whether the check on the method as a whole passed (step 6), with the numbers of controls that are `exact`, `shifted`, and `missing`, out of how many.
3. The inputs and tools, with versions and checksums.
4. How many entries the published file holds, and what you checked about the extraction from the PDF.
5. How the names resolved, for retrogenes and for parents: how many of each kind of step 2.
6. The three questions, each with its own denominator: `junction_evidence` over all entries, by value and reason. `parent` and `placement` over the entries with `joined`. Then `outcome` over all entries.
7. How many published pairs were reproduced, and for those that were not, the identity and the two coverages.
8. Every case where a rule gave a result that looks wrong to you, with the entry number and what you would have expected. Do not change the result.
9. Every judgment, or a pointer to `judgments.tsv` if there are many.
10. What you could not do, and why.

## 8. What happens afterward

Not your task, and described here so that you know why the rules are what they are. The project freezes its own settings and its rule for matching one of your entries to one of its places. Only then does a fixed script compare the two, once. It reports all entries by outcome, and how many of those that could be assessed its method found, for each of the three questions apart. The panel is not used to choose any setting. Because the published genes are functional retrogenes that kept their coding sequence, the result will describe that kind of copy and no other.
