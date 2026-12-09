# Curation protocol: the Bai et al. retrogene panel in *Drosophila melanogaster* Release 6

For: a curator that has seen no result of the RetroDetector project
Written by: Claude, 9 December 2026
Status: draft, to be checked by the review agent before it is used

This file is all you get, and all you need. Please read it to the end before you start.

## 1. What this is for

Bai and others published 97 candidate functional retrogenes of *D. melanogaster* in 2007, each with a parental gene (Genome Biology 8:R11, `https://link.springer.com/article/10.1186/gb-2007-8-1-r11`, Additional data file 1). A project called RetroDetector will use that list once, as an outside check: does a method that the project built find these genes in the reference assembly?

For that check to mean anything, two things must hold.

1. Someone must first establish, entry by entry, what the current reference assembly and annotation hold: where the retrogene is, which gene is its parent, and which exon junctions of the parent the retrogene carries without their introns. Bai's list is from 2007 and an older annotation. Genes have been renamed, merged, split, and withdrawn since.
2. That someone must not know what the project's method found. Otherwise the list of "verified" entries can drift toward the entries the method happens to find.

You are that someone. Your result is a table with one line for each of Bai's entries and an outcome for every line. It is frozen with checksums before anyone compares it with anything.

## 2. Rules

These rules are the point of the exercise. If one of them cannot be kept, stop and tell Rhyker. Do not work around it.

1. **Work in your own folder only.** Rhyker starts you in a new, empty folder. Write everything there. Do not read any other folder under `/scratch/rranallo-benavidez/`, and in particular nothing under `retrodetector-work/`.
2. **Do not open the RetroDetector repository**, in any form: no clone, no download, no page of `github.com/tbenavi1/RetroDetector`, no pull request, no report, and no file that someone copied from it, other than this one.
3. **Do not run RetroDetector or any script of that project.**
4. **Do not align transcript, cDNA, or coding nucleotide sequences to a genome**, with any program. The project's method does that, and your check must not repeat it. Your evidence for junctions comes from proteins and from the annotation, as described below. Nucleotide alignment is allowed for the flanks in step 8 only.
5. **Do not change a threshold of this protocol**, and do not add a criterion, whatever the results look like. If a rule gives a result that looks wrong to you, apply the rule, and describe the case in your report. The thresholds are trial settings that were fixed before any entry was looked at, and that is their whole value.
6. **Every one of Bai's entries gets a line and an outcome.** Never drop an entry, and never add one.
7. **Keep a log** (`log.md`) of every command you run, every file you download or open, with its path or address, and every judgment that the protocol leaves to you, with your reason. Keep every script you write.
8. **Say what you knew beforehand.** At the top of the log, before any work, state whether anything about RetroDetector, its results, or this panel is in your context, your memory, or your instructions, other than this file. If something is, stop and tell Rhyker.
9. Label every statement in your report as **ran** (you ran it and saw the result), **read** (you read it in a source that you name), **inferred**, or **proposed**.
10. You may read Bai and others' paper and its additional files, FlyBase, NCBI, and later papers about these genes. Name every source you use for a decision.

## 3. Inputs

Download these yourself, into `inputs/`, and record the address, the date, the size, and the SHA-256 of each file.

| Input | What it is | Check |
|---|---|---|
| Additional data file 1 of Bai and others 2007 | The table of retrogenes and parental genes | Record its format and its columns as you find them. |
| Additional data file 2 of the same paper | Presence of the genes in other *Drosophila* genomes | For reference only. Nothing below depends on it. |
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz` | The Release 6 reference genome, from NCBI RefSeq | SHA-256 must be `e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d` |
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` | Its RefSeq annotation | SHA-256 must be `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` |
| The protein FASTA of the same RefSeq assembly (`..._protein.faa.gz`) | Proteins, named by the `protein_id` of the GTF | Every `protein_id` of a `CDS` line of the GTF must be in it. Report how many are not. |
| A FlyBase table that lists, for every gene, its current annotation ID (the CG or CR number), its FBgn ID, and its earlier ("secondary") IDs | For entries whose ID changed | Record the FlyBase release. |

If a checksum does not match, stop and report. The project works on exactly these two files, and coordinates from any other version would be useless to it.

I could not reach NCBI or FlyBase from where I wrote this, so I give no addresses for them. The two checksums are **read** from the project's own records of its inputs.

**Stop rule for the panel.** The paper speaks of 97 candidate functional retrogenes. Count the entries of Additional data file 1. If the count is not 97, do not choose among them. Take every line of the file that names a retrogene as an entry, say at the top of your report how many there are and how the count differs, and go on.

## 4. Tools

Use what the cluster has, and record the exact version of each program. Choose once, before step 5, and use the same program for all entries.

- **Protein against protein:** BLAST+ (`blastp`) or DIAMOND, and for the alignment of one pair in step 5 a global-local alignment from a standard program or library (for example EMBOSS `needle` or `water`, parasail, or Biopython's `PairwiseAligner` with BLOSUM62).
- **Protein against genome, with introns:** miniprot. If it cannot be had, exonerate (`protein2genome`). If neither can be had, `tblastn`, and say so, because it does not model introns and can only show that a stretch is continuous.
- **Flanks:** BLAST+ (`blastn`).
- Python or R for the tables.

If you want a program that is not listed here, describe why in the log first. A program that aligns transcripts to a genome is not allowed (rule 4).

## 5. Steps

Write each step as a script that reads the inputs and writes a table, so that the whole curation can be run again from the inputs. Where the protocol asks for a judgment, make it in a table of its own (`judgments.tsv`: entry, question, answer, reason, source), which the scripts read. Do not edit a computed table by hand.

### Step 1. The entries as published

Write `original_entries.tsv`: one line for each entry of Additional data file 1, in the order of the file, with a number from 1 (`entry`), and every column of the file unchanged, as text. Nothing is corrected here, also no obvious typing error. This table is the anchor for everything else.

### Step 2. Which genes are meant today

For the retrogene and for the parental gene of each entry, find the gene of the Release 6 RefSeq annotation that the published ID means.

1. If the published ID is the current annotation ID of exactly one gene, that gene is meant (`current`).
2. Otherwise, if FlyBase lists the published ID as an earlier ID of exactly one current gene, that gene is meant (`renamed`).
3. If the published ID now belongs to more than one gene (`split`), to a gene that also took in another gene (`merged`), or to none (`withdrawn` or `not_found`), record which, and name all current genes involved.
4. Then find the gene in the GTF. Record its `gene_id` exactly as the GTF writes it, its FBgn ID, its symbol, and its `gene_biotype`. A gene that FlyBase has and the RefSeq GTF lacks is `not_in_this_annotation`.

Do not use a gene symbol to resolve an ID unless the published table gives only a symbol. Symbols change more often than IDs. If you do, say so in `judgments.tsv`.

### Step 3. Where the genes are and how they are built

For each resolved gene, from the GTF: contig, strand, first and last base of the gene, and for each of its protein-coding transcripts the `transcript_id`, the `protein_id`, the coding exons (`CDS` lines), and the introns between coding exons, with their coordinates and lengths. Coordinates are 1-based and inclusive, as in the GTF.

Also record, for the retrogene, the number of introns between its coding exons, and the number of introns between any of its exons. A retrogene can have gained an intron, or have one in an untranslated region. That is recorded here and judged in step 6, not here.

### Step 4. Is the stated parent the best parent, and is it the only one

Search the protein of the retrogene against all proteins of the annotation. If the retrogene has several proteins, use the longest, and on a tie the one whose `protein_id` sorts first. Keep, for each other gene, its best protein.

- **Hit:** a gene with a protein at 50% amino acid identity or more to the retrogene's protein, over an alignment that covers 70% or more of the shorter of the two proteins. The two numbers are those of Bai and others (**read**, their methods). How they measured the overlap is not in what I read, so "of the shorter protein" is this protocol's choice.
- `stated_parent_is_a_hit`: yes or no.
- `stated_parent_rank`: its rank by identity among the hits, with the retrogene itself and tandem copies of the retrogene left out (a tandem copy is a hit within 20,000 bases of the retrogene on the same contig that has no coding intron in the aligned stretch either).
- `parent_unique`: yes when the stated parent is the best hit and the next hit that has at least one coding intron in the aligned stretch is more than 10 percentage points of identity below it. Otherwise no.
- `family_members`: the `gene_id` of every hit, with its identity and overlap.

Give every entry a `family`: entries belong to one family when their retrogenes, stated parents, or family members share a gene. Number the families in the order of their first entry. The project will keep the entries of one family together when it splits the panel.

### Step 5. Which junctions of the parent the retrogene carries

Take the parent's transcript whose protein has the highest identity to the retrogene's protein in a pairwise alignment. On a tie, the longest protein, then the `protein_id` that sorts first. Record which one you took.

Align that protein with the retrogene's protein, as one pair. From the parent's coding exons, compute where each intron of the parent falls in its protein: after which amino acid, and in which phase.

A parent intron is **spanned** when the alignment has at least 10 aligned amino acid pairs within the 15 positions before it and at least 10 within the 15 positions after it. For each spanned intron write one line in `junctions.tsv` (columns in section 6).

An entry with no spanned intron has nothing that could show a retrocopy. It is `not_assessable` with the reason `no_parent_intron_in_the_aligned_part`.

### Step 6. Is the genome continuous there

Step 5 compared proteins, and a protein says nothing about introns in the gene that encodes it. This step looks at the genome.

Align the parent's protein of step 5 to the Release 6 genome with the protein-to-genome program of section 4.

1. **Control, at the parent.** The alignment at the parent gene must show an intron at each spanned position, at the annotated coordinates or within 3 bases of them. Record for each junction whether it does (`control_at_parent`: `intron_found`, `intron_shifted` with the shift, or `not_found`). This shows that the program sees an intron where there is one. If fewer than 90% of all spanned junctions of all entries come out `intron_found`, the method is not doing what this protocol assumes. Report that prominently, and finish the tables all the same.
2. **At the retrogene.** In the alignment of the same protein at the retrogene's locus (the gene of step 3, with 2,000 bases on each side), look at the same positions of the protein. Record for each junction:
   - `joined`: the amino acids before and after the position are aligned, and the genome between them has no stretch of more than 10 bases that the alignment skips.
   - `intron_there`: the alignment has an intron or skips more than 10 bases of the genome within 5 amino acids of the position.
   - `not_aligned`: the alignment at the retrogene's locus does not reach 10 aligned amino acids on each side of the position, or there is no alignment at the locus.
   Record the genome coordinates of the two codons on either side of the position at the retrogene, so that the junction can be found on the assembly without your alignment.
3. If the program reports no alignment of the parent's protein at the retrogene's locus, try once with the locus alone as the target (the gene with 2,000 bases on each side, cut out of the genome), and record that you did. Do not change any other setting.

### Step 7. Is it one copy

Record what could make the entry hard to place, without deciding anything from it:

- Tandem copies of the retrogene (from step 4), with their coordinates.
- Other genes whose coding exons overlap the retrogene on either strand.
- Whether the retrogene lies on one of the chromosome arms (`2L`, `2R`, `3L`, `3R`, `4`, `X`, `Y`) or on another sequence of the assembly. Give the RefSeq name of the contig as it is in the genome file.
- For every junction of `junctions.tsv`: the length of the parent's intron, and the lengths of the two coding exons that meet there. The project has rules about very short introns and exons. You are not told them, and you should not guess them. Record the lengths, and nothing more.

### Step 8. Flanks

Take 500 bases on each side of the retrogene, starting 150 bases away from the first and from the last base of the gene as the GTF gives it (the whole gene, with untranslated regions). Search each against the Release 6 genome with `blastn`.

- `unique`: one alignment of 200 bases or more at 90% identity or more, which is the flank itself, and no other alignment of 100 bases or more at 80% identity or more that covers half of the same bases.
- `not_unique`: another such alignment exists. Record where.
- `gap`: the flank holds an N.
- `contig_end`: fewer than 300 bases are left before the end of the contig.

### Step 9. The outcome of each entry

Apply this table from the top. The first line that fits gives the outcome and the first reason. Record every further reason that also holds, in `more_reasons`.

| Outcome | Reason | When |
|---|---|---|
| `not_assessable` | `retrogene_id_not_resolved` | Step 2 gave no single current gene for the retrogene, or the gene is not in the RefSeq annotation. |
| `not_assessable` | `parent_id_not_resolved` | The same for the parent. |
| `not_assessable` | `not_protein_coding_now` | The retrogene or the parent has no protein in the annotation. |
| `contradicted` | `below_the_published_thresholds` | The stated parent is not a hit in step 4. |
| `not_assessable` | `no_parent_intron_in_the_aligned_part` | Step 5 found no spanned intron. |
| `not_assessable` | `control_failed_at_the_parent` | No spanned junction of the entry is `intron_found` or `intron_shifted` in the control of step 6. |
| `contradicted` | `introns_at_the_retrogene` | Every spanned junction is `intron_there` at the retrogene. |
| `not_assessable` | `retrogene_locus_not_aligned` | No spanned junction is `joined`, and at least one is `not_aligned`. |
| `ambiguous` | `parent_not_unique` | At least one junction is `joined`, and `parent_unique` is no. |
| `ambiguous` | `tandem_copies` | At least one junction is `joined`, and the retrogene has a tandem copy. |
| `ambiguous` | `flank_not_unique` | At least one junction is `joined`, and a flank is not `unique`. |
| `verified` | `.` | At least one junction is `joined`, the parent is unique, there is no tandem copy, and both flanks are unique. |

`verified` means: in Release 6, this gene carries at least one exon junction of this parent without its intron, the parent is the only good candidate, and the place is unique. It does not mean that the gene arose by retroposition, that it is functional, or that Bai and others were right or wrong about it.

An `ambiguous` entry is a retrocopy by the same evidence, and something about its parent or its place is not unique. Those entries are valuable to the project. Do not try to resolve them.

### Step 10. Freeze

1. Check that `entries.tsv` has one line for every line of `original_entries.tsv`, in the same order, and that every line has an outcome.
2. Write `SHA256SUMS` over every file of the deliverables.
3. Write the report (section 7).
4. Tell Rhyker that the curation is frozen, and give him the SHA-256 of `entries.tsv` and of `junctions.tsv`. After that, change nothing. If you find an error later, say so, and leave the frozen files as they are. A corrected version is a new version with a new name, and the report of the error says what changed and why.

## 6. Deliverables

One folder, `bai-panel-curation/`, with:

| File | Content |
|---|---|
| `original_entries.tsv` | Step 1. |
| `entries.tsv` | One line per entry: `entry`, the published retrogene and parent IDs, the resolved `gene_id`, FBgn, and symbol of each with how it was resolved (step 2), `family`, the retrogene's contig, strand, start, and end, its numbers of introns (step 3), the columns of step 4, the parent's transcript and protein that were used (step 5), the numbers of junctions that are spanned, `joined`, `intron_there`, and `not_aligned`, the columns of step 7 that concern the entry, the two flanks with their coordinates and status (step 8), and `outcome`, `reason`, and `more_reasons` (step 9). |
| `junctions.tsv` | One line per entry and spanned parent intron: `entry`, the parent's `gene_id`, `transcript_id`, and `protein_id`, the intron's contig, strand, first base, last base, and length, the lengths of the coding exons before and after it in the order of the transcript, the position in the protein and the phase, the aligned amino acid pairs before and after (step 5), `control_at_parent` with any shift, the state at the retrogene, and the coordinates of the two codons there (step 6). |
| `family_members.tsv` | One line per entry and hit of step 4. |
| `judgments.tsv` | Every judgment the protocol left to you. |
| `inputs.tsv` | Every input: address, date, size, SHA-256, and for FlyBase the release. |
| `versions.txt` | Every program with its exact version, and the command lines with all options. |
| `scripts/` | Every script, in the order it is run. |
| `alignments/` | The protein-to-genome alignments of step 6 and the search results of steps 4 and 8, as the programs wrote them. |
| `log.md` | Rule 7 and rule 8. |
| `report.md` | Section 7. |
| `SHA256SUMS` | Step 10. |

Missing values are a dot. Several values in one field are joined by a comma. Tables are tab-separated with one header line.

Do not open a pull request, and do not put the folder into any repository. Rhyker passes it on.

## 7. The report

Short. In this order:

1. The statement of rule 8, and whether every rule of section 2 was kept. If one was not, which one, when, and what you saw.
2. The inputs and tools, with versions and checksums.
3. How many entries the published file holds, and how they came out: a table of outcome by reason.
4. How the IDs resolved: how many `current`, `renamed`, `split`, `merged`, `withdrawn`, `not_found`, and `not_in_this_annotation`, for retrogenes and for parents.
5. The control of step 6: how many spanned junctions, and how many came out `intron_found`, `intron_shifted`, and `not_found` at the parent.
6. Every case where a rule gave a result that looks wrong to you, with the entry number and what you would have expected. Do not change the result.
7. Every judgment, or a pointer to `judgments.tsv` if there are many.
8. What you could not do, and why.

## 8. What happens afterward

Not your task, and described here so that you know why the rules are what they are. The project freezes its own settings and its rule for matching one of your entries to one of its places. Only then does a fixed script compare the two, once. It reports all entries by outcome, and how many of the `verified` ones its method found. The panel is not used to choose any setting. Because the published genes are functional retrogenes that kept their coding sequence, the result will describe that kind of copy and no other.
