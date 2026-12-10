# Report: curation of the Bai et al. 2007 retrogene panel in Release 6

Curator: Claude (`claude-fable-5-2`), 9 December 2026 (local), for Rhyker.
Protocol: `bai-panel-curation-protocol.md`, SHA-256 `cb368a6c753da26dcb5f16d27988a43f8f410844c81f47991631c65950595330`.

Every statement is labelled **ran** (I ran it and saw the result), **read** (read in the source named), **inferred**, or **proposed**.

**The published file holds 97 entries, the number the paper gives. The count does not differ.** (**ran**)

**Result in one line:** of 97 entries, 65 are `verified`, 13 `ambiguous`, 0 `intron_present`, and 19 `not_assessable`. (**ran**)

## 1. What I knew beforehand, and the rules

- **Rule 8.** Before any work I wrote in `log.md` (section 0): nothing about RetroDetector, its repository, its results, or this panel was in my context, my memory (the memory folder was empty), or my instructions, other than the protocol file. I had general knowledge from training that the paper exists and of some well-known *Drosophila* retrogenes, and used none of it for a decision. Rhyker's message said that the review agent had already reviewed the protocol, whose header still says "draft, to be checked"; I proceeded on his statement. (**ran**, **read**)
- **Rules 1 to 3.** Kept. I wrote only in `/scratch/rranallo-benavidez/bai-panel/`, read no other folder under `/scratch/rranallo-benavidez/`, opened nothing of the RetroDetector repository, and ran nothing of that project. Two things outside the folder, for completeness: `mamba` keeps its package cache in its own default place, and I once wrote a temporary list of checksums into my session's scratch folder under `/tmp` and deleted it (logged). (**ran**)
- **Rule 4.** Kept. No transcript, cDNA, or coding nucleotide sequence was aligned to a genome. Nucleotide alignment was used for the flanks of step 8 only. The check script `09b_selfcheck.py` reads coding bases out of the genome by their annotated coordinates and translates them; it aligns nothing. (**ran**)
- **Rule 5.** Kept. No threshold was changed and no criterion added. The program options were fixed and logged before step 4. Where the protocol was silent I made a judgment and recorded it (item 9).
- **Rule 6.** Kept. 97 lines in, 97 lines out, same order, every line with an outcome. (**ran**)
- **Rules 7, 9, 10.** Kept: `log.md`, the labels here, and the sources named in `judgments.tsv` and `inputs.tsv`.
- **One thing Rhyker should decide on** (**proposed**): four parental symbols are in no FlyBase list as written (`Rpl37a`, `Robl`, `Genel(2)01810`, `Cr1`). The protocol gives a rule for ambiguous symbols and none for these. I resolved them from Additional data file 2 of the same paper, which gives a CG identifier for every pair. They keep the status `not_found` with `(judgment)` in `entries.tsv`. Read strictly, entries 17, 37, 47, and 82 would be `not_assessable` with reason `parent_not_resolved`; as curated, 17, 47, and 82 are `verified` and 37 is `not_assessable` for another reason.

## 2. The check on the method as a whole

**Passed.** Of 200 spanned junctions, the control at the parent is `exact` for 198, `shifted` for 0, and `missing` for 2: 99.0% are `exact` or `shifted`, against the line of 90%. (**ran**)

The two missing controls are junction 6.2 (an intron of 63 bases) and junction 53.1 (an intron of 60 bases). In both, miniprot writes the intron as a deletion of 21 and of 20 codons (`21D`, `20D`) and not as an intron. (**ran**, **read** in `alignments/step6_miniprot/entry_6.parent.paf` and `entry_53.parent.paf`.) **Inferred:** an intron whose length is a multiple of three and that holds no stop codon can be cheaper for miniprot as a deletion than as an intron.

A check that I read miniprot's alignments correctly (`step6_parse_check.txt`, **ran**): in all 197 alignments the operations add up to the end coordinate that miniprot gives, and all 255 intron operations begin GT (253) or GC (2) and end AG. A second check (`selfcheck.txt`, **ran**): for all 200 junctions the expected codons translate to the retrogene's amino acids of the pair, the parent's annotated intron begins GT or GC and ends AG, and anchors and phase follow from the coding bases before the intron.

## 3. Inputs and tools

Inputs (**ran**; all in `inputs.tsv` with address, date, size, and SHA-256):

| Input | SHA-256 | Note |
|---|---|---|
| Additional data file 1 (PDF, 4 pages) | `6b147887...b94628134` | |
| Additional data file 2 (`.xls`) | `96fe52a5...937879b0` | Cross-check of step 2, source of 8 judgments |
| Genome `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz` | `e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d` | **Matches the protocol** |
| Annotation `..._genomic.gtf.gz` | `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` | **Matches the protocol.** Header: FlyBase Release 6.54 (**read**) |
| Proteins `..._protein.faa.gz` | `4bf959b0...6edc2d9dff` | All 30,802 `protein_id` values of the GTF's CDS lines are in it; 0 are not |
| FlyBase `fbgn_annotation_ID` and `fb_synonym` tables | in `inputs.tsv` | Release **FB2026_03** (**read**) |

Tools (**ran**; command lines in `versions.txt`): BLAST+ 2.17.0 (`blastp`, default scoring; `blastn -task blastn -dust no`), miniprot 0.18-r281 (`-p 0 --outs=0`, all else default), poppler 26.12.0, Python 3.12.16. Installed with mamba into `work/env/` in my folder, as Rhyker allowed. Neither exonerate nor DIAMOND was needed.

The whole curation was run a second time from the inputs with `scripts/run_all.sh`; every table and every alignment file came out byte for byte the same. (**ran**)

## 4. The entries as published

97 rows: 18, 31, 30, and 18 on the four pages. (**ran**) What I checked:

- The row count of each page, by the script and by eye on a rendering of each page. The same.
- The last row of each page and the first of the next. No row wraps across a page break.
- No cell runs over two lines, no column slipped: every row has 11 fields, and no table-like line failed to parse.
- A second extraction (`pdftotext -raw`) confirms all 97 rows, token for token.
- I read the retrogene and parental-gene columns of every row on the rendered pages against the table. The numeric columns I compared for the first and last row of each page and scattered rows, not every cell.
- The header names "Chr." and "Intron #" occur twice; the columns are named with `(retrogene)` and `(parental gene)`. The cells are unchanged, including `Genel(2)01810` (entry 47), which is what the PDF holds.
- **Read** (caption): 76 typical, 11 with recruited introns or exons, 6 partial, 6 from three tandem duplications. That sums to 99; **inferred**: the 11 include 2 of the partial ones, and the rows are 76 + 9 + 6 + 6 = 97.

## 5. How the names resolved

(**ran**; `resolved_names.tsv`, FlyBase FB2026_03)

| Kind | Retrogenes | Parents |
|---|---|---|
| CG identifier, `current` | 63 | 42 |
| CG identifier, `renamed` / `split` / `withdrawn` / `not_found` | 0 | 0 |
| Symbol, `current_symbol` | 21 (3 with a Greek letter written out) | 22 (5 with a Greek letter written out) |
| Symbol, `earlier_symbol` | 13 | 25 (1 through a full name, `Cervantes`) |
| Symbol, `ambiguous_symbol`, resolved by judgment | 0 | 4 (entries 2, 24, 45, 70) |
| Symbol, `not_found`, resolved by judgment | 0 | 4 (entries 17, 37, 47, 82) |
| Total | 97 | 97 |

- All 194 names end at a gene that is in the GTF, `protein_coding`, with `gene_id` = `Dmel_` + the FlyBase annotation ID and the same FBgn. None is `not_in_this_annotation`.
- `merged`: FlyBase lists earlier IDs for 43 of the retrogenes' genes and 58 of the parents' genes. The tables do not tell a merger from a renaming, so this column is a flag and not a count of mergers. One case is visible in the names: the parent of entry 46, published as α-Man-I, is now CG42275 (alpha-Man-Ia), which took in CG32684, CG32682, CG18799, and CG17809; Additional data file 2 names CG32684.
- Cross-check against Additional data file 2 (`adf2_crosscheck.tsv`): all 97 retrogenes and the 89 parents resolved by rule agree with the CG identifiers of that file (88 directly, 1 as an earlier ID). For the 8 parents resolved by judgment the agreement is by construction.

## 6. The three questions

**`junction_evidence`, over all 97 entries** (**ran**)

| Value | Reason | Entries | Which |
|---|---|---|---|
| `joined` | | 78 | |
| `intron_present` | | 0 | |
| `not_assessable` | `published_pair_not_reproduced` | 4 | 48, 51, 62, 88 |
| `not_assessable` | `no_spanned_junction` | 8 | 1, 24, 26, 29, 55, 57, 58, 77 |
| `not_assessable` | `no_junction_shows_anything` | 7 | 37, 43, 45, 49, 73 (`not_aligned`); 42 (`off_target`); 53 (`control_missing`) |
| `not_assessable` | `retrogene_not_resolved`, `parent_not_resolved`, `no_protein`, `passing_junctions_do_not_agree` | 0 | |

So 78 of the 97 could be assessed for this question, and all 78 are `joined`.

Junctions: 200 spanned; 185 show `retrocopy`, 1 shows `intron` (36.2), 14 show `nothing` (9 `not_aligned`, 2 `off_target`, 2 `control_missing`, 1 `unclear_between_anchors`). No junction is `conflicting_chains`.

**`parent`, over the 78 entries with `joined`** (**ran**)

| Value | Entries | Which |
|---|---|---|
| `clear` | 74 | |
| `family` | 4 | 71, 72, 74, 75 |
| `uncertain` | 0 | |
| `not_assessable` | 0 | |

At the level of junctions that show `retrocopy`: 171 `only_candidate`, 4 `clear`, 9 `family`, 1 `uncertain` (66.6, a fallback of one amino acid on each side).

**`placement`, over the 78 entries with `joined`** (**ran**)

| Value | Entries | Which |
|---|---|---|
| `unique` | 69 | |
| `tandem_copies` | 7 | 31, 92, 93, 94, 95, 96, 97 |
| `flank_not_unique` | 2 | 54 (right flank), 90 (left flank) |
| `not_assessable` | 0 | |

No flank holds an N, none is at a contig end, and every flank finds its own place over 500 bases at 100%. All retrogenes lie on the chromosome arms (2L 19, 2R 17, 3L 24, 3R 25, X 12).

**`outcome`, over all 97 entries** (**ran**)

| Outcome | Entries |
|---|---|
| `verified` | 65 |
| `ambiguous` | 13 (31, 54, 71, 72, 74, 75, 90, 92 to 97) |
| `intron_present` | 0 |
| `not_assessable` | 19 |

Families: 90. Six hold more than one entry: entries 56 and 66 (parent Cnx99A); 59 and 75 (actins); 63 and 76 (parent CkIα); 69, 92, and 93 (parent Vha16); 94 and 95; 96 and 97. (**ran**)

## 7. Published pairs

93 of 97 published pairs are reproduced. (**ran**) The four that are not, each with its best pair by bit score:

| Entry | Retrogene / parent | Identity | Coverage of the retrogene's protein | Coverage of the parent's protein |
|---|---|---|---|---|
| 48 | CG17003 / CG3967 | 53.061 | 0.6725 | 0.4100 |
| 51 | CG18735 / CG4386 | 60.465 | 0.7060 | 0.6882 |
| 62 | CG13069 / CG13067 | 67.742 | 0.3093 | 0.3924 |
| 88 | Gskt / Sgg | 71.758 | 0.6926 | 0.2971 |

All four fail on coverage, none on identity. This says that today's proteins, measured as in step 4, do not reach the published thresholds. It does not say that the published pairs are wrong.

## 8. Cases where a rule gave a result that looks wrong to me

No result was changed.

1. **Entries 26, 29, 55: `no_spanned_junction`, because of which pair is the representative one.** The representative pair is the qualifying pair with the highest identity. In each of these, that is a pair with a shorter protein of the parent whose transcript has no intron between coding segments, while another qualifying pair of the same parent, with a lower identity, a higher bit score, and a longer alignment, is with a protein whose transcript has one (entry 26: 53.4% against 52.1%; entry 29: 62.7% against 58.5%; entry 55: 72.7% against 69.1%; `pairs.tsv`). I would have expected a junction to be examined. (**ran**)
2. **Entries 37, 43, 45, 49, 73: `not_aligned`, because miniprot writes no alignment at all in the retrogene's window.** The pairs are reproduced by blastp at 53% to 62% identity, the parent proteins are 97 to 202 amino acids long, and the control at the parent is `exact` for all nine junctions. I would have expected an alignment at the retrogene. **Inferred:** miniprot does not seed on proteins this short and this diverged. These five say nothing against the retrogenes; they are a limit of the tool the protocol names. (**ran**)
3. **Entry 42 (CG13078 / CG13077): `off_target`.** The parent lies next to the retrogene, inside the retrogene's window of 2,000 bases on each side. miniprot writes one alignment, at the parent itself, and none at the retrogene (identity of the pair 50.2%). (**ran**)
4. **Entry 53 (CG1409 / Blp): `control_missing` at its only junction**, which is `joined` at the retrogene. The control fails for the reason given in item 2 of this report (an intron of 60 bases written as a deletion). Entry 6 has the same at junction 6.2 and is `joined` through junction 6.3. (**ran**)
5. **Entries 24, 57, 58, 77: `no_spanned_junction`, because the parent's introns lie at the very start or end of the protein or outside the alignment.** Entry 58 (αTub84D): the only intron follows amino acid 1. Entry 57: after amino acid 3. Entry 24: one intron in codon 10 (9 amino acids before it), the other 3 amino acids before the end. Fifteen amino acids, of which 10 aligned, do not exist there. Entry 77: the alignment begins after the intron (3 of 15 aligned before it). (**ran**)
6. **Entry 1 (RpS15Ab / RpS15Aa): `no_spanned_junction`, because the parent has no intron between coding segments.** All four introns of the parent's transcripts lie in the 5' untranslated region; the published table gives the parent 2 introns. The protocol looks at coding junctions only. (**ran**)
7. **Entry 36 (CG9150 / CG8757): `verified`, with one junction that shows `intron`.** Junction 36.1 shows `retrocopy`. At junction 36.2 the retrogene has an annotated intron of its own, 57 bases (2L, `NT_033779.5` 6067809 to 6067865), exactly where the parent's intron falls, and miniprot writes an intron there. The rule makes the entry `joined` because one junction shows `retrocopy`. A copy that is joined at one junction and has an intron at the next is not what a plain retrocopy looks like, and I would have flagged it. (**ran**)
8. **Entry 86 (CG6208 / γSnap): junction 86.2 is `unclear_between_anchors`.** blastp and miniprot place parent amino acid 44 at retrogene codons 18 bases apart, so 18 fewer bases are found between the two codons than expected. The other three junctions show `retrocopy`. (**ran**)
9. **Entry 51 misses the pair threshold narrowly**: coverage of the parent's protein 0.6882 against 0.70. (**ran**)
10. **Entry 68 (CG9722 / Nmda1) is `clear` though one of its two junctions is `family`** (margin 0.9 points to CG3814 at junction 68.2); junction 68.3 is `only_candidate`, and the rule takes the best junction. Entries 60 and 80 are `clear` with a competitor at a margin of 21.6 and 11.2 points. (**ran**)
11. **Entry 31 (Pp2B-14D) is `ambiguous` for a tandem copy that the paper does not list as one**: CanA-14F (CG9819) qualifies, lies within 20,000 bases, and has no intron inside the aligned stretch. The paper's three tandem events are entries 92 to 97, which come out as expected. (**ran**; the remark about the paper is **read** from the caption of Additional data file 1.)
12. **miniprot writes some alignments more than once** with the options I chose (`-p 0 --outs=0`). At seven junctions (entries 93 to 96) two or four on-target alignments exist; they are copies of one alignment and give one answer, so none is `conflicting_chains`. (**ran**)

## 9. Judgments

All 35 are in `judgments.tsv`: 8 about single entries (which gene a parental symbol means: entries 2, 17, 24, 37, 45, 47, 70, 82) and 27 general ones, each with reason and source. Those that could move a result:

- The four `not_found` parents resolved from Additional data file 2 (item 1 above).
- miniprot options `-p 0 --outs=0`, so that every alignment in a window is written.
- `blastn -task blastn` for the flanks, because the default task (megablast) misses alignments near 80% identity.
- Flank coordinates: `start-649..start-150` and `end+150..end+649`. If the project counts the 150 bases differently, the flanks shift by one base.
- "Covers half of the flank" is read as one single other alignment; the share covered by all others together is recorded in `step8_entries.tsv`.
- Near the ends of a protein, the existing amino acids are counted and 10 aligned are still needed.

## 10. What I could not do, and what I did not do

- I did not read the text of the paper. The 50% identity and 70% coverage thresholds are in the protocol as **read** by the review agent; I did not verify them.
- I did not compare every numeric cell of the PDF by eye. Two extractions agree on all of them. The numeric columns are used for nothing.
- FlyBase's tables are release FB2026_03 and the GTF is FlyBase 6.54 (2023). For all 194 names the two agree on annotation ID and FBgn, so the gap had no effect here.
- For five entries the protocol's tool for step 6 gives no alignment (item 8.2). The protocol allows exonerate only if miniprot cannot be had, so I did not try it.
- Nothing else was left undone.

## Files

Deliverables of section 6: `original_entries.tsv`, `entries.tsv`, `junctions.tsv`, `family_members.tsv`, `family_junctions.tsv`, `judgments.tsv`, `inputs.tsv`, `versions.txt`, `scripts/`, `alignments/`, `log.md`, `report.md`, `SHA256SUMS`.

Tables of the single steps, which the scripts write and read, kept for tracing: `resolved_names.tsv`, `adf2_crosscheck.tsv` (step 2); `genes.tsv`, `transcripts.tsv`, `protein_check.txt` (step 3); `pairs.tsv`, `step4_entries.tsv` (step 4); `step5_junctions.tsv`, which also lists the 41 parent introns that are not spanned (step 5); `step6_windows.tsv`, `step6_junctions.tsv`, `step6_parse_check.txt` (step 6); `step7_junctions.tsv` (step 7); `step8_entries.tsv` (step 8); `summary.txt` (the counts quoted here); `selfcheck.txt`.

In `junctions.tsv` a junction is named `<entry>.<number of the parent's intron in its transcript>`. Where several on-target alignments exist, their values are joined by commas.
