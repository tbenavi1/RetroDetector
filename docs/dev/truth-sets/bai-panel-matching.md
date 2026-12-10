# How a result is set beside the panel of Bai et al.

Written by Claude on 10 December 2026, before any result of this project was set beside the panel, and revised the same day after its first review. Status: **version 1, proposed, to be approved and then frozen**. The script `bai_panel_match.py` beside this file is the rule. This document says what the script does and why.

## What is frozen, and in what order

1. **The labels.** `bai-panel-curation/` was frozen with pull request 27. It is read as it is, and the script checks it against its checksums every time.
2. **This rule.** It is fixed before the first comparison. The script has no option that changes what matches, and its tolerance is a constant. The script writes its version into every summary. Any later change to what matches is a new version under a new number, and the results of version 1 stay as they are.
3. **The freeze record** (below): the digests of the rule and the script, the revision and the settings of each thing that is scored, the endpoints and their denominators, and how the two seed settings are reported. It is written before anyone sees a result.
4. **The first comparison.** The detector and the truth method are scored first as they stand, and that first output is kept with the checksums of its inputs, whatever is changed afterward.

Rhyker decided on 10 December 2026 that the detector may then be developed against the panel. Every number from it is therefore reported as **development-panel recovery**, and a held-out claim needs other data. The panel has no part in choosing a setting of the assembly truth method.

**Nobody who can still change the rule has compared a result with the panel.** I wrote the rule from the formats of the tables and from the panel alone. The tests of the script use the real panel and tables of results that are made up. The comparison itself is run by the HPC agent from run specification 007, after the review of this rule.

## What the panel gives

97 entries, each a retrogene of Release 6 and the parent gene that Bai et al. published for it. For 78 of them the curation found at least one junction of the parent that the retrogene spans and shows joined: 185 such junctions in all.

| Outcome | Entries | What it means here |
|---|---|---|
| `verified` | 65 | The junction evidence is `joined`, the parent is `clear`, and the placement is `unique`. 23 of them rest on one junction. |
| `ambiguous` | 13 | The junction evidence is `joined`, and the parent or the placement is not clear: tandem copies (7), a family (4), or a flank that is not unique (2). |
| `intron_present` | 0 | No entry was classified so. |
| `not_assessable` | 19 | No spanned junction (8), no junction that shows anything (7), or the published pair was not reproduced (4). This is not a negative: nothing is known. |

For each junction the panel gives two places.

- **The intron at the parent**: `intron_contig`, `intron_first`, `intron_last`, the first and last base of the intron in Release 6.
- **The junction in the retrogene**: `junction_interval`, either `between:A|B` (the junction lies between the neighboring bases A and B, 97 junctions) or `X-Y` (it lies somewhere from just before X to just after Y). For 101 junctions that stretch is three bases, one codon that the curation could not divide between the two exons.
- **Two junctions have a longer stretch, and neither shows a retrocopy.** At 36.2 the retrogene kept an intron of 57 bases, and the stretch is that intron. At 86.2 the curation could not place 21 bases. A stretch like that is sequence of the retrogene between two exons. It is not a place where a junction may lie anywhere (see `rows` below). The script stops if a junction that shows a retrocopy ever has a stretch longer than the tolerance.
- **The strand of the retrogene** (`retrogene_strand`). The curation counted an alignment only on that strand.

## The key: places in the genome, and one name

A result is matched to the panel **by coordinates on Release 6**. What else is asked depends on the comparison.

| Comparison | The key |
|---|---|
| `rows`, the assembly truth method | The place of the intron, **and the gene of the transcript must be the curated parent gene**. A row must also lie on the strand of the retrogene. |
| `support`, the detector | The place of the intron alone. Its tables name genes otherwise than the panel does. |
| `calls`, the legacy workflow | The span of the retrogene and the span of the parent gene alone. |

- A junction of an annotation is the panel's junction when its intron has the same contig, first base, and last base. The transcript and its name play no part. The panel names RefSeq transcripts (`NM_…`), the truth method uses the same GTF, and the legacy tables of run 001 name the same introns under other transcript identifiers. All of them carry the place of the intron.
- Several transcripts can share an intron. All junctions with that intron are taken together, with one limit for the truth method (next point).
- **For the truth method, the junction must belong to the curated parent gene.** Two genes can have the same intron. A row of a transcript of another gene is not the parent's junction found, so only transcripts whose gene is the panel's parent gene are eligible and contribute rows. Every isoform of the parent that has the intron qualifies. Rows of other genes with the same intron are shown as a diagnostic and count for nothing.
- The junction table must give `contig`, `intron_start`, and `intron_end`, and the script stops when `intron_length` is not `intron_end - intron_start + 1`, since the positions would then mean something else.
- An intron of the panel that the junction table does not hold is reported as such (`intron_not_in_the_junction_table`) and is never counted as a miss of the method.

The one name that is compared is the gene identifier of the parent (`Dmel_CG…`), in the junction table and in the places table of the truth method. Both come from the same GTF as the panel. The tables of the detector and of the legacy workflow name genes otherwise (`CG…`), so `support` and `calls` go by places alone and show the gene names without asking for them.

## The three comparisons

### `rows`: the assembly truth method on Release 6

Inputs: the rows and the table per junction of `assembly_junctions.py` for `ref`, the junction table, the places of `locus_alleles.py places`, and what the other assemblies hold at them.

**For each junction of the panel**, the rows of the matching annotation junctions on the contig of the retrogene are looked at.

- **The row must be on the strand of the retrogene.** A row says on which strand of the assembly the transcript was aligned, and the panel says on which strand the retrogene lies. A row on the other strand is not the junction found. It is counted apart.
- A row has the junction after the base `min(left_position, right_position)`. When something lies between its two sides, it has two such bases, one on either side.
- The distance of a row from the panel's junction is 0 when one of those bases is among the bases that the panel allows, and otherwise the number of bases to the nearest one.
- **A row lies at the junction when the distance is 10 bases or less.** This is the one tolerance of the rule. It is a design choice, fixed beforehand, for how far an aligner may place a junction from where a protein alignment projected it. It was not measured, and nothing calibrates it. The script also counts how many matches are exact and how many lie within 3 bases, among the junctions that are eligible, so that the effect of the tolerance can be read off without changing it.
- A junction is **eligible** when the junction table holds its intron in a transcript of the parent gene, it is not set aside for a short exon, and it is informative.

| Result for a junction | Meaning |
|---|---|
| `joined` | A row at the junction, on the strand of the retrogene, is `no_intron` and is not set aside. The method found the junction of the retrocopy. |
| `joined_on_the_other_strand` | The only such rows are on the other strand. Not a junction found. |
| `joined_in_a_row_that_is_set_aside` | The only `no_intron` rows there are set aside for a short exon. |
| `row_in_another_state` | Rows lie at the junction, and none is `no_intron`. |
| `row_elsewhere_in_the_retrogene` | A row of the junction lies in the retrogene, more than 10 bases from where the panel has it. |
| `no_row` | No row of the junction in the retrogene. |
| `intron_only_under_another_gene` | The annotation has that intron only in transcripts of another gene than the panel's parent. Not eligible, and not a miss. |
| `intron_not_in_the_junction_table` | The annotation has no junction with that intron. |

Each junction also says how many joined rows of other genes with the same intron lie there (`joined_rows_of_other_genes`), and the summary counts the junctions that are not found while such a row is there (`joined_only_in_a_row_of_another_gene`).

**The two junctions over a longer stretch** (36.2 and 86.2) are never `joined`, and they are in no count of junctions found. They get one of four results, from rows on the strand of the retrogene.

| Result | Meaning |
|---|---|
| `gap_between_the_ends_of_the_stretch` | A row that is not `no_intron` has the stretch between its two sides, each within 10 bases of an end. It agrees with the panel that something lies between the two exons there. |
| `joined_at_an_end_of_the_stretch` | A `no_intron` row with one of its two junction bases within 10 bases of one end. Both bases are asked of both ends. |
| `joined_inside_the_stretch` | A `no_intron` row inside the stretch, with both bases further from both ends. |
| `nothing_at_the_stretch` | None of these. |

**For each entry**, `found_by_a_junction` is `yes` when at least one junction that the panel shows as a retrocopy is `joined`. It is `no` when none is and at least one of them is eligible. It is a dot when none is eligible, which is not a miss. **This is the stronger of the two measures:** it asks for the intron of the curated junction in a transcript of the curated parent gene, the strand of the retrogene, and a joined row where the panel projects the junction. Any transcript of the parent that shares the intron qualifies, so an equivalent isoform is not penalized.

**Places, a second and weaker measure.** `place_at_the_retrogene` asks the places table: does a place that counts overlap the span of the retrogene on its contig? It says that the method has a copy of the parent gene at the locus. It does not say that the curated junction was found.

| Result for an entry | Meaning |
|---|---|
| `place_of_the_parent` | Yes, and the place holds a junction of the parent gene that the panel names. |
| `place_of_another_gene` | Yes, and none of those places names that gene. The genes are listed. |
| `place_that_is_set_aside` | Only places that are set aside overlap it. |
| `no_place` | No place overlaps it. |

For a `place_of_the_parent`, the state of that place in each other assembly is carried over from `locus_alleles.py compare` (`state_in_iso1`, and so on), without a judgment.

### `support`: the detector, parent detection

Inputs: a support table of `retrodetector junction-evidence` or `genome-evidence`, and the junction table of that run.

The detector counts reads that support a junction of the **parent's transcript**. It does not say where the copy lies. So this comparison can say one thing: **whether the detector called a junction of the parent that the panel shows joined in a retrocopy.**

- A junction is `called` when a matching junction has `meets_min_support` `yes`, `support_below_the_minimum` when it has support and does not meet it, and `no_support` when it is not in the table.
- An entry has `parent_detected` `yes` when at least one junction that the panel shows as a retrocopy is called, and `no` when none is and the junction table holds at least one of them. It is `intron_not_in_the_junction_table` when the table holds none, and a dot when the entry has no such junction.
- **What a table measures is read from its columns.** A table of the genome evidence tells the molecules that are shown to lack the intron from the others. For such a table the same is given for those molecules alone (`parent_detected_on_resolved`), and a junction without a row in it is a measured no. For a table without those columns the value is a dot, for every entry, and the summary has no such count.

**What this is not.** A positive is an upper bound on the attribution of that junction signal to this retrogene. The call can come from another copy of the same parent, or from reads of the parent itself. A parent-level call is not a localization, and it is not reported as one. Two entries with the same parent are both `yes` from one call. The junction that the panel shows with its intron (36.2) is counted apart (`other_junctions_called`).

**What a negative is.** No matching junction of the parent met the minimum in these reads. That is what was observed. Whether it is a false negative for a locus needs two more things that this comparison does not have: that the sequenced sample carries the retrogene, and that the locus could be called in it. Release 6 does not establish the genotype of an F1 of two strains. The design treats inheritance from a parental assembly as a prediction (`DESIGN.md`).

### `calls`: the legacy workflow, parent and place

Input: the final results table of the legacy workflow, nine columns without a header. Its second column is where the transcript lies in the genome and its third where the copy lies. Contigs can be named by accession or by arm, and the panel gives both names. If no call lies on a contig that the panel names, the script stops, since the names are then not understood.

| Result for an entry | Meaning |
|---|---|
| `call_at_the_retrogene_of_the_parent` | A call whose copy overlaps the span of the retrogene, and whose transcript overlaps the span of the parent gene. |
| `call_at_the_retrogene_of_another_gene` | A call overlaps the retrogene, and its transcript lies elsewhere. |
| `parent_called_elsewhere_only` | The parent has a call, and none of its calls overlaps the retrogene. |
| `no_call` | Neither. |

Overlap is any shared base. The spans are those of `genes.tsv` in the panel.

## The freeze record

Fixed here, before any result is seen.

| What | Fixed as |
|---|---|
| Rule and script | Version 1. Their SHA-256 digests are taken from the approved commit and written into the report of run 007 before the first comparison, with the digest of the panel's `SHA256SUMS`. |
| Truth method, what is scored | `assembly_junctions.py` and `locus_alleles.py` at the commit of run 007, with their defaults (short exons 22 and 20), on the alignments of run 004 to Release 6. |
| Truth method, endpoint | **Primary:** `found_by_a_junction` among the 65 verified entries. **Secondary:** `place_of_the_parent` among the same 65. |
| The two seed settings | Both are reported in full, side by side, `k11_w3` first. **The headline is `k11_w3`**, the only setting that got a full run under the rules of run 004. No setting is chosen from this comparison. Every entry for which the two settings differ is listed. |
| Detector, what is scored | The support table that run 003 made from the alignments of run 001 with `retrodetector junction-evidence`, at the commit and settings that run report 003 records (minimum of 10 molecules). The report of run 007 quotes them. |
| Detector, endpoint | `parent_detected` among the 65 verified entries, with the number that the junction table could not assess. An upper bound, labeled so. |
| Legacy workflow, what is scored | The final table of run 001, at the commit and settings of run report 001. |
| Legacy workflow, endpoint | `call_at_the_retrogene_of_the_parent` among the 65 verified entries. |
| Denominators | The 65 verified entries for every headline. Beside each: the 62 of the strict reading, and the 13 ambiguous entries apart. The 19 entries that are not assessable are in no denominator. |
| Later results | The genome evidence stage (run 006) is scored later, as a separately versioned result with its own revision. It is not part of the first comparison. |

The first output of each comparison is preserved in the report of run 007 with the checksums of its inputs, which the script writes into each summary.

## How the numbers are reported

Every summary gives its counts **for each outcome of the panel apart**, and never as one share of 97.

1. **Recovery among the 65 verified entries** is the headline, beside the counts for the 13 ambiguous ones.
2. **The 19 entries that are not assessable are reported as not assessable.** A hit or a miss there says nothing, and they are in no denominator.
3. **The strict reading**: the same count without the three verified entries whose parent no list holds under its published name (17, 47, and 82, `not_found(judgment)`), so among 62. Rhyker accepted the curator's resolution of those names, and the strict count shows what rests on it.
4. **Entry 36** is `verified` with one junction that shows the retrocopy and one that shows an intron. It is named in every summary.
5. The 23 verified entries that rest on one junction can be read from `junctions_show_retrocopy` in the table of entries.
6. With every score: the revision of the code, the settings, and the checksums of the inputs. The script writes the checksums and the digest of the panel into its summary.

## What the rule does not decide

- **Whether a place of the truth method is right.** A `place_of_another_gene` at a retrogene can be a wrong parent in the panel, a wrong place in the method, or a gene family. Those are looked at one by one.
- **False positives.** The panel lists retrogenes that someone found. A call that is not in it is not thereby wrong.
- **Copies that the reference lacks.** The panel is of Release 6.
- **Whether the sequenced sample carries a retrogene.** See "What a negative is" above.
- **A threshold.** Nothing here chooses a setting. The tolerance of 10 bases was fixed before any comparison, and a change to it after the first comparison would be version 2.

## What the first review changed (10 December 2026)

The review agent ran the first draft on invented rows only and asked for these changes, all made before any comparison.

- A row on the other strand scored as the junction found. The strand of the retrogene is now part of the match.
- A joined row anywhere inside the intron that the retrogene kept at 36.2 scored as exact. A stretch longer than the tolerance now has results of its own and is never a junction found.
- Resolved support was reported as `no` for a table that does not measure it, and left out for one that does and has no row. It now goes by the columns of the table.
- The tolerance is described as a design choice. The insertion allowance of the evidence stage measures another quantity and calibrates nothing here.
- The junction measure is the stronger claim and the place measure the weaker one, as the review advised. The parent gene stays the key of the place measure.
- A negative of the detector is reported as observed, without a claim about the genotype of the sample.
- The freeze record was added.

A second review, again with invented rows only, asked for three more.

- A row of another gene with the same intron scored as the parent's junction found. Only transcripts of the curated parent gene are now eligible, and rows of other genes are a diagnostic.
- At a longer stretch, only the lower of a joined row's two junction bases was asked of the ends. Both are now asked of both ends, and a `no_intron` row is never a gap between the ends.
- The record before the comparison in run 007 now lists the six tables of what the other assemblies hold.
