# How a result is set beside the panel of Bai et al.

Written by Claude on 10 December 2026, before any result of this project was set beside the panel. Status: **proposed, to be reviewed and then frozen**. The script `bai_panel_match.py` beside this file is the rule. This document says what the script does and why.

## What is frozen, and in what order

1. **The labels.** `bai-panel-curation/` was frozen with pull request 27. It is read as it is, and the script checks it against its checksums every time.
2. **This rule.** It is fixed before the first comparison. The script has no option that changes what matches, and its tolerance is a constant.
3. **The first comparison.** The detector and the truth method are scored first as they stand, and that result is kept with its revision and settings, whatever is changed afterward.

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
- **The junction in the retrogene**: `junction_interval`, either `between:A|B` (the junction lies between the neighboring bases A and B) or `X-Y` (it lies somewhere from just before X to just after Y, because the bases on the two sides of the intron are alike).

## The key: places in the genome, and no names

A result is matched to the panel **by coordinates on Release 6 only**.

- A junction of an annotation is the panel's junction when its intron has the same contig, first base, and last base. The transcript and its name play no part. The panel names RefSeq transcripts (`NM_…`), the truth method uses the same GTF, and the legacy tables of run 001 name the same introns under other transcript identifiers. All of them carry the place of the intron.
- Several transcripts can share an intron. All junctions with that intron are taken together.
- The junction table must give `contig`, `intron_start`, and `intron_end`, and the script stops when `intron_length` is not `intron_end - intron_start + 1`, since the positions would then mean something else.
- An intron of the panel that the junction table does not hold is reported as such (`intron_not_in_the_junction_table`) and is never counted as a miss of the method.

The one name that is compared is the gene identifier of the parent in the places table of the truth method (`Dmel_CG…`). It comes from the same GTF as the panel. As a check on that, the script reports for every matched intron whether the junction table gives it to the gene that the panel names.

## The three comparisons

### `rows`: the assembly truth method on Release 6

Inputs: the rows and the table per junction of `assembly_junctions.py` for `ref`, the junction table, the places of `locus_alleles.py places`, and what the other assemblies hold at them.

**For each junction of the panel**, the rows of the matching annotation junctions on the contig of the retrogene are looked at.

- A row has the junction after the base `min(left_position, right_position)`. When something lies between its two sides, it has two such bases, one on either side.
- The distance of a row from the panel's junction is 0 when one of those bases is among the bases that the panel allows, and otherwise the number of bases to the nearest one.
- **A row lies at the junction when the distance is 10 bases or less.** This is the one tolerance of the rule. It is the same 10 bases that the evidence stage allows for inserted bases at a junction. The script also counts how many matches are exact and how many lie within 3 bases, so that the effect of the tolerance can be read off without changing it.

| Result for a junction | Meaning |
|---|---|
| `joined` | A row at the junction is `no_intron` and is not set aside. The method found the junction of the retrocopy. |
| `joined_in_a_row_that_is_set_aside` | The only `no_intron` rows there are set aside for a short exon. |
| `row_in_another_state` | Rows lie at the junction, and none is `no_intron`. |
| `row_elsewhere_in_the_retrogene` | A row of the junction lies inside the retrogene, more than 10 bases from where the panel has it. |
| `no_row` | No row of the junction in the retrogene. |
| `intron_not_in_the_junction_table` | The annotation has no junction with that intron. |

**For each entry**, `found_by_a_junction` is `yes` when at least one junction that the panel shows as a retrocopy is `joined`. It is `no` when none is and at least one of them could have been: in the junction table, not set aside, and informative. It is a dot when none could have been, which is not a miss.

**Places.** `place_at_the_retrogene` asks the places table: does a place that counts overlap the span of the retrogene on its contig?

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
- An entry has `parent_detected` `yes` when at least one junction that the panel shows as a retrocopy is called.
- With a table of the genome evidence, the same is given for the molecules that are shown to lack the intron (`parent_detected_on_resolved`), and each junction says whether it met the minimum before that stage.

**What this is not.** A call of the parent's junction can come from another copy of the same parent, or from reads of the parent itself. So `parent_detected` is an upper bound on what the detector found of the panel, and a miss is a real miss. Two entries with the same parent are both `yes` from one call. The junction that the panel shows with its intron (entry 36) is counted apart (`other_junctions_called`).

### `calls`: the legacy workflow, parent and place

Input: the final results table of the legacy workflow, nine columns without a header. Its second column is where the transcript lies in the genome and its third where the copy lies. Contigs can be named by accession or by arm, and the panel gives both names. If no call lies on a contig that the panel names, the script stops, since the names are then not understood.

| Result for an entry | Meaning |
|---|---|
| `call_at_the_retrogene_of_the_parent` | A call whose copy overlaps the span of the retrogene, and whose transcript overlaps the span of the parent gene. |
| `call_at_the_retrogene_of_another_gene` | A call overlaps the retrogene, and its transcript lies elsewhere. |
| `parent_called_elsewhere_only` | The parent has a call, and none of its calls overlaps the retrogene. |
| `no_call` | Neither. |

Overlap is any shared base. The spans are those of `genes.tsv` in the panel.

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
- **A threshold.** Nothing here chooses a setting. The tolerance of 10 bases was fixed before any comparison, and a change to it after the first comparison would be a new rule with a new name.

## Questions for the review

1. Is 10 bases the right tolerance for a row at a junction, given that the panel already gives a stretch where the junction cannot be placed to the base?
2. Should a place count for an entry only when it holds a junction of the panel's own parent transcript, or is the parent gene enough, as written?
3. `parent_detected` is an upper bound. Is it worth reporting at all before the detector says where a copy lies, or should the first score of the detector be the `calls` comparison alone?
4. Is anything in the order of freezing missing?
