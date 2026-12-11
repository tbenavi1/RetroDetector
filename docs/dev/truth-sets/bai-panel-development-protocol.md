# Protocol for looking into the entries of the Bai et al. panel that the detector missed

Version 0, proposed on 10 December 2026 and revised after its first and its second review (`Claude outputs/RetroDetector PR35 through PR38 review 2026-12-10.md` and `… second review 2026-12-10.md`). Not yet approved. **It is written before anybody has looked at a single entry**, as the review agent asked in its review of run 007. Until it is approved and Rhyker agrees, nobody opens the reads, the alignments, or the rows of one entry to see why it was missed.

## Why

Run 007 set a result of this project beside the panel for the first time. Of the 65 verified entries, the assembly method found 34 and the detector of run 003 found 16. Set beside each other: 15 by both, 19 by the assembly method only, 1 by the detector only, and 30 by neither. The report gave no reason for any entry.

The panel is development data for the detector from now on (Rhyker, 10 December 2026), and copies that have diverged from their parent stay in scope (Rhyker, 7 and 10 December 2026). This protocol says how the misses are looked into, so that the looking is the same for every entry and a reason is counted and not picked.

## What the panel is and is not used for

- It is used to find where the detector loses the evidence of a copy that an assembly shows.
- It has no part in choosing a setting of the truth method. The matching rule stays version 1, byte for byte, and no entry of the curation is changed. If an entry of the curation looks wrong, that is written down as a question for Rhyker and every count stays as it is.
- The first score (run 007) is kept as it came out. A later score of a changed detector records the revision and the settings and is called "development-panel recovery". It is never called accuracy.
- A change to the detector that this work suggests is tested first on simulated reads and on data that are not the panel. The pairs of Tan et al. stay held out.

## What is known before the start

From the tables of run 007 (`docs/dev/run-reports/007/panel/`), counted by the review agent and not looked into. Step 1 counts them again, and a difference from this table is reported and not smoothed.

| Group | Entries | Verified junctions that show the copy | Called in run 003 | Below ten | No support row |
|---|---:|---:|---:|---:|---:|
| Found by the assembly method only | 19 | 53 | 0 | 2 | 51 |
| Found by the detector only | 1 | 1 | 1 | 0 | 0 |
| Found by both | 15 | 40 | 40 | 0 | 0 |
| Found by neither | 30 | 52 | 0 | 0 | 52 |
| All verified | 65 | 146 | 41 | 2 | 103 |

The tables of run 007 have 185 such junctions, because they also hold the ambiguous entries. Of the 146, 107 have more than one junction of a transcript at their intron. The curated place of the junction in the retrogene (`junction_interval`) is a boundary between two bases for 72 and a range for 74.

Four things limit what can be concluded, and they are said in every report:

1. The panel's retrogenes are in the reference and most are old. The reads of run 001 are of another sample (`A4xISO1_F1`, `SRR10238607`), and the assembly method was scored on assemblies. The two methods were not asked the same question of the same data.
2. The frozen score of the detector says whether a junction of the parent was called, by the place of the intron alone. It does not say that the reads came from this retrogene. A call can come from another copy of the same parent.
3. A junction with no support row has no reason attached. The row is missing because no molecule was counted, and that can come from the annotation, from the reads, from the alignment to the transcripts, or from the rule for spanning.
4. Protein identity says little about the nucleotides next to a junction, and nothing about age.

## The four groups

Every verified entry is in exactly one group, by the two entry tables of run 007 (`truth.k11_w3.entries.tsv` and `detector.run003.entries.tsv`), and the groups are fixed in step 1 before anything else is computed.

- **The 19** found by the assembly method only. They are the question.
- **The 1** found by the detector only.
- **The 15** found by both. All fifteen are controls. None is chosen, so that no choice of "matched" examples can bend the comparison.
- **The 30** found by neither. They stay in every table and every denominator. Their reasons are reported apart, since for them the assembly method failed too, and a copy that has diverged far is a likely reason and not a shown one.

The 13 ambiguous and the 19 not assessable entries are not looked into. They are counted in step 1 and left.

## Names, places, and molecules

- **The unit** is a curated junction that shows the copy (`junction_shows` is `retrocopy`), in a verified entry: 146 junctions. Every step runs on all of them in one pass, in the order of the entry number and then the junction. No step is skipped for a group, and none is stopped early because a reason seems found.
- **The junctions of transcripts that belong to a curated junction** are those of the junction table of run 003 (`legacy.junctions.tsv`) whose intron has the same contig, first base, and last base as the curated intron, whatever their gene. That is the key of the frozen matching rule for the detector, and it is not changed.
- **Gene names.** The curation names genes `Dmel_CG…` and the legacy tables `CG…`. Both names are kept as they are written, and one table gives the crosswalk: the legacy name is the curated name without the prefix `Dmel_`. With it, the parent is found in the legacy table for all 146 junctions, and without it for none (review agent). A parent that the crosswalk does not find is listed and is not guessed. The crosswalk is used only where a step asks for the transcripts of the parent gene.
- **A molecule** is a read group and a read name. The cutoff is 10 molecules, the detector's minimum.
- **The junction point** of the retrogene is read from `junction_interval` with `junction_points` of `bai_panel_match.py`: `first` and `last`, the first and the last base that the junction can lie directly after. For a boundary the two are equal. For a range they differ, and the junction lies after one of the bases from `first` to `last`.
- **Two aligned bases lie at the junction point** when this holds for their two places in the genome, whichever strand the alignment is on. The strand is checked first, as each step says. The two places are then put in the order of the genome, `lo` and `hi`, and three things are asked: `lo <= last`, `hi > first`, and `hi - lo - 1 <= (last - first) + 3`. Example, for a boundary after base 100 (`first` and `last` are 100): the transcript base before the junction and the one after it lie at 100 and 101 when the retrogene is on the plus strand, and at 101 and 100 when it is on the minus strand. Both are `lo` 100 and `hi` 101, and both pass. 99 and 100 do not pass (`hi > first` fails), and 100 and 106 do not (five bases between, and three are allowed).

## Part A. The frozen endpoint, made again. This is the control.

**Step 1. The accounting.** One row for each of the 146 junctions with its entry, its group, the junctions of transcripts that belong to it, and what runs 003 and 007 say of it: `result` and `supporting_molecules` of `detector.run003.junctions.tsv`, and `result` of `truth.k11_w3.junctions.tsv`. The column `molecules` of the detector's table is a dot for every junction and is not used. The table of the section above is made again from these rows.

**Step 2. The replay.** From the evidence table that run 003 counted (`replay/ont_run001/ont_run001.junction_evidence.tsv`, with its recorded overhang of 10 bases and insertion allowance of 10), the distinct molecules of every junction of a transcript that belongs to a curated junction are counted again, over all reads. For each such junction the count must equal `supporting_molecules` of the support table of run 003, with a junction that has no row in that table taken as zero, as the frozen matcher takes it, and for each curated junction the largest of them and the call (any junction of a transcript with 10 or more) must equal what run 007 published.

**A difference in step 2 stops the interpretation.** It is reported first, with the junction and both numbers, and nothing of Part B is concluded until it is explained. Part A is the only place where this protocol asks that something equal run 003.

## Part B. Where the molecules are. These are descriptions.

Nothing in Part B has to equal the frozen result, and it can rightly differ. Ten molecules can support a junction of the parent while nine of them come from this copy. Ten can come from the copy while the genome stage leaves one out. Six molecules on each of two transcripts are twelve for the intron while neither transcript reaches ten. Each of these is reported as what it is.

**Step 3. The annotation.** Is the parent's intron in the junction table of run 003, and under which genes? States: `under_the_parent` (by the crosswalk), `under_another_gene_only`, `not_in_the_table`.

**Step 4. The sequences alone, without a read.**

- The parent's transcript of the curation (`parent_transcript_id`) is the query. The subject is the reference from 1,000 bases before the retrogene to 1,000 bases after it.
- `blastn -task blastn -word_size 7 -dust no -soft_masking false -evalue 10`, with the version recorded. The method depends neither on the detector's aligner nor on the truth method's settings.
- **An alignment qualifies for a junction** when all of these hold: it lies on the strand of the retrogene, the transcript base before the junction and the one after it are both inside it, the two reference bases that they are aligned to lie at the junction point by the rule above, which puts them in the order of the genome first, and it has at least 20 aligned transcript bases on each side of the junction. An alignment that lies only in the 1,000 bases beside the retrogene, or on the other strand, never qualifies.
- **Of several that qualify,** the one with the highest bit score is taken, then the lowest reference start, then the lowest transcript start.
- **Identity** is the identical columns over all alignment columns, gaps included, in the window of up to 50 transcript bases on each side of the junction. **Coverage** is how many of those 100 transcript bases are inside the alignment. Both are reported as numbers.
- **States:** `no_alignment_across` (with a note whether any alignment on the right strand lies inside the retrogene at all), `partial_window` when an alignment qualifies and fewer than 50 bases are available on a side, and otherwise the bin of the identity. The bins are half-open and fixed here: below 80, 80 to below 90, 90 to below 95, and 95 to 100. A `partial_window` junction is given its bin as well.

**Step 5. Reads at the copy.** In the genome alignment of run 001, a record covers the junction of the retrogene when it has at least 100 aligned reference bases (`M`, `=`, `X`) at or before base `first`, and at least 100 behind base `last`. For a range, both ends of the range are asked for, so a record that reaches only one of them does not cover the junction.

- Clipped and inserted bases count for nothing. Deleted and skipped bases (`D`, `N`) count for nothing on either side.
- A record with one deletion or one skip of more than 10 bases that takes away base `first`, base `last + 1`, or any base between them does not cover the junction. Such records are counted apart (`gap_at_the_junction`), because a haplotype without the retrogene looks like that. A deletion or a skip that lies wholly before `first` or wholly behind `last + 1` does not disqualify, and its bases count for nothing.
- Primary and supplementary records count alike, and secondary records do not. Mapping quality is reported and is no condition.
- A molecule counts once. States: `none`, `1_to_9`, `10_or_more`. The names of these molecules are kept for step 6.

The two parents of the F1 are pooled in this first pass. Beside each junction the table shows what run 007 found at the place in the ISO1 and the A4 assemblies (`state_in_iso1` and `state_in_a4` of its entry table). No read is given to a haplotype here. That is kept for reads that show a difference between the strains by themselves.

**Step 6. From the copy to the evidence.** Of the molecules of step 5:

- how many have any record on a transcript of the parent gene (by the crosswalk) in the transcript alignment that run 003 counted on (`map-ont`), and, as a second and separate count, in the `map-hifi` alignment of run 003 where it is still on scratch,
- how many of those have a record whose aligned stretch on the transcript covers the junction's position with the 10 bases of overhang on each side that run 003 asked for,
- and how many of those have a row in the evidence table of run 003 for a junction that belongs to the curated junction. For those that cover the position and have no row, the inserted bases in the overhang window and the clipped bases are tabulated, since the rule for spanning left them out.

**Step 7. From the evidence to the copy: the same stretch of the read.** A long read can cover the copy and align to the parent's transcript with another part of itself. So for every evidence row of a junction that belongs to a curated junction, over all reads, the two read bases at the junction (`read_base_before` and `read_base_after` of the evidence of run 006, whose rows are those of run 003 with these columns added) are followed through the genome records of that read:

| State of a row | Meaning |
|---|---|
| `conflicting` | more than one record holds both read bases, at different places, and one of the places is the copy. This goes before `at_the_copy`: one matching place among several is not a place |
| `at_the_copy` | one record holds both read bases, on the retrogene's contig and on the strand that the retrogene and the row's strand on the transcript give, and the two reference bases lie at the junction point by the rule above. No other record holds both at another place |
| `two_records` | no record holds both read bases, and each is aligned in a record of its own. Where the two records lie is written down, and the row is not at the copy |
| `at_another_place` | both read bases are aligned in one record, and not at the copy |
| `name_only` | as `at_another_place` or `two_records`, and another record of the same read covers the copy by step 5. The read is at the copy and this row is not |
| `not_projectable` | a read base lies in a clip or an insertion of every record, or the read has no genome record |

The states are asked in this order, and a row has the first that holds, with `name_only` going before `at_another_place` and `two_records`.

A molecule is `at_the_copy` for a curated junction when one of its rows is and none of its rows for that junction is `conflicting`, whatever the transcript. A molecule with a `conflicting` row is `conflicting`.

**Step 8. Pooled over the transcripts.** For each curated junction: the distinct molecules over all junctions of transcripts that belong to it, beside the largest count of a single one (the frozen number), and the same restricted to transcripts of the parent gene. A curated junction that has 10 or more pooled and fewer than 10 on every transcript is flagged.

**Step 9. The genome stage.** For the same rows, the category that `genome-evidence` gave in run 006 at a probe of 50, and for each junction of a transcript whether it met the minimum before and after that stage. The molecules that the stage leaves out are counted, and so are those among them that step 7 found `at_the_copy`.

## What is reported for a junction

**All the numbers, so that no loss is hidden:** the molecules at the copy (step 5), of those on a transcript of the parent, of those across the junction, of those with an evidence row (step 6), **of those with a row that is `at_the_copy` (steps 5 and 7 together)**, the supporters of run 003 and how many of them are `at_the_copy` (step 7), the pooled count (step 8), and what the genome stage leaves (step 9).

**One descriptive state,** read from the copy's side. It is the first of these that holds:

| State | Meaning |
|---|---|
| `not_in_the_annotation` | step 3 is `not_in_the_table` |
| `no_reads_at_the_copy` | no molecule in step 5 |
| `few_reads_at_the_copy` | 1 to 9 molecules in step 5 |
| `reads_not_aligned_to_the_parent` | 10 or more at the copy, fewer than 10 of them on a transcript of the parent |
| `aligned_and_not_across` | 10 or more on a transcript, fewer than 10 across the junction |
| `across_and_not_counted` | 10 or more across, fewer than 10 with an evidence row |
| `counted_by_name_only` | 10 or more molecules of the copy have an evidence row, and fewer than 10 of them have a row that is `at_the_copy`. The reads lie at the copy and their rows come from another part of them |
| `counted_at_the_copy` | 10 or more molecules of step 5 have an evidence row that is `at_the_copy` |

**Flags, apart from the state and never part of its order:**

- `called_in_run_003`: the frozen result.
- `replay_differs`: step 2 found a difference. Expected for none.
- `pooled_only`: 10 or more pooled over the transcripts and fewer than 10 on each (step 8).
- `supporters_elsewhere`: called in run 003 with fewer than 10 supporters `at_the_copy` (step 7).
- `counted_and_not_called`: the state is `counted_at_the_copy` and run 003 did not call the junction.
- `lost_at_the_genome_stage`: met the minimum before the genome stage of run 006 and not after it.

**The state of an entry** is the state of its junction that got furthest, in the order of the table, with the flags of all its junctions.

## What is reported overall

- The junctions and the entries in each state and with each flag, for each of the four groups, with the denominators of the table above. Rates use all junctions of a group, never the ones that were drawn.
- The states set against the bins and the numbers of step 4, for each group.
- The result of Part A, first.
- No sentence that says why an entry was missed. The states say where the molecules were lost, and a reason needs the next section.

## Looking at single junctions, afterwards

Only after the tables of the steps exist and are committed. For each state and group, three junctions are drawn and not chosen, or all if there are three or fewer. They illustrate, and no rate is taken from them.

The key of a junction is the text `entry:junction`, with the two values exactly as the columns `entry` and `junction` of `bai-panel-curation/junctions.tsv` have them, joined by one colon, without spaces and without a line end, encoded as UTF-8. The junctions are ordered by the lowercase hexadecimal SHA-256 of that key, and by the key itself if two were ever equal, and the first three are taken.

For those, the records are shown with the scripts of run 006, and what is seen is written as an observation about that junction. A general statement is made only with a count behind it.

## What is not done

- No setting of the detector or of an aligner is tried on the panel's reads to see whether an entry appears. A setting is changed for a reason, tested on simulation, and the panel is then scored once with it.
- No entry is moved between groups, and no junction is added to or taken from the curation.
- The assembly method is not run again.

## After the approval

The script and the specification for the cluster are written then, and not before. The script is tested on made-up tables first, with at least these cases: molecules divided between two transcripts of one intron, a read that covers the copy and aligns to the parent with another part of itself, a curated junction that is a range and one that is a boundary, each on both strands, a record that reaches only one end of a range, ten molecules that cover the copy and have all their rows elsewhere, a row whose two read bases lie in two records, a row with a matching place and a second place, a junction without any support, a molecule that the genome stage rightly leaves out, and a parent that the crosswalk does not find. All 15 controls and all 30 entries found by neither stay in it.

## What the first review changed

- **The control is the frozen endpoint made again (Part A).** The first version asked that reads at the copy, pooled over transcripts and after the genome stage of run 006, come out as run 003 did. Those are other questions than the one run 003 answered, and they can rightly differ. They are descriptions now (Part B), and disagreement is a flag outside the ordered states.
- **Names and the same stretch of the read.** The crosswalk between `Dmel_CG…` and `CG…` is written down, and an evidence row belongs to the copy only when the read bases at the junction lie at the copy in the genome (step 7).
- **The accounting** is the review agent's: 146 verified junctions, and `supporting_molecules` for the published number.
- **The five answers:** the comparison of the sequences has its rules for strand, place, choice among several alignments, denominators, bins, and a partial window. The 100 bases at the copy stay as a description, with zero told from one to nine and with rules for gaps, clips, and supplementary records. The F1 is pooled, with the two assemblies beside it. The draw has its exact key, and rates use all junctions. The script comes after the approval, with the test cases named above.

## What the second review changed

- **The order of the genome.** The rule for two bases at the junction point compared the base before with the base after in the order of the transcript, which is the wrong way round for a retrogene on the minus strand: 87 of the junctions, 43 of them exact boundaries. The strand is checked first now, and the two places are then ordered as the genome has them. The rule is written once and used in steps 4 and 7, with an example on each strand.
- **A range.** A record covers a junction that is a range only with 100 aligned bases at or before its first point and 100 behind its last, and the text says which deletions and skips disqualify.
- **A name is not a place.** Ten molecules can lie at the copy and have all their rows from another part of the read. That is `counted_by_name_only` now, and `counted_at_the_copy` asks that the same molecule has a row at the copy. A conflicting place goes before a matching one, and two read bases in two records are a state of their own.
- **The replay** takes a junction without a support row as zero, as the frozen matcher does.
