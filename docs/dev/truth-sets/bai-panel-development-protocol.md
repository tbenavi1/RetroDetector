# Protocol for looking into the entries of the Bai et al. panel that the detector missed

Version 0, proposed on 10 December 2026 and not yet reviewed. **It is written before anybody has looked at a single entry**, as the review agent asked in its review of run 007. Until it is reviewed and Rhyker agrees, nobody opens the reads, the alignments, or the rows of one entry to see why it was missed.

## Why

Run 007 set a result of this project beside the panel for the first time. Of the 65 verified entries, the assembly method found 34 and the detector of run 003 found 16. Set beside each other: 15 by both, 19 by the assembly method only, 1 by the detector only, and 30 by neither. The report gave no reason for any entry.

The panel is development data for the detector from now on (Rhyker, 10 December 2026). This protocol says how the misses are looked into, so that the looking is the same for every entry and a reason is counted and not picked.

## What the panel is and is not used for

- It is used to find where the detector loses the evidence of a copy that an assembly shows.
- It has no part in choosing a setting of the truth method. The matching rule stays version 1, byte for byte, and no entry of the curation is changed. If an entry of the curation looks wrong, that is written down as a question for Rhyker and every count stays as it is.
- The first score (run 007) is kept as it came out. A later score of a changed detector records the revision and the settings and is called "development-panel recovery". It is never called accuracy.
- A change to the detector that this work suggests is tested first on simulated reads and on data that are not the panel. The pairs of Tan et al. stay held out.

## What is known before the start

From the tables of run 007 (`docs/dev/run-reports/007/panel/`), counted and not looked into:

| Group | Entries | Their curated junctions that show the copy |
|---|---|---|
| Found by the assembly method only | 19 | 53: 51 with no support row in run 003, and 2 below the minimum, both in one entry |
| Found by the detector only | 1 | to be counted in step 1 |
| Found by both | 15 | to be counted in step 1 |
| Found by neither | 30 | 52 with no support row in run 003. The rest is counted in step 1 |

The numbers of the first and the last row are the review agent's. Step 1 counts all four rows again from the tables, and a difference from this table is reported and not smoothed.

Three things limit what can be concluded, and they are said in every report:

1. The panel's retrogenes are in the reference and most are old. The reads of run 001 are of another sample (`A4xISO1_F1`, `SRR10238607`), and the assembly method was scored on assemblies. The two methods were not asked the same question of the same data.
2. A junction with no support row has no reason attached. The row is missing because no molecule was counted, and that can come from the annotation, from the reads, from the alignment to the transcripts, or from the rule for spanning.
3. Protein identity says little about the nucleotides next to a junction, and nothing about age.

## The four groups

Every verified entry is in exactly one group, by the two entry tables of run 007 (`truth.k11_w3.entries.tsv` and `detector.run003.entries.tsv`), and the groups are fixed in step 1 before anything else is computed.

- **The 19** found by the assembly method only. They are the question.
- **The 1** found by the detector only.
- **The 15** found by both. All fifteen are controls. None is chosen, so that no choice of "matched" examples can bend the comparison.
- **The 30** found by neither. They stay in every table and every denominator. Their reasons are reported apart, since for them the assembly method failed too, and a copy that has diverged far is a likely reason and not a shown one.

The 13 ambiguous and the 19 not assessable entries are not looked into. They are counted in step 1 and left.

## The steps, the same for every junction

The unit is a curated junction that shows the copy (`junction_shows` of the curation), in a verified entry. Every step runs on all such junctions of all 65 entries in one pass, in the order of the entry number and then the junction. No step is skipped for a group, and no step is stopped early because a reason seems found.

A molecule is a read name. The cutoff is 10 molecules everywhere, the detector's minimum.

**Step 1. The accounting.** One row for each junction with its entry, its group, and what runs 003 and 007 say of it (`result`, `supporting_molecules`, and `molecules` of `detector.run003.junctions.tsv`, and `result` of `truth.k11_w3.junctions.tsv`). The table of the section above is made again from it.

**Step 2. The annotation.** Is the parent's intron of this junction in the junction table that run 003 counted on (`legacy.junctions.tsv`), under the parent gene, with the same coordinates? States: `in_the_table`, `under_another_gene_only`, `not_in_the_table`. Run 007 says that the table could assess every entry, so this step is expected to confirm it for each junction.

**Step 3. The sequences alone, without a read.** The parent's transcript of the curation is compared with the reference at the retrogene, with a method that does not depend on the detector's aligner or on the truth method's settings (`blastn -task blastn -word_size 7`, the transcript against the retrogene's stretch of the reference with 1,000 bases on each side). For the junction: is there an alignment that covers at least 20 transcript bases on each side of the junction with no gap of more than 3 bases at it, and what is the identity over the 50 transcript bases on each side? States: `no_alignment_across`, and identity in the bins `below 80`, `80 to 90`, `90 to 95`, `95 and above`. The bins are fixed here.

**Step 4. Reads at the copy.** In the genome alignment of run 001, how many molecules have a primary record that covers the curated `junction_interval` of the retrogene with at least 100 bases on each side? States: `none`, `fewer_than_10`, `10_or_more`. The names of these molecules are kept for the next steps.

**Step 5. Alignment to the parent's transcripts.** Of the molecules of step 4, how many have any record on any transcript of the parent gene, in the transcript alignment that run 003 counted on (`map-ont`), and apart from that in the `map-hifi` alignment of run 003 where it is still on scratch? The second count is described and decides no state.

**Step 6. Across the junction.** Of the molecules of step 5, how many have a record whose aligned stretch on the transcript covers the junction's position, and how many of those have a row in `junction_evidence.tsv` of the replay for this junction? For the molecules that cover the position and have no row, the reach on each side and the clipped bases are tabulated, since the rule for spanning is what left them out.

**Step 7. The genome stage.** Of the molecules with a row, the category that `genome-evidence` gave them in run 006 (probe 50), where run 006 has the junction.

**The state of a junction** is the first step at which fewer than 10 molecules are left:

| State | Meaning |
|---|---|
| `not_in_the_annotation` | step 2 is not `in_the_table` |
| `no_reads_at_the_copy` | fewer than 10 molecules in step 4 |
| `reads_not_aligned_to_the_parent` | 10 or more in step 4, fewer than 10 in step 5 |
| `aligned_and_not_across` | 10 or more in step 5, fewer than 10 that cover the junction's position |
| `across_and_not_counted` | 10 or more cover the position, fewer than 10 have a row |
| `counted_and_dropped_at_the_genome_stage` | 10 or more have a row, fewer than 10 are left after the genome stage |
| `called` | 10 or more are left |
| `contradiction` | the state does not agree with run 003's own result for the junction |

A `contradiction` is a finding about this protocol or about a table, and it is reported first. The state of step 3 is given beside the state of every junction and is not a part of it.

**The state of an entry** is the state of its junction that got furthest, in the order of the table.

## What is reported

- The junctions and the entries in each state, for each of the four groups, with the denominators of the table above.
- The states set against the bins of step 3, for each group.
- For the 15 controls: whether every junction that run 003 called has the state `called`. If not, the protocol does not measure what it claims to, and nothing else is concluded from it.
- No sentence that says why an entry was missed. The states say where the molecules were lost, and a reason needs the next section.

## Looking at single junctions, afterwards

Only after the tables of the steps exist and are committed. For each state and group, the junctions to look at are drawn and not chosen: the three with the smallest SHA-256 of the text `entry:junction`, or all if there are three or fewer. For those, the records are shown with the scripts of run 006, and what is seen is written as an observation about that junction. A general statement is made only with a count behind it.

## What is not done

- No setting of the detector or of an aligner is tried on the panel's reads to see whether an entry appears. A setting is changed for a reason, tested on simulation, and the panel is then scored once with it.
- No entry is moved between groups, and no junction is added to or taken from the curation.
- The assembly method is not run again.

## Open for the review

1. Is `blastn` with words of 7 an acceptable measure of the sequences alone, and are the windows (20 bases to count as across, 50 for the identity) and the bins right?
2. Step 4 asks for 100 bases on each side at the copy. For long reads that is small. Should it be the detector's own requirement instead?
3. The reads are of an F1 of A4 and ISO1. Should step 4 be split by haplotype where the two differ at the copy, or is the count of molecules enough for a first pass?
4. Is the draw by SHA-256 acceptable, and is three for each state and group enough?
5. The cluster agent needs a script and a run specification for steps 1 to 7. They are written after this protocol is reviewed, and the script is tested on made-up tables first.
