# Run report 020: the mapped reads of line 335 at the junction of T09

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 14 December 2026
Specification: `docs/dev/run-specs/020-the-mapped-reads-of-line-335-at-the-junction-of-t09.md`

**All of it ran, in one Slurm job, once:** the start block and steps A to E, in the order of the specification. No command failed, and nothing was started again. **[ran]**

**This is an exploratory analysis of one gene in one line, after the test on Tan et al. 2016. It is not a second scoring.** The result of run 019 for T09 is zero and stays zero, whatever this run shows. **[read]** (the specification)

**This report does not interpret beyond the table of outcomes of the specification.** It does not say that the line has or lacks a copy, and it does not say where reads were lost. No outcome of this run says either. **[read]** (the specification)

**No gene was looked up.** Nothing in this report comes from FlyBase, from a list of known retrogenes, from the paper of Tan et al., or from the web. The gene of this run is the one that the specification names, `Dmel_CG3631`. **[ran]**

`RUN_COMMIT`: `58da2bb9fc9361034bc12d4e85f3a9e4039329e5`, typed into the job script from the message that started the run, in a new clone. The job tested that its checkout was at that commit and clean. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. The outcome

**The outcome is `unresolved_few_or_conflicting_spliced_readings`** (`out/t09.summary.json`, and the one line that step D printed). **[ran]**

The sentence of the specification for it, with the numbers of this run: "1 molecule had a spliced record and no with-intron record at the assay junction. 0 additional molecules had both." **There is no conclusion.** **[ran]**

From the molecules of both runs together, in either mapping, with one reading only: `S` = 1 (`spliced` alone at the intron of the assay), `W` = 19 (`with_intron` alone there), `C` = 10 (`spliced` alone at the comparator), and `B` = 0 (both ways at the intron of the assay). The cutoff of the specification is 5: `C` and `W` are 5 or more, and `S` is between 1 and 4. **[ran]**

The molecules in either mapping, for the two runs apart and together (`molecules_in_either_mapping` of `out/t09.summary.json`): **[ran]**

| Intron | Run | `spliced` alone | `with_intron` alone | Both ways (`spliced_and_with_intron`) |
|---|---|---:|---:|---:|
| the intron of the assay | `SRR018521` | 1 | 13 | 0 |
| the intron of the assay | `SRR018522` | 0 | 6 | 0 |
| the intron of the assay | both runs together | 1 | 19 | 0 |
| the comparator | `SRR018521` | 4 | 11 | 0 |
| the comparator | `SRR018522` | 6 | 10 | 0 |
| the comparator | both runs together | 10 | 21 | 0 |

**The result of run 019 for T09 is zero and is not changed** (`the_result_of_run_019_is_unchanged` is `true`). **[ran]**

## 2. Whether a record passes the screen of run 019 at the junction of the assay

`agrees_with_the_zero_of_run_019` is `true`: 0 records on a transcript and 0 molecules pass the screen of run 019 at the junction of the assay (`at_the_assay_junction_passing_the_screen_of_run_019` of `out/t09.summary.json`). Run 019 counted no molecule there. **[ran]**

## 3. The reading at the intron of the assay and at the comparator

Every reading at the intron of the assay (`NT_033777.3:14880795-14880957`) and at the comparator (`NT_033777.3:14881797-14881852`), for the records on the transcripts, on the genome, and for both together (`either`), for each run and for both, over all mapping qualities (`out/t09.reading.tsv`, the rows with `mapping_quality` `all`). A molecule has one reading, and a molecule that reads both ways is in the line `spliced_and_with_intron` and in no other: **[ran]**

| Intron | Mapping | Reading | `SRR018521`: molecules | `SRR018521`: from primary records alone | `SRR018522`: molecules | `SRR018522`: from primary records alone | Both runs: molecules | Both runs: from primary records alone | Both runs: records |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `NT_033777.3:14880795-14880957` | transcripts | `spliced_and_with_intron` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | transcripts | `spliced` | 1 | 1 | 0 | 0 | 1 | 1 | 3 |
| `NT_033777.3:14880795-14880957` | transcripts | `with_intron` | 4 | 4 | 2 | 2 | 6 | 6 | 6 |
| `NT_033777.3:14880795-14880957` | transcripts | `cannot_tell` | 1 | 1 | 1 | 1 | 2 | 2 | 8 |
| `NT_033777.3:14880795-14880957` | transcripts | `neither` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | transcripts | `no_anchor_in_an_exon` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | transcripts | `does_not_reach` | 24 | 24 | 17 | 17 | 41 | 41 | 136 |
| `NT_033777.3:14880795-14880957` | transcripts | `no_sequence` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | genome | `spliced_and_with_intron` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | genome | `spliced` | 1 | 1 | 0 | 0 | 1 | 1 | 1 |
| `NT_033777.3:14880795-14880957` | genome | `with_intron` | 13 | 13 | 6 | 6 | 19 | 19 | 22 |
| `NT_033777.3:14880795-14880957` | genome | `cannot_tell` | 1 | 1 | 1 | 1 | 2 | 2 | 2 |
| `NT_033777.3:14880795-14880957` | genome | `neither` | 3 | 3 | 1 | 1 | 4 | 4 | 4 |
| `NT_033777.3:14880795-14880957` | genome | `no_anchor_in_an_exon` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | genome | `does_not_reach` | 34 | 34 | 24 | 24 | 58 | 58 | 82 |
| `NT_033777.3:14880795-14880957` | genome | `no_sequence` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | either | `spliced_and_with_intron` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | either | `spliced` | 1 | 1 | 0 | 0 | 1 | 1 | 4 |
| `NT_033777.3:14880795-14880957` | either | `with_intron` | 13 | 13 | 6 | 6 | 19 | 19 | 28 |
| `NT_033777.3:14880795-14880957` | either | `cannot_tell` | 1 | 1 | 1 | 1 | 2 | 2 | 10 |
| `NT_033777.3:14880795-14880957` | either | `neither` | 3 | 3 | 1 | 1 | 4 | 4 | 4 |
| `NT_033777.3:14880795-14880957` | either | `no_anchor_in_an_exon` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14880795-14880957` | either | `does_not_reach` | 35 | 35 | 24 | 24 | 59 | 59 | 218 |
| `NT_033777.3:14880795-14880957` | either | `no_sequence` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | transcripts | `spliced_and_with_intron` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | transcripts | `spliced` | 4 | 4 | 6 | 6 | 10 | 10 | 30 |
| `NT_033777.3:14881797-14881852` | transcripts | `with_intron` | 2 | 2 | 3 | 3 | 5 | 5 | 5 |
| `NT_033777.3:14881797-14881852` | transcripts | `cannot_tell` | 5 | 5 | 2 | 2 | 7 | 7 | 19 |
| `NT_033777.3:14881797-14881852` | transcripts | `neither` | 7 | 7 | 1 | 1 | 8 | 8 | 16 |
| `NT_033777.3:14881797-14881852` | transcripts | `no_anchor_in_an_exon` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | transcripts | `does_not_reach` | 22 | 22 | 11 | 11 | 33 | 33 | 129 |
| `NT_033777.3:14881797-14881852` | transcripts | `no_sequence` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | genome | `spliced_and_with_intron` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | genome | `spliced` | 2 | 2 | 4 | 4 | 6 | 6 | 6 |
| `NT_033777.3:14881797-14881852` | genome | `with_intron` | 11 | 11 | 10 | 10 | 21 | 21 | 21 |
| `NT_033777.3:14881797-14881852` | genome | `cannot_tell` | 4 | 4 | 2 | 2 | 6 | 6 | 6 |
| `NT_033777.3:14881797-14881852` | genome | `neither` | 14 | 14 | 1 | 1 | 15 | 15 | 15 |
| `NT_033777.3:14881797-14881852` | genome | `no_anchor_in_an_exon` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | genome | `does_not_reach` | 24 | 24 | 10 | 10 | 34 | 34 | 46 |
| `NT_033777.3:14881797-14881852` | genome | `no_sequence` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | either | `spliced_and_with_intron` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | either | `spliced` | 4 | 4 | 6 | 6 | 10 | 10 | 36 |
| `NT_033777.3:14881797-14881852` | either | `with_intron` | 11 | 11 | 10 | 10 | 21 | 21 | 26 |
| `NT_033777.3:14881797-14881852` | either | `cannot_tell` | 5 | 5 | 2 | 2 | 7 | 7 | 25 |
| `NT_033777.3:14881797-14881852` | either | `neither` | 14 | 14 | 1 | 1 | 15 | 15 | 31 |
| `NT_033777.3:14881797-14881852` | either | `no_anchor_in_an_exon` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `NT_033777.3:14881797-14881852` | either | `does_not_reach` | 24 | 24 | 10 | 10 | 34 | 34 | 175 |
| `NT_033777.3:14881797-14881852` | either | `no_sequence` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

In these rows the count from the primary records alone is the count from all records, in every line. The same counts by mapping quality (0, 1 to 19, 20 to 59, and 60 or more) are in the file. **[ran]**

## 4. The molecules that read as spliced, set against the screen of run 019

The molecules that read `spliced`, and apart from them those that read `spliced_and_with_intron`, each in exactly one line of the screen of run 019, at the intron of the assay and at the comparator (`out/t09.screen.tsv`, whole for these two introns). The lines of a reading add up to the molecules of that reading in section 3: **[ran]**

| Intron | Reading | In the screen of run 019 | `SRR018521` | `SRR018522` | Both runs |
|---|---|---|---:|---:|---:|
| the intron of the assay | `spliced` | `a_record_passes` | 0 | 0 | 0 |
| the intron of the assay | `spliced` | `left_short` | 0 | 0 | 0 |
| the intron of the assay | `spliced` | `right_short` | 1 | 0 | 1 |
| the intron of the assay | `spliced` | `both_short` | 0 | 0 | 0 |
| the intron of the assay | `spliced` | `too_many_inserted` | 0 | 0 | 0 |
| the intron of the assay | `spliced` | `mixed` | 0 | 0 | 0 |
| the intron of the assay | `spliced` | `no_such_record_reads_as_spliced` | 0 | 0 | 0 |
| the intron of the assay | `spliced` | `no_nearby_record_on_a_transcript_with_this_junction` | 0 | 0 | 0 |
| the intron of the assay | `spliced_and_with_intron` | `a_record_passes` | 0 | 0 | 0 |
| the intron of the assay | `spliced_and_with_intron` | `left_short` | 0 | 0 | 0 |
| the intron of the assay | `spliced_and_with_intron` | `right_short` | 0 | 0 | 0 |
| the intron of the assay | `spliced_and_with_intron` | `both_short` | 0 | 0 | 0 |
| the intron of the assay | `spliced_and_with_intron` | `too_many_inserted` | 0 | 0 | 0 |
| the intron of the assay | `spliced_and_with_intron` | `mixed` | 0 | 0 | 0 |
| the intron of the assay | `spliced_and_with_intron` | `no_such_record_reads_as_spliced` | 0 | 0 | 0 |
| the intron of the assay | `spliced_and_with_intron` | `no_nearby_record_on_a_transcript_with_this_junction` | 0 | 0 | 0 |
| the comparator | `spliced` | `a_record_passes` | 4 | 5 | 9 |
| the comparator | `spliced` | `left_short` | 0 | 0 | 0 |
| the comparator | `spliced` | `right_short` | 0 | 1 | 1 |
| the comparator | `spliced` | `both_short` | 0 | 0 | 0 |
| the comparator | `spliced` | `too_many_inserted` | 0 | 0 | 0 |
| the comparator | `spliced` | `mixed` | 0 | 0 | 0 |
| the comparator | `spliced` | `no_such_record_reads_as_spliced` | 0 | 0 | 0 |
| the comparator | `spliced` | `no_nearby_record_on_a_transcript_with_this_junction` | 0 | 0 | 0 |
| the comparator | `spliced_and_with_intron` | `a_record_passes` | 0 | 0 | 0 |
| the comparator | `spliced_and_with_intron` | `left_short` | 0 | 0 | 0 |
| the comparator | `spliced_and_with_intron` | `right_short` | 0 | 0 | 0 |
| the comparator | `spliced_and_with_intron` | `both_short` | 0 | 0 | 0 |
| the comparator | `spliced_and_with_intron` | `too_many_inserted` | 0 | 0 | 0 |
| the comparator | `spliced_and_with_intron` | `mixed` | 0 | 0 | 0 |
| the comparator | `spliced_and_with_intron` | `no_such_record_reads_as_spliced` | 0 | 0 | 0 |
| the comparator | `spliced_and_with_intron` | `no_nearby_record_on_a_transcript_with_this_junction` | 0 | 0 | 0 |

So, of the 1 molecule that read `spliced` at the intron of the assay: 1 `right_short`. Of the 10 at the comparator: 9 `a_record_passes`, 1 `right_short`. **[ran]**

## 5. This run beside run 019, intron by intron

For the records on the transcripts, the molecules with a record that `passes` the screen (`screen_of_run_019` in `out/t09.points.tsv`), beside `molecules` of `out/t09.run019_introns.tsv`, which is what the screen of run 019 counted at an intron before the genome stage. Step E wrote 3 rows of the gene from the table of run 019, and an intron without a row there had no molecule in that table. `supporting` is the count after the genome stage and is another thing: **[ran]**

| Intron | Place | This run, `SRR018521` | This run, `SRR018522` | This run, both runs | Run 019, `molecules` | Run 019, `supporting` | This run and `molecules` of run 019 are equal |
|---|---|---:|---:|---:|---:|---:|---|
| `NT_033777.3:14879761-14879831` | other | 0 | 0 | 0 | no row | no row | yes |
| `NT_033777.3:14879766-14879831` | other | 0 | 0 | 0 | no row | no row | yes |
| `NT_033777.3:14880044-14880163` | other | 0 | 2 | 2 | 2 | 2 | yes |
| `NT_033777.3:14880795-14880957` | target | 0 | 0 | 0 | no row | no row | yes |
| `NT_033777.3:14881536-14881595` | other | 3 | 2 | 5 | 5 | 5 | yes |
| `NT_033777.3:14881797-14881852` | comparator | 6 | 5 | 11 | 11 | 11 | yes |

**The two are equal at every one of the six introns,** where an intron without a row in the table of run 019 is taken as no molecule there. **[ran]**

## 6. The points table

The points table for the intron of the assay (`NT_033777.3:14880795-14880957`), as molecules, for each run and both, in both mappings (`out/t09.points.tsv`; the counts of records are in the file). `left_end` is the last base of the exon before the intron and `right_end` the first base of the exon after it, with the bases clipped there as the bin. `aligned_over` at an end is from the exon into the intron, by the shorter side. `left_135`, `left_90`, `right_90`, and `right_135` are the four places for comparison inside the exons. **No ratio is formed from these counts.** The lines of `screen_of_run_019` are in section 5: **[ran]**

| Point | Measure | Bin | Transcripts, `SRR018521` | Transcripts, `SRR018522` | Transcripts, both | Genome, `SRR018521` | Genome, `SRR018522` | Genome, both |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `intron` | `near` | all | 30 | 20 | 50 | 52 | 32 | 84 |
| `intron` | `near_by_mapping_quality` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `intron` | `near_by_mapping_quality` | 1-19 | 0 | 0 | 0 | 0 | 0 | 0 |
| `intron` | `near_by_mapping_quality` | 20-59 | 1 | 0 | 1 | 2 | 0 | 2 |
| `intron` | `near_by_mapping_quality` | 60+ | 29 | 20 | 49 | 50 | 32 | 82 |
| `junction` | `aligned_over_the_junction` | 1-4 | 2 | 1 | 3 | 0 | 0 | 0 |
| `junction` | `aligned_over_the_junction` | 5-9 | 1 | 0 | 1 | 0 | 0 | 0 |
| `junction` | `aligned_over_the_junction` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `junction` | `aligned_over_the_junction_with_inserted_bases` | all | 0 | 0 | 0 | 0 | 0 | 0 |
| `junction` | `reads_as_spliced_by_shorter_side` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `junction` | `reads_as_spliced_by_shorter_side` | 5-9 | 1 | 0 | 1 | 1 | 0 | 1 |
| `junction` | `reads_as_spliced_by_shorter_side` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_end` | `aligned_over` | 1-4 | 0 | 0 | 0 | 3 | 1 | 4 |
| `left_end` | `aligned_over` | 5-9 | 0 | 0 | 0 | 3 | 2 | 5 |
| `left_end` | `aligned_over` | 10+ | 0 | 0 | 0 | 3 | 1 | 4 |
| `left_end` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_end` | `ends_there` | 1-4 | 2 | 1 | 3 | 0 | 0 | 0 |
| `left_end` | `ends_there` | 5-9 | 1 | 0 | 1 | 1 | 0 | 1 |
| `left_end` | `ends_there` | 10+ | 0 | 1 | 1 | 0 | 0 | 0 |
| `right_end` | `aligned_over` | 1-4 | 0 | 0 | 0 | 3 | 2 | 5 |
| `right_end` | `aligned_over` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_end` | `aligned_over` | 10+ | 0 | 0 | 0 | 7 | 3 | 10 |
| `right_end` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_end` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_end` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_end` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `aligned_over` | 1-4 | 4 | 4 | 8 | 5 | 4 | 9 |
| `left_90` | `aligned_over` | 5-9 | 8 | 2 | 10 | 8 | 2 | 10 |
| `left_90` | `aligned_over` | 10+ | 2 | 2 | 4 | 3 | 3 | 6 |
| `left_90` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `ends_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `aligned_over` | 1-4 | 0 | 3 | 3 | 1 | 3 | 4 |
| `left_135` | `aligned_over` | 5-9 | 1 | 1 | 2 | 1 | 1 | 2 |
| `left_135` | `aligned_over` | 10+ | 3 | 1 | 4 | 4 | 1 | 5 |
| `left_135` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `ends_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `aligned_over` | 1-4 | 2 | 2 | 4 | 2 | 2 | 4 |
| `right_90` | `aligned_over` | 5-9 | 1 | 2 | 3 | 1 | 2 | 3 |
| `right_90` | `aligned_over` | 10+ | 9 | 5 | 14 | 6 | 5 | 11 |
| `right_90` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `ends_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `aligned_over` | 1-4 | 1 | 0 | 1 | 1 | 1 | 2 |
| `right_135` | `aligned_over` | 5-9 | 6 | 4 | 10 | 6 | 2 | 8 |
| `right_135` | `aligned_over` | 10+ | 8 | 1 | 9 | 7 | 1 | 8 |
| `right_135` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `ends_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |

The same for the comparator (`NT_033777.3:14881797-14881852`): **[ran]**

| Point | Measure | Bin | Transcripts, `SRR018521` | Transcripts, `SRR018522` | Transcripts, both | Genome, `SRR018521` | Genome, `SRR018522` | Genome, both |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `intron` | `near` | all | 40 | 23 | 63 | 55 | 27 | 82 |
| `intron` | `near_by_mapping_quality` | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `intron` | `near_by_mapping_quality` | 1-19 | 0 | 0 | 0 | 0 | 0 | 0 |
| `intron` | `near_by_mapping_quality` | 20-59 | 9 | 1 | 10 | 5 | 2 | 7 |
| `intron` | `near_by_mapping_quality` | 60+ | 32 | 22 | 54 | 50 | 25 | 75 |
| `junction` | `aligned_over_the_junction` | 1-4 | 6 | 2 | 8 | 0 | 0 | 0 |
| `junction` | `aligned_over_the_junction` | 5-9 | 0 | 1 | 1 | 0 | 0 | 0 |
| `junction` | `aligned_over_the_junction` | 10+ | 6 | 5 | 11 | 0 | 0 | 0 |
| `junction` | `aligned_over_the_junction_with_inserted_bases` | all | 0 | 0 | 0 | 0 | 0 | 0 |
| `junction` | `reads_as_spliced_by_shorter_side` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `junction` | `reads_as_spliced_by_shorter_side` | 5-9 | 0 | 1 | 1 | 0 | 1 | 1 |
| `junction` | `reads_as_spliced_by_shorter_side` | 10+ | 4 | 5 | 9 | 2 | 3 | 5 |
| `left_end` | `aligned_over` | 1-4 | 0 | 0 | 0 | 6 | 1 | 7 |
| `left_end` | `aligned_over` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_end` | `aligned_over` | 10+ | 0 | 0 | 0 | 6 | 4 | 10 |
| `left_end` | `ends_there` | no_clip | 2 | 0 | 2 | 1 | 0 | 1 |
| `left_end` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 1 | 1 |
| `left_end` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 1 | 1 |
| `left_end` | `ends_there` | 10+ | 2 | 0 | 2 | 1 | 0 | 1 |
| `right_end` | `aligned_over` | 1-4 | 0 | 0 | 0 | 4 | 1 | 5 |
| `right_end` | `aligned_over` | 5-9 | 0 | 0 | 0 | 3 | 3 | 6 |
| `right_end` | `aligned_over` | 10+ | 0 | 0 | 0 | 6 | 3 | 9 |
| `right_end` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_end` | `begins_there` | 1-4 | 0 | 1 | 1 | 1 | 0 | 1 |
| `right_end` | `begins_there` | 5-9 | 1 | 3 | 4 | 0 | 0 | 0 |
| `right_end` | `begins_there` | 10+ | 0 | 0 | 0 | 3 | 3 | 6 |
| `left_90` | `aligned_over` | 1-4 | 4 | 1 | 5 | 4 | 1 | 5 |
| `left_90` | `aligned_over` | 5-9 | 2 | 3 | 5 | 5 | 3 | 8 |
| `left_90` | `aligned_over` | 10+ | 11 | 4 | 15 | 10 | 4 | 14 |
| `left_90` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `ends_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_90` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `aligned_over` | 1-4 | 3 | 3 | 6 | 2 | 3 | 5 |
| `left_135` | `aligned_over` | 5-9 | 4 | 2 | 6 | 4 | 2 | 6 |
| `left_135` | `aligned_over` | 10+ | 4 | 4 | 8 | 5 | 4 | 9 |
| `left_135` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `ends_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `left_135` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `aligned_over` | 1-4 | 2 | 0 | 2 | 2 | 0 | 2 |
| `right_90` | `aligned_over` | 5-9 | 1 | 4 | 5 | 2 | 4 | 6 |
| `right_90` | `aligned_over` | 10+ | 15 | 5 | 20 | 16 | 5 | 21 |
| `right_90` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `ends_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_90` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `aligned_over` | 1-4 | 1 | 1 | 2 | 1 | 1 | 2 |
| `right_135` | `aligned_over` | 5-9 | 1 | 2 | 3 | 1 | 2 | 3 |
| `right_135` | `aligned_over` | 10+ | 18 | 4 | 22 | 17 | 4 | 21 |
| `right_135` | `ends_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `ends_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `ends_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `ends_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `begins_there` | no_clip | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `begins_there` | 1-4 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `begins_there` | 5-9 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_135` | `begins_there` | 10+ | 0 | 0 | 0 | 0 | 0 | 0 |

## 7. The other four introns

The readings at the other four introns of the gene, as molecules of both runs together over all mapping qualities (`out/t09.reading.tsv`). **They decide nothing.** The first two end at the same base and differ in where they begin, so a read can be counted at both: **[ran]**

| Intron | Reading | Transcripts | Genome | Either |
|---|---|---:|---:|---:|
| `NT_033777.3:14879761-14879831` | `spliced_and_with_intron` | 0 | 0 | 0 |
| `NT_033777.3:14879761-14879831` | `spliced` | 0 | 0 | 0 |
| `NT_033777.3:14879761-14879831` | `with_intron` | 49 | 49 | 49 |
| `NT_033777.3:14879761-14879831` | `cannot_tell` | 8 | 8 | 8 |
| `NT_033777.3:14879761-14879831` | `neither` | 4 | 7 | 7 |
| `NT_033777.3:14879761-14879831` | `no_anchor_in_an_exon` | 0 | 0 | 0 |
| `NT_033777.3:14879761-14879831` | `does_not_reach` | 38 | 40 | 40 |
| `NT_033777.3:14879761-14879831` | `no_sequence` | 0 | 0 | 0 |
| `NT_033777.3:14879766-14879831` | `spliced_and_with_intron` | 0 | 0 | 0 |
| `NT_033777.3:14879766-14879831` | `spliced` | 0 | 0 | 0 |
| `NT_033777.3:14879766-14879831` | `with_intron` | 45 | 45 | 45 |
| `NT_033777.3:14879766-14879831` | `cannot_tell` | 6 | 6 | 6 |
| `NT_033777.3:14879766-14879831` | `neither` | 3 | 6 | 6 |
| `NT_033777.3:14879766-14879831` | `no_anchor_in_an_exon` | 0 | 0 | 0 |
| `NT_033777.3:14879766-14879831` | `does_not_reach` | 44 | 46 | 46 |
| `NT_033777.3:14879766-14879831` | `no_sequence` | 0 | 0 | 0 |
| `NT_033777.3:14880044-14880163` | `spliced_and_with_intron` | 0 | 0 | 0 |
| `NT_033777.3:14880044-14880163` | `spliced` | 2 | 0 | 2 |
| `NT_033777.3:14880044-14880163` | `with_intron` | 11 | 48 | 48 |
| `NT_033777.3:14880044-14880163` | `cannot_tell` | 7 | 4 | 4 |
| `NT_033777.3:14880044-14880163` | `neither` | 0 | 7 | 5 |
| `NT_033777.3:14880044-14880163` | `no_anchor_in_an_exon` | 0 | 1 | 1 |
| `NT_033777.3:14880044-14880163` | `does_not_reach` | 48 | 76 | 77 |
| `NT_033777.3:14880044-14880163` | `no_sequence` | 0 | 0 | 0 |
| `NT_033777.3:14881536-14881595` | `spliced_and_with_intron` | 0 | 0 | 0 |
| `NT_033777.3:14881536-14881595` | `spliced` | 3 | 3 | 3 |
| `NT_033777.3:14881536-14881595` | `with_intron` | 4 | 30 | 30 |
| `NT_033777.3:14881536-14881595` | `cannot_tell` | 7 | 6 | 7 |
| `NT_033777.3:14881536-14881595` | `neither` | 5 | 8 | 9 |
| `NT_033777.3:14881536-14881595` | `no_anchor_in_an_exon` | 0 | 1 | 1 |
| `NT_033777.3:14881536-14881595` | `does_not_reach` | 27 | 30 | 31 |
| `NT_033777.3:14881536-14881595` | `no_sequence` | 0 | 0 | 0 |

## 8. The share of mapped reads of each run

The reads of each run and their primary mapped records, from `bam/335/reads_in.tsv` of run report 019 (**[read]**, in the checkout). A read is a mate, and the share is the primary mapped records over the first and second mates: **[ran]**

| Run | Mapping | Reads | Primary mapped records | Share |
|---|---|---:|---:|---:|
| `SRR018521` | transcripts | 42,901,664 | 6,520,260 | 15.2% |
| `SRR018521` | genome | 42,901,664 | 28,911,899 | 67.4% |
| `SRR018522` | transcripts | 17,616,734 | 3,877,555 | 22.0% |
| `SRR018522` | genome | 17,616,734 | 15,948,105 | 90.5% |
| both runs | transcripts | 60,518,398 | 10,397,815 | 17.2% |
| both runs | genome | 60,518,398 | 44,860,004 | 74.1% |

Beside it, the counts of each run in this run: the molecules with an aligned base within 45 bases of the intron of the assay (`near` in `out/t09.points.tsv`), and the molecules of section 1: **[ran]**

| Run | Near the intron of the assay, transcripts | Near it, genome | `spliced` alone at the intron of the assay | `with_intron` alone there | Both ways there | `spliced` alone at the comparator |
|---|---:|---:|---:|---:|---:|---:|
| `SRR018521` | 30 | 52 | 1 | 13 | 0 | 4 |
| `SRR018522` | 20 | 32 | 0 | 6 | 0 | 6 |
| both runs | 50 | 84 | 1 | 19 | 0 | 10 |

## 9. Wall time, peak memory, and anything surprising

The job, from `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**

| Job | Name | Cores | Memory asked | Start | End | Wall time | State, exit code | `MaxRSS` of the batch step | CPU time | Node |
|---|---|---:|---:|---|---|---:|---|---:|---:|---|
| 41792320 | `rd020` | 4 | 32G | 2026-12-14T14:36:56 | 2026-12-14T14:38:18 | 00:01:22 | COMPLETED, 0:0 | 4.62 GiB | 01:07.725 | `g-c-1-4-07` |

Step C read 3,535 records of the three transcripts and wrote 2,952 rows, and read 1,830 records of the place on the genome and wrote 1,332 rows (the two summaries of `records/`). A row is a record at an intron. Every summary of the run names `58da2bb9fc9361034bc12d4e85f3a9e4039329e5` as its code revision. **[ran]**

**Anything surprising.** I have none to report beyond what the sections above say, and I add no explanation to them. The specification wrote that it had no expectation of which outcome the real reads give. **[ran]**

What the specification expected before the run, as mean mates from the preflight and the reference alone (**[read]**, its section "What I expect"), is 14.0 mates that read `spliced` at the intron of the assay if a copy with this junction is on both chromosomes, or 10.4 with the share of mapped reads of the line applied, and about 30 that read `with_intron` there. The specification says that these are mates, that the rule counts distinct molecules, and that the numbers calibrate nothing. The counts of this run are in section 1. **[read]**

## 10. Code, tools, and the job

- **Commit.** `58da2bb9fc9361034bc12d4e85f3a9e4039329e5` of `dev`, the merge of pull request 73, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run020/RetroDetector`. It was the head of `dev` when it was cloned. **[ran]**
- **The checkout stayed clean.** The start block tested it, and the last line of the job printed that `git status --porcelain --ignored` has no line. It has none now either. `PYTHONDONTWRITEBYTECODE=1` was set in the job. **[ran]**
- **The inputs.** Step A printed `OK` for each of the six files of `provenance/inputs.sha256`, before anything else was read: the three reference files on scratch, and the three files of run 019 on project storage. **[ran]**
- **The tools.** `samtools` 1.16.1 with htslib 1.21, Python 3.12.16, and git 2.47.3 (`provenance/versions.txt`, whole). They are the two environments that run 019 used, as they stand on scratch (section 11, point 1). **[ran]**
- **The job.** One job, 4 cores and 32G asked, on one node. Every command ran on one thread. `LC_ALL=C`, `PYTHONNOUSERSITE=1`, and `TMPDIR` on scratch were set, as in run 019. **[ran]**
- **The commands of the steps are the text of the specification, byte for byte.** `provenance/scripts/make_job_script.py` copied the six shell blocks out of the markdown file of the checkout into the job script, and I compared each block with the script, and their order, before the job was submitted. **[ran]**

The job script (`provenance/scripts/run020.sbatch`), whole: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd020
#SBATCH --cpus-per-task=4
#SBATCH --mem=32G
#SBATCH --time=1-00:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run020/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run020/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run020/hpc/slurm/%x-%j.err
# Run specification 020, the mapped reads of line 335 at the junction of T09: steps A to E, in one job, once.
#
# Written by the HPC agent with make_job_script.py. Between the lines "# ---- specification" and
# "# ---- end" stands the text of the specification, byte for byte. The lines around it give the
# names that the specification leaves to the cluster, and change no option of samtools or of the
# script of the repository. The tools are the two environments that run 019 used, as they are.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run020
C=$R/RetroDetector
RUN_COMMIT=58da2bb9fc9361034bc12d4e85f3a9e4039329e5   # typed from the message that starts the run
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
R19=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019
TOOLS=/scratch/rranallo-benavidez/retrodetector-work/run019
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$TOOLS/env/bin:$TOOLS/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
cd $R/work
echo "slurm=$SLURM_JOB_ID host=$(hostname) cores=$SLURM_CPUS_PER_TASK start=$(date -Is)"
# ---- specification, the start block
set -euo pipefail
unset RETRODETECTOR_REVISION
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
mkdir provenance locus records out
{ samtools --version; python --version; git --version; } > provenance/versions.txt
test "$(sed -n 1p provenance/versions.txt)" = "samtools 1.16.1"
T9="python $C/docs/dev/run-specs/020/reads_at_the_junction.py"
# ---- end
which samtools python git
PS4='+ [$(date +%T)] '
set -x
# ---- specification, step A
cat > provenance/inputs.sha256 <<EOF
cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  $J
a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c  $TX
4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415  $GENOME
5ca35a3959b24e620d686972329ec8f47daa49711376e43d6c840de0dec358fe  $R19/bam/335/transcripts.bam
608458787d33e9cf1d73a0ea43e389d77b463a042b8a3b3dd2311b118caada43  $R19/bam/335/genome.bam
e3ab635cb90f2c7ef9b4a63eaac127e1031a77ee2aa7170a452cbb730c270767  $R19/junction/335/335.aligned.introns.tsv
EOF
sha256sum -c provenance/inputs.sha256
# ---- end
# ---- specification, step B
$T9 locus --junctions $J --transcripts $TX --genome $GENOME --out locus/t09.locus.json
# ---- end
# ---- specification, step C
samtools view -e 'rname=="NM_142141.3" || rname=="NM_169605.3" || rname=="NM_206490.3"' \
    $R19/bam/335/transcripts.bam \
    | $T9 records --space transcripts --locus locus/t09.locus.json \
        --out records/transcripts.records.tsv
samtools view -e 'rname=="NT_033777.3" && pos>=14878957 && pos<=14883131' \
    $R19/bam/335/genome.bam \
    | $T9 records --space genome --locus locus/t09.locus.json \
        --out records/genome.records.tsv
# ---- end
# ---- specification, step D
$T9 tables --locus locus/t09.locus.json \
    --records records/transcripts.records.tsv records/genome.records.tsv --outdir out
# ---- end
# ---- specification, step E
$T9 rows-of-the-gene --table $R19/junction/335/335.aligned.introns.tsv \
    --sha256 e3ab635cb90f2c7ef9b4a63eaac127e1031a77ee2aa7170a452cbb730c270767 \
    --out out/t09.run019_introns.tsv
# ---- end
set +x
echo "lines of git status of the checkout, with ignored files: $(git -C $C status --porcelain --ignored | wc -l)"
echo "DONE $(date -Is)"
```

What the job printed (`provenance/slurm/rd020-<job>.out`), whole: **[ran]**

```
slurm=41792320 host=g-c-1-4-07 cores=4 start=2026-12-14T14:36:56-07:00
/scratch/rranallo-benavidez/retrodetector-work/run019/tools/bin/samtools
/scratch/rranallo-benavidez/retrodetector-work/run019/env/bin/python
/usr/bin/git
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa: OK
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa: OK
/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019/bam/335/transcripts.bam: OK
/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019/bam/335/genome.bam: OK
/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019/junction/335/335.aligned.introns.tsv: OK
unresolved_few_or_conflicting_spliced_readings
lines of git status of the checkout, with ignored files: 0
DONE 2026-12-14T14:38:18-07:00
```

## 11. Deviations from the specification, and what I added to it

1. **Where the tools come from.** The specification says "`samtools` 1.16.1, as in run 019" and gives no path. I put the two environments of run 019 on the `PATH` of the job (`run019/env` for Python and `run019/tools` for `samtools`), unchanged since run 019. Rule 7 lists what the run reads, and those two folders are not in the list. I made no new environment, so that the run stayed one job and nothing of it ran on a login node. **[ran]**
2. **Lines around the blocks of the specification.** The job script sets the names that the specification leaves to the cluster (`C`, `RUN_COMMIT`, `J`, `TX`, `GENOME`, and `R19`), the `PATH`, and the settings of section 10, and changes into `work/`. It prints one line about the job, prints where the three tools are (`which`), turns on `set -x` with the time of day after the start block, and at the end prints the number of lines of `git status`. None of this changes an option of a command. **[ran]**
3. **The logs of Slurm are beside `work/`,** in my job folder, since the start block makes the four folders of `work/` itself. They are in this folder under `provenance/slurm/`. **[ran]**
4. **What ran on a login node, and what did not.** No step ran on a login node. Before the job I made the clone, read the specification and the source of its script, looked at the names and the sizes of the six input files (`stat`, no content), read the three lines of `left-on-cluster.tsv` of run report 019 in the checkout that name the three files of run 019, and wrote the job script with the Python of the system, which read the markdown file alone. After the job I made the tables of this report from the files of `out/` with the Python of run 019, and took the sizes, the line counts, and the checksums of the two tables of records. **[ran]**
5. **What I opened.** The files of `out/`, the two summaries of `records/`, `provenance/`, and the logs of the job. **I did not open the two tables of records, which have read names, and I did not open the table of introns of run 019.** `wc -l` and `sha256sum` read the two tables of records as bytes, and their checksums are those that step D wrote into `out/t09.summary.json`. I opened no other table of run 019, no record of another gene, and no raw read. **[ran]**
6. **A check for read names that does not read them.** The script that put this folder together does not open the two tables of records, so it cannot compare the folder with their names. It refuses instead any word of the folder that has the form of a name of a read of an archive run (three capital letters ending in `RR`, digits, a point or a slash, and digits), any table with a column `read_name`, and any stretch of twenty or more letters of `ACGTN` outside `locus/t09.locus.json`, which holds reference sequence. It found none. **[ran]**

No setting was chosen from a table, and no step was repeated with another setting. **[ran]**

## 12. What stays on the cluster

The two tables of the records step have read names. They stay under `/scratch/rranallo-benavidez/retrodetector-work/run020/work/records/` and are in no commit (`left-on-cluster.tsv`): **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run020/work/records/transcripts.records.tsv` | 474,277 | 2,953 | `2a452c5fd57710ba4da3b6f1c5e305c9e1c6e46f9f9d896916f8d0e600cf0b9c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run020/work/records/genome.records.tsv` | 192,215 | 1,333 | `b22e349027611a5798208498320a12b0a3ef88fbbf16492f7895c23eda5b94a5` |

Scratch is purged after 30 days, and the specification asks for no copy of them, so I made none. **[ran]** Steps B and C would write both again from the two files of records of run 019 on project storage and the three reference files, which are on scratch too. **[inferred]**

## 13. The files of this folder

- `020-report.md`, this report. **[ran]**
- `provenance/`: `inputs.sha256` and `versions.txt` as the job wrote them, `scripts/` (the job script and every script of mine), `sacct.tsv` and `sacct.maxrss.tsv`, `jobid.txt`, `slurm/`, and `report/` with the template of this report. **[ran]**
- `locus/t09.locus.json`, which holds reference sequence and no read. **[ran]**
- `out/`: `t09.reading.tsv`, `t09.points.tsv`, `t09.screen.tsv`, `t09.summary.json`, `t09.run019_introns.tsv`, and `t09.run019_introns.tsv.summary.json`, as the job wrote them. They are the only tables of counts in the folder. **[ran]**
- `records/transcripts.records.tsv.summary.json` and `records/genome.records.tsv.summary.json`, which count the records that were read and name none. **[ran]**
- `left-on-cluster.tsv`, and `files.sha256` over everything in the folder but itself. **[ran]**
