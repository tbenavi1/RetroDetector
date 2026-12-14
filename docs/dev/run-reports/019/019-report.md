# Run report 019: the scored run on the nine lines of Tan et al. 2016

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 13 December 2026
Specification: `docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md`

**The run was made once, and all of it ran:** steps A and B, the rehearsal (steps C, D to H, and I), steps D to H for each of the nine lines, and step J once, after all nine lines had ended without an error. No job of a step failed, no line was started again, and step J was started one time. **[ran]**

**This report does not interpret the result.** It says what the tables say. Whether an event that is not found is a miss of the detector, a matter of depth, or a copy that differs from the annotated transcript is not decided by this run, and I do not guess. **[read]** (the specification)

**The first submission of the jobs ended before any step of the specification,** on a check of my own in a job that is no step, and the run was submitted a second time with the same job scripts after Rhyker had said yes (section 11, point 1). No step ran twice. **[ran]**

**No gene was looked up, and no gene but those of the ten events is named in this folder** (section 12). **[ran]**

`RUN_COMMIT`: `467e0c30d86348699a39f6e1f24b6660c0370e37`, typed into the job scripts from the message that started the run, in a new clone with full history. Every job tested that its checkout was at that commit and clean. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. The primary result

**Of the ten events, 7 are `found` under the primary condition (`aligned_5_and_boundary_aligned`) at 10 molecules: 7 of 10, and 7 of the 8 that are assessable.** Of the other 3, 0 are `below_the_cutoff`, 1 is `zero`, and 2 are `not_assessable` (`score/tan-2016.summary.json`, `primary_results`). **[ran]**

The result of each of the ten events, from `score/tan-2016.events.tsv` (`primary_result`). "Most" is the most molecules at one eligible intron under the primary condition; molecules of two introns are never added: **[ran]**

| Event | Line | Gene | Eligibility | Depth at 168 Mb | Mate lengths | Most, `aligned_5_and_boundary_aligned` | Primary result |
|---|---|---|---|---:|---|---:|---|
| T01 | 303 | `Dmel_CG17604` | `not_eligible` (`no_transcript_has_the_product_of_table_s4`) | 175.5 | 45, 64, 100, 125 | . | `not_assessable` |
| T02 | 399 | `Dmel_CG32082` | `eligible` | 17.5 | 45, 75 | 18 | `found` |
| T03 | 303 | `Dmel_CG5119` | `eligible` | 175.5 | 45, 64, 100, 125 | 22 | `found` |
| T04 | 714 | `Dmel_CG33957` | `eligible` | 18.8 | 75 | 107 | `found` |
| T05 | 380 | `Dmel_CG14796` | `eligible` | 27.1 | 73, 75 | 48 | `found` |
| T06 | 859 | `Dmel_CG31605` | `eligible` | 16.5 | 75 | 20 | `found` |
| T07 | 306 | `Dmel_CG2662` | `eligible` | 70.3 | 45, 64, 75, 125 | 15 | `found` |
| T08 | 437 | `Dmel_CG5020` | `eligible` | 49.1 | 45, 125 | 80 | `found` |
| T09 | 335 | `Dmel_CG3631` | `eligible` | 16.2 | 45 | 0 | `zero` |
| T10 | 427 | `Dmel_CG4799`, `Dmel_CG11924` | `not_eligible` (`primers_in_two_genes`) | 17.2 | 45 | . | `not_assessable` |


An event is `found` when one eligible intron has the cutoff or more under a condition. The two events that are `not_assessable` are those that the freeze record names as not eligible, and the script counts them in the ten and not in the eight. **[read]** (the specification and `score/tan-2016.events.tsv`)

## 2. Beside it, and never added to it

The events that are `found`, of ten, under each condition and at each cutoff (`score/tan-2016.summary.json`, `found`). The primary result is the one number of the line of `aligned_5_and_boundary_aligned` at 10; **the eight others stand beside it and are never added to it**: **[ran]**

| Condition | At 10 | At 5 | At 2 |
|---|---:|---:|---:|
| `as_now` | 7 | 7 | 7 |
| `aligned_5_and_boundary_aligned` | 7 | 7 | 7 |
| `gapless_5` | 7 | 7 | 7 |

The ten events with `most_<condition>` and the nine results of each (`score/tan-2016.events.tsv`): **[ran]**

| Event | Line | Most, `as_now` | At 10 | At 5 | At 2 | Most, `aligned_5_and_boundary_aligned` | At 10 | At 5 | At 2 | Most, `gapless_5` | At 10 | At 5 | At 2 |
|---|---|---:|---|---|---|---:|---|---|---|---:|---|---|---|
| T01 | 303 | . | `not_assessable` | `not_assessable` | `not_assessable` | . | `not_assessable` | `not_assessable` | `not_assessable` | . | `not_assessable` | `not_assessable` | `not_assessable` |
| T02 | 399 | 18 | `found` | `found` | `found` | 18 | `found` | `found` | `found` | 18 | `found` | `found` | `found` |
| T03 | 303 | 22 | `found` | `found` | `found` | 22 | `found` | `found` | `found` | 22 | `found` | `found` | `found` |
| T04 | 714 | 107 | `found` | `found` | `found` | 107 | `found` | `found` | `found` | 107 | `found` | `found` | `found` |
| T05 | 380 | 48 | `found` | `found` | `found` | 48 | `found` | `found` | `found` | 48 | `found` | `found` | `found` |
| T06 | 859 | 20 | `found` | `found` | `found` | 20 | `found` | `found` | `found` | 20 | `found` | `found` | `found` |
| T07 | 306 | 15 | `found` | `found` | `found` | 15 | `found` | `found` | `found` | 15 | `found` | `found` | `found` |
| T08 | 437 | 80 | `found` | `found` | `found` | 80 | `found` | `found` | `found` | 80 | `found` | `found` | `found` |
| T09 | 335 | 0 | `zero` | `zero` | `zero` | 0 | `zero` | `zero` | `zero` | 0 | `zero` | `zero` | `zero` |
| T10 | 427 | . | `not_assessable` | `not_assessable` | `not_assessable` | . | `not_assessable` | `not_assessable` | `not_assessable` | . | `not_assessable` | `not_assessable` | `not_assessable` |


## 3. Every candidate intron

Every candidate intron, `score/tan-2016.introns.tsv` whole (11 lines), with the depth and the lengths of the mates of its line joined from `score/tan-2016.events.tsv` by the event: **[ran]**

| Event | Line | Gene | Intron | Eligible | Junction informative | `before` | `supporting` | `resolved` | `supporting_aligned_5_and_boundary_aligned` | `supporting_gapless_5` | Depth at 168 Mb | Mate lengths |
|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|---|
| T01 | 303 | `Dmel_CG17604` | `NT_033777.3:15790185-15790239` | no | yes | 116 | 116 | 53 | 116 | 116 | 175.5 | 45, 64, 100, 125 |
| T01 | 303 | `Dmel_CG17604` | `NT_033777.3:15790315-15790379` | no | yes | 133 | 133 | 55 | 133 | 133 | 175.5 | 45, 64, 100, 125 |
| T02 | 399 | `Dmel_CG32082` | `NT_037436.4:11158827-11158919` | yes | yes | 18 | 18 | 3 | 18 | 18 | 17.5 | 45, 75 |
| T02 | 399 | `Dmel_CG32082` | `NT_037436.4:11158986-11159296` | yes | yes | 14 | 14 | 0 | 14 | 14 | 17.5 | 45, 75 |
| T03 | 303 | `Dmel_CG5119` | `NT_033778.4:18144898-18144966` | yes | yes | 22 | 22 | 7 | 22 | 22 | 175.5 | 45, 64, 100, 125 |
| T04 | 714 | `Dmel_CG33957` | `NT_037436.4:15069834-15069931` | yes | yes | 107 | 107 | 13 | 107 | 107 | 18.8 | 75 |
| T05 | 380 | `Dmel_CG14796` | `NC_004354.4:1554564-1554667` | yes | yes | 48 | 48 | 8 | 48 | 48 | 27.1 | 73, 75 |
| T06 | 859 | `Dmel_CG31605` | `NT_033779.5:8107174-8107237` | yes | yes | 20 | 20 | 5 | 20 | 20 | 16.5 | 75 |
| T07 | 306 | `Dmel_CG2662` | `NC_004354.4:2698979-2699043` | yes | yes | 15 | 15 | 2 | 15 | 15 | 70.3 | 45, 64, 75, 125 |
| T08 | 437 | `Dmel_CG5020` | `NT_033779.5:17405423-17405484` | yes | yes | 80 | 80 | 30 | 80 | 80 | 49.1 | 45, 125 |
| T09 | 335 | `Dmel_CG3631` | `NT_033777.3:14880795-14880957` | yes | . | 0 | 0 | 0 | 0 | 0 | 16.2 | 45 |


**`before` and `resolved` are counts of the package:** `before` is all molecules that cover the window of the junction, and `resolved` is the supporting ones that are shown to lack the intron. `resolved` can be more than the molecules under the primary condition and is no part of them. **[read]** (the specification)

## 4. Shared support of the candidate introns

Its counts are of the package's supporting molecules (`counts_are_of` is `as_now` on every line), and it decides nothing. It gives the number of other genes (`other_genes_counted`) and not their names, which stay in the tables of the lines on project storage. **[read]** (the specification and the file)

Shared support of the candidate introns, `score/tan-2016.shared.tsv` whole (11 lines, 27 columns, under the names of the file). `other_genes_counted` is the last column: **[ran]**

| `event` | `line` | `gene_id` | `intron` | `eligible` | `counts_are_of` | `in_the_table` | `junction_informative` | `molecules` | `supporting` | `called` | `at_another_gene` | `compared` | `only_here` | `here_better_by_edit` | `alike_by_edit` | `elsewhere_better_by_edit` | `mates_disagree_by_edit` | `meets_without_elsewhere_better_by_edit` | `meets_on_here_best_by_edit` | `here_better_by_edit_and_clips` | `alike_by_edit_and_clips` | `elsewhere_better_by_edit_and_clips` | `mates_disagree_by_edit_and_clips` | `meets_without_elsewhere_better_by_edit_and_clips` | `meets_on_here_best_by_edit_and_clips` | `other_genes_counted` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T01 | 303 | `Dmel_CG17604` | `NT_033777.3:15790185-15790239` | no | `as_now` | yes | yes | 116 | 116 | yes | 0 | 0 | 116 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T01 | 303 | `Dmel_CG17604` | `NT_033777.3:15790315-15790379` | no | `as_now` | yes | yes | 133 | 133 | yes | 0 | 0 | 133 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T02 | 399 | `Dmel_CG32082` | `NT_037436.4:11158827-11158919` | yes | `as_now` | yes | yes | 18 | 18 | yes | 0 | 0 | 18 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T02 | 399 | `Dmel_CG32082` | `NT_037436.4:11158986-11159296` | yes | `as_now` | yes | yes | 14 | 14 | yes | 0 | 0 | 14 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T03 | 303 | `Dmel_CG5119` | `NT_033778.4:18144898-18144966` | yes | `as_now` | yes | yes | 22 | 22 | yes | 0 | 0 | 22 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T04 | 714 | `Dmel_CG33957` | `NT_037436.4:15069834-15069931` | yes | `as_now` | yes | yes | 107 | 107 | yes | 0 | 0 | 107 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T05 | 380 | `Dmel_CG14796` | `NC_004354.4:1554564-1554667` | yes | `as_now` | yes | yes | 48 | 48 | yes | 0 | 0 | 48 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T06 | 859 | `Dmel_CG31605` | `NT_033779.5:8107174-8107237` | yes | `as_now` | yes | yes | 20 | 20 | yes | 0 | 0 | 20 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T07 | 306 | `Dmel_CG2662` | `NC_004354.4:2698979-2699043` | yes | `as_now` | yes | yes | 15 | 15 | yes | 0 | 0 | 15 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T08 | 437 | `Dmel_CG5020` | `NT_033779.5:17405423-17405484` | yes | `as_now` | yes | yes | 80 | 80 | yes | 0 | 0 | 80 | 0 | 0 | 0 | 0 | yes | yes | 0 | 0 | 0 | 0 | yes | yes | 0 |
| T09 | 335 | `Dmel_CG3631` | `NT_033777.3:14880795-14880957` | yes | `as_now` | no | . | 0 | 0 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | no | no | 0 | 0 | 0 | 0 | no | no | 0 |


## 5. The weaker table, apart

**This table is never added to the results above.** It counts at any intron of the gene, also at one that is not the intron of the event, and it has a line for each of the two genes of T10. **[read]** (the specification and the file)

The weaker table, `score/tan-2016.genes.tsv` whole (11 lines, under the names of the file). It counts by gene, at any intron of the gene: **[ran]**

| `event` | `line` | `gene_id` | `introns_with_support` | `most_supporting_at_an_intron` | `that_intron` | `that_intron_informative` | `reaches_10` | `reaches_5` | `reaches_2` | `uninformative_introns_with_support` | `most_supporting_at_an_uninformative_intron` | `most_aligned_5_and_boundary_aligned_at_an_intron` | `most_gapless_5_at_an_intron` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| T01 | 303 | `Dmel_CG17604` | 3 | 133 | `NT_033777.3:15790315-15790379` | yes | yes | yes | yes | 0 | 0 | 133 | 133 |
| T02 | 399 | `Dmel_CG32082` | 5 | 20 | `NT_037436.4:11158426-11158504` | yes | yes | yes | yes | 0 | 0 | 20 | 20 |
| T03 | 303 | `Dmel_CG5119` | 1 | 22 | `NT_033778.4:18144898-18144966` | yes | yes | yes | yes | 0 | 0 | 22 | 22 |
| T04 | 714 | `Dmel_CG33957` | 1 | 107 | `NT_037436.4:15069834-15069931` | yes | yes | yes | yes | 0 | 0 | 107 | 107 |
| T05 | 380 | `Dmel_CG14796` | 1 | 48 | `NC_004354.4:1554564-1554667` | yes | yes | yes | yes | 0 | 0 | 48 | 48 |
| T06 | 859 | `Dmel_CG31605` | 5 | 20 | `NT_033779.5:8107174-8107237` | yes | yes | yes | yes | 0 | 0 | 20 | 20 |
| T07 | 306 | `Dmel_CG2662` | 1 | 15 | `NC_004354.4:2698979-2699043` | yes | yes | yes | yes | 0 | 0 | 15 | 15 |
| T08 | 437 | `Dmel_CG5020` | 1 | 80 | `NT_033779.5:17405423-17405484` | yes | yes | yes | yes | 0 | 0 | 80 | 80 |
| T09 | 335 | `Dmel_CG3631` | 3 | 11 | `NT_033777.3:14881797-14881852` | yes | yes | yes | yes | 0 | 0 | 11 | 11 |
| T10 | 427 | `Dmel_CG4799` | 1 | 23 | `NT_033779.5:10057205-10057621` | yes | yes | yes | yes | 0 | 0 | 23 | 23 |
| T10 | 427 | `Dmel_CG11924` | 2 | 15 | `NT_033779.5:4879197-4880377` | yes | yes | yes | yes | 0 | 0 | 15 | 15 |


## 6. Every line, as counts without a gene's name

Nothing in this report lists the genes of a line. The tables of a line that have a row for a gene or an intron are not in this folder (section 13). **[ran]**

The reads and the mapped records of each run, and of the one file of each line (`all`), for both mappings (`bam/<line>/reads_in.tsv`, 12 runs of 9 lines). `reads_in.py` wrote a table for every line, so for every run `bwa mem` wrote exactly the first and the second mates that the preflight counted, and the file of each line has the mapped records of its runs, count for count. No file of a line has a secondary record, as the specification expected. **[ran]**

| Line | Run | Target | First mates | Second mates | Records that `bwa mem` wrote | Mapped records | Primary | Secondary | Supplementary |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| 303 | `SRR835228` | transcripts | 161,621,929 | 161,621,929 | 506,677,087 | 269,162,128 | 85,728,899 | 0 | 183,433,229 |
| 303 | `SRR835228` | genome | 161,621,929 | 161,621,929 | 324,480,541 | 308,612,312 | 307,375,629 | 0 | 1,236,683 |
| 303 | all | transcripts | . | . | 269,162,128 | 269,162,128 | 85,728,899 | 0 | 183,433,229 |
| 303 | all | genome | . | . | 308,612,312 | 308,612,312 | 307,375,629 | 0 | 1,236,683 |
| 306 | `SRR835242` | transcripts | 63,246,817 | 63,246,817 | 189,249,385 | 93,770,493 | 31,014,742 | 0 | 62,755,751 |
| 306 | `SRR835242` | genome | 63,246,817 | 63,246,817 | 126,841,534 | 113,697,149 | 113,349,249 | 0 | 347,900 |
| 306 | all | transcripts | . | . | 93,770,493 | 93,770,493 | 31,014,742 | 0 | 62,755,751 |
| 306 | all | genome | . | . | 113,697,149 | 113,697,149 | 113,349,249 | 0 | 347,900 |
| 335 | `SRR018521` | transcripts | 21,450,832 | 21,450,832 | 55,653,533 | 19,272,129 | 6,520,260 | 0 | 12,751,869 |
| 335 | `SRR018521` | genome | 21,450,832 | 21,450,832 | 42,901,664 | 28,911,899 | 28,911,899 | 0 | 0 |
| 335 | `SRR018522` | transcripts | 8,808,367 | 8,808,367 | 25,753,987 | 12,014,808 | 3,877,555 | 0 | 8,137,253 |
| 335 | `SRR018522` | genome | 8,808,367 | 8,808,367 | 17,616,734 | 15,948,105 | 15,948,105 | 0 | 0 |
| 335 | all | transcripts | . | . | 31,286,937 | 31,286,937 | 10,397,815 | 0 | 20,889,122 |
| 335 | all | genome | . | . | 44,860,004 | 44,860,004 | 44,860,004 | 0 | 0 |
| 380 | `SRR018592` | transcripts | 10,190,478 | 10,190,478 | 32,461,124 | 17,905,214 | 5,825,046 | 0 | 12,080,168 |
| 380 | `SRR018592` | genome | 10,190,478 | 10,190,478 | 20,423,944 | 19,015,324 | 18,972,336 | 0 | 42,988 |
| 380 | `SRR018593` | transcripts | 10,302,670 | 10,302,670 | 32,903,559 | 18,229,450 | 5,931,231 | 0 | 12,298,219 |
| 380 | `SRR018593` | genome | 10,302,670 | 10,302,670 | 20,649,015 | 19,240,783 | 19,197,108 | 0 | 43,675 |
| 380 | `SRR018591` | transcripts | 10,046,350 | 10,046,350 | 32,019,612 | 17,667,947 | 5,741,035 | 0 | 11,926,912 |
| 380 | `SRR018591` | genome | 10,046,350 | 10,046,350 | 20,127,120 | 18,724,043 | 18,689,623 | 0 | 34,420 |
| 380 | all | transcripts | . | . | 53,802,611 | 53,802,611 | 17,497,312 | 0 | 36,305,299 |
| 380 | all | genome | . | . | 56,980,150 | 56,980,150 | 56,859,067 | 0 | 121,083 |
| 399 | `SRR933575` | transcripts | 27,838,535 | 27,838,535 | 84,465,994 | 42,783,446 | 13,994,522 | 0 | 28,788,924 |
| 399 | `SRR933575` | genome | 27,838,535 | 27,838,535 | 55,693,433 | 51,398,517 | 51,382,154 | 0 | 16,363 |
| 399 | all | transcripts | . | . | 42,783,446 | 42,783,446 | 13,994,522 | 0 | 28,788,924 |
| 399 | all | genome | . | . | 51,398,517 | 51,398,517 | 51,382,154 | 0 | 16,363 |
| 427 | `SRR933577` | transcripts | 32,053,468 | 32,053,468 | 96,936,640 | 49,008,186 | 16,178,482 | 0 | 32,829,704 |
| 427 | `SRR933577` | genome | 32,053,468 | 32,053,468 | 64,106,936 | 62,410,606 | 62,410,606 | 0 | 0 |
| 427 | all | transcripts | . | . | 49,008,186 | 49,008,186 | 16,178,482 | 0 | 32,829,704 |
| 427 | all | genome | . | . | 62,410,606 | 62,410,606 | 62,410,606 | 0 | 0 |
| 437 | `SRR835333` | transcripts | 46,855,270 | 46,855,270 | 150,045,873 | 82,786,277 | 26,450,944 | 0 | 56,335,333 |
| 437 | `SRR835333` | genome | 46,855,270 | 46,855,270 | 94,398,709 | 91,948,005 | 91,259,836 | 0 | 688,169 |
| 437 | all | transcripts | . | . | 82,786,277 | 82,786,277 | 26,450,944 | 0 | 56,335,333 |
| 437 | all | genome | . | . | 91,948,005 | 91,948,005 | 91,259,836 | 0 | 688,169 |
| 714 | `SRR933588` | transcripts | 21,045,461 | 21,045,461 | 71,154,847 | 42,675,583 | 13,611,658 | 0 | 29,063,925 |
| 714 | `SRR933588` | genome | 21,045,461 | 21,045,461 | 42,164,184 | 41,341,492 | 41,268,230 | 0 | 73,262 |
| 714 | all | transcripts | . | . | 42,675,583 | 42,675,583 | 13,611,658 | 0 | 29,063,925 |
| 714 | all | genome | . | . | 41,341,492 | 41,341,492 | 41,268,230 | 0 | 73,262 |
| 859 | `SRR933600` | transcripts | 18,459,744 | 18,459,744 | 59,922,789 | 33,820,914 | 10,817,613 | 0 | 23,003,301 |
| 859 | `SRR933600` | genome | 18,459,744 | 18,459,744 | 36,977,588 | 35,260,416 | 35,202,316 | 0 | 58,100 |
| 859 | all | transcripts | . | . | 33,820,914 | 33,820,914 | 10,817,613 | 0 | 23,003,301 |
| 859 | all | genome | . | . | 35,260,416 | 35,260,416 | 35,202,316 | 0 | 58,100 |


The evidence at the junctions, step E (`evidence/<line>/<line>.junction_evidence.summary.json`). A row is a record at one junction that it crosses, so a record that crosses two junctions has two rows; a molecule is a line, a read group, and a read name: **[ran]**

| Line | Records read | Rows | Records that cross a junction | Of them `primary` | Of them `supplementary` | Molecules | Junctions with a molecule | Junctions with 10 or more | Genes with such a junction |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 303 | 269,162,128 | 190,076 | 189,385 | 60,119 | 129,266 | 125,336 | 3,903 | 764 | 271 |
| 306 | 93,770,493 | 66,220 | 65,980 | 22,515 | 43,465 | 42,169 | 2,524 | 419 | 168 |
| 335 | 31,286,937 | 6,420 | 6,420 | 1,329 | 5,091 | 4,964 | 959 | 50 | 31 |
| 380 | 53,802,611 | 27,366 | 27,327 | 5,385 | 21,942 | 19,934 | 1,734 | 297 | 118 |
| 399 | 42,783,446 | 12,220 | 12,217 | 2,367 | 9,850 | 8,369 | 1,573 | 169 | 63 |
| 427 | 49,008,186 | 11,069 | 11,069 | 2,046 | 9,023 | 8,121 | 1,623 | 115 | 54 |
| 437 | 82,786,277 | 49,679 | 49,342 | 16,766 | 32,576 | 32,100 | 2,516 | 470 | 176 |
| 714 | 42,675,583 | 19,813 | 19,788 | 3,663 | 16,125 | 12,684 | 1,563 | 266 | 99 |
| 859 | 33,820,914 | 15,961 | 15,943 | 3,200 | 12,743 | 10,392 | 1,487 | 284 | 89 |

The genome stage, step F (`genome/<line>/<line>.genome_evidence.summary.json`), by category, as rows and as pairs of a molecule and a junction: **[ran]**

| Line | Counted as | All | `elsewhere` | `parent_with_intron` | `parent_without_intron` | `not_aligned` | `unclear` |
|---|---|---:|---:|---:|---:|---:|---:|
| 303 | rows | 190,076 | 148,312 | 20,261 | 5,151 | 15,695 | 657 |
| 303 | pairs of a molecule and a junction | 183,652 | 143,390 | 19,238 | 5,108 | 15,280 | 636 |
| 306 | rows | 66,220 | 52,577 | 6,718 | 1,696 | 4,966 | 263 |
| 306 | pairs of a molecule and a junction | 60,343 | 47,827 | 6,018 | 1,557 | 4,703 | 238 |
| 335 | rows | 6,420 | 4,140 | 809 | 0 | 1,471 | 0 |
| 335 | pairs of a molecule and a junction | 6,410 | 4,134 | 806 | 0 | 1,470 | 0 |
| 380 | rows | 27,366 | 21,612 | 2,660 | 292 | 2,767 | 35 |
| 380 | pairs of a molecule and a junction | 26,613 | 20,990 | 2,590 | 292 | 2,706 | 35 |
| 399 | rows | 12,220 | 8,409 | 1,581 | 104 | 2,117 | 9 |
| 399 | pairs of a molecule and a junction | 12,133 | 8,342 | 1,566 | 104 | 2,112 | 9 |
| 427 | rows | 11,069 | 7,150 | 1,315 | 0 | 2,598 | 6 |
| 427 | pairs of a molecule and a junction | 11,046 | 7,144 | 1,298 | 0 | 2,598 | 6 |
| 437 | rows | 49,679 | 37,561 | 5,361 | 1,695 | 4,737 | 325 |
| 437 | pairs of a molecule and a junction | 47,371 | 35,766 | 5,060 | 1,619 | 4,611 | 315 |
| 714 | rows | 19,813 | 14,387 | 2,077 | 384 | 2,938 | 27 |
| 714 | pairs of a molecule and a junction | 19,587 | 14,210 | 2,053 | 381 | 2,916 | 27 |
| 859 | rows | 15,961 | 11,505 | 1,608 | 389 | 2,427 | 32 |
| 859 | pairs of a molecule and a junction | 15,616 | 11,228 | 1,577 | 388 | 2,391 | 32 |

The reads of each run in the evidence (`reads_by_read_group` of the same summaries). Every run of every line has reads there: **[ran]**

| Line | Run | Reads in the evidence | With a genome record used | Without a genome record | With unmapped records only |
|---|---|---:|---:|---:|---:|
| 303 | `SRR835228` | 133,046 | 132,917 | 129 | 0 |
| 306 | `SRR835242` | 47,407 | 47,331 | 76 | 0 |
| 335 | `SRR018521` | 2,974 | 2,914 | 60 | 0 |
| 335 | `SRR018522` | 2,010 | 1,988 | 22 | 0 |
| 380 | `SRR018592` | 6,796 | 6,789 | 7 | 0 |
| 380 | `SRR018593` | 6,994 | 6,988 | 6 | 0 |
| 380 | `SRR018591` | 6,998 | 6,993 | 5 | 0 |
| 399 | `SRR933575` | 8,637 | 8,593 | 44 | 0 |
| 427 | `SRR933577` | 8,170 | 8,113 | 57 | 0 |
| 437 | `SRR835333` | 34,238 | 34,194 | 44 | 0 |
| 714 | `SRR933588` | 13,018 | 13,005 | 13 | 0 |
| 859 | `SRR933600` | 10,900 | 10,891 | 9 | 0 |


The introns and the genes that reach ten molecules under each of the three conditions, step G (`junction/<line>/<line>.aligned.conditions.tsv`: `rows_left`, `molecule_introns_left`, `introns_called_left`, and `genes_called_left`). **These are counts of all genes of a line, and no gene of them is named here or anywhere in this folder:** **[ran]**

| Line | Condition | Rows left | Molecules at an intron left | Introns with 10 or more | Genes with such an intron |
|---|---|---:|---:|---:|---:|
| 303 | `as_now` | 190,076 | 129,540 | 228 | 170 |
| 303 | `aligned_5_and_boundary_aligned` | 175,578 | 117,949 | 209 | 159 |
| 303 | `gapless_5` | 138,630 | 86,014 | 186 | 141 |
| 306 | `as_now` | 66,220 | 43,521 | 151 | 114 |
| 306 | `aligned_5_and_boundary_aligned` | 60,608 | 39,421 | 135 | 106 |
| 306 | `gapless_5` | 48,972 | 29,763 | 119 | 93 |
| 335 | `as_now` | 6,420 | 4,612 | 33 | 29 |
| 335 | `aligned_5_and_boundary_aligned` | 6,256 | 4,531 | 32 | 29 |
| 335 | `gapless_5` | 4,842 | 3,322 | 27 | 24 |
| 380 | `as_now` | 27,366 | 19,107 | 108 | 84 |
| 380 | `aligned_5_and_boundary_aligned` | 26,035 | 18,048 | 96 | 77 |
| 380 | `gapless_5` | 20,055 | 12,758 | 85 | 69 |
| 399 | `as_now` | 12,220 | 7,956 | 69 | 52 |
| 399 | `aligned_5_and_boundary_aligned` | 11,655 | 7,562 | 61 | 48 |
| 399 | `gapless_5` | 9,232 | 5,542 | 55 | 42 |
| 427 | `as_now` | 11,069 | 7,539 | 57 | 48 |
| 427 | `aligned_5_and_boundary_aligned` | 10,703 | 7,358 | 53 | 46 |
| 427 | `gapless_5` | 8,600 | 5,675 | 47 | 40 |
| 437 | `as_now` | 49,679 | 32,639 | 169 | 125 |
| 437 | `aligned_5_and_boundary_aligned` | 45,919 | 29,815 | 152 | 116 |
| 437 | `gapless_5` | 37,843 | 22,890 | 136 | 103 |
| 714 | `as_now` | 19,813 | 12,063 | 97 | 74 |
| 714 | `aligned_5_and_boundary_aligned` | 18,911 | 11,333 | 90 | 70 |
| 714 | `gapless_5` | 15,217 | 8,202 | 79 | 62 |
| 859 | `as_now` | 15,961 | 9,959 | 92 | 68 |
| 859 | `aligned_5_and_boundary_aligned` | 15,270 | 9,417 | 83 | 64 |
| 859 | `gapless_5` | 12,261 | 6,874 | 74 | 56 |


## 7. The rehearsal passed

The rehearsal ran before any sequence of the nine lines was parsed or mapped: job 41767178 ended at 20:45:50 on 13 December 2026, and the first job of a line started at 20:46:01, by the `afterok` dependency of Slurm (section 10). It ran the job script of a line (`provenance/scripts/line.sbatch`) with `LINE=rehearsal`, on the indexes that step B had made, with the same tools. **[ran]**

`rehearsal/check.json`: `the_scoring_script_reads_the_line` is `true`, for the line `rehearsal` with the runs `REHEARSALA` and `REHEARSALB`, rule version 1, primary condition `aligned_5_and_boundary_aligned`, and code revision `467e0c30d86348699a39f6e1f24b6660c0370e37`. The script ended without an error, so both runs of the rehearsal have reads in the evidence. **[ran]**

The counts of the check, **which are a sign that the path ran and no result** (two million pairs of ISO1, which is development data): 254 introns in the table, 15 with a molecule at another gene, and introns reaching 10, 5, and 2 molecules: `as_now` 16, 35, 106; `aligned_5_and_boundary_aligned` 12, 29, 98; `gapless_5` 8, 24, 86. **[ran]**

`bam/rehearsal/reads_in.tsv`: **[ran]**

| Run | Target | First mates | Second mates | Records that `bwa mem` wrote | Mapped records | Primary | Secondary | Supplementary |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `REHEARSALA` | transcripts | 1,000,000 | 1,000,000 | 3,370,211 | 2,110,267 | 740,056 | 0 | 1,370,211 |
| `REHEARSALA` | genome | 1,000,000 | 1,000,000 | 2,013,712 | 1,925,345 | 1,911,633 | 0 | 13,712 |
| `REHEARSALB` | transcripts | 1,000,000 | 1,000,000 | 3,375,745 | 2,115,014 | 739,269 | 0 | 1,375,745 |
| `REHEARSALB` | genome | 1,000,000 | 1,000,000 | 2,013,767 | 1,925,205 | 1,911,438 | 0 | 13,767 |
| all | transcripts | . | . | 4,225,281 | 4,225,281 | 1,479,325 | 0 | 2,745,956 |
| all | genome | . | . | 3,850,550 | 3,850,550 | 3,823,071 | 0 | 27,479 |


`rehearsal/check.json`, the two tables of `rehearsal/tables/`, and `bam/rehearsal/reads_in.tsv` are in this folder. **[ran]**

## 8. Wall time, peak memory, and anything surprising

Wall time and peak memory of every job, from `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The first thirteen lines are the first submission, of which only the job of the environments started (section 11, point 1). `MaxRSS` is of the batch step, as Slurm sampled it: **[ran]**

| Job | Name | What | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | CPU time | Node |
|---|---|---|---:|---:|---|---:|---|---:|---:|---|
| 41767094 | `rd019_env` | the two environments (no step); first submission | 4 | 16G | 2026-12-13T20:27:09 | 00:03:17 | FAILED, 1:0 | 0.61 GiB | 00:10.891 | `g-c-1-4-17` |
| 41767095 | `rd019_setup` | steps A and B | 0 | 16G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767096 | `rd019_rehearsal` | step C, steps D to H, step I | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767097 | `rd019_line303` | steps D to H, line 303 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767098 | `rd019_line306` | steps D to H, line 306 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767099 | `rd019_line335` | steps D to H, line 335 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767100 | `rd019_line380` | steps D to H, line 380 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767101 | `rd019_line399` | steps D to H, line 399 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767102 | `rd019_line427` | steps D to H, line 427 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767103 | `rd019_line437` | steps D to H, line 437 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767104 | `rd019_line714` | steps D to H, line 714 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767105 | `rd019_line859` | steps D to H, line 859 | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767106 | `rd019_score` | step J | 0 | 128G | None | 00:00:00 | CANCELLED, 0:0 | . | . | `None assigned` |
| 41767177 | `rd019_setup` | steps A and B | 4 | 16G | 2026-12-13T20:35:28 | 00:06:58 | COMPLETED, 0:0 | 16.00 GiB | 05:14.532 | `g-c-1-4-07` |
| 41767178 | `rd019_rehearsal` | step C, steps D to H, step I | 32 | 128G | 2026-12-13T20:42:37 | 00:03:13 | COMPLETED, 0:0 | 10.39 GiB | 23:38.443 | `g-c-1-4-29` |
| 41767179 | `rd019_line303` | steps D to H, line 303 | 32 | 128G | 2026-12-13T20:46:01 | 02:05:59 | COMPLETED, 0:0 | 81.39 GiB | 23:44:25 | `g-c-1-4-29` |
| 41767180 | `rd019_line306` | steps D to H, line 306 | 32 | 128G | 2026-12-13T20:46:01 | 00:45:42 | COMPLETED, 0:0 | 41.05 GiB | 08:29:50 | `g-c-1-4-30` |
| 41767181 | `rd019_line335` | steps D to H, line 335 | 32 | 128G | 2026-12-13T20:46:01 | 00:14:40 | COMPLETED, 0:0 | 13.08 GiB | 02:34:29 | `g-c-1-4-31` |
| 41767183 | `rd019_line380` | steps D to H, line 380 | 32 | 128G | 2026-12-13T20:46:01 | 00:24:04 | COMPLETED, 0:0 | 22.25 GiB | 04:10:35 | `g-c-1-4-32` |
| 41767184 | `rd019_line399` | steps D to H, line 399 | 32 | 128G | 2026-12-13T20:46:01 | 00:17:35 | COMPLETED, 0:0 | 39.24 GiB | 02:45:06 | `g-c-1-4-33` |
| 41767185 | `rd019_line427` | steps D to H, line 427 | 32 | 128G | 2026-12-13T21:00:42 | 00:19:31 | COMPLETED, 0:0 | 38.08 GiB | 02:42:21 | `g-c-1-4-31` |
| 41767186 | `rd019_line437` | steps D to H, line 437 | 32 | 128G | 2026-12-13T21:04:01 | 00:38:17 | COMPLETED, 0:0 | 32.86 GiB | 07:08:48 | `g-c-1-4-26` |
| 41767187 | `rd019_line714` | steps D to H, line 714 | 32 | 128G | 2026-12-13T21:10:31 | 00:16:22 | COMPLETED, 0:0 | 18.22 GiB | 02:30:03 | `g-c-1-4-32` |
| 41767188 | `rd019_line859` | steps D to H, line 859 | 32 | 128G | 2026-12-13T21:20:17 | 00:13:44 | COMPLETED, 0:0 | 16.50 GiB | 02:01:17 | `g-c-1-4-31` |
| 41767189 | `rd019_score` | step J | 8 | 128G | 2026-12-13T22:52:10 | 00:00:02 | COMPLETED, 0:0 | 0.07 GiB | 00:00.365 | `g-c-1-4-10` |
| 41768420 | `rd019_copy` | the copy to project storage (no step) | 8 | 16G | 2026-12-13T22:53:36 | 00:08:35 | COMPLETED, 0:0 | 16.00 GiB | 12:06.777 | `g-c-1-4-19` |


The `MaxRSS` of `setup` and of the copy is the 16 GiB that each of the two jobs asked for. Both ended without an error, and Slurm reports no job of the run as out of memory. The most of a line is that of line 303, of the 128 GiB that it asked for. **[ran]**

**Anything surprising.** These are statements of what the files say. None of them is an explanation. **[ran]**

1. **The three conditions give one count at every candidate intron.** At each of the 11 lines of `score/tan-2016.introns.tsv`, `before`, `supporting`, `supporting_aligned_5_and_boundary_aligned`, and `supporting_gapless_5` are one number. So no condition took a molecule from a candidate intron, and the two counts beside the primary one say what it says. **[ran]**

2. **Every event has one result at the cutoffs of 10, 5, and 2, under all three conditions.** The counts at 5 and at 2 change the result of no event: the lowest count of an event that is `found` is 15 molecules, and no event is between 1 and 9. **[ran]**

3. **T09 (line 335, `Dmel_CG3631`) is `zero`.** Its eligible intron has `before` 0 and `supporting` 0 (`NT_033777.3:14880795-14880957`), and `in_the_table` of `score/tan-2016.shared.tsv` is `no` for it. The weaker table, which is never added to the result, has for the same gene `introns_with_support` 3 and `most_supporting_at_an_intron` 11, at `NT_033777.3:14881797-14881852`, which is not the intron of the event. The run does not say why, and neither do I. **[ran]**

4. **At some eligible introns the count is far from the mean that the specification expected from the depth alone** (over twice it, or under half): T03 (22, where the mean was 139.0); T04 (107, where the mean was 14.0); T05 (48, where the mean was 20.2); T07 (15, where the mean was 56.0); T08 (80, where the mean was 38.6); T09 (0, where the mean was 9.4). The specification's number is of mates and the count is of molecules. The table is in section 8. The run does not say why. **[ran]**

5. No file of a line has a secondary record, as the specification expected. **[ran]**


What the specification expected before the run (**[read]**, its section "What I expect": the mean number of mates over one junction, from the preflight alone, and the chance of ten or more if that number is Poisson), beside the molecules that the tables count at each candidate intron (`before`, and under the primary condition). The specification gives its number for mates and the tables count molecules, so the two are not the same quantity: **[ran]**

| Event | Line | Intron | Eligible | Expected mean mates over one junction | Expected chance of ten or more | `before` | `supporting_aligned_5_and_boundary_aligned` |
|---|---|---|---|---:|---:|---:|---:|
| T01 | 303 | `NT_033777.3:15790185-15790239` | no | 139.0 | . | 116 | 116 |
| T01 | 303 | `NT_033777.3:15790315-15790379` | no | 139.0 | . | 133 | 133 |
| T02 | 399 | `NT_037436.4:11158827-11158919` | yes | 11.2 | 0.68 for one intron | 18 | 18 |
| T02 | 399 | `NT_037436.4:11158986-11159296` | yes | 11.2 | 0.68 for one intron | 14 | 14 |
| T03 | 303 | `NT_033778.4:18144898-18144966` | yes | 139.0 | 1.00 | 22 | 22 |
| T04 | 714 | `NT_037436.4:15069834-15069931` | yes | 14.0 | 0.89 | 107 | 107 |
| T05 | 380 | `NC_004354.4:1554564-1554667` | yes | 20.2 | 1.00 | 48 | 48 |
| T06 | 859 | `NT_033779.5:8107174-8107237` | yes | 12.3 | 0.78 | 20 | 20 |
| T07 | 306 | `NC_004354.4:2698979-2699043` | yes | 56.0 | 1.00 | 15 | 15 |
| T08 | 437 | `NT_033779.5:17405423-17405484` | yes | 38.6 | 1.00 | 80 | 80 |
| T09 | 335 | `NT_033777.3:14880795-14880957` | yes | 9.4 | 0.46 | 0 | 0 |


## 9. Code, tools, environment, and threads

- **Commit.** `467e0c30d86348699a39f6e1f24b6660c0370e37` of `dev`, the merge of pull request 70, which signed the freeze record. The clone is new, with full history (`git rev-parse --is-shallow-repository` printed `false`), at `/scratch/rranallo-benavidez/retrodetector-work/run019/RetroDetector`. It was the head of `dev` when it was cloned. **[ran]**
- **The checkout stayed clean.** The first block of every job tested it (`git status --porcelain --untracked-files=no` printed nothing), and after the last job `git status --porcelain --ignored` printed nothing either: no tracked file differs and no file was added, also no ignored one. `PYTHONDONTWRITEBYTECODE=1` was set in every job, so Python wrote nothing beside the scripts. **[ran]**
- **The freeze.** `provenance/freeze-files.check.txt`, which step A wrote, says that the record is frozen on 13 December 2026 with the code of commit `f4b58f25437ba21c6d4700536dd184456fcca8b5`, that the bound files are those of the reviewed commit, and that there are 31 files, as in the manifest. **[ran]**
- **The inputs.** `provenance/inputs.check.txt` has `OK` for the five files (the events, the lines, `J`, `TX`, and `GENOME`), `provenance/reads.check.txt` has `OK` for the 24 files of the twelve runs, and `provenance/rehearsal-reads.check.txt` has `OK` for the two files of ISO1. Step A read the 24 files as bytes and parsed no sequence. **[ran]**
- **The tools.** `bwa` 0.7.17-r1188 and `samtools` 1.16.1 with htslib 1.21, and Python 3.12.16, in two environments that were made new for this run from the lists of package files that run 010 recorded (`provenance/environment/`). The package files are those of run 010, name for name: 26 of the Python environment and 32 of the tools. **[ran]**
- **What the tools say of themselves** is in `provenance/versions/<job>.txt` for each of the twelve jobs, whole. The twelve files are the same, byte for byte. **[ran]**
- **The package was not installed.** It ran from the checkout by `PYTHONPATH`, as the steps write it, and `RETRODETECTOR_REVISION` was taken out of the environment by the first block of every job. Every summary of a line names `467e0c30d86348699a39f6e1f24b6660c0370e37` as its code revision, without `+changes` (section 6 is made by a script that stops otherwise, and so does `score.py`). **[ran]**
- **Threads.** `THREADS` was the number of cores of the job: 4 for `setup`, 32 for `rehearsal` and for each of the nine lines, and 8 for `score` (`provenance/jobs/`, one file for each job). It is `-t` of the `bwa mem` commands and `-@` of one `samtools view`. Every other command ran on one thread. **[ran]**
- **The environment of a job.** `LC_ALL=C`, `PYTHONNOUSERSITE=1`, `PYTHONDONTWRITEBYTECODE=1`, and `TMPDIR` on scratch, as in run 010. Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, git 2.47.3. **[ran]**

What the job of the environments recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit: 467e0c30d86348699a39f6e1f24b6660c0370e37
python: Python 3.12.16
samtools: samtools 1.16.1 Using htslib 1.21 
bwa: Version: 0.7.17-r1188
git: git version 2.47.3
retrodetector installed: False
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 10. The jobs and their scripts

The order was that of the message that started the run, and each job waited for the one before it with `--dependency=afterok`: `setup`, then `rehearsal`, then the nine lines, which could run side by side, then `score`, which waited for all nine. Every job was submitted with `--kill-on-invalid-dep=yes`, so a job whose dependency could not be met any more would have left the queue. **[ran]**

The job numbers with their state are in the table of section 8, and in `provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`. The numbers of the two submissions are in `provenance/jobids.first-submission.txt` and `provenance/jobids.second-submission.txt`. **[ran]**

**The commands of the steps are the text of the specification, byte for byte.** `provenance/scripts/make_job_scripts.py` copied the shell blocks out of the markdown file of the checkout into three scripts, and I compared each of the eleven blocks with the scripts before the first submission: the first block stands in all three, steps A and B in `setup.sbatch`, steps C to I in `line.sbatch`, and step J in `score.sbatch` and nowhere else. The three scripts had the same SHA-256 at the second submission as at the first (`provenance/scripts.before-submission.sha256`, which `submit_again.sh` tested). **[ran]**

**One script for the rehearsal and for a line.** `line.sbatch` runs step C before steps D to H and step I after them when `LINE` is `rehearsal`, and steps D to H alone for a line of the nine. **[ran]**

The job script of steps A and B (`provenance/scripts/setup.sbatch`), whole: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd019_setup
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=12:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run019/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.err
# Run specification 019, the scored run on the lines of Tan et al. 2016: steps A and B.
#
# Written by the HPC agent with make_job_scripts.py. Between the lines "# ---- specification" and
# "# ---- end" stands the text of the specification, byte for byte. The lines around it give the
# names that the specification leaves to the cluster, and change no option of bwa, samtools,
# retrodetector, or any script of the repository.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
C=$R/RetroDetector
RUN_COMMIT=467e0c30d86348699a39f6e1f24b6660c0370e37   # typed from the message that starts the run
READS=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/fastq
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
ISO1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=$SLURM_CPUS_PER_TASK
cd $R/work
JOB=setup
# ---- specification, the first block of every job
set -euo pipefail
unset RETRODETECTOR_REVISION
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
mkdir -p provenance/versions
{ samtools --version; bwa 2>&1 || true; python --version; git --version; } \
    > provenance/versions/$JOB.txt
test "$(sed -n 1p provenance/versions/$JOB.txt)" = "samtools 1.16.1"
test "$(sed -n 2p provenance/versions/$JOB.txt)" = "Using htslib 1.21"
grep -q '^Version: 0.7.17-r1188$' provenance/versions/$JOB.txt
S=$C/docs/dev/run-specs/019
B=$C/docs/dev/benchmarks
T=$C/docs/dev/truth-sets/tan-2016
REP8=$C/docs/dev/run-reports/008
RD="env PYTHONPATH=$C/src python -m retrodetector"
EVENTS_SUM=6a3382061c24720815281f75c805eb6539f18c445fc0b947a91cbae0d29c5a59
LINES_SUM=9cff1abac9506ac1d3115505e8948bbaf78d8e01022229d926494ce3fb13a1b3
J_SUM=cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1
TX_SUM=a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c
GENOME_SUM=4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415
# ---- end
mkdir -p provenance/jobs
echo "job=$JOB slurm=$SLURM_JOB_ID host=$(hostname) threads=$THREADS start=$(date -Is)" > provenance/jobs/$JOB.$SLURM_JOB_ID.txt
PS4='+ [$(date +%T)] '
set -x
# ---- specification, step A
mkdir -p index
echo $RUN_COMMIT > provenance/revision.txt
python $T/freeze_files.py --signed 2> provenance/freeze-files.check.txt
printf '%s  %s\n' $EVENTS_SUM $T/assay_events.tsv $LINES_SUM $REP8/preflight.lines.tsv \
    $J_SUM $J $TX_SUM $TX $GENOME_SUM $GENOME > provenance/inputs.sha256
sha256sum -c provenance/inputs.sha256 > provenance/inputs.check.txt
tail -n +2 $REP8/left-on-cluster.tsv \
    | awk -F'\t' -v reads=$READS '{n = split($1, part, "/"); print $4 "  " reads "/" part[n]}' \
    > provenance/reads.sha256
test "$(wc -l < provenance/reads.sha256)" -eq 24
sha256sum -c provenance/reads.sha256 > provenance/reads.check.txt
# ---- end
# ---- specification, step B
bwa index -p index/transcripts $TX
bwa index -p index/genome $GENOME
# ---- end
set +x
echo "end=$(date -Is)" >> provenance/jobs/$JOB.$SLURM_JOB_ID.txt
echo "DONE $JOB $(date -Is)"
```


The job script of the rehearsal and of a line (`provenance/scripts/line.sbatch`), whole: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd019_line
#SBATCH --cpus-per-task=32
#SBATCH --mem=128G
#SBATCH --time=4-00:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run019/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.err
# Run specification 019, the scored run on the lines of Tan et al. 2016: the rehearsal (steps C, D to H, and I) and a line (steps D to H).
#
# Written by the HPC agent with make_job_scripts.py. Between the lines "# ---- specification" and
# "# ---- end" stands the text of the specification, byte for byte. The lines around it give the
# names that the specification leaves to the cluster, and change no option of bwa, samtools,
# retrodetector, or any script of the repository.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
C=$R/RetroDetector
RUN_COMMIT=467e0c30d86348699a39f6e1f24b6660c0370e37   # typed from the message that starts the run
READS=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/fastq
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
ISO1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=$SLURM_CPUS_PER_TASK
cd $R/work
# One script for the rehearsal and for each of the nine lines, so that the rehearsal runs the job
# script of a line. LINE is given at submission (sbatch --export=ALL,LINE=...).
LINE=${LINE:?}
case "$LINE" in
    rehearsal) JOB=rehearsal ;;
    303|306|335|380|399|427|437|714|859) JOB=line$LINE ;;
    *) echo "no line of this run: $LINE" >&2; exit 1 ;;
esac
# ---- specification, the first block of every job
set -euo pipefail
unset RETRODETECTOR_REVISION
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
mkdir -p provenance/versions
{ samtools --version; bwa 2>&1 || true; python --version; git --version; } \
    > provenance/versions/$JOB.txt
test "$(sed -n 1p provenance/versions/$JOB.txt)" = "samtools 1.16.1"
test "$(sed -n 2p provenance/versions/$JOB.txt)" = "Using htslib 1.21"
grep -q '^Version: 0.7.17-r1188$' provenance/versions/$JOB.txt
S=$C/docs/dev/run-specs/019
B=$C/docs/dev/benchmarks
T=$C/docs/dev/truth-sets/tan-2016
REP8=$C/docs/dev/run-reports/008
RD="env PYTHONPATH=$C/src python -m retrodetector"
EVENTS_SUM=6a3382061c24720815281f75c805eb6539f18c445fc0b947a91cbae0d29c5a59
LINES_SUM=9cff1abac9506ac1d3115505e8948bbaf78d8e01022229d926494ce3fb13a1b3
J_SUM=cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1
TX_SUM=a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c
GENOME_SUM=4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415
# ---- end
mkdir -p provenance/jobs
echo "job=$JOB slurm=$SLURM_JOB_ID host=$(hostname) threads=$THREADS start=$(date -Is)" > provenance/jobs/$JOB.$SLURM_JOB_ID.txt
PS4='+ [$(date +%T)] '
set -x
if [ "$LINE" = rehearsal ]; then
# ---- specification, step C
sed -n '/SRR10728584_[12]\.fastq\.gz$/p' $C/docs/dev/run-reports/001/provenance/inputs/downloads.sha256 \
    | sed "s#  #  $ISO1/#" > provenance/rehearsal-reads.sha256
test "$(wc -l < provenance/rehearsal-reads.sha256)" -eq 2
sha256sum -c provenance/rehearsal-reads.sha256 > provenance/rehearsal-reads.check.txt
python $S/rehearsal_reads.py --r1 $ISO1/SRR10728584_1.fastq.gz \
    --r2 $ISO1/SRR10728584_2.fastq.gz --pairs 2000000 --out rehearsal
LINE=rehearsal
READS=rehearsal/fastq
REP8=rehearsal/tables
# ---- end
else
    # a line of the nine starts only when the check of the rehearsal has been written
    test -s rehearsal/check.json
fi
# ---- specification, step D
RUNS=$(awk -F'\t' -v line=$LINE '$1 == line {print $2}' $REP8/preflight.lines.tsv | tr ';' ' ')
test -n "$RUNS"
mkdir -p bam
mkdir bam/$LINE
for RUN in $RUNS; do
    RG="@RG\tID:$RUN\tSM:$LINE\tPL:ILLUMINA"
    R1=$READS/${RUN}_1.fastq.gz
    R2=$READS/${RUN}_2.fastq.gz
    mkfifo bam/$LINE/$RUN.fifo
    samtools flagstat -O json bam/$LINE/$RUN.fifo \
        > bam/$LINE/$RUN.transcripts.all.flagstat.json &
    bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t $THREADS -R "$RG" \
        index/transcripts $R1 $R2 | tee bam/$LINE/$RUN.fifo \
        | samtools view -F 4 -b -o bam/$LINE/$RUN.transcripts.bam -
    wait $!
    samtools flagstat -O json bam/$LINE/$RUN.fifo \
        > bam/$LINE/$RUN.genome.all.flagstat.json &
    bwa mem -K 100000000 -t $THREADS -R "$RG" \
        index/genome $R1 $R2 | tee bam/$LINE/$RUN.fifo \
        | samtools view -F 4 -b -o bam/$LINE/$RUN.genome.bam -
    wait $!
    unlink bam/$LINE/$RUN.fifo
done
for TARGET in transcripts genome; do
    PARTS=""
    for RUN in $RUNS; do
        PARTS="$PARTS bam/$LINE/$RUN.$TARGET.bam"
    done
    set -- $PARTS
    samtools view -H $1 | grep -v -e '^@RG' -e '^@PG' > bam/$LINE/$TARGET.header.sam
    for PART in $PARTS; do
        samtools view -H $PART | grep '^@RG' >> bam/$LINE/$TARGET.header.sam
    done
    samtools cat -h bam/$LINE/$TARGET.header.sam -o bam/$LINE/$TARGET.bam $PARTS
    samtools flagstat -O json bam/$LINE/$TARGET.bam > bam/$LINE/$TARGET.flagstat.json
    for RUN in $RUNS; do
        samtools view -@ $THREADS -u -d "RG:$RUN" bam/$LINE/$TARGET.bam \
            | samtools flagstat -O json - > bam/$LINE/$TARGET.$RUN.flagstat.json
    done
done
python $S/reads_in.py --lines $REP8/preflight.lines.tsv --runs $REP8/preflight.runs.tsv \
    --line $LINE --bam bam/$LINE --out bam/$LINE/reads_in.tsv
# ---- end
# ---- specification, step E
samtools view -h bam/$LINE/transcripts.bam | $RD junction-evidence \
    --junctions $J --outdir evidence --prefix $LINE --sample $LINE
# ---- end
# ---- specification, step F
E=evidence/$LINE/$LINE.junction_evidence.tsv
mkdir -p genome
cut -f3 $E | tail -n +2 | sort -u > genome/$LINE.read_names.txt
samtools view -h -N genome/$LINE.read_names.txt -o genome/$LINE.supporting.sam \
    bam/$LINE/genome.bam
$RD genome-evidence --junctions $J --evidence $E --sam genome/$LINE.supporting.sam \
    --outdir genome --prefix $LINE --sample $LINE --probe 10
# ---- end
# ---- specification, step G
mkdir -p junction/$LINE
samtools view bam/$LINE/transcripts.bam | python $B/aligned_at_junction.py records \
    --evidence $E --out junction/$LINE/$LINE.records.tsv
python $B/aligned_at_junction.py compare --records junction/$LINE/$LINE.records.tsv \
    --rows genome/$LINE/$LINE.genome_evidence.tsv \
    --introns genome/$LINE/$LINE.genome_intron_support.tsv \
    --gapless 1 3 5 --out junction/$LINE/$LINE.aligned
# ---- end
# ---- specification, step H
mkdir -p compare/$LINE
samtools view bam/$LINE/transcripts.bam | python $B/between_genes.py distances \
    --evidence $E --out compare/$LINE/$LINE.distances.tsv
python $B/between_genes.py compare --evidence $E \
    --rows genome/$LINE/$LINE.genome_evidence.tsv \
    --introns genome/$LINE/$LINE.genome_intron_support.tsv \
    --distances compare/$LINE/$LINE.distances.tsv \
    --out compare/$LINE/$LINE.between_genes
# ---- end
if [ "$LINE" = rehearsal ]; then
# ---- specification, step I
python $S/rehearsal_check.py --lines $REP8/preflight.lines.tsv --support genome \
    --conditions junction --shared compare --junctions-sha256 $J_SUM \
    --revision $RUN_COMMIT --out rehearsal/check.json
# ---- end
fi
set +x
echo "end=$(date -Is)" >> provenance/jobs/$JOB.$SLURM_JOB_ID.txt
echo "DONE $JOB $(date -Is)"
```


The job script of step J (`provenance/scripts/score.sbatch`), whole: **[ran]**

```sh
#!/bin/bash
#SBATCH --job-name=rd019_score
#SBATCH --cpus-per-task=8
#SBATCH --mem=128G
#SBATCH --time=2-00:00:00
#SBATCH --chdir=/scratch/rranallo-benavidez/retrodetector-work/run019/work
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/run019/work/slurm/%x-%j.err
# Run specification 019, the scored run on the lines of Tan et al. 2016: step J, once, after all nine lines.
#
# Written by the HPC agent with make_job_scripts.py. Between the lines "# ---- specification" and
# "# ---- end" stands the text of the specification, byte for byte. The lines around it give the
# names that the specification leaves to the cluster, and change no option of bwa, samtools,
# retrodetector, or any script of the repository.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
C=$R/RetroDetector
RUN_COMMIT=467e0c30d86348699a39f6e1f24b6660c0370e37   # typed from the message that starts the run
READS=/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/fastq
TX=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa
J=/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
GENOME=/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa
ISO1=/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads
for v in $(env | grep -o '^CONDA[A-Za-z0-9_]*') PYTHONPATH PYTHONHOME; do unset "$v"; done
export PATH=$R/env/bin:$R/tools/bin:/opt/tgen/slurm/current/bin:/usr/local/bin:/usr/bin:/usr/local/sbin:/usr/sbin
export PYTHONNOUSERSITE=1 PYTHONDONTWRITEBYTECODE=1 TMPDIR=$R/tmp LC_ALL=C
THREADS=$SLURM_CPUS_PER_TASK
cd $R/work
JOB=score
# ---- specification, the first block of every job
set -euo pipefail
unset RETRODETECTOR_REVISION
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
mkdir -p provenance/versions
{ samtools --version; bwa 2>&1 || true; python --version; git --version; } \
    > provenance/versions/$JOB.txt
test "$(sed -n 1p provenance/versions/$JOB.txt)" = "samtools 1.16.1"
test "$(sed -n 2p provenance/versions/$JOB.txt)" = "Using htslib 1.21"
grep -q '^Version: 0.7.17-r1188$' provenance/versions/$JOB.txt
S=$C/docs/dev/run-specs/019
B=$C/docs/dev/benchmarks
T=$C/docs/dev/truth-sets/tan-2016
REP8=$C/docs/dev/run-reports/008
RD="env PYTHONPATH=$C/src python -m retrodetector"
EVENTS_SUM=6a3382061c24720815281f75c805eb6539f18c445fc0b947a91cbae0d29c5a59
LINES_SUM=9cff1abac9506ac1d3115505e8948bbaf78d8e01022229d926494ce3fb13a1b3
J_SUM=cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1
TX_SUM=a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c
GENOME_SUM=4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415
# ---- end
mkdir -p provenance/jobs
echo "job=$JOB slurm=$SLURM_JOB_ID host=$(hostname) threads=$THREADS start=$(date -Is)" > provenance/jobs/$JOB.$SLURM_JOB_ID.txt
PS4='+ [$(date +%T)] '
set -x
# ---- specification, step J
test "$RUN_COMMIT" = "$(cat provenance/revision.txt)"
python $T/score.py --events $T/assay_events.tsv --lines $REP8/preflight.lines.tsv \
    --support genome --conditions junction --shared compare --out score \
    --events-sha256 $EVENTS_SUM --lines-sha256 $LINES_SUM \
    --junctions-sha256 $J_SUM --revision $RUN_COMMIT
# ---- end
set +x
echo "end=$(date -Is)" >> provenance/jobs/$JOB.$SLURM_JOB_ID.txt
echo "DONE $JOB $(date -Is)"
```


The script of the second submission, which is the one whose jobs ran the steps (`provenance/scripts/submit_again.sh`), whole: **[ran]**

```sh
#!/bin/bash
# Run specification 019: the second submission. Written by the HPC agent. NOT run until Rhyker says so.
#
# The first submission (hpc/run/jobids.txt) ended before any step of the specification: the job of
# the two environments, which is mine and no step, built both environments and then ended on its
# last check of the version of bwa ("bwa 2>&1 | grep -q ..." under pipefail: bwa without arguments
# ends with 1). Slurm then took the twelve jobs after it out of the queue before any of them started.
#
# This submits the same three job scripts, unchanged, in the same order with afterok. The environment
# job is not run again: both environments are there, and the first block of every job tests the tools.
set -euo pipefail
R=/scratch/rranallo-benavidez/retrodetector-work/run019
S=$R/hpc/scripts
test ! -e $R/hpc/run/jobids.second-submission.txt
( cd $R && sha256sum --quiet -c hpc/run/scripts.before-submission.sha256 )   # the scripts are those of the first submission
test "$(find $R/work | sort | tr '\n' ' ')" = "$R/work $R/work/slurm "        # nothing of the run exists
test -x $R/env/bin/python && test -x $R/tools/bin/samtools && test -x $R/tools/bin/bwa
sub() { sbatch --parsable --kill-on-invalid-dep=yes "$@"; }
out=$R/hpc/run/jobids.second-submission.txt
setup=$(sub $S/setup.sbatch)
rehearsal=$(sub --dependency=afterok:$setup --job-name=rd019_rehearsal --export=ALL,LINE=rehearsal $S/line.sbatch)
{ echo "setup=$setup"; echo "rehearsal=$rehearsal"; } > $out
all=""
for line in 303 306 335 380 399 427 437 714 859; do
    id=$(sub --dependency=afterok:$rehearsal --job-name=rd019_line$line --export=ALL,LINE=$line $S/line.sbatch)
    echo "line$line=$id" >> $out
    all="$all:$id"
done
score=$(sub --dependency=afterok$all $S/score.sbatch)
echo "score=$score" >> $out
cat $out
```


The other scripts are in `provenance/scripts/`: `env.sbatch` (the two environments), `submit.sh` (the first submission), `copy_to_project.sbatch` (the copy to project storage), and the scripts that made this report. **[ran]**

## 11. Deviations from the specification, and what I added to it

1. **The first submission ended before any step.** I submitted thirteen jobs at 20:27 on 13 December 2026: a job of my own that made the two environments (41767094, `provenance/scripts/env.sbatch`), and behind it `setup`, `rehearsal`, the nine lines, and `score` (41767095 to 41767106). The job of the environments built both environments and wrote what the tools say, and then ended with status 1 at its last check of the version of `bwa`: the line `bwa 2>&1 | grep -q '^Version: 0.7.17-r1188$'` runs under `pipefail`, and `bwa` without arguments ends with 1, so the line failed although the version was the right one. **The error was mine, in a line that is no command of the specification.** Slurm then took the twelve jobs behind it out of the queue (`CANCELLED`, with no start time and an elapsed time of 00:00:00). **No step had run, no input had been read, and `work/` held one empty folder.** **[ran]**
2. **I stopped and asked.** The message that started the run says to stop and report on a command failure and to resolve nothing by judgment. I ran by hand the checks that the job had not reached (the package files are those of run 010, the three versions, and that the package is not installed), reported, and asked Rhyker whether to submit again. Rhyker said yes. The second submission (41767177 to 41767189, `provenance/scripts/submit_again.sh`) used the same three job scripts, tested by their checksums, and did not run the job of the environments again. **[ran]**
3. **A job that is no step of the specification.** The specification has four kinds of job and names the tools "as run 010 recorded them". It says nothing of where they come from, and rule 9 lists what the run reads, which has no folder of run 010. So I made the two environments new, in a job before `setup`, from the two lists of package files in run report 010. **[ran]**
4. **Lines around the blocks of the specification.** Each job script sets the names that the specification leaves to the cluster (`C`, `RUN_COMMIT`, `READS`, `TX`, `J`, `GENOME`, `ISO1`, `THREADS`, `JOB`, and `LINE`), the `PATH`, and the settings of section 9, and changes into `work/`. After the first block it writes one line about the job to `provenance/jobs/<job>.<number>.txt` and turns on `set -x` with the time of day, so that the log shows which command ended a job. None of this changes an option of a command. **[ran]**
5. **One guard of mine.** A job of a line of the nine ends unless `rehearsal/check.json` is there and not empty (`test -s`). It can stop a job and can change no result. It stopped none. **[ran]**
6. **The logs of Slurm are under `work/slurm/`,** and are copied to project storage with the rest. They are in this folder too, under `provenance/slurm/`, since they hold the standard error of every command, whole. **[ran]**
7. **What I read before the first job, on the login node.** The names and the sizes of the 24 files of `READS`, of the three reference files, and of the two files of ISO1 (`stat` and `find`, no content). One run of `freeze_files.py --signed` on the checkout, with its output outside the run. What `samtools`, `bwa`, and `python` of the folders of run 010 say of themselves, to see that the first block would pass, and that Python also ran `make_job_scripts.py`. **Those programs of run 010 are outside what rule 9 lists.** No job used them, and no file of a run was read with them. A named pipe was made and removed in a folder of my own on scratch, to see that scratch has them. **[ran]**
8. **What I opened, and when.** Before step J had ended (22:52:12) I read the states of the jobs from `sacct` and `squeue`, the files of `provenance/` that step A and step C wrote, the two files of the rehearsal that section 7 shows, and the names of the files in `provenance/jobs/` and `provenance/versions/`. I opened no table and no log of a line. After step J I read the five files of `score/`, the log of step J, and, to write this report, the tables and summaries of the lines that section 6 names and the log of one line. **[ran]**
9. **The copy to project storage has two files of the rehearsal.** The specification leaves out `index/`, `rehearsal/`, and the folders named `rehearsal`. `genome/rehearsal.read_names.txt` and `genome/rehearsal.supporting.sam` are in no such folder, so they were copied (section 13). They are of ISO1, which is development data. **[ran]**
10. **Nothing was deleted.** The two indexes and the folders of the rehearsal are still on scratch. **[ran]**

No setting, cutoff, condition, read, or event was changed, before or after a table of this run existed. I chose no setting from a table. **[ran]**

## 12. What was not done, and the search for gene names

- **No gene was looked up.** I searched for no gene anywhere: not in a list of known retrogenes, not in FlyBase, not in the paper of Tan et al., and not on the web. A gene in this report is one that a file of `score/` names, and those are the genes of `assay_events.tsv`. I say of no gene that it has or lacks a copy. **[ran]**
- **Nothing was compared with the panel of Bai et al.,** and I did not open `docs/dev/truth-sets/bai-panel-curation/`. **[ran]**
- **No tracked file was modified,** and no command of the specification failed. **[ran]**
- **No line was scored alone, and no count of a line was reported before step J.** **[ran]**
- **No FASTQ, BAM, or SAM file, no evidence table, no records table, and no list of read names is in this folder,** and no table of the folder has a column of read names. The script that put the folder together read the names of all reads in the evidence of the nine lines and of the rehearsal (`genome/<line>.read_names.txt`) and found none of them among the words of the folder. **[ran]**
- **No table with a row for a gene or an intron is in this folder but the five files of `score/`.** **[ran]**

**The search for gene names.** Every gene of the annotation has an identifier that begins with `Dmel` and an underscore. The command below was run in the folder as it is committed. The pattern is written with brackets, so that the command itself does not match: **[ran]**

```sh
grep -rc 'Dmel[_]' docs/dev/run-reports/019 | grep -v ':0$' | sort
```

What it found, as the number of lines of each file that have the pattern: **[ran]**

```
docs/dev/run-reports/019/019-report.md:44
docs/dev/run-reports/019/score/tan-2016.events.tsv:10
docs/dev/run-reports/019/score/tan-2016.genes.tsv:11
docs/dev/run-reports/019/score/tan-2016.introns.tsv:11
docs/dev/run-reports/019/score/tan-2016.shared.tsv:11
```


So the pattern occurs in four of the five files of `score/` and in this report, and nowhere else. `score/tan-2016.summary.json` has no line with it. The script that put the folder together also read every identifier that the pattern begins: each of them is one of the eleven genes of the ten events, as `score/tan-2016.events.tsv` and `score/tan-2016.genes.tsv` name them. **[ran]**

## 13. What stays on the cluster, and the copy on project storage

**The copy.** The work directory was copied to `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019/` without `index/`, `rehearsal/`, and the folders named `rehearsal`, by a job of its own after step J (`provenance/scripts/copy_to_project.sbatch`). Every file was copied whole with `cp`, and the SHA-256 and the size of every copy are those of its source. The manifest of the copy is `copy-manifest.tsv` in this folder: the path under `work/`, the bytes, the lines (`.` for a BAM file), and the SHA-256 at the source and at the copy. No attempt was moved aside, since no line was started again. **[ran]**

`copy-manifest.tsv`: 405 files, 198,105,936,366 bytes, and `copy_is_the_source` is `yes` on every line. The folders that were copied are `bam/`, `compare/`, `evidence/`, `genome/`, `junction/`, `provenance/`, `score/`, `slurm/`. 57 files of `work/` were not copied: those of `index/`, of `rehearsal/`, and of the folders named `rehearsal`. When this report was put together, every source still had the size that it had when it was copied, and every copy was there with that size. **[ran]**


**What stays, and is not in this folder** (250 files, 200,421,991,154 bytes): `left-on-cluster.tsv` lists every file of `work/` whose content is not in this folder, with its path on scratch, its size, its line count, its SHA-256, and the path of its copy on project storage, or `.` where it has none. By folder: **[ran]**

| Folder of `work/` | Files | Bytes | Of them with a verified copy on project storage |
|---|---:|---:|---:|
| `bam/` | 78 | 199,195,478,650 | 60 |
| `compare/` | 32 | 13,013,921 | 27 |
| `evidence/` | 21 | 62,843,234 | 18 |
| `genome/` | 51 | 270,781,740 | 47 |
| `index/` | 10 | 407,025,934 | 0 |
| `junction/` | 54 | 40,335,840 | 45 |
| `rehearsal/` | 4 | 432,511,835 | 0 |


- **The tables that have a row for a gene or an intron stay there, whatever their size:** `<line>.genome_support.tsv` and `<line>.genome_intron_support.tsv`, the tables of `junction/<line>/<line>.aligned` for introns and genes, `<line>.between_genes.introns.tsv` and `<line>.between_genes.gene_pairs.tsv`, and `<line>.junction_support.tsv` of step E. **[ran]**
- `<line>.aligned.breakdown.tsv` and `<line>.aligned.gaps.tsv` of step G have no row for a gene, and the deliverables do not list them, so they stay there too. **[ran]**
- **The files with read names stay there:** the BAM and SAM files, the evidence tables, the records tables, the distances tables, and the lists of read names. **[ran]**
- The two environments, the package files of conda, and my job folder are on scratch beside `work/` and are not listed. Scratch is purged after 30 days. **[ran]**

## 14. The files of this folder

- `019-report.md`, this report. **[ran]**
- `score/`: the five files of `score.py`, as it wrote them. **[ran]**
- For each of the nine lines, the tables that count and name no gene, under the paths that they have in `work/`: `bam/<line>/reads_in.tsv` and the flagstat files of step D, `evidence/<line>/<line>.junction_evidence.summary.json`, `genome/<line>/<line>.genome_evidence.summary.json`, `junction/<line>/<line>.aligned.conditions.tsv`, `<line>.aligned.kinds.tsv`, `<line>.aligned.summary.json`, and `<line>.records.summary.json`, and `compare/<line>/<line>.between_genes.summary.json` and `<line>.distances.summary.json`. **[ran]**
- `rehearsal/check.json`, `rehearsal/tables/preflight.lines.tsv` and `preflight.runs.tsv`, and `bam/rehearsal/reads_in.tsv`. **[ran]**
- `provenance/`: the files of steps A and C, `versions/`, `jobs/`, `scripts/` (the job scripts and every script of mine), `sacct.tsv` and `sacct.maxrss.tsv`, the job numbers of both submissions, `environment/`, `slurm/`, and `report/` with the template of this report. **[ran]**
- `copy-manifest.tsv`, `left-on-cluster.tsv`, and `files.sha256` over everything in the folder but itself. **[ran]**
