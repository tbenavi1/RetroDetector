From the three summary files `genome/ont_run001.probeN.genome_evidence.summary.json`:

| Field | Probe 50 | Probe 25 | Probe 100 |
|---|---:|---:|---:|
| `genome_records` (read) | 83,467 | 83,467 | 83,467 |
| `genome_records_used` | 69,643 | 69,643 | 69,643 |
| `genome_records_secondary` | 13,824 | 13,824 | 13,824 |
| `genome_records_of_other_reads` | 0 | 0 | 0 |
| **`genome_records_of_another_length`** | 0 | 0 | 0 |
| `genome_records_unmapped` | 0 | 0 | 0 |
| `molecules` | 60,986 | 60,986 | 60,986 |
| `molecules_with_a_genome_record` | 60,985 | 60,985 | 60,985 |
| `evidence_rows` | 673,272 | 673,272 | 673,272 |
| rows, `elsewhere` | 511,789 | 526,859 | 484,820 |
| rows, `parent_without_intron` | 4,335 | 4,335 | 4,335 |
| rows, `unclear` | 43,966 | 29,355 | 70,150 |
| rows, `not_aligned` | 26,589 | 25,186 | 29,726 |
| rows, `parent_with_intron` | 86,593 | 87,537 | 84,241 |
| molecule-junction pairs, `elsewhere` | 120,153 | 120,430 | 117,308 |
| molecule-junction pairs, `parent_without_intron` | 3,316 | 3,316 | 3,316 |
| molecule-junction pairs, `unclear` | 1,835 | 1,315 | 5,134 |
| molecule-junction pairs, `not_aligned` | 2,480 | 1,999 | 3,775 |
| molecule-junction pairs, `parent_with_intron` | 77,621 | 78,345 | 75,872 |
| molecule-junction pairs, all five | 205,405 | 205,405 | 205,405 |
| `rows_explained_by_one_record` | 646,069 | 647,487 | 642,652 |
| `rows_explained_by_two_records` | 592 | 589 | 856 |
| `rows_with_two_records_that_do_not_fit` | 22 | 10 | 38 |
| `rows_with_explanations_that_disagree` | 23 | 9 | 51 |
| `rows_with_too_many_records` | 0 | 0 | 0 |
| `junctions_with_support_before` | 3,196 | 3,196 | 3,196 |
| `junctions_meeting_min_support_before` | 1,501 | 1,501 | 1,501 |
| `junctions_meeting_min_support` | 767 | 763 | 785 |
| `junctions_no_longer_meeting_min_support` | 734 | 738 | 716 |
| `junctions_meeting_min_support_on_resolved_molecules` | 739 | 739 | 704 |
| `genes_meeting_min_support_before` | 462 | 462 | 462 |
| `genes_meeting_min_support` | 219 | 215 | 226 |

The check of the two numbers of run 003, as the job printed it (`provenance/run-logs/C.check.txt`):

```
probe 50: junctions_meeting_min_support_before 1501, junctions_with_support_before 3196, as in run 003
   genome_records_of_another_length: 0
probe 25: junctions_meeting_min_support_before 1501, junctions_with_support_before 3196, as in run 003
   genome_records_of_another_length: 0
probe 100: junctions_meeting_min_support_before 1501, junctions_with_support_before 3196, as in run 003
   genome_records_of_another_length: 0
```

The summary for probe 50, whole:

```
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv",
  "evidence_table": "evidence/ont_run001/ont_run001.junction_evidence.tsv",
  "probe": 50,
  "slack": 10,
  "min_support": 10,
  "count_uninformative_junctions": false,
  "evidence_rows": 673272,
  "evidence_rows_without_read_name": 0,
  "molecules": 60986,
  "genome_records": 83467,
  "genome_records_unmapped": 0,
  "genome_records_unmapped_of_these_reads": 0,
  "genome_records_secondary": 13824,
  "genome_records_of_other_reads": 0,
  "genome_records_of_another_length": 0,
  "genome_records_used": 69643,
  "molecules_with_a_genome_record": 60985,
  "rows_by_category": {
    "elsewhere": 511789,
    "parent_without_intron": 4335,
    "unclear": 43966,
    "not_aligned": 26589,
    "parent_with_intron": 86593
  },
  "rows_explained_by_one_record": 646069,
  "rows_explained_by_two_records": 592,
  "rows_with_two_records_that_do_not_fit": 22,
  "rows_with_explanations_that_disagree": 23,
  "rows_with_too_many_records": 0,
  "molecule_junctions_by_category": {
    "elsewhere": 120153,
    "parent_without_intron": 3316,
    "unclear": 1835,
    "not_aligned": 2480,
    "parent_with_intron": 77621
  },
  "junctions_with_support_before": 3196,
  "junctions_meeting_min_support_before": 1501,
  "junctions_meeting_min_support": 767,
  "junctions_no_longer_meeting_min_support": 734,
  "junctions_meeting_min_support_on_resolved_molecules": 739,
  "genes_meeting_min_support_before": 462,
  "genes_meeting_min_support": 219
}
```

Not asked for: the junctions that meet the minimum at the three probe distances, set against each other, from the three `genome_support.tsv` files.

| Meets the minimum at 50 | at 25 | at 100 | Junctions |
|---|---|---|---:|
| yes | yes | yes | 763 |
| no | no | yes | 18 |
| yes | no | yes | 4 |
