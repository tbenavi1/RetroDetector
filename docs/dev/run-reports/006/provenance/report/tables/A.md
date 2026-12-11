What the job printed for the comparison with the table of run 003 (`provenance/run-logs/A.comparison.txt`):

```
the evidence table is that of run 003 in its first 23 columns
```

The counts of the new table (`provenance/run-logs/A.counts.txt`):

```
columns: 27
last four columns: ['left_exon_length', 'right_exon_length', 'read_base_before', 'read_base_after']
rows: 673272
rows with an empty read_base_before: 0
rows with an empty read_base_after: 0
rows with either empty: 0
read groups: 1 {'': 673272}
```

The summary of the stage, whole (`evidence/ont_run001.junction_evidence.summary.json`):

```
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv",
  "junction_overhang": 10,
  "max_insertions": 10,
  "min_support": 10,
  "transcripts_in_junction_table": 27191,
  "header_references": 27194,
  "header_references_in_junction_table": 27191,
  "alignment_records": 16783462,
  "records_unmapped": 0,
  "records_on_references_in_junction_table": 16782360,
  "records_on_references_not_in_junction_table": 1102,
  "supporting_records": 532079,
  "supporting_records_without_read_name": 0,
  "evidence_rows": 673272,
  "supporting_molecules": 60986,
  "junctions_with_support": 3196,
  "junctions_meeting_min_support": 1501,
  "transcripts_meeting_min_support": 1158,
  "genes_meeting_min_support": 462,
  "count_uninformative_junctions": false,
  "junctions_in_junction_table": 149545,
  "uninformative_junctions_in_junction_table": 0,
  "junctions_with_unknown_intron_length": 0,
  "uninformative_junctions_with_support": 0,
  "uninformative_junctions_reaching_min_support": 0,
  "supporting_records_by_origin": {
    "secondary": 531461,
    "supplementary": 618
  }
}
```

Not asked for: the fields in which this summary differs from that of run 003 (`summaries/ont_run001.junction_evidence.summary.json` of run report 003). All other fields are equal.

| Field | Run 003 | This run |
|---|---|---|
| `schema_version` | 2 | 4 |
| `junction_table` | legacy.junctions.tsv | /scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv |
