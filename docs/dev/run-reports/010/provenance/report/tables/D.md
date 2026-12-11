The line that the command printed (standard error of the job, `provenance/slurm/rd010_main-41708237.err`): **[ran]**

```
Read 87315431 alignment records. 99435 records from 51509 molecules cross a junction. Junctions with at least 10 supporting molecules: 495, in 179 genes.
```

`evidence/iso1/iso1.junction_evidence.summary.json`, whole: **[ran]**

```
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
  "junction_overhang": 10,
  "max_insertions": 10,
  "min_support": 10,
  "transcripts_in_junction_table": 29234,
  "header_references": 29234,
  "header_references_in_junction_table": 29234,
  "alignment_records": 87315431,
  "records_unmapped": 0,
  "records_on_references_in_junction_table": 87315431,
  "records_on_references_not_in_junction_table": 0,
  "supporting_records": 99435,
  "supporting_records_without_read_name": 0,
  "evidence_rows": 100269,
  "supporting_molecules": 51509,
  "junctions_with_support": 2402,
  "junctions_meeting_min_support": 495,
  "transcripts_meeting_min_support": 387,
  "genes_meeting_min_support": 179,
  "count_uninformative_junctions": false,
  "junctions_in_junction_table": 154743,
  "uninformative_junctions_in_junction_table": 0,
  "junctions_with_unknown_intron_length": 0,
  "uninformative_junctions_with_support": 0,
  "uninformative_junctions_reaching_min_support": 0,
  "supporting_records_by_origin": {
    "primary": 39902,
    "supplementary": 59533
  }
}
```

99,435 of 87,315,431 records cross a junction, in 100,269 rows of 51,509 molecules. 59,533 of the supporting records are supplementary and 39,902 primary. 2,402 junctions have support, and 495 have ten molecules, in 387 transcripts of 179 genes. **[ran]**
