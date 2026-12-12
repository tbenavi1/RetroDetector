The line that the command printed (`provenance/run-logs/C.junction_evidence.txt`): **[ran]**

```
Read 87315431 alignment records. 99435 records from 51509 molecules cross a junction. Junctions with at least 10 supporting molecules: 495, in 179 genes.
```

The two comparisons and the revision (`C.cmp.txt`): **[ran]**

```
the same: evidence/iso1/iso1.junction_evidence.tsv and the table of run 010
the same: evidence/iso1/iso1.junction_support.tsv and the table of run 010
the summary of the evidence names 1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e
```

**Both tables are those of run 010 byte for byte.** `evidence/iso1/iso1.junction_evidence.tsv` has 100,270 lines, which is 100,269 rows of data, and `evidence/iso1/iso1.junction_support.tsv` has 2,403 lines, which is 2,402 rows. **[ran]**

`evidence/iso1/iso1.junction_evidence.summary.json`, whole: **[ran]**

```json
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
  "junction_table_sha256": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
  "evidence_table_sha256": "7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4",
  "support_table_sha256": "08d502f17869a859ef442b6bd13ecbf10c8470c8860d1a470a50a02b60573bf6",
  "sample": "iso1",
  "code_revision": "1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e",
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

Beside the summary of run 010 (`docs/dev/run-reports/010/evidence/iso1/iso1.junction_evidence.summary.json`): the keys that are new are `junction_table_sha256`, `evidence_table_sha256`, `support_table_sha256`, `sample`, `code_revision`. No key that both have has another value. **[ran]**
