The lines that the command printed (`provenance/run-logs/B.genome_evidence.txt`): **[ran]**

```
Looked up 100269 evidence rows of 51509 molecules in 75553 genome alignment records. 7251 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 370, of 495 before. 363 of them meet it with the molecules that are shown to lack the intron there.
Warning: 10 of 51509 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

The three comparisons and the revision (`B.cmp.txt`; the job writes a line only after the `cmp` or the check before it passed): **[ran]**

```
the same: control/iso1/iso1.genome_evidence.tsv and the rows of run 010 on scratch
the same: control/iso1/iso1.genome_support.tsv and the table of run report 010
the same: control/iso1/iso1.genome_intron_support.tsv and the table of run report 010
the summary of the control names c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
```

The rows of the control by category, beside the numbers that the specification expects: **[ran]**

| Category | Rows of the control | Expected |  |
|---|---:|---:|---|
| `elsewhere` | 85,668 | 85,668 | the same |
| `parent_without_intron` | 1,147 | 1,147 | the same |
| `unclear` | 353 | 353 | the same |
| `not_aligned` | 3,414 | 3,414 | the same |
| `parent_with_intron` | 9,687 | 9,687 | the same |

The summary of the control says `not_verified` for the junction table, `not_verified` for the evidence table, and `not_verified_no_header` for the reference, as the specification says it would. **[ran]**

`control/iso1/iso1.genome_evidence.summary.json`, whole: **[ran]**

```json
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
  "evidence_table": "/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv",
  "probe": 10,
  "slack": 10,
  "min_support": 10,
  "count_uninformative_junctions": false,
  "max_insertions": 10,
  "max_insertions_from": "evidence summary",
  "junction_table_sha256": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
  "evidence_table_sha256": "7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4",
  "junction_overhang": 10,
  "junction_table_check": "not_verified",
  "evidence_table_check": "not_verified",
  "reference_check": "not_verified_no_header",
  "genome_header_sequences": 0,
  "sample": "",
  "code_revision": "c260bc5bf72b7ce9630b32dddfce1e7551d23cd8",
  "evidence_sample": null,
  "evidence_code_revision": null,
  "rows_table_sha256": "4418876260605c17432bca850d2f798b01eb5f408728b05338883e0ebabba843",
  "support_table_sha256": "0620ea8a8e99e7757d41075a95694fa40f7c7432876ec7b00e7435784be49dd4",
  "intron_support_table_sha256": "7ee04947c35eb86a1bd87361bb07dc56a4fc79cfcd11cc1bbe5f467a881ba897",
  "reads_by_read_group": {
    "SRR10728584": {
      "reads": 72221,
      "with_a_genome_record_used": 72205,
      "with_unmapped_records_only": 0,
      "without_a_genome_record": 16
    }
  },
  "evidence_rows": 100269,
  "evidence_rows_without_read_name": 0,
  "molecules": 51509,
  "genome_records": 107090,
  "genome_records_unmapped": 0,
  "genome_records_unmapped_of_these_reads": 0,
  "genome_records_secondary": 0,
  "genome_records_of_other_reads": 31537,
  "genome_records_of_another_length": 0,
  "genome_records_used": 75553,
  "molecules_with_a_genome_record": 51499,
  "rows_by_category": {
    "elsewhere": 85668,
    "parent_without_intron": 1147,
    "unclear": 353,
    "not_aligned": 3414,
    "parent_with_intron": 9687
  },
  "rows_explained_by_one_record": 95535,
  "rows_explained_by_two_records": 1269,
  "rows_with_two_records_that_do_not_fit": 51,
  "rows_with_explanations_that_disagree": 0,
  "rows_with_too_many_records": 0,
  "molecule_junctions_by_category": {
    "elsewhere": 62729,
    "parent_without_intron": 927,
    "unclear": 269,
    "not_aligned": 2560,
    "parent_with_intron": 7251
  },
  "junctions_with_support_before": 2402,
  "junctions_meeting_min_support_before": 495,
  "junctions_meeting_min_support": 370,
  "junctions_no_longer_meeting_min_support": 125,
  "junctions_meeting_min_support_on_resolved_molecules": 363,
  "genes_meeting_min_support_before": 179,
  "genes_meeting_min_support": 125,
  "introns_with_support_before": 1018,
  "introns_of_several_transcripts": 507,
  "introns_meeting_min_support_before": 240,
  "introns_meeting_min_support": 184,
  "introns_meeting_min_support_on_resolved_molecules": 179,
  "introns_meeting_min_support_with_no_junction_that_does": 9,
  "introns_not_meeting_min_support_with_a_junction_that_does": 0,
  "genes_meeting_min_support_by_an_intron": 134
}
```
