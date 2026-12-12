The lines that the command printed (`provenance/run-logs/E.genome_evidence.txt`): **[ran]**

```
Looked up 100269 evidence rows of 51509 molecules in 75553 genome alignment records. 7229 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 370, of 495 before. 363 of them meet it with the molecules that are shown to lack the intron there.
Warning: 10 of 51509 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

The line that the check of the summary printed (`E.check.txt`): **[ran]**

```
the three checks passed, with one sample and the commit after at both stages
```

The two `must_be` lines before it passed: `code_revision` and `evidence_code_revision` of the summary are both `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e`, the commit of the checkout after. **[ran]**

`genome/iso1/iso1.genome_evidence.summary.json`, whole: **[ran]**

```json
{
  "retrodetector_version": "0.2.0.dev0",
  "schema_version": 4,
  "junction_table": "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
  "evidence_table": "evidence/iso1/iso1.junction_evidence.tsv",
  "probe": 10,
  "slack": 10,
  "min_support": 10,
  "count_uninformative_junctions": false,
  "max_insertions": 10,
  "max_insertions_from": "evidence summary",
  "junction_table_sha256": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
  "evidence_table_sha256": "7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4",
  "junction_overhang": 10,
  "junction_table_check": "same_as_the_evidence",
  "evidence_table_check": "same_as_its_summary",
  "reference_check": "contigs_and_lengths_in_the_header",
  "genome_header_sequences": 1870,
  "sample": "iso1",
  "code_revision": "1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e",
  "evidence_sample": "iso1",
  "evidence_code_revision": "1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e",
  "rows_table_sha256": "0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b",
  "support_table_sha256": "bca9d899cc64992b28c38f961bbe41bcbd53b1800d362c9a362919285c138f43",
  "intron_support_table_sha256": "c498a668ce620830b8fa72a77df44868e859532216cedea16ac2d40ba8b0b99c",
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
    "unclear": 390,
    "not_aligned": 3414,
    "parent_with_intron": 9650
  },
  "rows_explained_by_one_record": 95535,
  "rows_explained_by_two_records": 1269,
  "rows_with_two_records_that_do_not_fit": 51,
  "rows_with_explanations_that_disagree": 0,
  "rows_with_too_many_records": 0,
  "molecule_junctions_by_category": {
    "elsewhere": 62729,
    "parent_without_intron": 927,
    "unclear": 291,
    "not_aligned": 2560,
    "parent_with_intron": 7229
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

What step E of run 010 stated, with the number of run 010 beside each (`docs/dev/run-reports/010/genome/iso1/iso1.genome_evidence.summary.json`). The genome records and the molecules: **[ran]**

|  | This run, after the change | Run 010 |  |
|---|---:|---:|---|
| Genome records read (`genome/supporting.sam`) | 107,090 | 107,090 | the same |
| Used | 75,553 | 75,553 | the same |
| Secondary | 0 | 0 | the same |
| Of other reads | 31,537 | 31,537 | the same |
| Of another length | 0 | 0 | the same |
| Unmapped | 0 | 0 | the same |
| Molecules | 51,509 | 51,509 | the same |
| Molecules with a genome record | 51,499 | 51,499 | the same |

The rows and the pairs of a molecule and a junction, by category: **[ran]**

| Category | Rows, this run | Rows, run 010 | Difference | Pairs of a molecule and a junction, this run | Pairs, run 010 | Difference |
|---|---:|---:|---:|---:|---:|---:|
| `elsewhere` | 85,668 | 85,668 | 0 | 62,729 | 62,729 | 0 |
| `parent_without_intron` | 1,147 | 1,147 | 0 | 927 | 927 | 0 |
| `unclear` | 390 | 353 | 37 | 291 | 269 | 22 |
| `not_aligned` | 3,414 | 3,414 | 0 | 2,560 | 2,560 | 0 |
| `parent_with_intron` | 9,650 | 9,687 | -37 | 7,229 | 7,251 | -22 |
| All | 100,269 | 100,269 | 0 | 73,736 | 73,736 | 0 |

What meets the minimum of ten molecules. The summary has no count of genes by an intron before the stage or on resolved molecules, so those two are counted from `genome/iso1/iso1.genome_intron_support.tsv`, as in run report 010: **[ran]**

|  | This run, after the change | Run 010 |  |
|---|---:|---:|---|
| Junctions with support before the stage | 2,402 | 2,402 | the same |
| Junctions that meet the minimum before | 495 | 495 | the same |
| Junctions that meet it after | 370 | 370 | the same |
| Junctions that meet it on resolved molecules alone | 363 | 363 | the same |
| Junctions that no longer meet it | 125 | 125 | the same |
| Introns with support before | 1,018 | 1,018 | the same |
| Introns that meet the minimum before | 240 | 240 | the same |
| Introns that meet it after | 184 | 184 | the same |
| Introns that meet it on resolved molecules alone | 179 | 179 | the same |
| Genes that meet the minimum before, by a junction | 179 | 179 | the same |
| Genes that meet it after, by a junction | 125 | 125 | the same |
| Genes that meet it after, by an intron | 134 | 134 | the same |
| Genes that meet it before, by an intron (counted from the table of introns) | 187 | 187 | the same |
| Genes that meet it on resolved molecules alone, by an intron (counted from the table of introns) | 129 | 129 | the same |

`reads_by_read_group` of this run. The summary of run 010 was written before the stage had this count, so it has none. The summary of the control of step B has it, with the same four numbers: **[ran]**

| Read group | Reads | With a genome record used | With unmapped records only | Without a genome record |
|---|---:|---:|---:|---:|
| `SRR10728584` | 72,221 | 72,205 | 0 | 16 |
