The lines that the command printed: **[ran]**

```
Looked up 100269 evidence rows of 51509 molecules in 75553 genome alignment records. 7251 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 370, of 495 before. 363 of them meet it with the molecules that are shown to lack the intron there.
Warning: 10 of 51509 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

`genome/iso1/iso1.genome_evidence.summary.json`, whole: **[ran]**

```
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

The genome records: **[ran]**

| Genome records | Count |
|---|---:|
| Read (`genome/supporting.sam`) | 107,090 |
| Used | 75,553 |
| Secondary | 0 |
| Of other reads | 31,537 |
| **Of another length** | **0** |
| Unmapped | 0 |

**No genome record is of another length,** so there are no ten records to report. `samtools view -N` chooses by read name, and a read name is that of both mates, so the file holds 31,537 records of mates that the evidence table does not name. **[ran]** That those are the other mates is **[inferred]** from the count's name and the way the file was made.

Molecules: 51,509. Molecules with a genome record: 51,499, so 10 have none. **[ran]**

The rows and the pairs of a molecule and a junction, by category: **[ran]**

| Category | Rows | Share | Pairs of a molecule and a junction | Share |
|---|---:|---:|---:|---:|
| `parent_with_intron` | 9,687 | 9.7% | 7,251 | 9.8% |
| `parent_without_intron` | 1,147 | 1.1% | 927 | 1.3% |
| `elsewhere` | 85,668 | 85.4% | 62,729 | 85.1% |
| `unclear` | 353 | 0.4% | 269 | 0.4% |
| `not_aligned` | 3,414 | 3.4% | 2,560 | 3.5% |
| All | 100,269 |  | 73,736 |  |

What meets the minimum of ten molecules, before the genome stage, after it, and on resolved molecules alone. The summary counts genes by a junction before and after, and by an intron after. The two counts of genes that it does not have are counted here from `genome/iso1/iso1.genome_intron_support.tsv` (`met_min_support_before` and `resolved_meets_min_support`): **[ran]**

|  | With support | Meet the minimum before | Meet it after | Meet it on resolved molecules alone |
|---|---:|---:|---:|---:|
| Junctions | 2,402 | 495 | 370 | 363 |
| Introns | 1,018 | 240 | 184 | 179 |
| Genes, by a junction | . | 179 | 125 | not in the summary |
| Genes, by an intron | . | 187 (counted from the table of introns) | 134 | 129 (counted from the table of introns) |

125 junctions no longer meet the minimum. The support table has 2,402 junctions. **[ran]**

| Count of the summary | Introns |
|---|---:|
| `introns_of_several_transcripts` | 507 |
| `introns_meeting_min_support_with_no_junction_that_does` | 9 |
| `introns_not_meeting_min_support_with_a_junction_that_does` | 0 |

From `genome/iso1/iso1.genome_intron_support.tsv`, the introns by `junction_informative`: **[ran]**

| `junction_informative` | Introns with support | Introns that meet the minimum |
|---|---:|---:|
| `yes` | 1,018 | 184 |
| `no` | 0 | 0 |
| `unknown` | 0 | 0 |

Summed over the introns, 52,620 supporting molecules are resolved and 1,805 are not (columns `resolved_molecules` and `unresolved_molecules`; a molecule at two introns is counted at both). **[ran]**
