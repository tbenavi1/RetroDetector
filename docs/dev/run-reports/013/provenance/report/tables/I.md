The lines that the two commands printed (`provenance/run-logs/I.genome_evidence.before.txt` and `I.genome_evidence.after.txt`), before and then after: **[ran]**

```
Looked up 673272 evidence rows of 60986 molecules in 69643 genome alignment records. 77621 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 767, of 1501 before. 739 of them meet it with the molecules that are shown to lack the intron there.
Warning: 1 of 60986 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
Looked up 673272 evidence rows of 60986 molecules in 69643 genome alignment records. 77621 pairs of a molecule and a junction hold the intron at the parent gene and do not count. Junctions with at least 10 supporting molecules: 767, of 1501 before. 739 of them meet it with the molecules that are shown to lack the intron there.
Warning: 1 of 60986 molecules have no genome alignment record that could be used. Their rows are not_aligned and count as support.
```

**The rows before the change equal those of run 009:** the job printed `the rows before the change equal those of run 009` (`I.cmp.txt`). The two `must_be` lines passed: the summary before names `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8` and the summary after `1e95db4a3cb08d89ebb2eaafeceb335ff03ac53e`. **[ran]**

The three checks of both summaries say `not_verified`, `not_verified`, and `not_verified_no_header`, which the specification accepts for this part. **[ran]**

The line that the script printed (`provenance/run-logs/I.before_and_after.txt`): **[ran]**

```
673272 rows, 0 with another category. Introns called: 351 before and 351 after, 0 gained and 0 lost.
```

`long/rule.summary.json`, whole: **[ran]**

```json
{
  "rows": 673272,
  "rows_whose_category_changed": 0,
  "rows_by_change": {},
  "columns_only_before": [],
  "columns_only_after": [],
  "columns_that_differ": {},
  "introns": 1413,
  "introns_with_another_count_or_call": 0,
  "call": {
    "introns_called_before": 351,
    "introns_called_after": 351,
    "introns_gained": 0,
    "introns_lost": 0,
    "genes_called_before": 219,
    "genes_called_after": 219,
    "genes_gained": [],
    "genes_lost": []
  },
  "resolved_call": {
    "introns_called_before": 330,
    "introns_called_after": 330,
    "introns_gained": 0,
    "introns_lost": 0,
    "genes_called_before": 204,
    "genes_called_after": 204,
    "genes_gained": [],
    "genes_lost": []
  }
}
```

`long/rule.categories.tsv`, whole: **[ran]**

| `category_before` | `category_after` | `rows` |
|---|---|---|
| elsewhere | elsewhere | 511789 |
| not_aligned | not_aligned | 26589 |
| parent_with_intron | parent_with_intron | 86593 |
| parent_without_intron | parent_without_intron | 4335 |
| unclear | unclear | 43966 |

`long/rule.columns.tsv`, whole: **[ran]**

| `column` | `rows_that_differ` |
|---|---|
| record_number | 0 |
| read_group | 0 |
| read_name | 0 |
| mate | 0 |
| gene_id | 0 |
| transcript_id | 0 |
| junction_index | 0 |
| junction_position | 0 |
| read_base_before | 0 |
| read_base_after | 0 |
| contig | 0 |
| intron_start | 0 |
| intron_end | 0 |
| probe_before | 0 |
| probe_after | 0 |
| genome_before | 0 |
| genome_after | 0 |
| extra | 0 |
| records | 0 |
| record_before | 0 |
| record_after | 0 |
| taken_together | 0 |
| intron_aligned | 0 |
| intron_skipped | 0 |
| explanations | 0 |
| category | 0 |

`long/rule.introns.tsv`, whole. It has its header and no row. The header: **[ran]**

```
gene_id	contig	intron_start	intron_end	supporting_molecules_before	supporting_molecules_after	resolved_molecules_before	resolved_molecules_after	unclear_before	unclear_after	parent_with_intron_before	parent_with_intron_after	call	resolved_call
```

**The rows whose category changed:** 0 of 673,272. No column differs in any row. The two tables have the same columns. **[ran]**

**The introns and the genes that are called, before and after** (from the summary of the comparison): **[ran]**

| By | Introns before | Introns after | Gained | Lost | Genes before | Genes after | Gained | Lost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `meets_min_support` | 351 | 351 | 0 | 0 | 219 | 219 | 0 | 0 |
| `resolved_meets_min_support` | 330 | 330 | 0 | 0 | 204 | 204 | 0 | 0 |

**The genes gained and lost, by name:** none, by either column. **[ran]**

**The introns and the genes that are called were compared as sets, and not by their counts alone.** I read the two tables of introns that the stage wrote, before and after, and took an intron by its gene, contig, start, and end: by `meets_min_support`, the 351 introns before and the 351 after are the same introns, and the 219 genes before and the 219 after are the same genes. The table of run report 009 calls the same introns and genes; by `resolved_meets_min_support`, the 330 introns before and the 330 after are the same introns, and the 204 genes before and the 204 after are the same genes. The table of run report 009 calls the same introns and genes. **[ran]**

**The introns with another count and the same call:** 0 of the 1,413 introns. 0 introns have another count or call in all. **[ran]**

**No row changed,** so there is no `records`, `intron_aligned`, or `intron_skipped` of a changed row to count. `long/rule.changed_rows.tsv` has its header and no row. **[ran]**

The two summaries of the stage differ in `code_revision` and in nothing else. The three tables of the stage are the same before and after: the summaries give one SHA-256 for each (`rows_table_sha256`, `support_table_sha256`, `intron_support_table_sha256`). **[ran]**

The junctions, introns, and genes that meet the minimum support, from the two summaries, beside those of run 009 (`docs/dev/run-reports/009/genome/cli.w10/cli.w10.genome_evidence.summary.json`): **[ran]**

|  | Before the change | After the change | Run 009 |  |
|---|---:|---:|---:|---|
| Junctions with support before the stage | 3,196 | 3,196 | 3,196 | the same |
| Junctions that meet the minimum before | 1,501 | 1,501 | 1,501 | the same |
| Junctions that meet it after | 767 | 767 | 767 | the same |
| Junctions that meet it on resolved molecules alone | 739 | 739 | 739 | the same |
| Introns that meet the minimum before | 627 | 627 | 627 | the same |
| Introns that meet it after | 351 | 351 | 351 | the same |
| Introns that meet it on resolved molecules alone | 330 | 330 | 330 | the same |
| Genes that meet the minimum before, by a junction | 462 | 462 | 462 | the same |
| Genes that meet it after, by a junction | 219 | 219 | 219 | the same |
| Genes that meet it after, by an intron | 219 | 219 | 219 | the same |

The specification names 767 junctions kept of 1,501 at this window and probe: both runs of this step give 767 of 1,501. **[ran]**

The rows by category: **[ran]**

| Category | Before the change | After the change | Run 009 |
|---|---:|---:|---:|
| `elsewhere` | 511,789 | 511,789 | 511,789 |
| `parent_without_intron` | 4,335 | 4,335 | 4,335 |
| `unclear` | 43,966 | 43,966 | 43,966 |
| `not_aligned` | 26,589 | 26,589 | 26,589 |
| `parent_with_intron` | 86,593 | 86,593 | 86,593 |

`surprise.py` printed `surprise: no` for this part (`I.surprise.txt`). **[ran]**
