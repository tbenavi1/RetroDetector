The line that the script printed (`provenance/run-logs/F.before_and_after.txt`): **[ran]**

```
100269 rows, 37 with another category. Introns called: 184 before and 184 after, 0 gained and 0 lost.
```

`compare/rule.summary.json`, whole: **[ran]**

```json
{
  "rows": 100269,
  "rows_whose_category_changed": 37,
  "rows_by_change": {
    "parent_with_intron to unclear": 37
  },
  "columns_only_before": [],
  "columns_only_after": [],
  "columns_that_differ": {
    "category": 37
  },
  "introns": 1018,
  "introns_with_another_count_or_call": 2,
  "call": {
    "introns_called_before": 184,
    "introns_called_after": 184,
    "introns_gained": 0,
    "introns_lost": 0,
    "genes_called_before": 134,
    "genes_called_after": 134,
    "genes_gained": [],
    "genes_lost": []
  },
  "resolved_call": {
    "introns_called_before": 179,
    "introns_called_after": 179,
    "introns_gained": 0,
    "introns_lost": 0,
    "genes_called_before": 129,
    "genes_called_after": 129,
    "genes_gained": [],
    "genes_lost": []
  }
}
```

`compare/rule.categories.tsv`, whole: **[ran]**

| `category_before` | `category_after` | `rows` |
|---|---|---|
| elsewhere | elsewhere | 85668 |
| not_aligned | not_aligned | 3414 |
| parent_with_intron | parent_with_intron | 9650 |
| parent_with_intron | unclear | 37 |
| parent_without_intron | parent_without_intron | 1147 |
| unclear | unclear | 353 |

`compare/rule.columns.tsv`, whole: **[ran]**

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
| category | 37 |

`compare/rule.introns.tsv`, whole: **[ran]**

| `gene_id` | `contig` | `intron_start` | `intron_end` | `supporting_molecules_before` | `supporting_molecules_after` | `resolved_molecules_before` | `resolved_molecules_after` | `unclear_before` | `unclear_after` | `parent_with_intron_before` | `parent_with_intron_after` | `call` | `resolved_call` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Dmel_CG32580 | NC_004354.4 | 16019348 | 16019639 | 1328 | 1340 | 1328 | 1328 | 0 | 12 | 15 | 3 | called_in_both | called_in_both |
| Dmel_CG32602 | NC_004354.4 | 14282191 | 14282248 | 585 | 595 | 585 | 585 | 0 | 10 | 14 | 4 | called_in_both | called_in_both |

**The rows whose category changed:** 37 of 100,269, by the category before and after: `parent_with_intron` to `unclear` 37. The only column that differs is `category`. The two tables have the same columns. **[ran]**

**The introns and the genes that are called, before and after** (from the summary of the comparison): **[ran]**

| By | Introns before | Introns after | Gained | Lost | Genes before | Genes after | Gained | Lost |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `meets_min_support` | 184 | 184 | 0 | 0 | 134 | 134 | 0 | 0 |
| `resolved_meets_min_support` | 179 | 179 | 0 | 0 | 129 | 129 | 0 | 0 |

**The genes gained and lost, by name:** none, by either column. **[ran]**

**The introns with another count and the same call:** 2 of the 1,018 introns (`compare/rule.introns.tsv`, above). 2 introns have another count or call in all. **[ran]**

**The changed rows by the records that explain them** (`records` in `compare/rule.changed_rows.tsv`): 37 by 1 record. **[ran]**

The values of `intron_aligned` and `intron_skipped` that the changed rows have, with the length of the intron (`intron_end` less `intron_start`, plus one): **[ran]**

| `intron_aligned` | `intron_skipped` | Rows | Length of the intron |
|---:|---:|---:|---|
| 1 | 0 | 23 | 292 |
| 5 | 1 | 1 | 73 |
| 7 | 0 | 13 | 58 |

**Where the changed rows are.** The 37 rows are of 27 molecules, at 3 introns of 2 genes, all on one contig. For each intron, the changed rows, their molecules, and the counts of the intron before and after (from the two tables of introns): **[ran]**

| Gene | Contig | Intron start | Intron end | Changed rows | Their molecules | Supporting molecules | `parent_with_intron` | `unclear` | Resolved molecules |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dmel_CG32580` | `NC_004354.4` | 16,019,348 | 16,019,639 | 23 | 13 | 1,328 to 1,340 | 15 to 3 | 0 to 12 | 1,328 to 1,328 |
| `Dmel_CG32602` | `NC_004354.4` | 14,282,191 | 14,282,248 | 13 | 13 | 585 to 595 | 14 to 4 | 0 to 10 | 585 to 585 |
| `Dmel_CG32602` | `NC_004354.4` | 14,283,932 | 14,284,004 | 1 | 1 | 1,429 to 1,429 | 33 to 33 | 0 to 0 | 1,414 to 1,414 |

Together 22 molecules count as support after the change that did not before, at 2 introns. **[ran]** A molecule with a changed row counts only when no other row of it at that intron is `parent_with_intron`. That is why fewer molecules are gained than have a changed row, and why the third intron keeps its counts: its one molecule has a row of the other mate that is `parent_with_intron` before and after. **[inferred]** from the rows of that molecule in the two row tables.

**What the specification expects, and what the run found:**

| Expected | Found |  |
|---|---|---|
| Every changed row goes from `parent_with_intron` to `unclear` | 37 of 37 | as expected |
| No column but `category` differs | `category` | as expected |
| No intron loses a call | 0 lost by `meets_min_support`, 0 by `resolved_meets_min_support` | as expected |
| No intron loses a molecule | 0 introns with fewer supporting or resolved molecules after | as expected |
| No more than 9,687 rows change | 37 | as expected |
| Resolved support is the same before and after | the same at every intron with another count | as expected |

`surprise.py`, my script for this decision, printed `surprise: no` (`provenance/run-logs/F.surprise.txt`). **So the control on the same files was left out,** as the specification says: there is no `control_after/` and no `compare/rule_on_the_same_files`. **[ran]**

**The first twenty changed rows** (`compare/rule.changed_rows.tsv`, which is in the folder whole, with all 27 columns; these are 16 of them). They are there to be looked at, and are no sample: **[ran]**

| `category_before` | `record_number` | `read_name` | `mate` | `gene_id` | `transcript_id` | `junction_index` | `intron_start` | `intron_end` | `genome_before` | `genome_after` | `extra` | `records` | `intron_aligned` | `intron_skipped` | `category` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `parent_with_intron` | 2084231 | `SRR10728584.988694` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 2262721 | `SRR10728584.1072499` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 2262739 | `SRR10728584.1072499` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 11002876 | `SRR10728584.5181663` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 13099197 | `SRR10728584.6170199` | 2 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 14023662 | `SRR10728584.6602128` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 23885044 | `SRR10728584.11226795` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 30369201 | `SRR10728584.14273466` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 30369218 | `SRR10728584.14273466` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 32268238 | `SRR10728584.15158669` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 32268271 | `SRR10728584.15158669` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 32298425 | `SRR10728584.15172422` | 2 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 36751971 | `SRR10728584.17259303` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 36752007 | `SRR10728584.17259303` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 38173084 | `SRR10728584.17921308` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 38173102 | `SRR10728584.17921308` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 42084795 | `SRR10728584.19765900` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |
| `parent_with_intron` | 42388528 | `SRR10728584.19907844` | 1 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 42388569 | `SRR10728584.19907844` | 2 | `Dmel_CG32580` | `NM_167482.4` | 4 | 16019348 | 16019639 | `NC_004354.4:16019327` | `NC_004354.4:16019348` | 0 | 1 | 1 | 0 | `unclear` |
| `parent_with_intron` | 43630668 | `SRR10728584.20489574` | 1 | `Dmel_CG32602` | `NM_001382061.1` | 2 | 14282191 | 14282248 | `NC_004354.4:14282176` | `NC_004354.4:14282197` | 0 | 1 | 7 | 0 | `unclear` |

**The genome records of the reads of the first five rows** (`provenance/run-logs/F.genome_records_of_the_first_five.tsv`, from `genome/supporting.sam` by read name). The five rows are of 4 read names, since two of them are the two mates of one read, and the file has the records of both mates of each: **[ran]**

| Read name | Flag | Contig | Position | CIGAR |
|---|---:|---|---:|---|
| `SRR10728584.988694` | 99 | `NC_004354.4` | 14,282,134 | `84M1D66M` |
| `SRR10728584.988694` | 147 | `NC_004354.4` | 14,282,232 | `5S145M` |
| `SRR10728584.1072499` | 83 | `NC_004354.4` | 16,019,257 | `150M` |
| `SRR10728584.1072499` | 163 | `NC_004354.4` | 16,019,246 | `150M` |
| `SRR10728584.5181663` | 83 | `NC_004354.4` | 14,282,105 | `113M1D37M` |
| `SRR10728584.5181663` | 163 | `NC_004354.4` | 14,281,903 | `150M` |
| `SRR10728584.6170199` | 83 | `NC_004354.4` | 14,282,149 | `69M1D81M` |
| `SRR10728584.6170199` | 163 | `NC_004354.4` | 14,282,107 | `111M1D39M` |

**An addition of mine: what the genome record of every changed row does at its intron** (`provenance/run-logs/F.intron_bases_of_the_changed_rows.tsv`, from `provenance/scripts/intron_bases_of_changed_rows.py`, which I ran from the login node after the job). For each changed row it takes the genome records of the same read and mate that are not secondary, and counts from the CIGAR the bases of the intron to which a read base is aligned, and the aligned bases of the record before and after the intron. Every changed row has one such record, 37 in all. **In each of them, read bases are aligned to between 19 and 107 bases of the intron,** while `intron_aligned` of the row, which counts between the two read bases at the probe alone, is 1, 5, or 7. 9 of the records also have aligned bases after the last base of the intron. All 37: **[ran]**

| Read name | Mate | Gene | Length of the intron | `intron_aligned` of the row | Flag | Position | CIGAR | Bases of the intron with an aligned read base | Aligned bases before the intron | After it |
|---|---:|---|---:|---:|---:|---:|---|---:|---:|---:|
| `SRR10728584.988694` | 1 | `Dmel_CG32602` | 58 | 7 | 99 | 14,282,134 | `84M1D66M` | 57 | 57 | 36 |
| `SRR10728584.1072499` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,257 | `150M` | 59 | 91 | 0 |
| `SRR10728584.1072499` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,246 | `150M` | 48 | 102 | 0 |
| `SRR10728584.5181663` | 1 | `Dmel_CG32602` | 58 | 7 | 83 | 14,282,105 | `113M1D37M` | 57 | 86 | 7 |
| `SRR10728584.6170199` | 2 | `Dmel_CG32602` | 58 | 7 | 163 | 14,282,107 | `111M1D39M` | 57 | 84 | 9 |
| `SRR10728584.6602128` | 1 | `Dmel_CG32602` | 58 | 7 | 83 | 14,282,120 | `98M1D52M` | 57 | 71 | 22 |
| `SRR10728584.11226795` | 1 | `Dmel_CG32602` | 58 | 7 | 83 | 14,282,121 | `97M1D53M` | 57 | 70 | 23 |
| `SRR10728584.14273466` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,288 | `150M` | 90 | 60 | 0 |
| `SRR10728584.14273466` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,246 | `150M` | 48 | 102 | 0 |
| `SRR10728584.15158669` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,271 | `17S133M` | 56 | 77 | 0 |
| `SRR10728584.15158669` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,271 | `133M17S` | 56 | 77 | 0 |
| `SRR10728584.15172422` | 2 | `Dmel_CG32602` | 58 | 7 | 163 | 14,282,139 | `79M1D71M` | 57 | 52 | 41 |
| `SRR10728584.17259303` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,288 | `150M` | 90 | 60 | 0 |
| `SRR10728584.17259303` | 2 | `Dmel_CG32580` | 292 | 1 | 147 | 16,019,304 | `150M` | 106 | 44 | 0 |
| `SRR10728584.17921308` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,301 | `150M` | 103 | 47 | 0 |
| `SRR10728584.17921308` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,296 | `150M` | 98 | 52 | 0 |
| `SRR10728584.19765900` | 1 | `Dmel_CG32602` | 58 | 7 | 99 | 14,282,127 | `91M1D59M` | 57 | 64 | 29 |
| `SRR10728584.19907844` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,259 | `150M` | 61 | 89 | 0 |
| `SRR10728584.19907844` | 2 | `Dmel_CG32580` | 292 | 1 | 147 | 16,019,261 | `150M` | 63 | 87 | 0 |
| `SRR10728584.20489574` | 1 | `Dmel_CG32602` | 58 | 7 | 99 | 14,282,079 | `139M1D11M` | 38 | 112 | 0 |
| `SRR10728584.22746208` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,232 | `150M` | 34 | 116 | 0 |
| `SRR10728584.27553249` | 1 | `Dmel_CG32602` | 58 | 7 | 99 | 14,282,111 | `107M1D43M` | 57 | 80 | 13 |
| `SRR10728584.28128059` | 2 | `Dmel_CG32602` | 58 | 7 | 147 | 14,282,092 | `126M1D24M` | 51 | 99 | 0 |
| `SRR10728584.29518610` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,255 | `150M` | 57 | 93 | 0 |
| `SRR10728584.30440608` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,278 | `150M` | 80 | 70 | 0 |
| `SRR10728584.30440608` | 2 | `Dmel_CG32580` | 292 | 1 | 147 | 16,019,305 | `150M` | 107 | 43 | 0 |
| `SRR10728584.31599760` | 2 | `Dmel_CG32602` | 58 | 7 | 163 | 14,282,150 | `68M1D82M` | 57 | 41 | 52 |
| `SRR10728584.32656754` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,229 | `150M` | 31 | 119 | 0 |
| `SRR10728584.34337622` | 2 | `Dmel_CG32602` | 58 | 7 | 147 | 14,282,091 | `127M1D23M` | 50 | 100 | 0 |
| `SRR10728584.36430362` | 1 | `Dmel_CG32602` | 73 | 5 | 99 | 14,283,801 | `134M1D16M` | 19 | 131 | 0 |
| `SRR10728584.38375817` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,249 | `150M` | 51 | 99 | 0 |
| `SRR10728584.38375817` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,250 | `150M` | 52 | 98 | 0 |
| `SRR10728584.39652711` | 1 | `Dmel_CG32580` | 292 | 1 | 83 | 16,019,316 | `21S129M` | 97 | 32 | 0 |
| `SRR10728584.39652711` | 2 | `Dmel_CG32580` | 292 | 1 | 163 | 16,019,316 | `130M20S` | 98 | 32 | 0 |
| `SRR10728584.40085842` | 2 | `Dmel_CG32602` | 58 | 7 | 163 | 14,282,076 | `142M1D8M` | 35 | 115 | 0 |
| `SRR10728584.40920860` | 1 | `Dmel_CG32580` | 292 | 1 | 99 | 16,019,276 | `150M` | 78 | 72 | 0 |
| `SRR10728584.40920860` | 2 | `Dmel_CG32580` | 292 | 1 | 147 | 16,019,284 | `150M` | 86 | 64 | 0 |

This describes records, and it is no measure of accuracy: nobody knows where these reads came from. I did not look at the sequence of a read, and I did not ask why the transcript record and the genome record of a read place the junction differently. **[read]** (the specification, and the script)
