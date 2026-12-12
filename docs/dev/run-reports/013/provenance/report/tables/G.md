The three comparisons of the tables of step E with those of step B (`provenance/run-logs/G.cmp.txt`, without the trace of the shell): **[ran]**

```
genome/iso1/iso1.genome_evidence.tsv control/iso1/iso1.genome_evidence.tsv differ: char 510019, line 2695
genome/iso1/iso1.genome_support.tsv control/iso1/iso1.genome_support.tsv differ: char 86105, line 1221
genome/iso1/iso1.genome_intron_support.tsv control/iso1/iso1.genome_intron_support.tsv differ: char 52154, line 433
```

The job printed `the three tables of step E equal those of step B: no`. **All three differ, so steps G and H ran.** **[ran]**

The line that the command printed (`G.between_genes.txt`): **[ran]**

```
184 introns called in 134 genes. 31 of the introns have a supporting molecule with a row at another gene.
```

`compare/between_genes.summary.json`, whole: **[ran]**

```json
{
  "rows_table": "genome/iso1/iso1.genome_evidence.tsv",
  "introns_table": "genome/iso1/iso1.genome_intron_support.tsv",
  "min_support": 10,
  "evidence_rows": 100269,
  "molecules": 51509,
  "molecules_at_two_or_more_genes": 4562,
  "molecules_counting_for_two_or_more_genes": 4495,
  "introns": 1018,
  "introns_called": 184,
  "genes_called": 134,
  "genes_called_before_the_genome_stage": 187,
  "supporting_molecules_at_another_gene": 4542,
  "introns_called_with_a_molecule_at_another_gene": 31,
  "genes_called_with_a_molecule_at_another_gene": 28,
  "supporting_molecules_compared_within_a_mate": 4253,
  "introns_called_with_a_molecule_compared_within_a_mate": 30,
  "genes_called_with_a_molecule_compared_within_a_mate": 27,
  "introns_called_that_meet_without_elsewhere_better_by_edit": 184,
  "introns_called_that_meet_on_here_best_by_edit": 176,
  "genes_called_that_keep_an_intron_without_elsewhere_better_by_edit": 134,
  "genes_called_that_keep_an_intron_on_here_best_by_edit": 126,
  "introns_called_that_meet_without_elsewhere_better_by_edit_and_clips": 183,
  "introns_called_that_meet_on_here_best_by_edit_and_clips": 175,
  "genes_called_that_keep_an_intron_without_elsewhere_better_by_edit_and_clips": 133,
  "genes_called_that_keep_an_intron_on_here_best_by_edit_and_clips": 125,
  "gene_pairs": 38,
  "gene_pairs_with_both_called": 18,
  "gene_pairs_with_min_support_at_both": 13
}
```

**Beside the summary of run 010** (`docs/dev/run-reports/010/compare/between_genes.summary.json`): every key has the same value, so the summary of run 010 is the one above, key for key. **[ran]**

`compare/between_genes.legacy.tsv`, whole: **[ran]**

| `list` | `genes` | `with_a_row_here` | `called_before_the_genome_stage` | `called_here` | `called_here_and_not_in_the_list` |
|---|---|---|---|---|---|
| all | 99 | 98 | 97 | 97 | 37 |
| no_alternate | 56 | 55 | 55 | 55 | 79 |
| no_non_overlapping | 97 | 97 | 97 | 97 | 37 |

`compare/between_genes.legacy.tsv` of run 010 is the same file, byte for byte. **[ran]**

What step F of run 010 stated, with the number of run 010 beside each: **[ran]**

|  | This run, after the change | Run 010 |  |
|---|---:|---:|---|
| Molecules of the evidence table | 51,509 | 51,509 | the same |
| Molecules with a row at two or more genes | 4,562 | 4,562 | the same |
| Molecules that count for two or more genes | 4,495 | 4,495 | the same |
| **Shared molecules:** supporting molecules with a row at another gene, by either mate | 4,542 | 4,542 | the same |
| Called introns that have one | 31 of 184 | 31 of 184 | the same |
| Called genes that have one | 28 of 134 | 28 of 134 | the same |
| **Competition within a mate:** supporting molecules of which one mate has a row at an intron and at another gene | 4,253 | 4,253 | the same |
| Called introns that have one | 30 of 184 | 30 of 184 | the same |
| Called genes that have one | 27 of 134 | 27 of 134 | the same |
| Introns called | 184 | 184 | the same |
| Called introns that still meet the minimum without the molecules that fit another gene better, by edit | 184 | 184 | the same |
| With the molecules that fit this gene best alone, by edit | 176 | 176 | the same |
| Without the molecules that fit another gene better, by edit and clips | 183 | 183 | the same |
| With the molecules that fit this gene best alone, by edit and clips | 175 | 175 | the same |
| Genes called | 134 | 134 | the same |
| Called genes that keep an intron without the molecules that fit another gene better, by edit | 134 | 134 | the same |
| With the molecules that fit this gene best alone, by edit | 126 | 126 | the same |
| Without the molecules that fit another gene better, by edit and clips | 133 | 133 | the same |
| With the molecules that fit this gene best alone, by edit and clips | 125 | 125 | the same |
| Pairs of genes with a molecule at both | 38 | 38 | the same |
| With both genes called | 18 | 18 | the same |
| With the minimum support at both | 13 | 13 | the same |

The ten pairs of genes with the most molecules at both, as rows of `compare/between_genes.gene_pairs.tsv` (all 38 pairs are in the folder), in the order of `molecules_at_both`, pairs with the same number in the order of the file: **[ran]**

| `gene_a` | `gene_b` | `molecules_at_both` | `supporting_at_both` | `by_different_mates` | `a_better_by_edit` | `alike_by_edit` | `b_better_by_edit` | `mates_disagree_by_edit` | `a_better_by_edit_and_clips` | `alike_by_edit_and_clips` | `b_better_by_edit_and_clips` | `mates_disagree_by_edit_and_clips` | `introns_called_a` | `introns_called_b` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `Dmel_CR40596` | `Dmel_CR45851` | 4065 | 4065 | 272 | 2214 | 121 | 1166 | 292 | 2139 | 111 | 1276 | 267 | 1 | 1 |
| `Dmel_CG12047` | `Dmel_CR46473` | 178 | 123 | 11 | 70 | 12 | 71 | 14 | 104 | 5 | 48 | 10 | 2 | 3 |
| `Dmel_CG7756` | `Dmel_CG8937` | 164 | 164 | 3 | 128 | 1 | 21 | 11 | 10 | 2 | 143 | 6 | 1 | 1 |
| `Dmel_CG5178` | `Dmel_CG7478` | 52 | 52 | 1 | 48 | 3 | 0 | 0 | 41 | 3 | 7 | 0 | 1 | 1 |
| `Dmel_CR30508` | `Dmel_CR31143` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR30508` | `Dmel_CR32127` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR30508` | `Dmel_CR32841` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR31143` | `Dmel_CR32127` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR31143` | `Dmel_CR32841` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |
| `Dmel_CR32127` | `Dmel_CR32841` | 19 | 19 | 0 | 0 | 19 | 0 | 0 | 0 | 19 | 0 | 0 | 1 | 1 |

`compare/between_genes.gene_pairs.tsv` of run 010 is the same file, byte for byte. **[ran]**

`compare/between_genes.introns.tsv` has 1,018 introns, as that of run 010 has, and 2 of its rows differ from run 010. The rows that differ, with the columns that differ: **[ran]**

| Gene | Intron start | Intron end | Run 010 to this run |
|---|---:|---:|---|
| `Dmel_CG32580` | 16,019,348 | 16,019,639 | `supporting` 1328 to 1340; `only_here` 1328 to 1340 |
| `Dmel_CG32602` | 14,282,191 | 14,282,248 | `supporting` 585 to 595; `only_here` 585 to 595 |

The supporting molecules of the 184 called introns, summed over the introns, by how they fit (a molecule at two introns is counted at both): **[ran]**

| Measure | Supporting | Only here | Here better | Alike | Elsewhere better | Mates disagree |
|---|---:|---:|---:|---:|---:|---:|
| By edit, this run | 53,498 | 44,875 | 3,794 | 407 | 3,789 | 633 |
| By edit, run 010 | 53,476 | 44,853 | 3,794 | 407 | 3,789 | 633 |
| By edit and clips, this run | 53,498 | 44,875 | 3,867 | 375 | 3,814 | 567 |
| By edit and clips, run 010 | 53,476 | 44,853 | 3,867 | 375 | 3,814 | 567 |
