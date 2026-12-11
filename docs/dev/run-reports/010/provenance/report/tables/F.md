The lines that the two commands printed: **[ran]**

```
99435 records of evidence/iso1/iso1.junction_evidence.tsv
184 introns called in 134 genes. 31 of the introns have a supporting molecule with a row at another gene.
```

`compare/between_genes.summary.json`, whole: **[ran]**

```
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

`compare/between_genes.legacy.tsv`, whole: **[ran]**

| `list` | `genes` | `with_a_row_here` | `called_before_the_genome_stage` | `called_here` | `called_here_and_not_in_the_list` |
|---|---:|---:|---:|---:|---:|
| `all` | 99 | 98 | 97 | 97 | 37 |
| `no_alternate` | 56 | 55 | 55 | 55 | 79 |
| `no_non_overlapping` | 97 | 97 | 97 | 97 | 37 |

What the specification asks to state, from the summary: **[ran]**

|  | Count |
|---|---:|
| Molecules of the evidence table | 51,509 |
| Molecules with a row at two or more genes | 4,562 |
| Molecules that count for two or more genes | 4,495 |
| **Shared molecules:** supporting molecules with a row at another gene, by either mate | 4,542 |
| Called introns that have one | 31 of 184 |
| Called genes that have one | 28 of 134 |
| **Competition within a mate:** supporting molecules of which one mate has a row at an intron and at another gene | 4,253 |
| Called introns that have one | 30 of 184 |
| Called genes that have one | 27 of 134 |

The two rules of the script, neither of them the package's. "Without elsewhere better" leaves out the molecules that fit another gene better. "On here best" is the stricter rule: count a molecule if no mate supporting this intron also has a competing junction record at another gene, or if the within-mate comparison favors this gene. A molecule is `only_here` when no same-mate comparison is possible, and its other mate can still have a row at another gene. **[read]** (`docs/dev/benchmarks/between_genes.py`)

The called introns and genes that would still meet the minimum under each rule, by the two measures: **[ran]**

|  | Called | Still meet: without elsewhere better, by edit | On here best, by edit | Without elsewhere better, by edit and clips | On here best, by edit and clips |
|---|---:|---:|---:|---:|---:|
| Introns called | 184 | 184 | 176 | 183 | 175 |
| Genes called | 134 | 134 | 126 | 133 | 125 |

Pairs of genes with a molecule at both: 38; with both genes called: 18; with the minimum support at both: 13. `genes_called_before_the_genome_stage` is 187, which is the count of genes by an intron that section 10 takes from the table of introns (187). **[ran]**

The ten pairs of genes with the most molecules at both, as rows of `compare/between_genes.gene_pairs.tsv` (all 38 pairs are in the folder). They are in the order of `molecules_at_both`, and pairs with the same number stay in the order of the file: **[ran]**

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

The ten pairs hold 4,573 of the 4,659 molecules at both genes of a pair, summed over the 38 pairs. **[ran]**

The supporting molecules of the 184 called introns, summed over the introns, by how they fit (`compare/between_genes.introns.tsv`; a molecule at two introns is counted at both). "Only here" is `only_here`, as described above: **[ran]**

| Measure | Supporting | Only here | Here better | Alike | Elsewhere better | Mates disagree |
|---|---:|---:|---:|---:|---:|---:|
| By edit | 53,476 | 44,853 | 3,794 | 407 | 3,789 | 633 |
| By edit and clips | 53,476 | 44,853 | 3,867 | 375 | 3,814 | 567 |
