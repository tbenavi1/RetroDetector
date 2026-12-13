`shared_loss.py` printed, on standard output (`provenance/run-logs/B.shared.out.txt`, which is empty): **[ran]**

and on standard error (`provenance/run-logs/B.shared.txt`): **[ran]**

```
as_now to gapless_5: 12701 molecules lost at 184 introns that are called
gapless_1 to gapless_3: 8559 molecules lost at 173 introns that are called
gapless_1 to gapless_5: 9373 molecules lost at 173 introns that are called
aligned_5_and_boundary_aligned to gapless_5: 9152 molecules lost at 173 introns that are called
```

**Every line that `shared_adds_up.py` printed,** on standard output (`provenance/run-logs/B.adds_up.out.txt`): **[ran]**

```
holds: as_now to gapless_5: 184 introns called under as_now, with their support
holds: as_now to gapless_5: 8 pairs of introns that share a lost molecule
holds: as_now to gapless_5: 1 same sets and 6 components, by the pairs
holds: as_now to gapless_5: 12701 molecules lost, which add up to the loss sets
holds: as_now to gapless_5: 134 genes called, 10 lose their last call
holds: as_now to gapless_5: the 28 counts of .shared.tsv
holds: gapless_1 to gapless_3: 173 introns called under gapless_1, with their support
holds: gapless_1 to gapless_3: the molecules lost at each are those of --lost
holds: gapless_1 to gapless_3: 2 pairs of introns that share a lost molecule
holds: gapless_1 to gapless_3: 0 same sets and 2 components, by the pairs
holds: gapless_1 to gapless_3: 8559 molecules lost, which add up to the loss sets
holds: gapless_1 to gapless_3: 130 genes called, 3 lose their last call
holds: gapless_1 to gapless_3: the 28 counts of .shared.tsv
holds: gapless_1 to gapless_5: 173 introns called under gapless_1, with their support
holds: gapless_1 to gapless_5: the molecules lost at each are those of --lost
holds: gapless_1 to gapless_5: 5 pairs of introns that share a lost molecule
holds: gapless_1 to gapless_5: 1 same sets and 3 components, by the pairs
holds: gapless_1 to gapless_5: 9373 molecules lost, which add up to the loss sets
holds: gapless_1 to gapless_5: 130 genes called, 6 lose their last call
holds: gapless_1 to gapless_5: the 28 counts of .shared.tsv
holds: aligned_5_and_boundary_aligned to gapless_5: 173 introns called under aligned_5_and_boundary_aligned, with their support
holds: aligned_5_and_boundary_aligned to gapless_5: the molecules lost at each are those of --lost
holds: aligned_5_and_boundary_aligned to gapless_5: 2 pairs of introns that share a lost molecule
holds: aligned_5_and_boundary_aligned to gapless_5: 1 same sets and 2 components, by the pairs
holds: aligned_5_and_boundary_aligned to gapless_5: 9152 molecules lost, which add up to the loss sets
holds: aligned_5_and_boundary_aligned to gapless_5: 131 genes called, 7 lose their last call
holds: aligned_5_and_boundary_aligned to gapless_5: the 28 counts of .shared.tsv
counted: as_now to gapless_5: introns_called_from: 184
counted: as_now to gapless_5: introns_losing_the_call: 22
counted: as_now to gapless_5: molecule_introns_lost: 13749
counted: as_now to gapless_5: molecules_lost: 12701
counted: as_now to gapless_5: molecules_lost_at_more_introns: 904
counted: as_now to gapless_5: molecules_lost_in_more_genes: 111
counted: as_now to gapless_5: overlapping_pairs: 8
counted: as_now to gapless_5: same_sets: 1
counted: as_now to gapless_5: introns_in_same_sets: 2
counted: as_now to gapless_5: components: 6
counted: as_now to gapless_5: introns_in_components: 13
counted: as_now to gapless_5: genes_called_from: 134
counted: as_now to gapless_5: genes_losing_the_last_call: 10
counted: as_now to gapless_5: losing_genes_sharing_with_a_losing_gene: 0
counted: as_now to gapless_5: losing_genes_sharing_with_a_gene: 1
counted: as_now to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 1
counted: as_now to gapless_5: losing_genes_with_support_left: 2
counted: gapless_1 to gapless_3: introns_called_from: 173
counted: gapless_1 to gapless_3: introns_losing_the_call: 5
counted: gapless_1 to gapless_3: molecule_introns_lost: 8616
counted: gapless_1 to gapless_3: molecules_lost: 8559
counted: gapless_1 to gapless_3: molecules_lost_at_more_introns: 57
counted: gapless_1 to gapless_3: molecules_lost_in_more_genes: 56
counted: gapless_1 to gapless_3: overlapping_pairs: 2
counted: gapless_1 to gapless_3: same_sets: 0
counted: gapless_1 to gapless_3: introns_in_same_sets: 0
counted: gapless_1 to gapless_3: components: 2
counted: gapless_1 to gapless_3: introns_in_components: 4
counted: gapless_1 to gapless_3: genes_called_from: 130
counted: gapless_1 to gapless_3: genes_losing_the_last_call: 3
counted: gapless_1 to gapless_3: losing_genes_sharing_with_a_losing_gene: 0
counted: gapless_1 to gapless_3: losing_genes_sharing_with_a_gene: 0
counted: gapless_1 to gapless_3: losing_genes_with_a_lost_molecule_kept_in_the_gene: 0
counted: gapless_1 to gapless_3: losing_genes_with_support_left: 0
counted: gapless_1 to gapless_5: introns_called_from: 173
counted: gapless_1 to gapless_5: introns_losing_the_call: 11
counted: gapless_1 to gapless_5: molecule_introns_lost: 9477
counted: gapless_1 to gapless_5: molecules_lost: 9373
counted: gapless_1 to gapless_5: molecules_lost_at_more_introns: 104
counted: gapless_1 to gapless_5: molecules_lost_in_more_genes: 56
counted: gapless_1 to gapless_5: overlapping_pairs: 5
counted: gapless_1 to gapless_5: same_sets: 1
counted: gapless_1 to gapless_5: introns_in_same_sets: 2
counted: gapless_1 to gapless_5: components: 3
counted: gapless_1 to gapless_5: introns_in_components: 7
counted: gapless_1 to gapless_5: genes_called_from: 130
counted: gapless_1 to gapless_5: genes_losing_the_last_call: 6
counted: gapless_1 to gapless_5: losing_genes_sharing_with_a_losing_gene: 0
counted: gapless_1 to gapless_5: losing_genes_sharing_with_a_gene: 1
counted: gapless_1 to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 1
counted: gapless_1 to gapless_5: losing_genes_with_support_left: 2
counted: aligned_5_and_boundary_aligned to gapless_5: introns_called_from: 173
counted: aligned_5_and_boundary_aligned to gapless_5: introns_losing_the_call: 11
counted: aligned_5_and_boundary_aligned to gapless_5: molecule_introns_lost: 9208
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost: 9152
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost_at_more_introns: 56
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost_in_more_genes: 55
counted: aligned_5_and_boundary_aligned to gapless_5: overlapping_pairs: 2
counted: aligned_5_and_boundary_aligned to gapless_5: same_sets: 1
counted: aligned_5_and_boundary_aligned to gapless_5: introns_in_same_sets: 2
counted: aligned_5_and_boundary_aligned to gapless_5: components: 2
counted: aligned_5_and_boundary_aligned to gapless_5: introns_in_components: 4
counted: aligned_5_and_boundary_aligned to gapless_5: genes_called_from: 131
counted: aligned_5_and_boundary_aligned to gapless_5: genes_losing_the_last_call: 7
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_sharing_with_a_losing_gene: 0
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_sharing_with_a_gene: 1
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 1
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_with_support_left: 2
counted: genes that lose their last call to gapless_5, from as_now and from gapless_1: 6 from both, 10 from one or the other
counted: genes that lose their last call to gapless_5, from as_now and from aligned_5_and_boundary_aligned: 7 from both, 10 from one or the other
counted: genes that lose their last call to gapless_5, from gapless_1 and from aligned_5_and_boundary_aligned: 4 from both, 9 from one or the other
counted: genes that lose their last call to gapless_5 from as_now, and from none of gapless_1 and aligned_5_and_boundary_aligned: 1
```

and on standard error (`provenance/run-logs/B.adds_up.txt`): **[ran]**

```
every check holds
```
