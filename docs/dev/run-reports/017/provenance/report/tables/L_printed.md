`shared_loss.py` printed, on standard output (`provenance/run-logs/A.shared.out.txt`, which is empty): **[ran]**

and on standard error (`provenance/run-logs/A.shared.txt`): **[ran]**

```
as_now to gapless_5: 15173 molecules lost at 351 introns that are called
gapless_1 to gapless_3: 7398 molecules lost at 307 introns that are called
gapless_1 to gapless_5: 10536 molecules lost at 307 introns that are called
aligned_5_and_boundary_aligned to gapless_5: 10611 molecules lost at 308 introns that are called
```

**Every line that `shared_adds_up.py` printed,** on standard output (`provenance/run-logs/A.adds_up.out.txt`): **[ran]**

```
holds: as_now to gapless_5: 351 introns called under as_now, with their support
holds: as_now to gapless_5: 517 pairs of introns that share a lost molecule
holds: as_now to gapless_5: 14 same sets and 45 components, by the pairs
holds: as_now to gapless_5: 15173 molecules lost, which add up to the loss sets
holds: as_now to gapless_5: 219 genes called, 94 lose their last call
holds: as_now to gapless_5: the 28 counts of .shared.tsv
holds: as_now to gapless_5: 4 groups, by the lines of their introns and pairs
holds: gapless_1 to gapless_3: 307 introns called under gapless_1, with their support
holds: gapless_1 to gapless_3: the molecules lost at each are those of --lost
holds: gapless_1 to gapless_3: 292 pairs of introns that share a lost molecule
holds: gapless_1 to gapless_3: 5 same sets and 27 components, by the pairs
holds: gapless_1 to gapless_3: 7398 molecules lost, which add up to the loss sets
holds: gapless_1 to gapless_3: 200 genes called, 62 lose their last call
holds: gapless_1 to gapless_3: the 28 counts of .shared.tsv
holds: gapless_1 to gapless_3: 4 groups, by the lines of their introns and pairs
holds: gapless_1 to gapless_5: 307 introns called under gapless_1, with their support
holds: gapless_1 to gapless_5: the molecules lost at each are those of --lost
holds: gapless_1 to gapless_5: 383 pairs of introns that share a lost molecule
holds: gapless_1 to gapless_5: 7 same sets and 36 components, by the pairs
holds: gapless_1 to gapless_5: 10536 molecules lost, which add up to the loss sets
holds: gapless_1 to gapless_5: 200 genes called, 75 lose their last call
holds: gapless_1 to gapless_5: the 28 counts of .shared.tsv
holds: gapless_1 to gapless_5: 4 groups, by the lines of their introns and pairs
holds: aligned_5_and_boundary_aligned to gapless_5: 308 introns called under aligned_5_and_boundary_aligned, with their support
holds: aligned_5_and_boundary_aligned to gapless_5: the molecules lost at each are those of --lost
holds: aligned_5_and_boundary_aligned to gapless_5: 395 pairs of introns that share a lost molecule
holds: aligned_5_and_boundary_aligned to gapless_5: 7 same sets and 38 components, by the pairs
holds: aligned_5_and_boundary_aligned to gapless_5: 10611 molecules lost, which add up to the loss sets
holds: aligned_5_and_boundary_aligned to gapless_5: 200 genes called, 75 lose their last call
holds: aligned_5_and_boundary_aligned to gapless_5: the 28 counts of .shared.tsv
holds: aligned_5_and_boundary_aligned to gapless_5: 4 groups, by the lines of their introns and pairs
counted: the draw: cluster: 1 taken
counted: the draw: insertion: 3 taken
counted: the draw: deletion: 3 taken
counted: the draw: junction: 2 taken
counted: the draw: lower_share: 2 taken
counted: the draw: retained: 2 taken
holds: the draw: 93 lines as drawn, 13 taken by its rule, 0 of them with molecules shared with a line taken before
counted: as_now to gapless_5: introns_called_from: 351
counted: as_now to gapless_5: introns_losing_the_call: 144
counted: as_now to gapless_5: molecule_introns_lost: 24008
counted: as_now to gapless_5: molecules_lost: 15173
counted: as_now to gapless_5: molecules_lost_at_more_introns: 3700
counted: as_now to gapless_5: molecules_lost_in_more_genes: 808
counted: as_now to gapless_5: overlapping_pairs: 517
counted: as_now to gapless_5: same_sets: 14
counted: as_now to gapless_5: introns_in_same_sets: 44
counted: as_now to gapless_5: components: 45
counted: as_now to gapless_5: introns_in_components: 191
counted: as_now to gapless_5: genes_called_from: 219
counted: as_now to gapless_5: genes_losing_the_last_call: 94
counted: as_now to gapless_5: losing_genes_sharing_with_a_losing_gene: 40
counted: as_now to gapless_5: losing_genes_sharing_with_a_gene: 44
counted: as_now to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 5
counted: as_now to gapless_5: losing_genes_with_support_left: 26
counted: gapless_1 to gapless_3: introns_called_from: 307
counted: gapless_1 to gapless_3: introns_losing_the_call: 78
counted: gapless_1 to gapless_3: molecule_introns_lost: 9301
counted: gapless_1 to gapless_3: molecules_lost: 7398
counted: gapless_1 to gapless_3: molecules_lost_at_more_introns: 682
counted: gapless_1 to gapless_3: molecules_lost_in_more_genes: 323
counted: gapless_1 to gapless_3: overlapping_pairs: 292
counted: gapless_1 to gapless_3: same_sets: 5
counted: gapless_1 to gapless_3: introns_in_same_sets: 26
counted: gapless_1 to gapless_3: components: 27
counted: gapless_1 to gapless_3: introns_in_components: 100
counted: gapless_1 to gapless_3: genes_called_from: 200
counted: gapless_1 to gapless_3: genes_losing_the_last_call: 62
counted: gapless_1 to gapless_3: losing_genes_sharing_with_a_losing_gene: 35
counted: gapless_1 to gapless_3: losing_genes_sharing_with_a_gene: 35
counted: gapless_1 to gapless_3: losing_genes_with_a_lost_molecule_kept_in_the_gene: 2
counted: gapless_1 to gapless_3: losing_genes_with_support_left: 18
counted: gapless_1 to gapless_5: introns_called_from: 307
counted: gapless_1 to gapless_5: introns_losing_the_call: 100
counted: gapless_1 to gapless_5: molecule_introns_lost: 14695
counted: gapless_1 to gapless_5: molecules_lost: 10536
counted: gapless_1 to gapless_5: molecules_lost_at_more_introns: 1756
counted: gapless_1 to gapless_5: molecules_lost_in_more_genes: 488
counted: gapless_1 to gapless_5: overlapping_pairs: 383
counted: gapless_1 to gapless_5: same_sets: 7
counted: gapless_1 to gapless_5: introns_in_same_sets: 31
counted: gapless_1 to gapless_5: components: 36
counted: gapless_1 to gapless_5: introns_in_components: 147
counted: gapless_1 to gapless_5: genes_called_from: 200
counted: gapless_1 to gapless_5: genes_losing_the_last_call: 75
counted: gapless_1 to gapless_5: losing_genes_sharing_with_a_losing_gene: 38
counted: gapless_1 to gapless_5: losing_genes_sharing_with_a_gene: 40
counted: gapless_1 to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 2
counted: gapless_1 to gapless_5: losing_genes_with_support_left: 23
counted: aligned_5_and_boundary_aligned to gapless_5: introns_called_from: 308
counted: aligned_5_and_boundary_aligned to gapless_5: introns_losing_the_call: 101
counted: aligned_5_and_boundary_aligned to gapless_5: molecule_introns_lost: 14028
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost: 10611
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost_at_more_introns: 1616
counted: aligned_5_and_boundary_aligned to gapless_5: molecules_lost_in_more_genes: 489
counted: aligned_5_and_boundary_aligned to gapless_5: overlapping_pairs: 395
counted: aligned_5_and_boundary_aligned to gapless_5: same_sets: 7
counted: aligned_5_and_boundary_aligned to gapless_5: introns_in_same_sets: 31
counted: aligned_5_and_boundary_aligned to gapless_5: components: 38
counted: aligned_5_and_boundary_aligned to gapless_5: introns_in_components: 154
counted: aligned_5_and_boundary_aligned to gapless_5: genes_called_from: 200
counted: aligned_5_and_boundary_aligned to gapless_5: genes_losing_the_last_call: 75
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_sharing_with_a_losing_gene: 38
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_sharing_with_a_gene: 41
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_with_a_lost_molecule_kept_in_the_gene: 2
counted: aligned_5_and_boundary_aligned to gapless_5: losing_genes_with_support_left: 22
counted: genes that lose their last call to gapless_5, from as_now and from gapless_1: 75 from both, 94 from one or the other
counted: genes that lose their last call to gapless_5, from as_now and from aligned_5_and_boundary_aligned: 75 from both, 94 from one or the other
counted: genes that lose their last call to gapless_5, from gapless_1 and from aligned_5_and_boundary_aligned: 69 from both, 81 from one or the other
counted: genes that lose their last call to gapless_5 from as_now, and from none of gapless_1 and aligned_5_and_boundary_aligned: 13
```

and on standard error (`provenance/run-logs/A.adds_up.txt`): **[ran]**

```
every check holds
```
