**The genes that lose their last call,** each pair of rules apart (`short/shared.run013.shared.tsv` and `short/shared.run013.shared_genes.tsv`, which has a line for every gene: this report lists none). A gene can lose molecules and keep its last call, so the genes with a lost molecule and the genes that lose their last call are two columns. "Shares with another gene" means that both genes lose the molecule at an intron that the first rule calls. A gene that loses its last call can have molecules left under the second rule, at an informative intron under the minimum of ten, and the last column is the largest `most_supporting_to` among them: **[ran]**

| Pair of rules | Genes called under the first | Genes with a lost molecule | Of them, keep a call | Genes that lose their last call | Of those: share a lost molecule with another gene that loses its last call | Share one with any other gene | Have a lost molecule that still counts at another intron of the gene | Have support left under the second rule | The most support that one has left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 134 | 24 | 14 | 10 | 0 | 1 | 1 | 2 | 9 |
| `gapless_1` to `gapless_3` | 130 | 13 | 10 | 3 | 0 | 0 | 0 | 0 | 0 |
| `gapless_1` to `gapless_5` | 130 | 15 | 9 | 6 | 0 | 1 | 1 | 2 | 9 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 131 | 18 | 11 | 7 | 0 | 1 | 1 | 2 | 9 |
