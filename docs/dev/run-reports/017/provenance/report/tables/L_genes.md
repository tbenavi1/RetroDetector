**The genes that lose their last call,** each pair of rules apart (`long/shared.shared.tsv` and `long/shared.shared_genes.tsv`, which has a line for every gene: this report lists none). A gene can lose molecules and keep its last call, so the genes with a lost molecule and the genes that lose their last call are two columns. "Shares with another gene" means that both genes lose the molecule at an intron that the first rule calls. A gene that loses its last call can have molecules left under the second rule, at an informative intron under the minimum of ten, and the last column is the largest `most_supporting_to` among them: **[ran]**

| Pair of rules | Genes called under the first | Genes with a lost molecule | Of them, keep a call | Genes that lose their last call | Of those: share a lost molecule with another gene that loses its last call | Share one with any other gene | Have a lost molecule that still counts at another intron of the gene | Have support left under the second rule | The most support that one has left |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 219 | 200 | 106 | 94 | 40 | 44 | 5 | 26 | 7 |
| `gapless_1` to `gapless_3` | 200 | 144 | 82 | 62 | 35 | 35 | 2 | 18 | 8 |
| `gapless_1` to `gapless_5` | 200 | 173 | 98 | 75 | 38 | 40 | 2 | 23 | 7 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 200 | 175 | 100 | 75 | 38 | 41 | 2 | 22 | 7 |
