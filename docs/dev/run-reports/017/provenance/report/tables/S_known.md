**The lines that begin with `counted:` are above. Beside the table of the specification** (the counts of this run are those of `short/shared.run013.shared.tsv`): **[ran]**

| Pair of rules |  | Introns called under the first | Lose the call | Molecules at an intron lost | At introns that lose the call | At introns that keep it | Genes called under the first | Genes that lose their last call | Of those, with support left under the second rule |  |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `as_now` to `gapless_5` | the specification | 184 | 22 | 13,749 | 13,295 | 454 | 134 | 10 | 2 |  |
|  | this run | 184 | 22 | 13,749 | 13,295 | 454 | 134 | 10 | 2 | holds |
| `gapless_1` to `gapless_3` | the specification | 173 | 5 | 8,616 | 469 | 8,147 | 130 | 3 | 0 |  |
|  | this run | 173 | 5 | 8,616 | 469 | 8,147 | 130 | 3 | 0 | holds |
| `gapless_1` to `gapless_5` | the specification | 173 | 11 | 9,477 | 9,225 | 252 | 130 | 6 | 2 |  |
|  | this run | 173 | 11 | 9,477 | 9,225 | 252 | 130 | 6 | 2 | holds |
| `aligned_5_and_boundary_aligned` to `gapless_5` | the specification | 173 | 11 | 9,208 | 8,983 | 225 | 131 | 7 | 2 |  |
|  | this run | 173 | 11 | 9,208 | 8,983 | 225 | 131 | 7 | 2 | holds |

**The genes that lose their last call to `gapless_5`, by their names** (`short/shared.run013.shared_genes.tsv`): 4 lose it from both `gapless_1` and the nominated condition, 9 from one or the other, and 1 of the 10 from the caller as it is are among neither. The specification says 4, 9, and 1: holds. The lines that the second command prints for them, once: **[ran]**

```
counted: genes that lose their last call to gapless_5, from as_now and from gapless_1: 6 from both, 10 from one or the other
counted: genes that lose their last call to gapless_5, from as_now and from aligned_5_and_boundary_aligned: 7 from both, 10 from one or the other
counted: genes that lose their last call to gapless_5, from gapless_1 and from aligned_5_and_boundary_aligned: 4 from both, 9 from one or the other
counted: genes that lose their last call to gapless_5 from as_now, and from none of gapless_1 and aligned_5_and_boundary_aligned: 1
```
