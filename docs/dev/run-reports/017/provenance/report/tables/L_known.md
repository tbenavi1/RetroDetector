**The lines that begin with `counted:` are above. Beside the table of the specification** (the counts of this run are those of `long/shared.shared.tsv`): **[ran]**

| Pair of rules |  | Introns called under the first | Lose the call | Molecules at an intron lost | At introns that lose the call | At introns that keep it | Genes called under the first | Genes that lose their last call | Of those, with support left under the second rule |  |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `as_now` to `gapless_5` | the specification | 351 | 144 | 24,008 | 18,247 | 5,761 | 219 | 94 | 26 |  |
|  | this run | 351 | 144 | 24,008 | 18,247 | 5,761 | 219 | 94 | 26 | holds |
| `gapless_1` to `gapless_3` | the specification | 307 | 78 | 9,301 | 8,002 | 1,299 | 200 | 62 | 18 |  |
|  | this run | 307 | 78 | 9,301 | 8,002 | 1,299 | 200 | 62 | 18 | holds |
| `gapless_1` to `gapless_5` | the specification | 307 | 100 | 14,695 | 11,162 | 3,533 | 200 | 75 | 23 |  |
|  | this run | 307 | 100 | 14,695 | 11,162 | 3,533 | 200 | 75 | 23 | holds |
| `aligned_5_and_boundary_aligned` to `gapless_5` | the specification | 308 | 101 | 14,028 | 11,281 | 2,747 | 200 | 75 | 22 |  |
|  | this run | 308 | 101 | 14,028 | 11,281 | 2,747 | 200 | 75 | 22 | holds |

**The genes that lose their last call to `gapless_5`, by their names** (`long/shared.shared_genes.tsv`): 69 lose it from both `gapless_1` and the nominated condition, 81 from one or the other, and 13 of the 94 from the caller as it is are among neither. The specification says 69, 81, and 13: holds. The lines that the second command prints for them, once: **[ran]**

```
counted: genes that lose their last call to gapless_5, from as_now and from gapless_1: 75 from both, 94 from one or the other
counted: genes that lose their last call to gapless_5, from as_now and from aligned_5_and_boundary_aligned: 75 from both, 94 from one or the other
counted: genes that lose their last call to gapless_5, from gapless_1 and from aligned_5_and_boundary_aligned: 69 from both, 81 from one or the other
counted: genes that lose their last call to gapless_5 from as_now, and from none of gapless_1 and aligned_5_and_boundary_aligned: 13
```
