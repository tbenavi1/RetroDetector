**The nine lines that begin with `counted:` are above. Their first line for each pair of rules, beside the table of the specification** (the counts of this run are made here again from `long/aligned.lost.tsv`): **[ran]**

| Pair of rules |  | Introns called under the first | Lose the call | Molecules lost | At introns that lose the call | At introns that keep it | Keep the call and lose no molecule |  |
|---|---|---:|---:|---:|---:|---:|---:|---|
| `gapless_1` to `gapless_3` | the specification | 307 | 78 | 9,301 | 8,002 | 1,299 | 103 |  |
|  | this run | 307 | 78 | 9,301 | 8,002 | 1,299 | 103 | holds |
| `gapless_1` to `gapless_5` | the specification | 307 | 100 | 14,695 | 11,162 | 3,533 | 49 |  |
|  | this run | 307 | 100 | 14,695 | 11,162 | 3,533 | 49 | holds |
| `aligned_5_and_boundary_aligned` to `gapless_5` | the specification | 308 | 101 | 14,028 | 11,281 | 2,747 | 45 |  |
|  | this run | 308 | 101 | 14,028 | 11,281 | 2,747 | 45 | holds |

The introns that lose the call at a flank of five under one or the other rule to start from are 109, and 92 of them under both. The introns that either rule calls are 316. The specification says 109, 92, and 316: holds. **[ran]**
