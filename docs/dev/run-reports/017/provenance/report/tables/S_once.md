**The molecules at an intron lost, and the molecules lost** (`short/shared.run013.shared.tsv`). A number of molecules at an intron adds over introns, and a number of molecules is the size of a union. "At both" are the molecules that are lost at an intron that loses the call and at one that keeps it, so the two numbers of molecules add up to the molecules lost with these counted once: **[ran]**

| Pair of rules | Molecules at an intron lost | Molecules lost | At an intron where the call is lost: molecules at an intron | Molecules | Where the call is kept: molecules at an intron | Molecules | Molecules lost at both |
|---|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 13,749 | 12,701 | 13,295 | 12,360 | 454 | 453 | 112 |
| `gapless_1` to `gapless_3` | 8,616 | 8,559 | 469 | 469 | 8,147 | 8,090 | 0 |
| `gapless_1` to `gapless_5` | 9,477 | 9,373 | 9,225 | 9,178 | 252 | 251 | 56 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 9,208 | 9,152 | 8,983 | 8,983 | 225 | 224 | 55 |

**The lost molecules by where they are lost** (`short/shared.run013.shared_molecules.tsv`), a molecule once. An intron here is one that the first rule calls, and "another intron" in the last two lines is any other intron, called or not: **[ran]**

| Molecules lost | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| all | 12,701 | 8,559 | 9,373 | 9,152 |
| at one intron | 11,797 | 8,502 | 9,269 | 9,096 |
| at two introns | 760 | 57 | 104 | 56 |
| at three to five introns | 144 | 0 | 0 | 0 |
| at six introns or more | 0 | 0 | 0 | 0 |
| in one gene | 12,590 | 8,503 | 9,317 | 9,097 |
| in two genes | 111 | 56 | 56 | 55 |
| in three genes or more | 0 | 0 | 0 | 0 |
| still count under the second rule at another intron | 4,203 | 3,985 | 3,999 | 4,086 |
| of those, at an intron of a gene that they are lost in | 248 | 91 | 48 | 131 |
