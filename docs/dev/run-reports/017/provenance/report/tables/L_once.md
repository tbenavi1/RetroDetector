**The molecules at an intron lost, and the molecules lost** (`long/shared.shared.tsv`). A number of molecules at an intron adds over introns, and a number of molecules is the size of a union. "At both" are the molecules that are lost at an intron that loses the call and at one that keeps it, so the two numbers of molecules add up to the molecules lost with these counted once: **[ran]**

| Pair of rules | Molecules at an intron lost | Molecules lost | At an intron where the call is lost: molecules at an intron | Molecules | Where the call is kept: molecules at an intron | Molecules | Molecules lost at both |
|---|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 24,008 | 15,173 | 18,247 | 13,396 | 5,761 | 2,418 | 641 |
| `gapless_1` to `gapless_3` | 9,301 | 7,398 | 8,002 | 6,294 | 1,299 | 1,188 | 84 |
| `gapless_1` to `gapless_5` | 14,695 | 10,536 | 11,162 | 9,172 | 3,533 | 1,763 | 399 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 14,028 | 10,611 | 11,281 | 9,071 | 2,747 | 1,885 | 345 |

**The lost molecules by where they are lost** (`long/shared.shared_molecules.tsv`), a molecule once. An intron here is one that the first rule calls, and "another intron" in the last two lines is any other intron, called or not: **[ran]**

| Molecules lost | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| all | 15,173 | 7,398 | 10,536 | 10,611 |
| at one intron | 11,473 | 6,716 | 8,780 | 8,995 |
| at two introns | 1,932 | 570 | 987 | 1,135 |
| at three to five introns | 1,365 | 39 | 687 | 404 |
| at six introns or more | 403 | 73 | 82 | 77 |
| in one gene | 14,365 | 7,075 | 10,048 | 10,122 |
| in two genes | 699 | 229 | 382 | 383 |
| in three genes or more | 109 | 94 | 106 | 106 |
| still count under the second rule at another intron | 5,056 | 2,726 | 3,815 | 3,673 |
| of those, at an intron of a gene that they are lost in | 4,580 | 2,478 | 3,472 | 3,316 |
