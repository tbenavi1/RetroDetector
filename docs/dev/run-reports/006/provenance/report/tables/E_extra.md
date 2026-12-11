The opposed readings of probe 50 by the two readings, counted from `reads/probe50.opposed.tsv`:

| Class in run 003 | Category in the new stage | Readings |
|---|---|---:|
| `intron_present` | `elsewhere` | 11,237 |
| `intron_present` | `parent_without_intron` | 72 |

Where the two read bases lie in the genome, for the opposed readings of probe 50: the distance of the nearer of `genome_before` and `genome_after` from the intron of the junction, whose place is taken from the junction table `J`. The last two columns say whether `record_before` and `record_after` name the same genome record.

| Nearer read base | Readings | `elsewhere` | `parent_without_intron` | Same record for both read bases | Two records |
|---|---:|---:|---:|---:|---:|
| 1 to 200 bases from the intron | 241 | 169 | 72 | 169 | 72 |
| 201 to 1,000 bases | 1,093 | 1,093 | 0 | 1,093 | 0 |
| 1,001 to 10,000 bases | 7,789 | 7,789 | 0 | 7,789 | 0 |
| 10,001 to 100,000 bases | 2,186 | 2,186 | 0 | 2,186 | 0 |
| all | 11,309 | 11,237 | 72 | 11,237 | 72 |

The junctions that hold the opposed readings of probe 50, from `reads/probe50.junctions.tsv`: 221 of 1,501 junctions have at least one, and 160 have ten or more.

| Majority in run 003 | Junctions with an opposed reading | With ten or more | Opposed readings |
|---|---:|---:|---:|
| `intron_present` | 117 | 108 | 9,060 |
| `mapped_elsewhere` | 75 | 31 | 1,416 |
| `intron_deleted` | 17 | 17 | 569 |
| `conflicting` | 8 | 0 | 28 |
| `none` | 4 | 4 | 236 |

The opposed readings of probe 50 by gene: 94 genes have at least one. The fifteen genes with the most hold 6,572 of the 11,309.

| Gene | Junctions with an opposed reading | Opposed readings |
|---|---:|---:|
| `CG33196` | 36 | 2,017 |
| `CG30359` | 6 | 732 |
| `CG17176` | 5 | 625 |
| `CG32580` | 9 | 510 |
| `CG6145` | 4 | 380 |
| `CG13794` | 2 | 292 |
| `CG32744` | 2 | 287 |
| `CG31668` | 2 | 278 |
| `CG12819` | 2 | 272 |
| `CG31352` | 4 | 220 |
| `CG6045` | 2 | 204 |
| `CG32602` | 3 | 203 |
| `CG33124` | 3 | 196 |
| `CG13063` | 1 | 188 |
| `CG3292` | 1 | 168 |

The 867 junctions with the majority `intron_present`, probe 50: whether they still meet the minimum (`compare/probe50.junctions.tsv`) against the number of their examined reads with an opposed reading (`reads/probe50.junctions.tsv`). For a junction where run 003 stopped at 200 reads, the opposed readings are counted among those 200 and the call rests on all molecules.

| `still_called` | Reads examined in run 003 | No opposed reading | One to nine | Ten or more | Junctions |
|---|---|---:|---:|---:|---:|
| `yes` | `all_examined` | 14 | 9 | 101 | 124 |
| `yes` | `capped` | 2 | 0 | 7 | 9 |
| `no` | `all_examined` | 655 | 0 | 0 | 655 |
| `no` | `capped` | 79 | 0 | 0 | 79 |
