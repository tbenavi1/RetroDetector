Wall time and maximum resident set size of each command, each under `/usr/bin/time -v`: **[ran]**

| Step | Command | Wall time, seconds | Maximum resident set size, kB | The same in GiB | Exit status | Record |
|---|---|---:|---:|---:|---:|---|
| A | `shared_loss.py`, part L, with the groups and the draw | 14.34 | 1,825,288 | 1.74 | 0 | `provenance/time/A.shared.time` |
| A | `shared_adds_up.py`, part L | 0.22 | 25,728 | 0.02 | 0 | `provenance/time/A.adds_up.time` |
| B | `shared_loss.py`, part S | 5.22 | 369,760 | 0.35 | 0 | `provenance/time/B.shared.time` |
| B | `shared_adds_up.py`, part S | 0.43 | 19,008 | 0.02 | 0 | `provenance/time/B.adds_up.time` |

By step, the two commands of a step one after the other: **[ran]**

| Step | Wall time, seconds | Peak memory, GiB |
|---|---:|---:|
| A | 14.6 | 1.74 |
| B | 5.6 | 0.35 |

The ten tables of step A and the six of step B, as the jobs wrote them (`provenance/run-logs/sizes_and_lines.A.tsv` and `.B.tsv`, which have their checksums). `long/shared.shared_pairs.tsv` would stay on scratch if it were over 5 MB: **[ran]**

| Table | Bytes | Lines |  |
|---|---:|---:|---|
| `long/shared.draw.tsv` | 19,183 | 94 | in the folder |
| `long/shared.draw_pairs.tsv` | 329 | 7 | in the folder |
| `long/shared.shared.tsv` | 6,333 | 113 | in the folder |
| `long/shared.shared_components.tsv` | 9,006 | 147 | in the folder |
| `long/shared.shared_genes.tsv` | 49,894 | 820 | in the folder |
| `long/shared.shared_group_pairs.tsv` | 1,906 | 25 | in the folder |
| `long/shared.shared_groups.tsv` | 1,615 | 17 | in the folder |
| `long/shared.shared_introns.tsv` | 119,945 | 1,274 | in the folder |
| `long/shared.shared_molecules.tsv` | 17,119 | 464 | in the folder |
| `long/shared.shared_pairs.tsv` | 203,029 | 1,588 | in the folder |
| `short/shared.run013.shared.tsv` | 6,246 | 113 | in the folder |
| `short/shared.run013.shared_components.tsv` | 940 | 14 | in the folder |
| `short/shared.run013.shared_genes.tsv` | 33,554 | 526 | in the folder |
| `short/shared.run013.shared_introns.tsv` | 68,286 | 704 | in the folder |
| `short/shared.run013.shared_molecules.tsv` | 1,447 | 37 | in the folder |
| `short/shared.run013.shared_pairs.tsv` | 2,562 | 18 | in the folder |
