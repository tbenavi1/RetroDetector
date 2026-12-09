
<!-- section: pilot -->

#### Pilot, one row per setting

Transcripts in `pilot/tx.fa`: 293 with 826,677 bases. In `$TX`: 29,234 with 87,107,904 bases. Ratio of bases: 105.37. Threads: 32.

| Setting | minimap2 wall time | minimap2 CPU time (s) | minimap2 maximum resident set size (GiB) | Records in the BAM | Size of the BAM | Rows of the junction table | Junction script wall time (s) | Junction script maximum resident set size (GiB) | Predicted wall time, whole set, one assembly | Predicted BAM, whole set |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k15_w5` | 0:00:05 (5.5 s) | 14 | 3.68 | 514 | 51.61 kB | 1,700 | 1.4 | 0.12 | 0.16 h | 5.44 MB |
| `k13_w5` | 0:00:06 (5.8 s) | 18 | 5.57 | 512 | 52.52 kB | 1,692 | 1.3 | 0.12 | 0.17 h | 5.53 MB |
| `k11_w3` | 0:05:44 (344.2 s) | 6,088 | 50.33 | 864 | 79.71 kB | 1,703 | 1.3 | 0.12 | 10.07 h | 8.40 MB |
| `k9_w3` | 0:34:21 (2061.2 s) | 51,310 | 34.80 | 875 | 102.54 kB | 1,711 | 1.3 | 0.12 | 60.33 h | 10.80 MB |

#### Pilot, control outcomes and candidates (`pilot/summary.NAME.summary.json`)

| Setting | `exact` | `exact_after_shift` | `intron_elsewhere_in_gene` | `uninformative` | `no_intron_at_gene` | `other_gap_at_gene` | `no_row_at_gene` | Candidate rows | Candidate junctions | Candidate stretches |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k15_w5` | 1,585 | 0 | 0 | 0 | 0 | 2 | 153,156 | 7 | 7 | 4 |
| `k13_w5` | 1,585 | 0 | 0 | 0 | 0 | 1 | 153,157 | 8 | 8 | 5 |
| `k11_w3` | 1,585 | 1 | 0 | 0 | 0 | 1 | 153,156 | 7 | 7 | 5 |
| `k9_w3` | 1,581 | 1 | 0 | 0 | 0 | 2 | 153,159 | 13 | 12 | 9 |
