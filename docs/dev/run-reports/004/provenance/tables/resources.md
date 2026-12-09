
<!-- section: resources -->

#### Resources of the `minimap2` and `assembly_junctions.py` commands of steps C to E

| Step | Setting | Assembly | Command | Threads | Wall time | Wall time (s) | CPU time (s) | Maximum resident set size (GiB) | Records | Output | Output size | Exit status |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| C | `k15_w5` | `ref`, pilot | `minimap2` | 32 | 0:00:05 | 5.5 | 14 | 3.68 | 514 | `pilot/k15_w5.bam` | 51.61 kB | 0 |
| C | `k15_w5` | `ref`, pilot | `assembly_junctions.py` | 1 | 0:00:01 | 1.4 | 1 | 0.12 | 1,700 | `pilot/rows.k15_w5.junctions.tsv` | 338.47 kB | 0 |
| C | `k13_w5` | `ref`, pilot | `minimap2` | 32 | 0:00:06 | 5.8 | 18 | 5.57 | 512 | `pilot/k13_w5.bam` | 52.52 kB | 0 |
| C | `k13_w5` | `ref`, pilot | `assembly_junctions.py` | 1 | 0:00:01 | 1.3 | 1 | 0.12 | 1,692 | `pilot/rows.k13_w5.junctions.tsv` | 336.92 kB | 0 |
| C | `k11_w3` | `ref`, pilot | `minimap2` | 32 | 0:05:44 | 344.2 | 6,088 | 50.33 | 864 | `pilot/k11_w3.bam` | 79.71 kB | 0 |
| C | `k11_w3` | `ref`, pilot | `assembly_junctions.py` | 1 | 0:00:01 | 1.3 | 1 | 0.12 | 1,703 | `pilot/rows.k11_w3.junctions.tsv` | 339.47 kB | 0 |
| C | `k9_w3` | `ref`, pilot | `minimap2` | 32 | 0:34:21 | 2061.2 | 51,310 | 34.80 | 875 | `pilot/k9_w3.bam` | 102.54 kB | 0 |
| C | `k9_w3` | `ref`, pilot | `assembly_junctions.py` | 1 | 0:00:01 | 1.3 | 1 | 0.12 | 1,711 | `pilot/rows.k9_w3.junctions.tsv` | 341.00 kB | 0 |
| D | `k11_w3` | `ref` | `minimap2` | 32 | 5:07:48 | 18468.0 | 578,315 | 76.18 | 122,155 | `aln/k11_w3.ref.bam` | 13.79 MB | 0 |
| E | `k11_w3` | `ref` | `assembly_junctions.py` | 1 | 0:00:26 | 26.3 | 26 | 0.28 | 166,472 | `rows/k11_w3.ref.junctions.tsv` | 33.49 MB | 0 |
| D | `k11_w3` | `iso1` | `minimap2` | 32 | 6:54:36 | 24876.0 | 782,374 | 82.32 | 161,276 | `aln/k11_w3.iso1.bam` | 16.77 MB | 0 |
| E | `k11_w3` | `iso1` | `assembly_junctions.py` | 1 | 0:00:33 | 33.5 | 33 | 0.29 | 177,167 | `rows/k11_w3.iso1.junctions.tsv` | 35.19 MB | 0 |
| D | `k11_w3` | `a4` | `minimap2` | 32 | 7:51:46 | 28306.0 | 891,026 | 73.11 | 160,612 | `aln/k11_w3.a4.bam` | 17.80 MB | 0 |
| E | `k11_w3` | `a4` | `assembly_junctions.py` | 1 | 0:00:36 | 35.9 | 36 | 0.30 | 182,649 | `rows/k11_w3.a4.junctions.tsv` | 36.17 MB | 0 |
| D | `k11_w3` | `a4old` | `minimap2` | 32 | 5:03:23 | 18203.0 | 569,530 | 78.15 | 122,207 | `aln/k11_w3.a4old.bam` | 14.62 MB | 0 |
| E | `k11_w3` | `a4old` | `assembly_junctions.py` | 1 | 0:00:29 | 29.0 | 29 | 0.28 | 170,400 | `rows/k11_w3.a4old.junctions.tsv` | 33.69 MB | 0 |
| D | `k13_w5` | `ref` | `minimap2` | 8 | 0:04:32 | 272.2 | 2,065 | 15.98 | 73,958 | `aln/k13_w5.ref.bam` | 6.77 MB | 0 |
| E | `k13_w5` | `ref` | `assembly_junctions.py` | 1 | 0:00:19 | 18.7 | 18 | 0.28 | 164,646 | `rows/k13_w5.ref.junctions.tsv` | 33.08 MB | 0 |
| D | `k13_w5` | `iso1` | `minimap2` | 8 | 0:12:06 | 726.3 | 5,637 | 19.73 | 105,847 | `aln/k13_w5.iso1.bam` | 9.82 MB | 0 |
| E | `k13_w5` | `iso1` | `assembly_junctions.py` | 1 | 0:00:23 | 22.8 | 22 | 0.28 | 171,042 | `rows/k13_w5.iso1.junctions.tsv` | 33.91 MB | 0 |
| D | `k13_w5` | `a4` | `minimap2` | 8 | 0:13:02 | 782.4 | 6,073 | 21.10 | 109,000 | `aln/k13_w5.a4.bam` | 10.81 MB | 0 |
| E | `k13_w5` | `a4` | `assembly_junctions.py` | 1 | 0:00:25 | 24.5 | 24 | 0.28 | 169,625 | `rows/k13_w5.a4.junctions.tsv` | 33.62 MB | 0 |
| D | `k13_w5` | `a4old` | `minimap2` | 8 | 0:13:02 | 781.5 | 6,044 | 19.77 | 97,331 | `aln/k13_w5.a4old.bam` | 9.74 MB | 0 |
| E | `k13_w5` | `a4old` | `assembly_junctions.py` | 1 | 0:00:24 | 23.8 | 23 | 0.28 | 169,010 | `rows/k13_w5.a4old.junctions.tsv` | 33.37 MB | 0 |
| D | `k15_w5` | `ref` | `minimap2` | 8 | 0:02:05 | 124.6 | 931 | 11.43 | 69,131 | `aln/k15_w5.ref.bam` | 6.05 MB | 0 |
| E | `k15_w5` | `ref` | `assembly_junctions.py` | 1 | 0:00:17 | 16.9 | 17 | 0.28 | 163,302 | `rows/k15_w5.ref.junctions.tsv` | 32.82 MB | 0 |
| D | `k15_w5` | `iso1` | `minimap2` | 8 | 0:08:17 | 497.5 | 3,748 | 17.41 | 91,165 | `aln/k15_w5.iso1.bam` | 8.30 MB | 0 |
| E | `k15_w5` | `iso1` | `assembly_junctions.py` | 1 | 0:00:20 | 20.3 | 20 | 0.28 | 164,003 | `rows/k15_w5.iso1.junctions.tsv` | 32.53 MB | 0 |
| D | `k15_w5` | `a4` | `minimap2` | 8 | 0:06:50 | 409.6 | 3,033 | 15.86 | 98,528 | `aln/k15_w5.a4.bam` | 9.45 MB | 0 |
| E | `k15_w5` | `a4` | `assembly_junctions.py` | 1 | 0:00:23 | 23.3 | 23 | 0.28 | 167,674 | `rows/k15_w5.a4.junctions.tsv` | 33.22 MB | 0 |
| D | `k15_w5` | `a4old` | `minimap2` | 8 | 0:03:48 | 227.9 | 1,709 | 16.54 | 84,127 | `aln/k15_w5.a4old.bam` | 8.34 MB | 0 |
| E | `k15_w5` | `a4old` | `assembly_junctions.py` | 1 | 0:00:22 | 21.6 | 21 | 0.28 | 166,355 | `rows/k15_w5.a4old.junctions.tsv` | 32.87 MB | 0 |

Step G (`logs/stepG.seconds.txt`, threads 32): step G alignments: 61 seconds; step G as a whole: 132 seconds.
