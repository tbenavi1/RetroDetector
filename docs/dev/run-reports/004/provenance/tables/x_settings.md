
<!-- section: settings -->

#### The three seed settings side by side

| | `k15_w5` | `k13_w5` | `k11_w3` |
|---|---:|---:|---:|
| Release 6 control: `exact`, `exact_after_shift`, or `uninformative` | 154,047 (99.550%) | 154,086 (99.575%) | 154,092 (99.579%) |
| Release 6 control: `exact` | 153,997 | 154,020 | 153,997 |
| Release 6 control: `exact_after_shift` | 50 | 66 | 95 |
| Release 6 control: `intron_elsewhere_in_gene` | 37 | 32 | 32 |
| Release 6 control: `uninformative` | 0 | 0 | 0 |
| Release 6 control: `no_intron_at_gene` | 147 | 138 | 139 |
| Release 6 control: `other_gap_at_gene` | 159 | 143 | 153 |
| Release 6 control: `no_row_at_gene` | 353 | 344 | 327 |
| Release 6 control: `also_without_intron_at_gene` | 7 | 6 | 13 |
| `ref`: candidate rows | 1,183 | 1,812 | 2,345 |
| `ref`: candidate junctions | 563 | 748 | 1,129 |
| `ref`: genes with a candidate | 129 | 180 | 254 |
| `ref`: candidate stretches | 482 | 727 | 885 |
| `ref`: stretches, best alignment identity `0.99_and_above` | 130 | 91 | 57 |
| `ref`: stretches, best alignment identity `0.95_and_above` | 130 | 207 | 234 |
| `ref`: stretches, best alignment identity `0.90_and_above` | 69 | 133 | 150 |
| `ref`: stretches, best alignment identity `0.85_and_above` | 49 | 93 | 140 |
| `ref`: stretches, best alignment identity `0.80_and_above` | 44 | 95 | 120 |
| `ref`: stretches, best alignment identity `0.75_and_above` | 57 | 100 | 154 |
| `ref`: stretches, best alignment identity `under_0.75` | 3 | 8 | 30 |
| `ref`: places | 552 | 793 | 953 |
| `iso1`: candidate rows | 2,214 | 3,807 | 4,294 |
| `iso1`: candidate junctions | 718 | 907 | 1,285 |
| `iso1`: genes with a candidate | 203 | 250 | 329 |
| `iso1`: candidate stretches | 1,210 | 1,573 | 1,693 |
| `iso1`: stretches, best alignment identity `0.99_and_above` | 396 | 396 | 325 |
| `iso1`: stretches, best alignment identity `0.95_and_above` | 399 | 469 | 501 |
| `iso1`: stretches, best alignment identity `0.90_and_above` | 186 | 193 | 215 |
| `iso1`: stretches, best alignment identity `0.85_and_above` | 121 | 131 | 162 |
| `iso1`: stretches, best alignment identity `0.80_and_above` | 49 | 276 | 307 |
| `iso1`: stretches, best alignment identity `0.75_and_above` | 56 | 100 | 156 |
| `iso1`: stretches, best alignment identity `under_0.75` | 3 | 8 | 27 |
| `iso1`: places | 1,210 | 1,573 | 1,693 |
| `a4`: candidate rows | 2,423 | 3,939 | 4,388 |
| `a4`: candidate junctions | 770 | 987 | 1,351 |
| `a4`: genes with a candidate | 238 | 288 | 360 |
| `a4`: candidate stretches | 1,304 | 1,571 | 1,680 |
| `a4`: stretches, best alignment identity `0.99_and_above` | 466 | 425 | 350 |
| `a4`: stretches, best alignment identity `0.95_and_above` | 414 | 415 | 444 |
| `a4`: stretches, best alignment identity `0.90_and_above` | 192 | 202 | 214 |
| `a4`: stretches, best alignment identity `0.85_and_above` | 119 | 137 | 176 |
| `a4`: stretches, best alignment identity `0.80_and_above` | 46 | 273 | 306 |
| `a4`: stretches, best alignment identity `0.75_and_above` | 64 | 108 | 164 |
| `a4`: stretches, best alignment identity `under_0.75` | 3 | 11 | 26 |
| `a4`: places | 1,304 | 1,571 | 1,680 |
| `a4old`: candidate rows | 1,987 | 3,542 | 4,104 |
| `a4old`: candidate junctions | 763 | 974 | 1,339 |
| `a4old`: genes with a candidate | 234 | 282 | 353 |
| `a4old`: candidate stretches | 948 | 1,251 | 1,369 |
| `a4old`: stretches, best alignment identity `0.99_and_above` | 362 | 330 | 267 |
| `a4old`: stretches, best alignment identity `0.95_and_above` | 261 | 285 | 310 |
| `a4old`: stretches, best alignment identity `0.90_and_above` | 117 | 128 | 139 |
| `a4old`: stretches, best alignment identity `0.85_and_above` | 93 | 108 | 144 |
| `a4old`: stretches, best alignment identity `0.80_and_above` | 48 | 281 | 310 |
| `a4old`: stretches, best alignment identity `0.75_and_above` | 64 | 108 | 176 |
| `a4old`: stretches, best alignment identity `under_0.75` | 3 | 11 | 23 |
| `a4old`: places | 948 | 1,251 | 1,369 |
| `ref`: minimap2 wall time, CPU time, maximum resident set size, threads | 0:02:05, 0.26 CPU hours, 11.4 GiB, 8 threads | 0:04:32, 0.57 CPU hours, 16.0 GiB, 8 threads | 5:07:48, 160.64 CPU hours, 76.2 GiB, 32 threads |
| `iso1`: minimap2 wall time, CPU time, maximum resident set size, threads | 0:08:17, 1.04 CPU hours, 17.4 GiB, 8 threads | 0:12:06, 1.57 CPU hours, 19.7 GiB, 8 threads | 6:54:36, 217.33 CPU hours, 82.3 GiB, 32 threads |
| `a4`: minimap2 wall time, CPU time, maximum resident set size, threads | 0:06:50, 0.84 CPU hours, 15.9 GiB, 8 threads | 0:13:02, 1.69 CPU hours, 21.1 GiB, 8 threads | 7:51:46, 247.51 CPU hours, 73.1 GiB, 32 threads |
| `a4old`: minimap2 wall time, CPU time, maximum resident set size, threads | 0:03:48, 0.47 CPU hours, 16.5 GiB, 8 threads | 0:13:02, 1.68 CPU hours, 19.8 GiB, 8 threads | 5:03:23, 158.20 CPU hours, 78.2 GiB, 32 threads |
