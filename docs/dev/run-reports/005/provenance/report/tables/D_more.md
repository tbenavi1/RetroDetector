#### Outcomes, and junctions with any row without the intron at their own gene

| Outcome | `k11_w3`: junctions (`outcomes`) | `k11_w3`: `any_no_intron_at_gene_by_outcome` | `k13_w5`: junctions (`outcomes`) | `k13_w5`: `any_no_intron_at_gene_by_outcome` |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 13 | 154,020 | 6 |
| `exact_after_shift` | 95 | 0 | 66 | 0 |
| `uninformative` | 0 | 0 | 0 | 0 |
| `intron_elsewhere_in_gene` | 32 | 0 | 32 | 0 |
| `no_intron_at_gene` | 139 | 139 | 138 | 138 |
| `other_gap_at_gene` | 153 | 0 | 143 | 0 |
| `no_row_at_gene` | 327 | 0 | 344 | 0 |
| all junctions | 154,743 | 152 | 154,743 | 144 |

- `k11_w3`: `any_no_intron_at_gene_by_outcome` for `exact` in `control/k11_w3.ref.json` is 13, and `also_without_intron_at_gene` in `summary/k11_w3.ref.summary.json` is 13: the same number. `set_aside_in_the_rows` of the same file: {".": 154079, "short_adjacent_exon": 664}. **[ran]**
- `k13_w5`: `any_no_intron_at_gene_by_outcome` for `exact` in `control/k13_w5.ref.json` is 6, and `also_without_intron_at_gene` in `summary/k13_w5.ref.summary.json` is 6: the same number. `set_aside_in_the_rows` of the same file: {".": 154079, "short_adjacent_exon": 664}. **[ran]**

#### Junctions that are not right, by range of the shorter exon, `k11_w3`

Up to 10 per range, in the order of `summary/k11_w3.ref.control.tsv`. The shorter exon and its kind are worked out here from the two lengths in `rows/k11_w3.ref.per_junction.tsv` by the rule of the docstring of `control_by_exon_length.py`, and the number of junctions that this gives for each kind and range is the same as `junctions` minus `right` in `control/k11_w3.ref.by_length.tsv`. **[ran]**

##### Shorter exon of 15-19 bases: 151 junctions that are not right, 10 shown

| Gene | Transcript | Junction | Left exon | Right exon | Kind of the shorter exon | Intron length | Outcome | Rows found at the gene |
|---|---|---:|---:|---:|---|---:|---|---|
| `Dmel_CG4944` (`cib`) | `NM_001297923.1` | 1 | 161 | 15 | internal | 3221 | `intron_elsewhere_in_gene` | `intron_like:4106273-4109674:gap=3400:shift=0` |
| `Dmel_CG4944` (`cib`) | `NM_001297923.1` | 2 | 15 | 136 | internal | 179 | `no_intron_at_gene` | `no_intron:4109688-4109689:gap=0:shift=0` |
| `Dmel_CG14445` (`CG14445`) | `NM_001298005.1` | 2 | 260 | 18 | internal | 460 | `no_intron_at_gene` | `no_intron:6238260-6238261:gap=0:shift=0` |
| `Dmel_CG14445` (`CG14445`) | `NM_001298005.1` | 3 | 18 | 289 | internal | 207 | `other_gap_at_gene` | `other_gap:6238274-6238946:gap=671:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_176718.4` | 6 | 77 | 18 | internal | 510 | `no_intron_at_gene` | `no_intron:9112239-9112240:gap=0:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_176718.4` | 7 | 18 | 257 | internal | 875 | `other_gap_at_gene` | `other_gap:9112252-9113643:gap=1390:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_176717.4` | 7 | 77 | 18 | internal | 510 | `no_intron_at_gene` | `no_intron:9112239-9112240:gap=0:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_176717.4` | 8 | 18 | 257 | internal | 875 | `other_gap_at_gene` | `other_gap:9112252-9113643:gap=1390:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_001258661.2` | 7 | 77 | 18 | internal | 510 | `no_intron_at_gene` | `no_intron:9112239-9112240:gap=0:shift=0` |
| `Dmel_CG9113` (`AP-1gamma`) | `NM_001258661.2` | 8 | 18 | 257 | internal | 875 | `other_gap_at_gene` | `other_gap:9112252-9113643:gap=1390:shift=0` |

All 151 by outcome: `no_row_at_gene` 67, `no_intron_at_gene` 42, `other_gap_at_gene` 39, `intron_elsewhere_in_gene` 3. By the biotype of the gene in the GTF: protein_coding 150, lncRNA 1. **[ran]**

##### Shorter exon of 20-24 bases: 30 junctions that are not right, 10 shown

| Gene | Transcript | Junction | Left exon | Right exon | Kind of the shorter exon | Intron length | Outcome | Rows found at the gene |
|---|---|---:|---:|---:|---|---:|---|---|
| `Dmel_CR32665` (`lncRNA:roX2`) | `NR_047796.2` | 1 | 60 | 22 | internal | 90 | `no_row_at_gene` | `.` |
| `Dmel_CR32665` (`lncRNA:roX2`) | `NR_047796.2` | 2 | 22 | 180 | internal | 112 | `no_row_at_gene` | `.` |
| `Dmel_CG11111` (`rdgB`) | `NM_001014741.3` | 1 | 117 | 20 | internal | 200 | `no_intron_at_gene` | `no_intron:13762868-13762869:gap=0:shift=0` |
| `Dmel_CG11111` (`rdgB`) | `NM_001014741.3` | 2 | 20 | 371 | internal | 4698 | `intron_elsewhere_in_gene` | `intron_like:13762883-13767787:gap=4903:shift=0` |
| `Dmel_CG18000` (`sw`) | `NM_057729.4` | 4 | 128 | 21 | internal | 1331 | `other_gap_at_gene` | `other_gap:20234775-20230621:gap=4153:shift=4` |
| `Dmel_CG18000` (`sw`) | `NM_057729.4` | 5 | 21 | 156 | internal | 2826 | `no_intron_at_gene` | `no_intron:20230597-20230596:gap=0:shift=0` |
| `Dmel_CG9171` (`CG9171`) | `NM_001169420.3` | 2 | 160 | 20 | internal | 11133 | `no_intron_at_gene` | `no_intron:5799118-5799116:gap=1:shift=0` |
| `Dmel_CG9171` (`CG9171`) | `NM_001169420.3` | 3 | 20 | 259 | internal | 16755 | `other_gap_at_gene` | `other_gap:5799095-5771209:gap=27885:shift=0` |
| `Dmel_CG9171` (`CG9171`) | `NM_135114.5` | 2 | 155 | 20 | internal | 11133 | `no_intron_at_gene` | `no_intron:5799118-5799116:gap=1:shift=0` |
| `Dmel_CG9171` (`CG9171`) | `NM_135114.5` | 3 | 20 | 259 | internal | 16755 | `other_gap_at_gene` | `other_gap:5799095-5771209:gap=27885:shift=0` |

All 30 by outcome: `no_intron_at_gene` 12, `other_gap_at_gene` 11, `no_row_at_gene` 6, `intron_elsewhere_in_gene` 1. By the biotype of the gene in the GTF: protein_coding 28, lncRNA 2. **[ran]**

##### Shorter exon of 25-29 bases: 0 junctions that are not right, 0 shown

None. **[ran]**

##### Shorter exon of 30-39 bases: 22 junctions that are not right, 10 shown

| Gene | Transcript | Junction | Left exon | Right exon | Kind of the shorter exon | Intron length | Outcome | Rows found at the gene |
|---|---|---:|---:|---:|---|---:|---|---|
| `Dmel_CG5014` (`Vap33`) | `NM_206625.2` | 5 | 72 | 39 | internal | 102 | `intron_elsewhere_in_gene` | `intron_like:3951901-3952003:gap=101:shift=-7` |
| `Dmel_CG42249` (`CG42249`) | `NM_132455.3` | 1 | 33 | 178 | terminal | 7132 | `other_gap_at_gene` | `other_gap:11103084-11103438:gap=353:shift=0` |
| `Dmel_CG42249` (`CG42249`) | `NM_132456.3` | 1 | 33 | 178 | terminal | 7132 | `other_gap_at_gene` | `other_gap:11103084-11103438:gap=353:shift=0` |
| `Dmel_CR46473` (`asRNA:CR46473`) | `NR_167854.1` | 1 | 5983 | 36 | terminal | 438 | `no_intron_at_gene` | `no_intron:14253254-14253253:gap=0:shift=0;no_intron:14252816-14252815:gap=0:shift=0;no_intron:14253002-14253001:gap=0:shift=0` |
| `Dmel_CR32520` (`tRNA:Tyr-GTA-1-1`) | `unassigned_transcript_25` | 1 | 37 | 36 | terminal | 22 | `no_row_at_gene` | `.` |
| `Dmel_CR32525` (`tRNA:Tyr-GTA-2-1`) | `unassigned_transcript_26` | 1 | 37 | 36 | terminal | 35 | `no_row_at_gene` | `.` |
| `Dmel_CR46037` (`lncRNA:flam`) | `NR_167806.1` | 1 | 6932 | 34 | terminal | 69471 | `other_gap_at_gene` | `other_gap:21640360-21640459:gap=98:shift=0;other_gap:21655456-21681003:gap=25546:shift=0;other_gap:21709722-21709832:gap=109:shift=0` |
| `Dmel_CR31986` (`tRNA:Tyr-GTA-1-2`) | `unassigned_transcript_36` | 1 | 37 | 36 | terminal | 48 | `no_row_at_gene` | `.` |
| `Dmel_CR31987` (`tRNA:Tyr-GTA-1-3`) | `unassigned_transcript_37` | 1 | 37 | 36 | terminal | 21 | `no_row_at_gene` | `.` |
| `Dmel_CR31905` (`tRNA:Tyr-GTA-1-9`) | `unassigned_transcript_44` | 1 | 37 | 36 | terminal | 113 | `no_row_at_gene` | `.` |

All 22 by outcome: `no_row_at_gene` 16, `other_gap_at_gene` 3, `intron_elsewhere_in_gene` 2, `no_intron_at_gene` 1. By the biotype of the gene in the GTF: tRNA 16, protein_coding 4, antisense_RNA 1, lncRNA 1. **[ran]**
