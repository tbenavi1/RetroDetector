
<!-- section: control -->

#### Control at the annotated genes, Release 6, `k11_w3`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 99.518% | 59,840 | 99.341% |
| `exact_after_shift` | 95 | 0.061% | 47 | 0.078% |
| `intron_elsewhere_in_gene` | 32 | 0.021% | 21 | 0.035% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 139 | 0.090% | 66 | 0.110% |
| `other_gap_at_gene` | 153 | 0.099% | 85 | 0.141% |
| `no_row_at_gene` | 327 | 0.211% | 178 | 0.295% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,092 of 154,743 junctions (99.579%) and 59,887 of 60,237 distinct introns (99.419%). `also_without_intron_at_gene`: 13. Rows at the gene by state: `intron_like` 154,469, `no_intron` 213, `other_gap` 246.

All 154,743 junctions, for comparison: intron length minimum / quartile 1 / median / quartile 3 / maximum 20 / 63 / 104 / 756 / 268107; the shorter of the two exons 1 / 106 / 155 / 239 / 6799; junctions with an exon under 20 bases next to them: 664.

##### `exact_after_shift`, `k11_w3`: 95 junctions

- 50 distinct introns, 94 transcripts, 49 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 23 / 64 / 303 / 4512.5 / 158159.
- The shorter of the two exons: 26 / 99 / 161 / 234.5 / 715. With an exon under 20 bases: 0 (0.000%); under 30 bases: 1.
- Genes with the most such junctions: `Dmel_CG11486` 9, `Dmel_CG42540` 9, `Dmel_CG40494` 6, `Dmel_CG7147` 5, `Dmel_CG3019` 4, `Dmel_CG9695` 4, `Dmel_CG9492` 4, `Dmel_CG34355` 4.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_037436.4` 29 / 28,204, `NC_004354.4` 22 / 28,798, `NT_033777.3` 21 / 35,886, `NT_033779.5` 12 / 26,540, `NT_033778.4` 8 / 32,419, `NC_024512.1` 2 / 86, `NW_007931121.1` 1 / 2.
- Rows at the gene, by state: `intron_like` 95.
- `gap_shift` of the rows with the intron: -10: 5, -6: 1, -5: 6, -4: 3, -3: 3, -2: 11, -1: 33, 1: 4, 2: 3, 3: 2, 4: 13, 5: 4, 6: 5, 7: 1, 8: 1.

##### `no_intron_at_gene`, `k11_w3`: 139 junctions

- 76 distinct introns, 139 transcripts, 71 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 48 / 103 / 403 / 1859 / 69363.
- The shorter of the two exons: 2 / 6 / 13 / 18 / 6547. With an exon under 20 bases: 117 (84.173%); under 30 bases: 129.
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CG11052` 4.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 49 / 35,886, `NC_004354.4` 34 / 28,798, `NT_037436.4` 23 / 28,204, `NT_033779.5` 17 / 26,540, `NT_033778.4` 12 / 32,419, `NC_004353.4` 4 / 2,791.
- Rows at the gene, by state: `no_intron` 156, `other_gap` 1.

20 examples, spread evenly over the 139 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 2 of 7 | `NC_004354.4` | + | 2018005-2018079 | 75 | 3,663 | 7 | no_intron:2018004-2018007:gap=2:shift=0 |
| `Dmel_CG3869` | `NM_132092.3` | 5 of 8 | `NC_004354.4` | + | 6368344-6368525 | 182 | 12 | 927 | no_intron:6368525-6368526:gap=0:shift=0 |
| `Dmel_CG11727` | `NM_132488.5` | 4 of 8 | `NC_004354.4` | - | 11436793-11437022 | 230 | 115 | 18 | no_intron:11437023-11437022:gap=0:shift=0 |
| `Dmel_CG12047` | `NM_001272615.2` | 6 of 7 | `NC_004354.4` | + | 14252876-14252935 | 60 | 3,231 | 1,353 | no_intron:14252875-14252876:gap=0:shift=0; no_intron:14253061-14253062:gap=0:shift=0; no_intron:14253187-14253188:gap=0:shift=0 |
| `Dmel_CG32521` | `NM_001272831.1` | 1 of 5 | `NC_004354.4` | - | 21279187-21281045 | 1,859 | 108 | 5 | no_intron:21281046-21281045:gap=0:shift=0 |
| `Dmel_CG34381` | `NM_001273179.2` | 7 of 9 | `NT_033779.5` | + | 5852899-5852992 | 94 | 15 | 266 | no_intron:5852992-5852993:gap=0:shift=0 |
| `Dmel_CG34161` | `NM_001169471.3` | 2 of 3 | `NT_033779.5` | - | 10581356-10581423 | 68 | 17 | 95 | no_intron:10581356-10581355:gap=0:shift=0 |
| `Dmel_CG1399` | `NM_001273859.1` | 15 of 21 | `NT_033778.4` | - | 7680313-7680924 | 612 | 75 | 21 | no_intron:7680925-7680924:gap=0:shift=0 |
| `Dmel_CG17835` | `NM_165838.3` | 1 of 3 | `NT_033778.4` | + | 11477270-11504928 | 27,659 | 1,562 | 6 | no_intron:11477269-11477270:gap=0:shift=0 |
| `Dmel_CG42543` | `NM_001169887.2` | 20 of 23 | `NT_037436.4` | + | 7050188-7050564 | 377 | 15 | 131 | no_intron:7050564-7050565:gap=0:shift=0 |
| `Dmel_CG8110` | `NM_001274623.1` | 7 of 13 | `NT_037436.4` | - | 7930746-7931231 | 486 | 18 | 58 | no_intron:7930746-7930745:gap=0:shift=0 |
| `Dmel_CG43749` | `NM_001274881.2` | 13 of 16 | `NT_037436.4` | - | 13874009-13877623 | 3,615 | 6 | 87 | no_intron:13874009-13874008:gap=0:shift=0 |
| `Dmel_CG32490` | `NM_001170033.2` | 3 of 6 | `NT_033777.3` | + | 4288084-4295128 | 7,045 | 12 | 158 | no_intron:4295128-4295129:gap=0:shift=0 |
| `Dmel_CG2082` | `NM_001170047.1` | 6 of 9 | `NT_033777.3` | - | 5761243-5761645 | 403 | 72 | 6 | no_intron:5761646-5761643:gap=2:shift=0 |
| `Dmel_CG2943` | `NM_141490.2` | 5 of 12 | `NT_033777.3` | - | 7905386-7905690 | 305 | 21 | 335 | no_intron:7905386-7905385:gap=0:shift=0 |
| `Dmel_CG2747` | `NM_001275435.1` | 6 of 7 | `NT_033777.3` | - | 8017461-8018207 | 747 | 3,742 | 21 | no_intron:8018208-8018207:gap=0:shift=0 |
| `Dmel_CR43261` | `NR_074018.1` | 3 of 6 | `NT_033777.3` | - | 16859149-16874308 | 15,160 | 6 | 38 | no_intron:16859149-16859148:gap=0:shift=0 |
| `Dmel_CG14307` | `NM_001170177.2` | 3 of 8 | `NT_033777.3` | - | 18435791-18463266 | 27,476 | 15 | 148 | no_intron:18435791-18435790:gap=0:shift=0 |
| `Dmel_CG33203` | `NM_001170294.2` | 5 of 7 | `NT_033777.3` | - | 28872436-28872519 | 84 | 138 | 9 | no_intron:28872520-28872519:gap=0:shift=0 |
| `Dmel_CG34403` | `NM_001258476.2` | 1 of 13 | `NC_004353.4` | + | 69982-72320 | 2,339 | 656 | 15 | no_intron:69981-69982:gap=0:shift=0 |

##### `intron_elsewhere_in_gene`, `k11_w3`: 32 junctions

- 22 distinct introns, 31 transcripts, 19 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 56 / 618 / 1377 / 7896.5 / 67382.
- The shorter of the two exons: 5 / 10 / 54 / 162.5 / 1107. With an exon under 20 bases: 12 (37.500%); under 30 bases: 13.
- Genes with the most such junctions: `Dmel_CG1354` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CG32580` 2, `Dmel_CG12787` 2, `Dmel_CG34381` 2, `Dmel_CG5014` 1, `Dmel_CG4944` 1.
- By sequence (junctions of this outcome / all junctions annotated on it): `NC_004354.4` 20 / 28,798, `NT_033779.5` 7 / 26,540, `NT_033777.3` 2 / 35,886, `NT_033778.4` 1 / 32,419, `NC_004353.4` 1 / 2,791, `NC_024512.1` 1 / 86.
- Rows at the gene, by state: `intron_like` 58.

20 examples, spread evenly over the 32 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001297869.1` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001201602.2` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4944` | `NM_001297923.1` | 1 of 4 | `NC_004354.4` | + | 4106274-4109494 | 3,221 | 161 | 15 | intron_like:4106273-4109674:gap=3400:shift=0 |
| `Dmel_CG1354` | `NM_001369969.1` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_132352.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_167202.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_001272460.1` | 1 of 3 | `NC_004354.4` | + | 9779243-9780240 | 998 | 285 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG32580` | `NM_167482.4` | 9 of 13 | `NC_004354.4` | + | 16052390-16052465 | 76 | 2,977 | 969 | intron_like:16052674-16052751:gap=76:shift=0; intron_like:16049535-16049612:gap=76:shift=0; intron_like:16053244-16053321:gap=76:shift=0; intron_like:1604982... |
| `Dmel_CG32521` | `NM_001272831.1` | 2 of 5 | `NC_004354.4` | - | 21223648-21279181 | 55,534 | 5 | 68 | intron_like:21281042-21223647:gap=57394:shift=0 |
| `Dmel_CG32521` | `NM_167734.2` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CG32521` | `NM_167736.3` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CG15429` | `NM_001273092.1` | 1 of 2 | `NT_033779.5` | + | 4353194-4353249 | 56 | 219 | 366 | intron_like:4353195-4353250:gap=54:shift=0 |
| `Dmel_CG12787` | `NM_001273131.1` | 1 of 10 | `NT_033779.5` | - | 4926351-4928243 | 1,893 | 150 | 522 | intron_like:4928244-4926346:gap=1897:shift=0 |
| `Dmel_CG34381` | `NM_001273179.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG34381` | `NM_001103622.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG42238` | `NM_001316403.1` | 3 of 5 | `NT_033779.5` | - | 20993378-21028634 | 35,257 | 47 | 145 | intron_like:21028637-20993377:gap=35259:shift=0 |
| `Dmel_CG3143` | `NM_001316497.1` | 6 of 10 | `NT_033777.3` | + | 14080464-14080692 | 229 | 225 | 223 | intron_like:14080464-14080693:gap=228:shift=-1 |
| `Dmel_CG10618` | `NM_001104448.2` | 2 of 4 | `NT_033777.3` | - | 25324411-25328922 | 4,512 | 80 | 414 | intron_like:25328922-25324410:gap=4511:shift=3 |
| `Dmel_CG45786` | `NM_001015499.4` | 13 of 16 | `NC_024512.1` | - | 29393-83225 | 53,833 | 3,932 | 139 | intron_like:83228-29392:gap=53835:shift=0 |

##### `other_gap_at_gene`, `k11_w3`: 153 junctions

- 90 distinct introns, 151 transcripts, 76 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 54 / 165 / 596 / 5439 / 80361.
- The shorter of the two exons: 3 / 9 / 15 / 33 / 2977. With an exon under 20 bases: 102 (66.667%); under 30 bases: 113.
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG31000` 5, `Dmel_CG4587` 4, `Dmel_CG11052` 4.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 57 / 35,886, `NC_004354.4` 26 / 28,798, `NT_037436.4` 26 / 28,204, `NT_033779.5` 21 / 26,540, `NT_033778.4` 17 / 32,419, `NC_004353.4` 4 / 2,791, `NC_024512.1` 2 / 86.
- Rows at the gene, by state: `other_gap` 177.

20 examples, spread evenly over the 153 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4376` | `NM_001272235.1` | 9 of 10 | `NC_004354.4` | - | 2026910-2027183 | 274 | 6 | 1,135 | other_gap:2027280-2026909:gap=370:shift=0 |
| `Dmel_CG34408` | `NM_001298147.1` | 11 of 15 | `NC_004354.4` | + | 10226656-10226971 | 316 | 141 | 18 | other_gap:10226655-10227377:gap=721:shift=0 |
| `Dmel_CG7107` | `NM_001272593.2` | 4 of 10 | `NC_004354.4` | - | 13597405-13598173 | 769 | 3 | 24 | other_gap:13599412-13597404:gap=2007:shift=0 |
| `Dmel_CG1338` | `NM_001258853.1` | 1 of 3 | `NC_004354.4` | - | 20672377-20676239 | 3,863 | 124 | 257 | other_gap:20675135-20672376:gap=2758:shift=0 |
| `Dmel_CG43756` | `NM_001201783.1` | 8 of 10 | `NT_033779.5` | - | 7649084-7649188 | 105 | 12 | 126 | other_gap:7649295-7649083:gap=211:shift=0 |
| `Dmel_CG4587` | `NM_001103693.3` | 5 of 16 | `NT_033779.5` | - | 15652821-15698580 | 45,760 | 111 | 474 | other_gap:15663584-15652820:gap=10763:shift=0 |
| `Dmel_CG42595` | `NM_001301215.1` | 1 of 9 | `NT_033778.4` | - | 3943336-3947599 | 4,264 | 116 | 140 | other_gap:3943429-3943335:gap=93:shift=0 |
| `Dmel_CG17835` | `NM_165839.3` | 3 of 4 | `NT_033778.4` | + | 11504935-11506068 | 1,134 | 6 | 161 | other_gap:11477273-11506069:gap=28795:shift=0 |
| `Dmel_CG13895` | `NM_001274291.1` | 3 of 3 | `NT_037436.4` | - | 707623-707678 | 56 | 21 | 1,675 | other_gap:707873-707622:gap=250:shift=0 |
| `Dmel_CG8110` | `NM_001169902.2` | 7 of 15 | `NT_037436.4` | - | 7931250-7931754 | 505 | 36 | 18 | other_gap:7931755-7930763:gap=991:shift=0 |
| `Dmel_CG43749` | `NM_001144475.3` | 10 of 14 | `NT_037436.4` | - | 13877630-13883263 | 5,634 | 72 | 6 | other_gap:13883264-13874014:gap=9249:shift=0 |
| `Dmel_CG40160` | `NM_001170384.1` | 2 of 2 | `NT_037436.4` | + | 26220153-26224648 | 4,496 | 185 | 1,358 | other_gap:26222186-26224649:gap=2462:shift=-1 |
| `Dmel_CG14670` | `NM_001300247.1` | 3 of 11 | `NT_033777.3` | + | 5476319-5476540 | 222 | 13 | 1,007 | other_gap:5475816-5476541:gap=724:shift=0 |
| `Dmel_CG31481` | `NM_206441.2` | 3 of 8 | `NT_033777.3` | - | 6711936-6727217 | 15,282 | 15 | 143 | other_gap:6739538-6711935:gap=27602:shift=0 |
| `Dmel_CG2747` | `NM_001275434.1` | 6 of 6 | `NT_033777.3` | - | 8017006-8017439 | 434 | 21 | 796 | other_gap:8018194-8017005:gap=1188:shift=0 |
| `Dmel_CR43261` | `NR_048414.1` | 2 of 6 | `NT_033777.3` | - | 16874315-16890071 | 15,757 | 56 | 6 | other_gap:16890072-16859155:gap=30916:shift=0 |
| `Dmel_CG14307` | `NM_001170177.2` | 2 of 8 | `NT_033777.3` | - | 18463282-18515051 | 51,770 | 292 | 15 | other_gap:18515052-18435802:gap=79249:shift=0 |
| `Dmel_CG31048` | `NM_001276119.1` | 9 of 12 | `NT_033777.3` | + | 28866171-28866316 | 146 | 18 | 207 | other_gap:28866072-28866317:gap=244:shift=0 |
| `Dmel_CG31000` | `NM_001260470.1` | 1 of 16 | `NT_033777.3` | - | 31979620-31981020 | 1,401 | 149 | 97 | other_gap:31980455-31979619:gap=835:shift=0 |
| `Dmel_CG40440` | `NM_001015502.3` | 5 of 5 | `NC_024512.1` | + | 1804359-1884719 | 80,361 | 335 | 127 | other_gap:1804358-1903959:gap=99600:shift=0 |

##### `no_row_at_gene`, `k11_w3`: 327 junctions

- 196 distinct introns, 177 transcripts, 107 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 20 / 124 / 703 / 3000 / 98126.
- The shorter of the two exons: 1 / 4.5 / 9 / 15 / 2865. With an exon under 20 bases: 299 (91.437%); under 30 bases: 305.
- Genes with the most such junctions: `Dmel_CG43368` 25, `Dmel_CG10632` 24, `Dmel_CG44099` 22, `Dmel_CG8502` 10, `Dmel_CG42667` 8, `Dmel_CG5627` 8, `Dmel_CG3151` 8, `Dmel_CG17816` 8.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_037436.4` 80 / 28,204, `NC_004354.4` 74 / 28,798, `NT_033777.3` 70 / 35,886, `NT_033778.4` 48 / 32,419, `NT_033779.5` 28 / 26,540, `NC_004353.4` 25 / 2,791, `NC_024512.1` 1 / 86, `NW_001846712.1` 1 / 1.
- Rows at the gene, by state: `no row` 327.

20 examples, spread evenly over the 327 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG12598` | `NM_001258541.2` | 1 of 7 | `NC_004354.4` | + | 1774196-1775735 | 1,540 | 471 | 3 | . |
| `Dmel_CG32677` | `NM_167239.4` | 12 of 14 | `NC_004354.4` | + | 10707823-10708066 | 244 | 6 | 768 | . |
| `Dmel_CG43368` | `NM_001014735.4` | 20 of 31 | `NC_004354.4` | - | 11956925-11962019 | 5,095 | 84 | 3 | . |
| `Dmel_CG5627` | `NM_001258747.1` | 17 of 19 | `NC_004354.4` | + | 15106450-15109696 | 3,247 | 9 | 73 | . |
| `Dmel_CG1693` | `NM_001272837.2` | 5 of 7 | `NC_004354.4` | - | 21334051-21334871 | 821 | 161 | 12 | . |
| `Dmel_CG8475` | `NM_001273301.1` | 6 of 10 | `NT_033779.5` | - | 8193230-8194044 | 815 | 15 | 105 | . |
| `Dmel_CG9446` | `NM_001273813.1` | 2 of 7 | `NT_033778.4` | - | 6865885-6866686 | 802 | 255 | 18 | . |
| `Dmel_CG8502` | `NM_001299416.1` | 4 of 5 | `NT_033778.4` | + | 12388534-12388922 | 389 | 16 | 164 | . |
| `Dmel_CG8938` | `NM_166217.3` | 1 of 6 | `NT_033778.4` | - | 17098307-17099491 | 1,185 | 10 | 181 | . |
| `Dmel_CG13936` | `NM_001202092.1` | 3 of 4 | `NT_037436.4` | - | 1851497-1851661 | 165 | 310 | 12 | . |
| `Dmel_CG18815` | `NM_001274790.1` | 5 of 5 | `NT_037436.4` | + | 11629599-11630466 | 868 | 18 | 283 | . |
| `Dmel_CG10632` | `NM_168503.5` | 6 of 11 | `NT_037436.4` | - | 12541378-12544318 | 2,941 | 3 | 90 | . |
| `Dmel_CG44099` | `NM_001038935.3` | 14 of 16 | `NT_037436.4` | - | 15852698-15858100 | 5,403 | 51 | 3 | . |
| `Dmel_CG9674` | `NM_001259875.2` | 5 of 15 | `NT_037436.4` | - | 16794666-16794836 | 171 | 3 | 167 | . |
| `Dmel_CG17816` | `NM_001275421.1` | 6 of 14 | `NT_033777.3` | - | 7865762-7868368 | 2,607 | 4 | 61 | . |
| `Dmel_CG11963` | `NM_001316546.1` | 6 of 7 | `NT_033777.3` | + | 8941317-8941407 | 91 | 3 | 425 | . |
| `Dmel_CG46527` | `NM_001414137.1` | 3 of 7 | `NT_033777.3` | - | 16874315-16876574 | 2,260 | 20 | 6 | . |
| `Dmel_CG5930` | `NM_057647.4` | 2 of 6 | `NT_033777.3` | + | 27254729-27255015 | 287 | 201 | 9 | . |
| `Dmel_CG42314` | `NM_001201588.2` | 17 of 18 | `NC_004353.4` | - | 330340-337535 | 7,196 | 12 | 69 | . |
| `Dmel_CG40635` | `NM_001110696.2` | 1 of 1 | `NW_001846712.1` | - | 815-868 | 54 | 11 | 253 | . |

#### Control at the annotated genes, Release 6, `k13_w5`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 154,020 | 99.533% | 59,848 | 99.354% |
| `exact_after_shift` | 66 | 0.043% | 40 | 0.066% |
| `intron_elsewhere_in_gene` | 32 | 0.021% | 21 | 0.035% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 138 | 0.089% | 65 | 0.108% |
| `other_gap_at_gene` | 143 | 0.092% | 78 | 0.129% |
| `no_row_at_gene` | 344 | 0.222% | 185 | 0.307% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,086 of 154,743 junctions (99.575%) and 59,888 of 60,237 distinct introns (99.421%). `also_without_intron_at_gene`: 6. Rows at the gene by state: `intron_like` 154,414, `no_intron` 216, `other_gap` 218.

All 154,743 junctions, for comparison: intron length minimum / quartile 1 / median / quartile 3 / maximum 20 / 63 / 104 / 756 / 268107; the shorter of the two exons 1 / 106 / 155 / 239 / 6799; junctions with an exon under 20 bases next to them: 664.

##### `exact_after_shift`, `k13_w5`: 66 junctions

- 42 distinct introns, 65 transcripts, 41 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 23 / 90 / 181 / 7563 / 158159.
- The shorter of the two exons: 26 / 111 / 220.5 / 305 / 715. With an exon under 20 bases: 0 (0.000%); under 30 bases: 1.
- Genes with the most such junctions: `Dmel_CG15792` 9, `Dmel_CG3019` 4, `Dmel_CG9695` 4, `Dmel_CG9492` 4, `Dmel_CG34355` 4, `Dmel_CG42275` 2, `Dmel_CG13109` 2, `Dmel_CG18177` 2.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 18 / 35,886, `NT_033778.4` 15 / 32,419, `NC_004354.4` 14 / 28,798, `NT_033779.5` 9 / 26,540, `NT_037436.4` 7 / 28,204, `NC_024512.1` 2 / 86, `NW_007931121.1` 1 / 2.
- Rows at the gene, by state: `intron_like` 66.
- `gap_shift` of the rows with the intron: -10: 1, -8: 1, -6: 1, -5: 5, -4: 3, -3: 3, -2: 3, -1: 8, 1: 4, 2: 4, 3: 2, 4: 13, 5: 13, 6: 3, 7: 1, 8: 1.

##### `no_intron_at_gene`, `k13_w5`: 138 junctions

- 75 distinct introns, 138 transcripts, 70 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 42 / 103 / 392.5 / 1859 / 69363.
- The shorter of the two exons: 2 / 6 / 12.5 / 18 / 6547. With an exon under 20 bases: 117 (84.783%); under 30 bases: 129.
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CG11052` 4.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 49 / 35,886, `NC_004354.4` 33 / 28,798, `NT_037436.4` 23 / 28,204, `NT_033779.5` 17 / 26,540, `NT_033778.4` 12 / 32,419, `NC_004353.4` 4 / 2,791.
- Rows at the gene, by state: `no_intron` 155, `other_gap` 1.

20 examples, spread evenly over the 138 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 2 of 7 | `NC_004354.4` | + | 2018005-2018079 | 75 | 3,663 | 7 | no_intron:2018004-2018007:gap=2:shift=0 |
| `Dmel_CG3869` | `NM_132092.3` | 5 of 8 | `NC_004354.4` | + | 6368344-6368525 | 182 | 12 | 927 | no_intron:6368525-6368526:gap=0:shift=0 |
| `Dmel_CG11727` | `NM_167285.4` | 4 of 8 | `NC_004354.4` | - | 11436793-11437022 | 230 | 115 | 18 | no_intron:11437023-11437022:gap=0:shift=0 |
| `Dmel_CG12047` | `NM_001272616.1` | 6 of 11 | `NC_004354.4` | + | 14252876-14253061 | 186 | 3,231 | 1,227 | no_intron:14253061-14253062:gap=0:shift=0; no_intron:14252875-14252876:gap=0:shift=0; no_intron:14253187-14253188:gap=0:shift=0 |
| `Dmel_CG32521` | `NM_167734.2` | 1 of 4 | `NC_004354.4` | - | 21279187-21281045 | 1,859 | 126 | 5 | no_intron:21281046-21281045:gap=0:shift=0 |
| `Dmel_CG34381` | `NM_001103622.2` | 7 of 9 | `NT_033779.5` | + | 5852899-5852992 | 94 | 15 | 266 | no_intron:5852992-5852993:gap=0:shift=0 |
| `Dmel_CG34161` | `NM_001169471.3` | 2 of 3 | `NT_033779.5` | - | 10581356-10581423 | 68 | 17 | 95 | no_intron:10581356-10581355:gap=0:shift=0 |
| `Dmel_CG1399` | `NM_001273859.1` | 15 of 21 | `NT_033778.4` | - | 7680313-7680924 | 612 | 75 | 21 | no_intron:7680925-7680924:gap=0:shift=0 |
| `Dmel_CG42708` | `NM_001169659.1` | 5 of 5 | `NT_033778.4` | - | 12671487-12671534 | 48 | 1,053 | 412 | no_intron:12671535-12671534:gap=0:shift=0 |
| `Dmel_CG42543` | `NM_001169887.2` | 20 of 23 | `NT_037436.4` | + | 7050188-7050564 | 377 | 15 | 131 | no_intron:7050564-7050565:gap=0:shift=0 |
| `Dmel_CG8110` | `NM_001274622.1` | 7 of 14 | `NT_037436.4` | - | 7930746-7931231 | 486 | 18 | 58 | no_intron:7930746-7930745:gap=0:shift=0 |
| `Dmel_CG43749` | `NM_001144475.3` | 11 of 14 | `NT_037436.4` | - | 13874009-13877623 | 3,615 | 6 | 87 | no_intron:13874009-13874008:gap=0:shift=0 |
| `Dmel_CG34357` | `NM_001104211.2` | 13 of 14 | `NT_033777.3` | - | 4494621-4494934 | 314 | 178 | 12 | no_intron:4494935-4494931:gap=3:shift=0 |
| `Dmel_CG2082` | `NM_141327.4` | 6 of 9 | `NT_033777.3` | - | 5761447-5761645 | 199 | 72 | 9 | no_intron:5761646-5761645:gap=0:shift=0 |
| `Dmel_CG2943` | `NM_141490.2` | 5 of 12 | `NT_033777.3` | - | 7905386-7905690 | 305 | 21 | 335 | no_intron:7905386-7905385:gap=0:shift=0 |
| `Dmel_CG2747` | `NM_001275435.1` | 6 of 7 | `NT_033777.3` | - | 8017461-8018207 | 747 | 3,742 | 21 | no_intron:8018208-8018207:gap=0:shift=0 |
| `Dmel_CR43261` | `NR_074018.1` | 3 of 6 | `NT_033777.3` | - | 16859149-16874308 | 15,160 | 6 | 38 | no_intron:16859149-16859148:gap=0:shift=0 |
| `Dmel_CG42668` | `NM_169892.5` | 6 of 9 | `NT_033777.3` | + | 20321637-20321701 | 65 | 161 | 12 | no_intron:20321636-20321637:gap=0:shift=0 |
| `Dmel_CG33203` | `NM_001170294.2` | 5 of 7 | `NT_033777.3` | - | 28872436-28872519 | 84 | 138 | 9 | no_intron:28872520-28872519:gap=0:shift=0 |
| `Dmel_CG34403` | `NM_001258476.2` | 1 of 13 | `NC_004353.4` | + | 69982-72320 | 2,339 | 656 | 15 | no_intron:69981-69982:gap=0:shift=0 |

##### `intron_elsewhere_in_gene`, `k13_w5`: 32 junctions

- 22 distinct introns, 32 transcripts, 19 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 56 / 903 / 1770 / 10952.2 / 67382.
- The shorter of the two exons: 5 / 10 / 54 / 162 / 1107. With an exon under 20 bases: 12 (37.500%); under 30 bases: 13.
- Genes with the most such junctions: `Dmel_CG1354` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CR46037` 2, `Dmel_CG12787` 2, `Dmel_CG34381` 2, `Dmel_CG5014` 1, `Dmel_CG4944` 1.
- By sequence (junctions of this outcome / all junctions annotated on it): `NC_004354.4` 20 / 28,798, `NT_033779.5` 7 / 26,540, `NT_033777.3` 2 / 35,886, `NT_033778.4` 1 / 32,419, `NC_004353.4` 1 / 2,791, `NC_024512.1` 1 / 86.
- Rows at the gene, by state: `intron_like` 50.

20 examples, spread evenly over the 32 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001297869.1` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001201602.2` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4944` | `NM_001297923.1` | 1 of 4 | `NC_004354.4` | + | 4106274-4109494 | 3,221 | 161 | 15 | intron_like:4106273-4109674:gap=3400:shift=0 |
| `Dmel_CG1354` | `NM_001369969.1` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_132352.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_167202.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_001272460.1` | 1 of 3 | `NC_004354.4` | + | 9779243-9780240 | 998 | 285 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG32580` | `NM_167482.4` | 9 of 13 | `NC_004354.4` | + | 16052390-16052465 | 76 | 2,977 | 969 | intron_like:16056096-16056173:gap=76:shift=0; intron_like:16054956-16055033:gap=76:shift=0; intron_like:16050963-16051040:gap=76:shift=0; intron_like:1605267... |
| `Dmel_CG32521` | `NM_167734.2` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CG32521` | `NM_167735.2` | 2 of 5 | `NC_004354.4` | - | 21223648-21279181 | 55,534 | 5 | 68 | intron_like:21281042-21223647:gap=57394:shift=0 |
| `Dmel_CR46037` | `NR_167801.1` | 1 of 1 | `NC_004354.4` | + | 21632262-21633958 | 1,697 | 371 | 657 | intron_like:21632264-21633959:gap=1694:shift=0 |
| `Dmel_CG15429` | `NM_001273092.1` | 1 of 2 | `NT_033779.5` | + | 4353194-4353249 | 56 | 219 | 366 | intron_like:4353195-4353250:gap=54:shift=0 |
| `Dmel_CG12787` | `NM_001273131.1` | 1 of 10 | `NT_033779.5` | - | 4926351-4928243 | 1,893 | 150 | 522 | intron_like:4928244-4926346:gap=1897:shift=0 |
| `Dmel_CG34381` | `NM_001273179.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG34381` | `NM_001103622.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG42238` | `NM_001316403.1` | 3 of 5 | `NT_033779.5` | - | 20993378-21028634 | 35,257 | 47 | 145 | intron_like:21028637-20993377:gap=35259:shift=0 |
| `Dmel_CG3143` | `NM_001316497.1` | 6 of 10 | `NT_033777.3` | + | 14080464-14080692 | 229 | 225 | 223 | intron_like:14080464-14080693:gap=228:shift=-1 |
| `Dmel_CG10618` | `NM_001104448.2` | 2 of 4 | `NT_033777.3` | - | 25324411-25328922 | 4,512 | 80 | 414 | intron_like:25328922-25324410:gap=4511:shift=3 |
| `Dmel_CG45786` | `NM_001015499.4` | 13 of 16 | `NC_024512.1` | - | 29393-83225 | 53,833 | 3,932 | 139 | intron_like:83228-29392:gap=53835:shift=0 |

##### `other_gap_at_gene`, `k13_w5`: 143 junctions

- 83 distinct introns, 140 transcripts, 72 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 54 / 151 / 505 / 4345.5 / 80361.
- The shorter of the two exons: 3 / 9 / 15 / 21 / 2977. With an exon under 20 bases: 102 (71.329%); under 30 bases: 113.
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG31000` 5, `Dmel_CG4587` 4, `Dmel_CG11052` 4.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 55 / 35,886, `NC_004354.4` 25 / 28,798, `NT_037436.4` 25 / 28,204, `NT_033779.5` 19 / 26,540, `NT_033778.4` 14 / 32,419, `NC_004353.4` 4 / 2,791, `NC_024512.1` 1 / 86.
- Rows at the gene, by state: `other_gap` 159.

20 examples, spread evenly over the 143 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4376` | `NM_001272235.1` | 9 of 10 | `NC_004354.4` | - | 2026910-2027183 | 274 | 6 | 1,135 | other_gap:2027280-2026909:gap=370:shift=0 |
| `Dmel_CG34408` | `NM_001298147.1` | 11 of 15 | `NC_004354.4` | + | 10226656-10226971 | 316 | 141 | 18 | other_gap:10226655-10227377:gap=721:shift=0 |
| `Dmel_CG7107` | `NM_001272593.2` | 4 of 10 | `NC_004354.4` | - | 13597405-13598173 | 769 | 3 | 24 | other_gap:13599412-13597404:gap=2007:shift=0 |
| `Dmel_CG1338` | `NM_001258852.1` | 1 of 3 | `NC_004354.4` | - | 20672377-20673937 | 1,561 | 106 | 257 | other_gap:20672884-20672376:gap=507:shift=0 |
| `Dmel_CG43756` | `NM_058001.3` | 9 of 11 | `NT_033779.5` | - | 7649084-7649188 | 105 | 12 | 126 | other_gap:7649295-7649083:gap=211:shift=0 |
| `Dmel_CG4587` | `NM_001103693.3` | 5 of 16 | `NT_033779.5` | - | 15652821-15698580 | 45,760 | 111 | 474 | other_gap:15663584-15652820:gap=10763:shift=0 |
| `Dmel_CG42595` | `NM_001301215.1` | 1 of 9 | `NT_033778.4` | - | 3943336-3947599 | 4,264 | 116 | 140 | other_gap:3943429-3943335:gap=93:shift=0 |
| `Dmel_CG17835` | `NM_165839.3` | 3 of 4 | `NT_033778.4` | + | 11504935-11506068 | 1,134 | 6 | 161 | other_gap:11477273-11506069:gap=28795:shift=0 |
| `Dmel_CG42543` | `NM_001169887.2` | 19 of 23 | `NT_037436.4` | + | 7048965-7050172 | 1,208 | 123 | 15 | other_gap:7048964-7050551:gap=1586:shift=0 |
| `Dmel_CG8110` | `NM_001274622.1` | 6 of 14 | `NT_037436.4` | - | 7931250-7931754 | 505 | 36 | 18 | other_gap:7931755-7930763:gap=991:shift=0 |
| `Dmel_CG43749` | `NM_001274881.2` | 12 of 16 | `NT_037436.4` | - | 13877630-13883263 | 5,634 | 72 | 6 | other_gap:13883264-13874014:gap=9249:shift=0 |
| `Dmel_CG40160` | `NM_001276236.1` | 1 of 1 | `NT_037436.4` | + | 26215899-26224648 | 8,750 | 84 | 4,785 | other_gap:26222031-26224649:gap=2617:shift=0 |
| `Dmel_CG1347` | `NM_141316.2` | 2 of 5 | `NT_033777.3` | + | 5672734-5673489 | 756 | 21 | 3,071 | other_gap:5670587-5673490:gap=2902:shift=0 |
| `Dmel_CG31481` | `NM_206441.2` | 3 of 8 | `NT_033777.3` | - | 6711936-6727217 | 15,282 | 15 | 143 | other_gap:6739538-6711935:gap=27602:shift=0 |
| `Dmel_CG2747` | `NM_001275434.1` | 6 of 6 | `NT_033777.3` | - | 8017006-8017439 | 434 | 21 | 796 | other_gap:8018194-8017005:gap=1188:shift=0 |
| `Dmel_CR43261` | `NR_074019.1` | 2 of 6 | `NT_033777.3` | - | 16874315-16890071 | 15,757 | 56 | 6 | other_gap:16890072-16859155:gap=30916:shift=0 |
| `Dmel_CG3937` | `NM_001275730.1` | 5 of 18 | `NT_033777.3` | - | 17109723-17110213 | 491 | 336 | 15 | other_gap:17110214-17108849:gap=1364:shift=0 |
| `Dmel_CG31048` | `NM_001276119.1` | 9 of 12 | `NT_033777.3` | + | 28866171-28866316 | 146 | 18 | 207 | other_gap:28866072-28866317:gap=244:shift=0 |
| `Dmel_CG31000` | `NM_001260470.1` | 1 of 16 | `NT_033777.3` | - | 31979620-31981020 | 1,401 | 149 | 97 | other_gap:31980455-31979619:gap=835:shift=0 |
| `Dmel_CG40440` | `NM_001015502.3` | 5 of 5 | `NC_024512.1` | + | 1804359-1884719 | 80,361 | 335 | 127 | other_gap:1804358-1903959:gap=99600:shift=0 |

##### `no_row_at_gene`, `k13_w5`: 344 junctions

- 204 distinct introns, 186 transcripts, 111 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 20 / 124 / 719 / 2970.5 / 268107.
- The shorter of the two exons: 1 / 5 / 9 / 15 / 1580. With an exon under 20 bases: 317 (92.151%); under 30 bases: 323.
- Genes with the most such junctions: `Dmel_CG43368` 25, `Dmel_CG10632` 24, `Dmel_CG44099` 22, `Dmel_CG8502` 10, `Dmel_CG42667` 8, `Dmel_CG5627` 8, `Dmel_CG3151` 8, `Dmel_CG7100` 8.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_037436.4` 86 / 28,204, `NT_033777.3` 74 / 35,886, `NC_004354.4` 73 / 28,798, `NT_033778.4` 48 / 32,419, `NT_033779.5` 37 / 26,540, `NC_004353.4` 24 / 2,791, `NC_024512.1` 1 / 86, `NW_001846712.1` 1 / 1.
- Rows at the gene, by state: `no row` 344.

20 examples, spread evenly over the 344 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG12598` | `NM_001258541.2` | 1 of 7 | `NC_004354.4` | + | 1774196-1775735 | 1,540 | 471 | 3 | . |
| `Dmel_CG32677` | `NM_167239.4` | 12 of 14 | `NC_004354.4` | + | 10707823-10708066 | 244 | 6 | 768 | . |
| `Dmel_CG43368` | `NM_001014735.4` | 21 of 31 | `NC_004354.4` | - | 11954282-11956921 | 2,640 | 3 | 183 | . |
| `Dmel_CG5627` | `NM_001347811.1` | 20 of 22 | `NC_004354.4` | + | 15106450-15109696 | 3,247 | 9 | 73 | . |
| `Dmel_CG1693` | `NM_080712.7` | 6 of 7 | `NC_004354.4` | - | 21333958-21334038 | 81 | 12 | 937 | . |
| `Dmel_CG33114` | `NM_176013.2` | 8 of 22 | `NT_033779.5` | - | 11142648-11142775 | 128 | 109 | 1 | . |
| `Dmel_CG42238` | `NM_001273724.1` | 4 of 6 | `NT_033779.5` | - | 20993378-21019775 | 26,398 | 2 | 145 | . |
| `Dmel_CG8502` | `NM_001299415.1` | 4 of 5 | `NT_033778.4` | + | 12388534-12388922 | 389 | 16 | 164 | . |
| `Dmel_CG8938` | `NM_001274111.1` | 1 of 4 | `NT_033778.4` | - | 17095061-17099491 | 4,431 | 10 | 296 | . |
| `Dmel_CG13936` | `NM_001202092.1` | 3 of 4 | `NT_037436.4` | - | 1851497-1851661 | 165 | 310 | 12 | . |
| `Dmel_CG6502` | `NM_001274753.1` | 3 of 7 | `NT_037436.4` | - | 10636441-10636623 | 183 | 161 | 15 | . |
| `Dmel_CG10632` | `NM_001144471.3` | 8 of 11 | `NT_037436.4` | - | 12540463-12541181 | 719 | 6 | 73 | . |
| `Dmel_CG44099` | `NM_001038934.4` | 12 of 14 | `NT_037436.4` | - | 15852698-15859811 | 7,114 | 215 | 3 | . |
| `Dmel_CG9674` | `NM_001259875.2` | 4 of 15 | `NT_037436.4` | - | 16794840-16795250 | 411 | 1,087 | 3 | . |
| `Dmel_CG17816` | `NM_001104235.2` | 5 of 15 | `NT_033777.3` | - | 7868373-7870231 | 1,859 | 117 | 4 | . |
| `Dmel_CG11963` | `NM_001170088.2` | 7 of 9 | `NT_033777.3` | + | 8941317-8941407 | 91 | 3 | 425 | . |
| `Dmel_CG9593` | `NM_142236.2` | 1 of 2 | `NT_033777.3` | + | 15802288-15802339 | 52 | 13 | 430 | . |
| `Dmel_CG43095` | `NM_001260321.2` | 1 of 1 | `NT_033777.3` | - | 22771698-22771758 | 61 | 12 | 542 | . |
| `Dmel_CG42314` | `NM_001201587.2` | 17 of 17 | `NC_004353.4` | - | 329429-337535 | 8,107 | 12 | 1,236 | . |
| `Dmel_CG40635` | `NM_001110696.2` | 1 of 1 | `NW_001846712.1` | - | 815-868 | 54 | 11 | 253 | . |

#### Control at the annotated genes, Release 6, `k15_w5`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 99.518% | 59,821 | 99.309% |
| `exact_after_shift` | 50 | 0.032% | 37 | 0.061% |
| `intron_elsewhere_in_gene` | 37 | 0.024% | 23 | 0.038% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 147 | 0.095% | 72 | 0.120% |
| `other_gap_at_gene` | 159 | 0.103% | 89 | 0.148% |
| `no_row_at_gene` | 353 | 0.228% | 195 | 0.324% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,047 of 154,743 junctions (99.550%) and 59,858 of 60,237 distinct introns (99.371%). `also_without_intron_at_gene`: 7. Rows at the gene by state: `intron_like` 154,403, `no_intron` 214, `other_gap` 246.

All 154,743 junctions, for comparison: intron length minimum / quartile 1 / median / quartile 3 / maximum 20 / 63 / 104 / 756 / 268107; the shorter of the two exons 1 / 106 / 155 / 239 / 6799; junctions with an exon under 20 bases next to them: 664.

##### `exact_after_shift`, `k15_w5`: 50 junctions

- 37 distinct introns, 49 transcripts, 36 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 23 / 73.25 / 1518 / 7605.5 / 158159.
- The shorter of the two exons: 26 / 101.75 / 159.5 / 343 / 715. With an exon under 20 bases: 0 (0.000%); under 30 bases: 1.
- Genes with the most such junctions: `Dmel_CG3019` 4, `Dmel_CG9492` 4, `Dmel_CG34355` 4, `Dmel_CG42275` 2, `Dmel_CG9035` 2, `Dmel_CG18177` 2, `Dmel_CG14865` 2, `Dmel_CG45930` 2.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 16 / 35,886, `NC_004354.4` 13 / 28,798, `NT_033778.4` 8 / 32,419, `NT_033779.5` 7 / 26,540, `NT_037436.4` 3 / 28,204, `NC_024512.1` 2 / 86, `NW_007931121.1` 1 / 2.
- Rows at the gene, by state: `intron_like` 50.
- `gap_shift` of the rows with the intron: -8: 1, -6: 1, -5: 1, -4: 3, -3: 3, -2: 2, -1: 6, 1: 4, 2: 3, 3: 2, 4: 13, 5: 4, 6: 5, 7: 1, 8: 1.

##### `no_intron_at_gene`, `k15_w5`: 147 junctions

- 82 distinct introns, 147 transcripts, 76 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 48 / 111.5 / 460 / 2114 / 69363.
- The shorter of the two exons: 2 / 6 / 12 / 18 / 6547. With an exon under 20 bases: 126 (85.714%); under 30 bases: 138.
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG4399` 4, `Dmel_CG18102` 4, `Dmel_CG32521` 4.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 51 / 35,886, `NC_004354.4` 38 / 28,798, `NT_037436.4` 23 / 28,204, `NT_033779.5` 18 / 26,540, `NT_033778.4` 13 / 32,419, `NC_004353.4` 4 / 2,791.
- Rows at the gene, by state: `no_intron` 164, `other_gap` 2.

20 examples, spread evenly over the 147 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 2 of 7 | `NC_004354.4` | + | 2018005-2018079 | 75 | 3,663 | 7 | no_intron:2018004-2018007:gap=2:shift=0 |
| `Dmel_CG33181` | `NM_001103440.2` | 2 of 10 | `NC_004354.4` | + | 8509467-8510569 | 1,103 | 11 | 135 | no_intron:8510569-8510570:gap=0:shift=0 |
| `Dmel_CG11727` | `NM_132488.5` | 4 of 8 | `NC_004354.4` | - | 11436793-11437022 | 230 | 115 | 18 | no_intron:11437023-11437022:gap=0:shift=0 |
| `Dmel_CR46473` | `NR_167854.1` | 1 of 1 | `NC_004354.4` | - | 14252816-14253253 | 438 | 5,983 | 36 | no_intron:14252816-14252815:gap=0:shift=0; no_intron:14253002-14253001:gap=0:shift=0 |
| `Dmel_CG9579` | `NM_001169333.2` | 3 of 4 | `NC_004354.4` | - | 20171932-20172040 | 109 | 182 | 3 | no_intron:20172041-20172040:gap=0:shift=0 |
| `Dmel_CG9171` | `NM_001169420.3` | 2 of 7 | `NT_033779.5` | - | 5787985-5799117 | 11,133 | 160 | 20 | no_intron:5799118-5799116:gap=1:shift=0 |
| `Dmel_CG43756` | `NM_164757.2` | 9 of 12 | `NT_033779.5` | - | 7649201-7649303 | 103 | 211 | 12 | no_intron:7649304-7649303:gap=0:shift=0 |
| `Dmel_CG15825` | `NM_001273641.1` | 2 of 4 | `NT_033779.5` | - | 19385706-19385779 | 74 | 13 | 36 | no_intron:19385706-19385705:gap=0:shift=0 |
| `Dmel_CG11895` | `NM_001299362.1` | 6 of 7 | `NT_033778.4` | + | 10718316-10718835 | 520 | 7 | 65 | no_intron:10718835-10718836:gap=0:shift=0 |
| `Dmel_CG13895` | `NM_001274291.1` | 2 of 3 | `NT_037436.4` | - | 707700-707889 | 190 | 114 | 21 | no_intron:707890-707889:gap=0:shift=0 |
| `Dmel_CG8110` | `NM_168245.3` | 8 of 14 | `NT_037436.4` | - | 7930746-7931231 | 486 | 18 | 58 | no_intron:7930746-7930745:gap=0:shift=0 |
| `Dmel_CG10738` | `NM_168547.2` | 8 of 15 | `NT_037436.4` | + | 13462108-13462202 | 95 | 6 | 91 | no_intron:13462202-13462203:gap=0:shift=0 |
| `Dmel_CG32490` | `NM_001170029.2` | 4 of 6 | `NT_033777.3` | + | 4288084-4295128 | 7,045 | 12 | 158 | no_intron:4295128-4295129:gap=0:shift=0 |
| `Dmel_CG2082` | `NM_001170047.1` | 6 of 9 | `NT_033777.3` | - | 5761243-5761645 | 403 | 72 | 6 | no_intron:5761646-5761643:gap=2:shift=0 |
| `Dmel_CG2943` | `NM_141490.2` | 5 of 12 | `NT_033777.3` | - | 7905386-7905690 | 305 | 21 | 335 | no_intron:7905386-7905385:gap=0:shift=0 |
| `Dmel_CG2747` | `NM_001275435.1` | 6 of 7 | `NT_033777.3` | - | 8017461-8018207 | 747 | 3,742 | 21 | no_intron:8018208-8018207:gap=0:shift=0 |
| `Dmel_CR43261` | `NR_048412.2` | 4 of 7 | `NT_033777.3` | - | 16859149-16874308 | 15,160 | 6 | 38 | no_intron:16859149-16859148:gap=0:shift=0 |
| `Dmel_CG5685` | `NM_001300505.1` | 4 of 9 | `NT_033777.3` | + | 21008737-21011266 | 2,530 | 15 | 149 | no_intron:21011264-21011267:gap=2:shift=0 |
| `Dmel_CG33203` | `NM_001144647.3` | 5 of 7 | `NT_033777.3` | - | 28872436-28872519 | 84 | 138 | 9 | no_intron:28872520-28872519:gap=0:shift=0 |
| `Dmel_CG34403` | `NM_001258476.2` | 1 of 13 | `NC_004353.4` | + | 69982-72320 | 2,339 | 656 | 15 | no_intron:69981-69982:gap=0:shift=0 |

##### `intron_elsewhere_in_gene`, `k15_w5`: 37 junctions

- 25 distinct introns, 37 transcripts, 22 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 56 / 618 / 1697 / 8123 / 80361.
- The shorter of the two exons: 5 / 15 / 61 / 200 / 1444. With an exon under 20 bases: 13 (35.135%); under 30 bases: 14.
- Genes with the most such junctions: `Dmel_CG1354` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CG33196` 3, `Dmel_CR46037` 2, `Dmel_CG12787` 2, `Dmel_CG34381` 2, `Dmel_CG5014` 1.
- By sequence (junctions of this outcome / all junctions annotated on it): `NC_004354.4` 20 / 28,798, `NT_033779.5` 10 / 26,540, `NT_033778.4` 2 / 32,419, `NT_033777.3` 2 / 35,886, `NC_024512.1` 2 / 86, `NC_004353.4` 1 / 2,791.
- Rows at the gene, by state: `intron_like` 83.

20 examples, spread evenly over the 37 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001297869.1` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG5014` | `NM_206625.2` | 5 of 7 | `NC_004354.4` | + | 3951901-3952002 | 102 | 72 | 39 | intron_like:3951901-3952003:gap=101:shift=-7 |
| `Dmel_CG33181` | `NM_001103440.2` | 1 of 10 | `NC_004354.4` | + | 8490016-8509455 | 19,440 | 201 | 11 | intron_like:8490015-8510556:gap=20540:shift=0 |
| `Dmel_CG1354` | `NM_132352.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_167201.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_001272460.1` | 1 of 3 | `NC_004354.4` | + | 9779243-9780240 | 998 | 285 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG32580` | `NM_167482.4` | 9 of 13 | `NC_004354.4` | + | 16052390-16052465 | 76 | 2,977 | 969 | intron_like:16054671-16054748:gap=76:shift=0; intron_like:16055526-16055603:gap=76:shift=0; intron_like:16056096-16056173:gap=76:shift=0; intron_like:1605638... |
| `Dmel_CG32521` | `NM_167734.2` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CG32521` | `NM_167736.3` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CR46037` | `NR_167803.1` | 2 of 2 | `NC_004354.4` | + | 21640865-21681408 | 40,544 | 6,500 | 198 | intron_like:21640865-21681409:gap=40543:shift=0 |
| `Dmel_CG33196` | `NM_001273103.1` | 14 of 81 | `NT_033779.5` | - | 4538828-4538912 | 85 | 1,444 | 3,584 | intron_like:4539832-4539746:gap=85:shift=0; intron_like:4537692-4537606:gap=85:shift=0; intron_like:4542272-4542186:gap=85:shift=0; intron_like:4539220-45391... |
| `Dmel_CG33196` | `NM_001258946.1` | 14 of 46 | `NT_033779.5` | - | 4538828-4538912 | 85 | 1,444 | 3,584 | intron_like:4541666-4541580:gap=85:shift=0; intron_like:4539220-4539134:gap=85:shift=0; intron_like:4537692-4537606:gap=85:shift=0; intron_like:4541054-45409... |
| `Dmel_CG12787` | `NM_175967.2` | 1 of 10 | `NT_033779.5` | - | 4926351-4928193 | 1,843 | 200 | 522 | intron_like:4928194-4926346:gap=1847:shift=0 |
| `Dmel_CG34381` | `NM_001103622.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG2637` | `NM_001259179.2` | 7 of 8 | `NT_033779.5` | + | 20740299-20748119 | 7,821 | 1,107 | 1,269 | intron_like:20740300-20748120:gap=7819:shift=9 |
| `Dmel_CG1358` | `NM_136457.6` | 1 of 10 | `NT_033778.4` | - | 7608459-7613608 | 5,150 | 927 | 37 | intron_like:7613609-7608457:gap=5151:shift=0 |
| `Dmel_CG3143` | `NM_001316497.1` | 6 of 10 | `NT_033777.3` | + | 14080464-14080692 | 229 | 225 | 223 | intron_like:14080464-14080693:gap=228:shift=-1 |
| `Dmel_CG32850` | `NM_001272124.1` | 3 of 3 | `NC_004353.4` | + | 320040-328162 | 8,123 | 588 | 3,225 | intron_like:320040-328163:gap=8122:shift=4 |
| `Dmel_CG40440` | `NM_001015502.3` | 5 of 5 | `NC_024512.1` | + | 1804359-1884719 | 80,361 | 335 | 127 | intron_like:1804358-1899640:gap=95281:shift=0 |

##### `other_gap_at_gene`, `k15_w5`: 159 junctions

- 93 distinct introns, 157 transcripts, 79 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 54 / 174 / 521 / 4225 / 69471.
- The shorter of the two exons: 3 / 9 / 15 / 21 / 2977. With an exon under 20 bases: 111 (69.811%); under 30 bases: 122.
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG1338` 5, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG31000` 5, `Dmel_CG18102` 4.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 59 / 35,886, `NC_004354.4` 32 / 28,798, `NT_037436.4` 26 / 28,204, `NT_033779.5` 21 / 26,540, `NT_033778.4` 16 / 32,419, `NC_004353.4` 4 / 2,791, `NC_024512.1` 1 / 86.
- Rows at the gene, by state: `other_gap` 174.

20 examples, spread evenly over the 159 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4376` | `NM_001272235.1` | 9 of 10 | `NC_004354.4` | - | 2026910-2027183 | 274 | 6 | 1,135 | other_gap:2027280-2026909:gap=370:shift=0 |
| `Dmel_CG34408` | `NM_001298147.1` | 11 of 15 | `NC_004354.4` | + | 10226656-10226971 | 316 | 141 | 18 | other_gap:10226655-10227377:gap=721:shift=0 |
| `Dmel_CG18102` | `NM_001169297.2` | 10 of 16 | `NC_004354.4` | + | 15899075-15899443 | 369 | 120 | 12 | other_gap:15899074-15901531:gap=2456:shift=0 |
| `Dmel_CG18000` | `NM_057729.4` | 4 of 7 | `NC_004354.4` | - | 20233444-20234774 | 1,331 | 128 | 21 | other_gap:20234775-20230621:gap=4153:shift=4 |
| `Dmel_CG9171` | `NM_001169420.3` | 3 of 7 | `NT_033779.5` | - | 5771210-5787964 | 16,755 | 20 | 259 | other_gap:5799095-5771209:gap=27885:shift=0 |
| `Dmel_CG6686` | `NM_164977.3` | 1 of 6 | `NT_033779.5` | - | 11987513-11987695 | 183 | 344 | 18 | other_gap:11987696-11987415:gap=280:shift=2 |
| `Dmel_CG15825` | `NM_001169542.2` | 1 of 4 | `NT_033779.5` | - | 19385793-19386086 | 294 | 119 | 13 | other_gap:19386087-19385716:gap=370:shift=3 |
| `Dmel_CR45139` | `NR_125411.1` | 1 of 1 | `NT_033778.4` | + | 3943883-3949321 | 5,439 | 170 | 436 | other_gap:3948053-3949322:gap=1268:shift=0; other_gap:3943882-3945151:gap=1268:shift=0 |
| `Dmel_CG30187` | `NM_166570.4` | 4 of 6 | `NT_033778.4` | - | 22917550-22917633 | 84 | 564 | 16 | other_gap:22917634-22917480:gap=153:shift=0 |
| `Dmel_CG42543` | `NM_001300032.1` | 19 of 23 | `NT_037436.4` | + | 7049577-7050172 | 596 | 27 | 15 | other_gap:7049576-7050551:gap=974:shift=0 |
| `Dmel_CG42268` | `NM_168366.4` | 11 of 12 | `NT_037436.4` | - | 9735681-9735970 | 290 | 22 | 9 | other_gap:9735971-9735298:gap=672:shift=0 |
| `Dmel_CG42637` | `NM_001007095.3` | 4 of 18 | `NT_037436.4` | - | 19726874-19780039 | 53,166 | 240 | 226 | other_gap:19780040-19758288:gap=21751:shift=0 |
| `Dmel_CG14670` | `NM_001275355.1` | 3 of 11 | `NT_033777.3` | + | 5476319-5476540 | 222 | 13 | 1,007 | other_gap:5475816-5476541:gap=724:shift=0 |
| `Dmel_CG31481` | `NM_057321.5` | 3 of 8 | `NT_033777.3` | - | 6711951-6727217 | 15,267 | 15 | 158 | other_gap:6739538-6711950:gap=27587:shift=0 |
| `Dmel_CG11052` | `NM_001260049.1` | 3 of 4 | `NT_033777.3` | - | 8008662-8008775 | 114 | 17 | 110 | other_gap:8008829-8008661:gap=167:shift=0 |
| `Dmel_CR43261` | `NR_074020.1` | 2 of 6 | `NT_033777.3` | - | 16874315-16890071 | 15,757 | 56 | 6 | other_gap:16890072-16859155:gap=30916:shift=0 |
| `Dmel_CR43261` | `NR_074025.1` | 3 of 5 | `NT_033777.3` | - | 16874315-16890071 | 15,757 | 56 | 6 | other_gap:16890072-16859155:gap=30916:shift=0 |
| `Dmel_CG1842` | `NM_079817.3` | 1 of 46 | `NT_033777.3` | + | 28488066-28488192 | 127 | 1,113 | 21 | other_gap:28488065-28488732:gap=666:shift=0 |
| `Dmel_CG31000` | `NM_176603.3` | 2 of 15 | `NT_033777.3` | - | 31979620-31981866 | 2,247 | 60 | 97 | other_gap:31984126-31979619:gap=4506:shift=0 |
| `Dmel_CG45785` | `NM_001111012.3` | 1 of 15 | `NC_024512.1` | + | 337507-350630 | 13,124 | 1,126 | 104 | other_gap:348740-350631:gap=1890:shift=0 |

##### `no_row_at_gene`, `k15_w5`: 353 junctions

- 215 distinct introns, 197 transcripts, 121 genes.
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 20 / 113 / 641 / 2941 / 268107.
- The shorter of the two exons: 1 / 6 / 10 / 15 / 1580. With an exon under 20 bases: 325 (92.068%); under 30 bases: 332.
- Genes with the most such junctions: `Dmel_CG43368` 25, `Dmel_CG10632` 24, `Dmel_CG44099` 22, `Dmel_CG8502` 10, `Dmel_CG42667` 8, `Dmel_CG5627` 8, `Dmel_CG3151` 8, `Dmel_CG7100` 8.
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_037436.4` 90 / 28,204, `NT_033777.3` 77 / 35,886, `NC_004354.4` 71 / 28,798, `NT_033778.4` 49 / 32,419, `NT_033779.5` 40 / 26,540, `NC_004353.4` 24 / 2,791, `NC_024512.1` 1 / 86, `NW_001846712.1` 1 / 1.
- Rows at the gene, by state: `no row` 353.

20 examples, spread evenly over the 353 lines of this outcome in the order of `control.tsv`:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG12598` | `NM_001258541.2` | 1 of 7 | `NC_004354.4` | + | 1774196-1775735 | 1,540 | 471 | 3 | . |
| `Dmel_CR32665` | `NR_047795.2` | 1 of 3 | `NC_004354.4` | + | 11579125-11579385 | 261 | 60 | 14 | . |
| `Dmel_CG43368` | `NM_001258707.2` | 20 of 33 | `NC_004354.4` | - | 11960081-11962019 | 1,939 | 84 | 6 | . |
| `Dmel_CG5627` | `NM_001347809.1` | 19 of 21 | `NC_004354.4` | + | 15106450-15109696 | 3,247 | 9 | 73 | . |
| `Dmel_CG3151` | `NM_057589.3` | 5 of 7 | `NT_033779.5` | + | 2962287-2962585 | 299 | 15 | 280 | . |
| `Dmel_CG4551` | `NM_001038818.1` | 2 of 10 | `NT_033779.5` | - | 14222082-14229531 | 7,450 | 5 | 65 | . |
| `Dmel_CG34212` | `NM_001201937.2` | 1 of 1 | `NT_033778.4` | - | 6050220-6050274 | 55 | 12 | 346 | . |
| `Dmel_CG8502` | `NM_001299416.1` | 4 of 5 | `NT_033778.4` | + | 12388534-12388922 | 389 | 16 | 164 | . |
| `Dmel_CG17818` | `NM_137404.5` | 3 of 6 | `NT_033778.4` | - | 17696937-17697831 | 895 | 89 | 8 | . |
| `Dmel_CG13936` | `NM_139412.2` | 4 of 4 | `NT_037436.4` | - | 1851419-1851484 | 66 | 12 | 147 | . |
| `Dmel_CG18815` | `NM_001274789.1` | 4 of 5 | `NT_037436.4` | + | 11629505-11629580 | 76 | 544 | 18 | . |
| `Dmel_CG10632` | `NM_168503.5` | 5 of 11 | `NT_037436.4` | - | 12544322-12545402 | 1,081 | 3 | 3 | . |
| `Dmel_CG44099` | `NM_001038935.3` | 14 of 16 | `NT_037436.4` | - | 15852698-15858100 | 5,403 | 51 | 3 | . |
| `Dmel_CG9674` | `NM_001275044.1` | 5 of 15 | `NT_037436.4` | - | 16794666-16794836 | 171 | 3 | 167 | . |
| `Dmel_CG2336` | `NM_169148.5` | 2 of 2 | `NT_033777.3` | + | 6581011-6581072 | 62 | 15 | 1,199 | . |
| `Dmel_CG11963` | `NM_001170088.2` | 7 of 9 | `NT_033777.3` | + | 8941317-8941407 | 91 | 3 | 425 | . |
| `Dmel_CG9593` | `NM_142236.2` | 1 of 2 | `NT_033777.3` | + | 15802288-15802339 | 52 | 13 | 430 | . |
| `Dmel_CG43093` | `NM_001260319.1` | 1 of 1 | `NT_033777.3` | - | 22770236-22770292 | 57 | 15 | 461 | . |
| `Dmel_CG42314` | `NM_001201587.2` | 16 of 17 | `NC_004353.4` | - | 337548-342921 | 5,374 | 139 | 12 | . |
| `Dmel_CG40635` | `NM_001110696.2` | 1 of 1 | `NW_001846712.1` | - | 815-868 | 54 | 11 | 253 | . |
