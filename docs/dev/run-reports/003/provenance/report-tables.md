### time and memory

| Step | Command | Wall time | Wall time (s) | Maximum resident set size (GiB) | CPU time (s) | Exit status |
|---|---|---:|---:|---:|---:|---:|
| A.legacy_junction_table | `python legacy_junction_table.py ncbi_dmel.transcriptome.junctions.t...` | 0:00.66 | 1 | 0.03 | 0 | 0 |
| B.hifi_eqx.junction-evidence | `retrodetector junction-evidence --junctions legacy.junctions.tsv --...` | 12:02.05 | 722 | 0.05 | 720 | 0 |
| B.ont_eqx.junction-evidence | `retrodetector junction-evidence --junctions legacy.junctions.tsv --...` | 16:12.68 | 973 | 0.08 | 969 | 0 |
| B.ont_run001.compare_with_legacy | `python compare_with_legacy.py ncbi_dmel.A4xISO1_F1.junctover10.inse...` | 0:03.77 | 4 | 0.16 | 4 | 0 |
| B.ont_run001.junction-evidence | `retrodetector junction-evidence --junctions legacy.junctions.tsv --...` | 5:46.34 | 346 | 0.08 | 344 | 0 |
| C.hifi_eqx.junction_reach | `python junction_reach.py replay/hifi_eqx/hifi_eqx.junction_evidence...` | 3:33.74 | 214 | 1.31 | 208 | 0 |
| C.ont_eqx.junction_reach | `python junction_reach.py replay/ont_eqx/ont_eqx.junction_evidence.t...` | 3:57.63 | 238 | 1.86 | 230 | 0 |
| C.ont_run001.junction_reach | `python junction_reach.py replay/ont_run001/ont_run001.junction_evid...` | 0:40.80 | 41 | 1.33 | 34 | 0 |
| D.hifi_eqx.classify | `python intron_in_reads.py classify legacy.junctions.tsv replay/hifi...` | 2:02.76 | 123 | 0.11 | 3 | 0 |
| D.hifi_eqx.names | `python intron_in_reads.py names legacy.junctions.tsv replay/hifi_eq...` | 0:01.91 | 2 | 0.11 | 2 | 0 |
| D.ont_eqx.classify | `python intron_in_reads.py classify legacy.junctions.tsv replay/ont_...` | 2:17.58 | 138 | 0.14 | 14 | 0 |
| D.ont_eqx.names | `python intron_in_reads.py names legacy.junctions.tsv replay/ont_eqx...` | 0:03.21 | 3 | 0.13 | 3 | 0 |
| D.ont_run001.classify | `python intron_in_reads.py classify legacy.junctions.tsv replay/ont_...` | 2:14.29 | 134 | 0.14 | 15 | 0 |
| D.ont_run001.names | `python intron_in_reads.py names legacy.junctions.tsv replay/ont_run...` | 0:02.95 | 3 | 0.13 | 3 | 0 |
| E.compare_presets | `python compare_presets.py reach/ont_eqx.junctions.tsv reach/hifi_eq...` | 0:00.95 | 1 | 0.02 | 0 | 0 |
| E.map-hifi.index | `minimap2 -x map-hifi -d tx.map-hifi.mmi ncbi_dmel.multiexontranscri...` | 0:01.99 | 2 | 0.34 | 3 | 0 |
| E.map-hifi.map | `minimap2 -x map-hifi --eqx --sam-hit-only -P -t 31 -a tx.map-hifi.m...` | 20:32.22 | 1232 | 11.37 | 19141 | 0 |
| E.map-ont.index | `minimap2 -x map-ont -d tx.map-ont.mmi ncbi_dmel.multiexontranscript...` | 0:02.46 | 2 | 0.53 | 3 | 0 |
| E.map-ont.map | `minimap2 -x map-ont --eqx --sam-hit-only -P -t 31 -a tx.map-ont.mmi...` | 23:31.28 | 1411 | 7.43 | 25941 | 0 |
| E.ont_eqx.compare_with_legacy | `python compare_with_legacy.py ncbi_dmel.A4xISO1_F1.junctover10.inse...` | 0:04.02 | 4 | 0.16 | 4 | 0 |
| F.load_junctions | `python -c` | 0:18.58 | 19 | 0.95 | 18 | 0 |
| X.hits | `python extra_loss.py hits replay/ont_eqx/ont_eqx.junction_evidence....` | 1:49.73 | 110 | 0.09 | 107 | 0 |
| X.identity | `python extra_loss.py identity replay/ont_eqx/ont_eqx.junction_evide...` | 1:31.97 | 92 | 0.18 | 83 | 0 |
| X.summarize | `python extra_loss.py summarize reach/ont_eqx.junctions.tsv reach/hi...` | 0:04.76 | 5 | 0.13 | 4 | 0 |

### reach, ont_run001

supporting records 532,079, CIGAR strings read 532,079

| Group | Junctions with support | Called junctions | Median reach of 15 or less | Still called when only reach over 15 counts | over 20 | over 30 | over 50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `parent_only` | 1,245 | 952 | 598 | 354 | 258 | 230 | 219 |
| `distant` | 566 | 542 | 14 | 530 | 522 | 495 | 479 |
| `none` | 1,385 | 7 | 0 | 7 | 7 | 7 | 7 |

### reach, ont_eqx

supporting records 532,079, CIGAR strings read 532,079

| Group | Junctions with support | Called junctions | Median reach of 15 or less | Still called when only reach over 15 counts | over 20 | over 30 | over 50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `parent_only` | 1,245 | 952 | 598 | 354 | 258 | 230 | 219 |
| `distant` | 566 | 542 | 14 | 530 | 522 | 495 | 479 |
| `none` | 1,385 | 7 | 0 | 7 | 7 | 7 | 7 |

### reach, hifi_eqx

supporting records 334,671, CIGAR strings read 334,671

| Group | Junctions with support | Called junctions | Median reach of 15 or less | Still called when only reach over 15 counts | over 20 | over 30 | over 50 |
|---|---:|---:|---:|---:|---:|---:|---:|
| `parent_only` | 198 | 103 | 2 | 101 | 101 | 101 | 99 |
| `distant` | 158 | 146 | 4 | 142 | 136 | 131 | 126 |
| `none` | 288 | 4 | 1 | 3 | 2 | 2 | 2 |

### introns, ont_run001

chosen_reads 53,748; chosen_reads_with_a_mapped_genome_record 53,747 (1 without, 0.0019%); genome_records_of_chosen_reads 70,238; junctions 1,501

read_junction_pairs: intron_present 85,513, intron_deleted 3,822, conflicting 1,115, unclear 432, mapped_elsewhere 88,765, no_genome_alignment 2

| Group and median reach | Junctions | `intron_present` | `intron_deleted` | `conflicting` | `unclear` | `mapped_elsewhere` | `no_genome_alignment` | `none` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| distant, median reach 15 or less | 14 | 2 | 0 | 0 | 0 | 12 | 0 | 0 |
| distant, median reach over 15 | 528 | 8 | 0 | 2 | 0 | 516 | 0 | 2 |
| none, median reach over 15 | 7 | 4 | 0 | 0 | 0 | 3 | 0 | 0 |
| parent_only, median reach 15 or less | 598 | 592 | 0 | 0 | 0 | 6 | 0 | 0 |
| parent_only, median reach over 15 | 354 | 261 | 45 | 8 | 1 | 37 | 0 | 2 |
| all (`junctions_by_majority`) | 1,501 | 867 | 45 | 10 | 1 | 574 | 0 | 4 |

### introns, ont_eqx

chosen_reads 53,748; chosen_reads_with_a_mapped_genome_record 53,747 (1 without, 0.0019%); genome_records_of_chosen_reads 70,238; junctions 1,501

read_junction_pairs: intron_present 85,513, intron_deleted 3,822, conflicting 1,115, unclear 432, mapped_elsewhere 88,765, no_genome_alignment 2

| Group and median reach | Junctions | `intron_present` | `intron_deleted` | `conflicting` | `unclear` | `mapped_elsewhere` | `no_genome_alignment` | `none` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| distant, median reach 15 or less | 14 | 2 | 0 | 0 | 0 | 12 | 0 | 0 |
| distant, median reach over 15 | 528 | 8 | 0 | 2 | 0 | 516 | 0 | 2 |
| none, median reach over 15 | 7 | 4 | 0 | 0 | 0 | 3 | 0 | 0 |
| parent_only, median reach 15 or less | 598 | 592 | 0 | 0 | 0 | 6 | 0 | 0 |
| parent_only, median reach over 15 | 354 | 261 | 45 | 8 | 1 | 37 | 0 | 2 |
| all (`junctions_by_majority`) | 1,501 | 867 | 45 | 10 | 1 | 574 | 0 | 4 |

### introns, hifi_eqx

chosen_reads 7,029; chosen_reads_with_a_mapped_genome_record 7,029 (0 without, 0.0000%); genome_records_of_chosen_reads 9,787; junctions 253

read_junction_pairs: intron_present 6,354, intron_deleted 3,526, conflicting 512, unclear 375, mapped_elsewhere 22,184, no_genome_alignment 0

| Group and median reach | Junctions | `intron_present` | `intron_deleted` | `conflicting` | `unclear` | `mapped_elsewhere` | `no_genome_alignment` | `none` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| distant, median reach 15 or less | 4 | 0 | 0 | 0 | 0 | 4 | 0 | 0 |
| distant, median reach over 15 | 142 | 6 | 0 | 0 | 0 | 136 | 0 | 0 |
| none, median reach 15 or less | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| none, median reach over 15 | 3 | 2 | 0 | 0 | 0 | 1 | 0 | 0 |
| parent_only, median reach 15 or less | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 |
| parent_only, median reach over 15 | 101 | 42 | 44 | 2 | 1 | 7 | 0 | 5 |
| all (`junctions_by_majority`) | 253 | 53 | 44 | 2 | 1 | 148 | 0 | 5 |

### parent_only with median reach over 15, examples by majority class, ont_run001

354 junctions. Up to 10 per class, spread evenly over the junctions of the class in file order.

| Majority | Gene | Transcript | Junction | Intron | Molecules | Median reach | Reads examined | present | deleted | conflicting | unclear | elsewhere | no genome alignment |
|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `intron_present` | `CG1674` | `NM_001169350.2_34980` | 8 | `NC_004353.4:242680-243169` | 100 | 19 | 100 | 100 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG46504` | `NM_001414115.1_5916` | 1 | `NC_004354.4:22148149-22148221` | 61 | 360 | 61 | 53 | 0 | 0 | 0 | 8 | 0 |
| `intron_present` | `CG45263` | `NM_001260060.2_28003` | 10 | `NT_033777.3:8393490-8394894` | 37 | 23 | 37 | 37 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG11466` | `NM_141932.3_29258` | 3 | `NT_033777.3:12403594-12403650` | 95 | 254 | 95 | 69 | 0 | 0 | 0 | 26 | 0 |
| `intron_present` | `CG18741` | `NM_170420.2_34156` | 1 | `NT_033777.3:29659394-29659791` | 174 | 28 | 174 | 174 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG3292` | `NM_137809.2_18760` | 3 | `NT_033778.4:22203920-22203984` | 214 | 161 | 200 | 168 | 0 | 0 | 0 | 32 | 0 |
| `intron_present` | `CG32975` | `NM_001259098.3_10590` | 4 | `NT_033779.5:14062622-14068866` | 135 | 18 | 135 | 135 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG10043` | `NM_001273693.1_12115` | 6 | `NT_033779.5:20360434-20360563` | 98 | 1668 | 98 | 98 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG42330` | `NM_001043131.3_22359` | 21 | `NT_037436.4:8275668-8275986` | 32 | 16 | 32 | 30 | 0 | 0 | 2 | 0 | 0 |
| `intron_present` | `CG42318` | `NM_206343.5_23613` | 1 | `NT_037436.4:12264911-12266654` | 89 | 25 | 89 | 89 | 0 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG33931` | `NM_001031907.2_5491` | 1 | `NC_004354.4:19744682-19744754` | 16 | 202 | 16 | 0 | 16 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG3019` | `NM_001258529.2_284` | 1 | `NC_004354.4:1033402-1040981` | 75 | 86 | 75 | 0 | 64 | 0 | 11 | 0 | 0 |
| `intron_deleted` | `CG2221` | `NM_001316627.1_2671` | 7 | `NC_004354.4:10348855-10356366` | 68 | 175 | 68 | 0 | 52 | 0 | 0 | 16 | 0 |
| `intron_deleted` | `CG32594` | `NM_167424.2_3889` | 6 | `NC_004354.4:15034141-15041615` | 103 | 445 | 103 | 2 | 92 | 0 | 0 | 9 | 0 |
| `intron_deleted` | `CG1867` | `NM_079816.4_33880` | 2 | `NT_033777.3:28352793-28352844` | 79 | 496 | 79 | 0 | 79 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG40196` | `NM_001170411.1_12844` | 2 | `NT_033778.4:1516662-1521331` | 376 | 189 | 200 | 24 | 146 | 11 | 17 | 2 | 0 |
| `intron_deleted` | `CG33196` | `NM_001258947.3_7473` | 15 | `NT_033779.5:4540357-4540441` | 125 | 3760 | 125 | 49 | 71 | 1 | 0 | 4 | 0 |
| `intron_deleted` | `CG33196` | `NM_001273106.1_7479` | 13 | `NT_033779.5:4540357-4540441` | 125 | 3760 | 125 | 49 | 71 | 1 | 0 | 4 | 0 |
| `intron_deleted` | `CG33196` | `NM_001273113.1_7486` | 13 | `NT_033779.5:4540357-4540441` | 126 | 3744.5 | 126 | 50 | 71 | 1 | 0 | 4 | 0 |
| `intron_deleted` | `CG4760` | `NM_168320.2_22666` | 1 | `NT_037436.4:9130609-9134316` | 93 | 89 | 93 | 0 | 88 | 0 | 5 | 0 | 0 |
| `conflicting` | `CG12047` | `NM_001272616.1_3763` | 6 | `NC_004354.4:14252876-14253061` | 166 | 3626 | 166 | 77 | 0 | 86 | 0 | 3 | 0 |
| `conflicting` | `CG33497` | `NM_001298551.2_5584` | 4 | `NC_004354.4:20182692-20182758` | 33 | 924 | 33 | 3 | 0 | 28 | 0 | 2 | 0 |
| `conflicting` | `CG33497` | `NM_001298552.2_5583` | 4 | `NC_004354.4:20182692-20182758` | 33 | 924 | 33 | 3 | 0 | 28 | 0 | 2 | 0 |
| `conflicting` | `CG32823` | `NM_001298553.2_5587` | 4 | `NC_004354.4:20190416-20190482` | 33 | 815 | 33 | 6 | 0 | 18 | 0 | 9 | 0 |
| `conflicting` | `CG32823` | `NM_001298554.2_5588` | 4 | `NC_004354.4:20190416-20190482` | 33 | 579 | 33 | 6 | 0 | 18 | 0 | 9 | 0 |
| `conflicting` | `CG32823` | `NM_167693.4_5586` | 4 | `NC_004354.4:20190416-20190482` | 33 | 924 | 33 | 6 | 0 | 18 | 0 | 9 | 0 |
| `conflicting` | `CG33497` | `NM_206793.2_5585` | 4 | `NC_004354.4:20182692-20182758` | 33 | 580 | 33 | 3 | 0 | 28 | 0 | 2 | 0 |
| `conflicting` | `CG42708` | `NM_001169659.1_15461` | 5 | `NT_033778.4:12671487-12671534` | 97 | 412 | 97 | 4 | 0 | 90 | 2 | 1 | 0 |
| `unclear` | `CG1867` | `NM_079816.4_33880` | 1 | `NT_033777.3:28352552-28352606` | 79 | 310 | 79 | 0 | 0 | 0 | 79 | 0 | 0 |
| `mapped_elsewhere` | `CG32506` | `NM_001298565.1_5657` | 2 | `NC_004354.4:20461597-20461650` | 190 | 442 | 190 | 18 | 0 | 0 | 0 | 172 | 0 |
| `mapped_elsewhere` | `CG32580` | `NM_167482.4_4308` | 3 | `NC_004354.4:16015692-16016482` | 642 | 2499 | 200 | 63 | 5 | 30 | 0 | 102 | 0 |
| `mapped_elsewhere` | `CG32580` | `NM_167482.4_4308` | 7 | `NC_004354.4:16034044-16034095` | 601 | 6982 | 200 | 83 | 6 | 7 | 0 | 104 | 0 |
| `mapped_elsewhere` | `CG31445` | `NM_001276135.1_34097` | 4 | `NT_033777.3:29242184-29242236` | 37 | 828 | 37 | 12 | 0 | 0 | 0 | 25 | 0 |
| `mapped_elsewhere` | `CG6834` | `NM_141847.3_29017` | 2 | `NT_033777.3:11686854-11686910` | 16 | 421 | 16 | 4 | 0 | 0 | 0 | 12 | 0 |
| `mapped_elsewhere` | `CG31445` | `NM_143432.3_34098` | 4 | `NT_033777.3:29242184-29242236` | 45 | 828 | 45 | 20 | 0 | 0 | 0 | 25 | 0 |
| `mapped_elsewhere` | `CG32473` | `NM_169504.3_29490` | 4 | `NT_033777.3:13311109-13311173` | 16 | 367 | 16 | 1 | 0 | 0 | 0 | 15 | 0 |
| `mapped_elsewhere` | `CG11956` | `NM_170405.2_34100` | 5 | `NT_033777.3:29246725-29246783` | 151 | 1014 | 151 | 71 | 0 | 0 | 0 | 80 | 0 |
| `mapped_elsewhere` | `CG3264` | `NM_001299780.1_18762` | 2 | `NT_033778.4:22209505-22209562` | 43 | 292 | 43 | 5 | 0 | 0 | 0 | 38 | 0 |
| `mapped_elsewhere` | `CG17759` | `NM_165920.3_15422` | 4 | `NT_033778.4:12616942-12617071` | 46 | 334 | 46 | 11 | 0 | 0 | 0 | 35 | 0 |
| `none` | `CG32602` | `NM_001382061.1_3773` | 1 | `NC_004354.4:14281416-14281530` | 162 | 3681 | 162 | 51 | 20 | 60 | 0 | 31 | 0 |
| `none` | `CG32602` | `NM_001382061.1_3773` | 3 | `NC_004354.4:14283932-14284004` | 168 | 3901 | 168 | 45 | 26 | 67 | 0 | 30 | 0 |

Genes per class: intron_present 115, intron_deleted 21, conflicting 4, unclear 1, mapped_elsewhere 12, none 1

### parent_only with median reach over 15, examples by majority class, ont_eqx

354 junctions. Up to 10 per class, spread evenly over the junctions of the class in file order.

| Majority | Gene | Transcript | Junction | Intron | Molecules | Median reach | Reads examined | present | deleted | conflicting | unclear | elsewhere | no genome alignment |
|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `intron_present` | `CG1674` | `NM_001169350.2_34980` | 8 | `NC_004353.4:242680-243169` | 100 | 19 | 100 | 100 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG46504` | `NM_001414115.1_5916` | 1 | `NC_004354.4:22148149-22148221` | 61 | 360 | 61 | 53 | 0 | 0 | 0 | 8 | 0 |
| `intron_present` | `CG45263` | `NM_001260060.2_28003` | 10 | `NT_033777.3:8393490-8394894` | 37 | 23 | 37 | 37 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG11466` | `NM_141932.3_29258` | 3 | `NT_033777.3:12403594-12403650` | 95 | 254 | 95 | 69 | 0 | 0 | 0 | 26 | 0 |
| `intron_present` | `CG18741` | `NM_170420.2_34156` | 1 | `NT_033777.3:29659394-29659791` | 174 | 28 | 174 | 174 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG3292` | `NM_137809.2_18760` | 3 | `NT_033778.4:22203920-22203984` | 214 | 161 | 200 | 168 | 0 | 0 | 0 | 32 | 0 |
| `intron_present` | `CG32975` | `NM_001259098.3_10590` | 4 | `NT_033779.5:14062622-14068866` | 135 | 18 | 135 | 135 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG10043` | `NM_001273693.1_12115` | 6 | `NT_033779.5:20360434-20360563` | 98 | 1668 | 98 | 98 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG42330` | `NM_001043131.3_22359` | 21 | `NT_037436.4:8275668-8275986` | 32 | 16 | 32 | 30 | 0 | 0 | 2 | 0 | 0 |
| `intron_present` | `CG42318` | `NM_206343.5_23613` | 1 | `NT_037436.4:12264911-12266654` | 89 | 25 | 89 | 89 | 0 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG33931` | `NM_001031907.2_5491` | 1 | `NC_004354.4:19744682-19744754` | 16 | 202 | 16 | 0 | 16 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG3019` | `NM_001258529.2_284` | 1 | `NC_004354.4:1033402-1040981` | 75 | 86 | 75 | 0 | 64 | 0 | 11 | 0 | 0 |
| `intron_deleted` | `CG2221` | `NM_001316627.1_2671` | 7 | `NC_004354.4:10348855-10356366` | 68 | 175 | 68 | 0 | 52 | 0 | 0 | 16 | 0 |
| `intron_deleted` | `CG32594` | `NM_167424.2_3889` | 6 | `NC_004354.4:15034141-15041615` | 103 | 445 | 103 | 2 | 92 | 0 | 0 | 9 | 0 |
| `intron_deleted` | `CG1867` | `NM_079816.4_33880` | 2 | `NT_033777.3:28352793-28352844` | 79 | 496 | 79 | 0 | 79 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG40196` | `NM_001170411.1_12844` | 2 | `NT_033778.4:1516662-1521331` | 376 | 189 | 200 | 24 | 146 | 11 | 17 | 2 | 0 |
| `intron_deleted` | `CG33196` | `NM_001258947.3_7473` | 15 | `NT_033779.5:4540357-4540441` | 125 | 3760 | 125 | 49 | 71 | 1 | 0 | 4 | 0 |
| `intron_deleted` | `CG33196` | `NM_001273106.1_7479` | 13 | `NT_033779.5:4540357-4540441` | 125 | 3760 | 125 | 49 | 71 | 1 | 0 | 4 | 0 |
| `intron_deleted` | `CG33196` | `NM_001273113.1_7486` | 13 | `NT_033779.5:4540357-4540441` | 126 | 3744.5 | 126 | 50 | 71 | 1 | 0 | 4 | 0 |
| `intron_deleted` | `CG4760` | `NM_168320.2_22666` | 1 | `NT_037436.4:9130609-9134316` | 93 | 89 | 93 | 0 | 88 | 0 | 5 | 0 | 0 |
| `conflicting` | `CG12047` | `NM_001272616.1_3763` | 6 | `NC_004354.4:14252876-14253061` | 166 | 3626 | 166 | 77 | 0 | 86 | 0 | 3 | 0 |
| `conflicting` | `CG33497` | `NM_001298551.2_5584` | 4 | `NC_004354.4:20182692-20182758` | 33 | 924 | 33 | 3 | 0 | 28 | 0 | 2 | 0 |
| `conflicting` | `CG33497` | `NM_001298552.2_5583` | 4 | `NC_004354.4:20182692-20182758` | 33 | 924 | 33 | 3 | 0 | 28 | 0 | 2 | 0 |
| `conflicting` | `CG32823` | `NM_001298553.2_5587` | 4 | `NC_004354.4:20190416-20190482` | 33 | 815 | 33 | 6 | 0 | 18 | 0 | 9 | 0 |
| `conflicting` | `CG32823` | `NM_001298554.2_5588` | 4 | `NC_004354.4:20190416-20190482` | 33 | 579 | 33 | 6 | 0 | 18 | 0 | 9 | 0 |
| `conflicting` | `CG32823` | `NM_167693.4_5586` | 4 | `NC_004354.4:20190416-20190482` | 33 | 924 | 33 | 6 | 0 | 18 | 0 | 9 | 0 |
| `conflicting` | `CG33497` | `NM_206793.2_5585` | 4 | `NC_004354.4:20182692-20182758` | 33 | 580 | 33 | 3 | 0 | 28 | 0 | 2 | 0 |
| `conflicting` | `CG42708` | `NM_001169659.1_15461` | 5 | `NT_033778.4:12671487-12671534` | 97 | 412 | 97 | 4 | 0 | 90 | 2 | 1 | 0 |
| `unclear` | `CG1867` | `NM_079816.4_33880` | 1 | `NT_033777.3:28352552-28352606` | 79 | 310 | 79 | 0 | 0 | 0 | 79 | 0 | 0 |
| `mapped_elsewhere` | `CG32506` | `NM_001298565.1_5657` | 2 | `NC_004354.4:20461597-20461650` | 190 | 442 | 190 | 18 | 0 | 0 | 0 | 172 | 0 |
| `mapped_elsewhere` | `CG32580` | `NM_167482.4_4308` | 3 | `NC_004354.4:16015692-16016482` | 642 | 2499 | 200 | 63 | 5 | 30 | 0 | 102 | 0 |
| `mapped_elsewhere` | `CG32580` | `NM_167482.4_4308` | 7 | `NC_004354.4:16034044-16034095` | 601 | 6982 | 200 | 83 | 6 | 7 | 0 | 104 | 0 |
| `mapped_elsewhere` | `CG31445` | `NM_001276135.1_34097` | 4 | `NT_033777.3:29242184-29242236` | 37 | 828 | 37 | 12 | 0 | 0 | 0 | 25 | 0 |
| `mapped_elsewhere` | `CG6834` | `NM_141847.3_29017` | 2 | `NT_033777.3:11686854-11686910` | 16 | 421 | 16 | 4 | 0 | 0 | 0 | 12 | 0 |
| `mapped_elsewhere` | `CG31445` | `NM_143432.3_34098` | 4 | `NT_033777.3:29242184-29242236` | 45 | 828 | 45 | 20 | 0 | 0 | 0 | 25 | 0 |
| `mapped_elsewhere` | `CG32473` | `NM_169504.3_29490` | 4 | `NT_033777.3:13311109-13311173` | 16 | 367 | 16 | 1 | 0 | 0 | 0 | 15 | 0 |
| `mapped_elsewhere` | `CG11956` | `NM_170405.2_34100` | 5 | `NT_033777.3:29246725-29246783` | 151 | 1014 | 151 | 71 | 0 | 0 | 0 | 80 | 0 |
| `mapped_elsewhere` | `CG3264` | `NM_001299780.1_18762` | 2 | `NT_033778.4:22209505-22209562` | 43 | 292 | 43 | 5 | 0 | 0 | 0 | 38 | 0 |
| `mapped_elsewhere` | `CG17759` | `NM_165920.3_15422` | 4 | `NT_033778.4:12616942-12617071` | 46 | 334 | 46 | 11 | 0 | 0 | 0 | 35 | 0 |
| `none` | `CG32602` | `NM_001382061.1_3773` | 1 | `NC_004354.4:14281416-14281530` | 162 | 3681 | 162 | 51 | 20 | 60 | 0 | 31 | 0 |
| `none` | `CG32602` | `NM_001382061.1_3773` | 3 | `NC_004354.4:14283932-14284004` | 168 | 3901 | 168 | 45 | 26 | 67 | 0 | 30 | 0 |

Genes per class: intron_present 115, intron_deleted 21, conflicting 4, unclear 1, mapped_elsewhere 12, none 1

### parent_only with median reach over 15, examples by majority class, hifi_eqx

101 junctions. Up to 10 per class, spread evenly over the junctions of the class in file order.

| Majority | Gene | Transcript | Junction | Intron | Molecules | Median reach | Reads examined | present | deleted | conflicting | unclear | elsewhere | no genome alignment |
|---|---|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `intron_present` | `CG32744` | `NM_001298008.1_1600` | 1 | `NC_004354.4:6278754-6279135` | 19 | 254 | 19 | 15 | 0 | 0 | 0 | 4 | 0 |
| `intron_present` | `CG46506` | `NM_001414117.1_5918` | 1 | `NC_004354.4:22158247-22158319` | 62 | 360 | 62 | 60 | 0 | 0 | 0 | 2 | 0 |
| `intron_present` | `CG3869` | `NM_132092.3_1634` | 5 | `NC_004354.4:6368344-6368525` | 163 | 1176 | 163 | 163 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG10240` | `NM_001299502.1_16195` | 1 | `NT_033778.4:14871530-14871637` | 89 | 164 | 89 | 89 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `CG33196` | `NM_001258947.3_7473` | 17 | `NT_033779.5:4534975-4535243` | 126 | 1404 | 126 | 118 | 0 | 0 | 0 | 8 | 0 |
| `intron_present` | `CG33196` | `NM_001273103.1_7480` | 14 | `NT_033779.5:4538828-4538912` | 147 | 4518 | 147 | 142 | 4 | 0 | 0 | 1 | 0 |
| `intron_present` | `CG33196` | `NM_001273106.1_7479` | 14 | `NT_033779.5:4538828-4538912` | 147 | 4657 | 147 | 142 | 4 | 0 | 0 | 1 | 0 |
| `intron_present` | `CG33196` | `NM_001273108.1_7476` | 13 | `NT_033779.5:4534975-4535243` | 124 | 1404 | 124 | 116 | 0 | 0 | 0 | 8 | 0 |
| `intron_present` | `CG33196` | `NM_001273110.1_7474` | 16 | `NT_033779.5:4534975-4535243` | 124 | 1404 | 124 | 116 | 0 | 0 | 0 | 8 | 0 |
| `intron_present` | `CG32264` | `NM_168039.3_21120` | 1 | `NT_037436.4:3743773-3745827` | 74 | 757 | 74 | 74 | 0 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG33931` | `NM_001031907.2_5491` | 1 | `NC_004354.4:19744682-19744754` | 16 | 202 | 16 | 0 | 16 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG3019` | `NM_001258529.2_284` | 1 | `NC_004354.4:1033402-1040981` | 73 | 86 | 73 | 0 | 63 | 0 | 10 | 0 | 0 |
| `intron_deleted` | `CG2221` | `NM_001316627.1_2671` | 7 | `NC_004354.4:10348855-10356366` | 68 | 175 | 68 | 0 | 52 | 0 | 0 | 16 | 0 |
| `intron_deleted` | `CG42274` | `NM_133124.4_5219` | 7 | `NC_004354.4:19136606-19143472` | 91 | 499 | 91 | 0 | 82 | 0 | 9 | 0 | 0 |
| `intron_deleted` | `CG1867` | `NM_079816.4_33880` | 2 | `NT_033777.3:28352793-28352844` | 79 | 496 | 79 | 0 | 79 | 0 | 0 | 0 | 0 |
| `intron_deleted` | `CG17632` | `NM_001299840.1_19188` | 3 | `NT_033778.4:23529627-23537148` | 100 | 1207 | 100 | 0 | 95 | 0 | 4 | 1 | 0 |
| `intron_deleted` | `CG33196` | `NM_001273101.1_7482` | 14 | `NT_033779.5:4540357-4540441` | 69 | 4444 | 69 | 14 | 52 | 1 | 0 | 2 | 0 |
| `intron_deleted` | `CG33196` | `NM_001273106.1_7479` | 13 | `NT_033779.5:4540357-4540441` | 69 | 4444 | 69 | 12 | 54 | 1 | 0 | 2 | 0 |
| `intron_deleted` | `CG33196` | `NM_001273113.1_7486` | 13 | `NT_033779.5:4540357-4540441` | 69 | 4444 | 69 | 12 | 54 | 1 | 0 | 2 | 0 |
| `intron_deleted` | `CG4760` | `NM_168320.2_22666` | 1 | `NT_037436.4:9130609-9134316` | 93 | 89 | 93 | 0 | 88 | 0 | 5 | 0 | 0 |
| `conflicting` | `CG12047` | `NM_001272616.1_3763` | 6 | `NC_004354.4:14252876-14253061` | 163 | 3626 | 163 | 77 | 0 | 86 | 0 | 0 | 0 |
| `conflicting` | `CG42708` | `NM_001169659.1_15461` | 5 | `NT_033778.4:12671487-12671534` | 96 | 412 | 96 | 3 | 0 | 90 | 2 | 1 | 0 |
| `unclear` | `CG1867` | `NM_079816.4_33880` | 1 | `NT_033777.3:28352552-28352606` | 79 | 310 | 79 | 0 | 0 | 0 | 79 | 0 | 0 |
| `mapped_elsewhere` | `CG32506` | `NM_001298565.1_5657` | 6 | `NC_004354.4:20464239-20464793` | 177 | 48 | 177 | 13 | 0 | 0 | 1 | 163 | 0 |
| `mapped_elsewhere` | `CG32506` | `NM_134551.7_5658` | 6 | `NC_004354.4:20464239-20464793` | 177 | 48 | 177 | 13 | 0 | 0 | 1 | 163 | 0 |
| `mapped_elsewhere` | `CG32580` | `NM_167482.4_4308` | 4 | `NC_004354.4:16019348-16019639` | 618 | 5341 | 200 | 47 | 11 | 39 | 0 | 103 | 0 |
| `mapped_elsewhere` | `CG32580` | `NM_167482.4_4308` | 5 | `NC_004354.4:16030134-16030304` | 619 | 6436 | 200 | 58 | 25 | 11 | 0 | 106 | 0 |
| `mapped_elsewhere` | `CG32580` | `NM_167482.4_4308` | 8 | `NC_004354.4:16048677-16049412` | 602 | 4231 | 200 | 56 | 0 | 19 | 0 | 125 | 0 |
| `mapped_elsewhere` | `CG32580` | `NM_167482.4_4308` | 10 | `NC_004354.4:16053435-16053607` | 552 | 3888 | 200 | 79 | 1 | 3 | 0 | 117 | 0 |
| `mapped_elsewhere` | `CG9468` | `NM_135409.3_8999` | 4 | `NT_033779.5:8778913-8778976` | 35 | 654 | 35 | 1 | 0 | 0 | 0 | 34 | 0 |
| `none` | `CG32602` | `NM_001382061.1_3773` | 1 | `NC_004354.4:14281416-14281530` | 159 | 3681 | 159 | 51 | 20 | 60 | 0 | 28 | 0 |
| `none` | `CG32602` | `NM_001382061.1_3773` | 3 | `NC_004354.4:14283932-14284004` | 167 | 3897 | 167 | 45 | 26 | 67 | 0 | 29 | 0 |
| `none` | `CG32580` | `NM_167482.4_4308` | 3 | `NC_004354.4:16015692-16016482` | 630 | 2476 | 200 | 64 | 5 | 31 | 0 | 100 | 0 |
| `none` | `CG32580` | `NM_167482.4_4308` | 6 | `NC_004354.4:16031425-16031489` | 493 | 7177 | 200 | 47 | 54 | 17 | 0 | 82 | 0 |
| `none` | `CG32580` | `NM_167482.4_4308` | 7 | `NC_004354.4:16034044-16034095` | 588 | 4647 | 200 | 87 | 6 | 8 | 0 | 99 | 0 |

Genes per class: intron_present 17, intron_deleted 20, conflicting 2, unclear 1, mapped_elsewhere 3, none 2

### presets/ont_vs_hifi.json

```json
{
  "runs": {
    "ont_eqx": {
      "junctions_with_support": 3196,
      "called_junctions": 1501,
      "genes_with_a_called_junction": 462
    },
    "hifi_eqx": {
      "junctions_with_support": 644,
      "called_junctions": 253,
      "genes_with_a_called_junction": 82
    }
  },
  "by_group": {
    "distant": {
      "called_in_ont_eqx": 542,
      "of_those_called_in_hifi_eqx": 146,
      "of_those_with_support_but_not_called_in_hifi_eqx": 12,
      "of_those_without_support_in_hifi_eqx": 384,
      "called_in_hifi_eqx_and_not_in_ont_eqx": 0
    },
    "none": {
      "called_in_ont_eqx": 7,
      "of_those_called_in_hifi_eqx": 0,
      "of_those_with_support_but_not_called_in_hifi_eqx": 0,
      "of_those_without_support_in_hifi_eqx": 7,
      "called_in_hifi_eqx_and_not_in_ont_eqx": 4
    },
    "parent_only": {
      "called_in_ont_eqx": 952,
      "of_those_called_in_hifi_eqx": 103,
      "of_those_with_support_but_not_called_in_hifi_eqx": 43,
      "of_those_without_support_in_hifi_eqx": 806,
      "called_in_hifi_eqx_and_not_in_ont_eqx": 0
    }
  },
  "genes_of_the_final_table": {
    "genes": 96,
    "with_a_called_junction_in_ont_eqx": 96,
    "with_a_called_junction_in_hifi_eqx": 20
  }
}
```

`lost.tsv`: 1252 junctions; by group: distant 396, none 7, parent_only 849

`gained.tsv`: 4 junctions; by group: none 4

### distant junctions lost with map-hifi: 396

Up to 10, spread evenly over the list in file order.

| Gene | Transcript | Junction | Molecules `ont_eqx` | Median reach `ont_eqx` | Molecules `hifi_eqx` | Called `hifi_eqx` | Median reach `hifi_eqx` |
|---|---|---:|---:|---:|---:|---|---:|
| `CG1651` | `NM_001169348.2_34923` | 1 | 197 | 10 | . | . | . |
| `CG2151` | `NM_001382047.1_2133` | 2 | 163 | 342 | . | . | . |
| `CG14213` | `NM_134491.4_5430` | 4 | 201 | 210 | . | . | . |
| `CG1455` | `NM_001260448.2_34642` | 7 | 236 | 476.0 | . | . | . |
| `CG1455` | `NM_079861.4_34641` | 6 | 235 | 648 | . | . | . |
| `CG1709` | `NM_170393.3_34042` | 4 | 140 | 291.0 | . | . | . |
| `CG11217` | `NM_001259263.2_13659` | 3 | 143 | 167 | . | . | . |
| `CG15113` | `NM_079065.6_17650` | 8 | 168 | 45.0 | . | . | . |
| `CG9244` | `NM_001299190.1_12389` | 2 | 193 | 687 | . | . | . |
| `CG4118` | `NM_168674.4_24740` | 6 | 461 | 311 | . | . | . |

Molecules with `hifi_eqx` among the lost distant junctions: 1: 3, 2: 1, 4: 8, no support: 384

### edits in the short stretch, called junctions with median reach of 15 or less, ont_eqx

`median_mismatches`

| Group | Junctions | 0 | 0.5 to 1 | 1.5 to 2 | 2.5 to 3 | 3.5 to 5 | over 5 | Minimum | Quartile 1 | Median | Quartile 3 | Maximum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_only` | 598 | 106 | 263 | 142 | 83 | 4 | 0 | 0 | 1 | 1 | 2 | 4 |
| `distant` | 14 | 4 | 1 | 7 | 2 | 0 | 0 | 0 | 0.25 | 2 | 2 | 3 |

`median_indel_bases`

| Group | Junctions | 0 | 0.5 to 1 | 1.5 to 2 | 2.5 to 3 | 3.5 to 5 | over 5 | Minimum | Quartile 1 | Median | Quartile 3 | Maximum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_only` | 598 | 146 | 206 | 126 | 62 | 54 | 4 | 0 | 1 | 1 | 2 | 6 |
| `distant` | 14 | 11 | 2 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 3 |

Median edits (mismatches plus indel bases, each a median over molecules):

| Group | Junctions | 0 | over 0 to 1 | over 1 to 2 | over 2 |
|---|---:|---:|---:|---:|---:|
| `parent_only` | 598 | 0 | 26 | 223 | 349 |
| `distant` | 14 | 4 | 0 | 5 | 5 |

### edits in the short stretch, called junctions with median reach of 15 or less, hifi_eqx

`median_mismatches`

| Group | Junctions | 0 | 0.5 to 1 | 1.5 to 2 | 2.5 to 3 | 3.5 to 5 | over 5 | Minimum | Quartile 1 | Median | Quartile 3 | Maximum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_only` | 2 | 0 | 1 | 1 | 0 | 0 | 0 | 1 | 1.25 | 1.5 | 1.75 | 2 |
| `distant` | 4 | 0 | 4 | 0 | 0 | 0 | 0 | 1 | 1 | 1 | 1 | 1 |
| `none` | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 2 | 2 | 2 | 2 | 2 |

`median_indel_bases`

| Group | Junctions | 0 | 0.5 to 1 | 1.5 to 2 | 2.5 to 3 | 3.5 to 5 | over 5 | Minimum | Quartile 1 | Median | Quartile 3 | Maximum |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `parent_only` | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `distant` | 4 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `none` | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |

Median edits (mismatches plus indel bases, each a median over molecules):

| Group | Junctions | 0 | over 0 to 1 | over 1 to 2 | over 2 |
|---|---:|---:|---:|---:|---:|
| `parent_only` | 2 | 0 | 1 | 1 | 0 |
| `distant` | 4 | 0 | 4 | 0 | 0 |
| `none` | 1 | 0 | 0 | 1 | 0 |
