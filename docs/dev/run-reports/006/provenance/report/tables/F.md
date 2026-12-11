`reads/probe50.for_review.tsv`, whole. The columns `gene_id` to `category` first, then the columns of the row of the new stage:

| Reading | `gene_id` | `transcript_id` | `junction_index` | `read_name` | `class_in_run_003` | `category` |
|---:|---|---|---|---|---|---|
| 1 | `CG40813` | `lcl|NC_004354.4_mrna_NM_001110601.3_5915` | `1` | `SRR10238607.123667` | `intron_present` | `elsewhere` |
| 2 | `CG41562` | `lcl|NC_004354.4_mrna_NM_001110620.3_5935` | `1` | `SRR10238607.28028` | `intron_present` | `elsewhere` |
| 3 | `CG12047` | `lcl|NC_004354.4_mrna_NM_001272615.2_3765` | `6` | `SRR10238607.1017088` | `intron_present` | `elsewhere` |
| 4 | `CG12047` | `lcl|NC_004354.4_mrna_NM_001272616.1_3763` | `6` | `SRR10238607.15031` | `intron_present` | `elsewhere` |
| 5 | `CG32744` | `lcl|NC_004354.4_mrna_NM_001298008.1_1600` | `1` | `SRR10238607.1008832` | `intron_present` | `elsewhere` |
| 6 | `CG3458` | `lcl|NC_004354.4_mrna_NM_001298009.1_1604` | `3` | `SRR10238607.101819` | `intron_present` | `elsewhere` |
| 7 | `CG15645` | `lcl|NC_004354.4_mrna_NM_001298349.1_4056` | `1` | `SRR10238607.1009427` | `intron_present` | `elsewhere` |
| 8 | `CG33497` | `lcl|NC_004354.4_mrna_NM_001298551.2_5584` | `4` | `SRR10238607.1803` | `intron_present` | `elsewhere` |
| 9 | `CG33497` | `lcl|NC_004354.4_mrna_NM_001298552.2_5583` | `4` | `SRR10238607.25993` | `intron_present` | `elsewhere` |
| 10 | `CG32823` | `lcl|NC_004354.4_mrna_NM_001298553.2_5587` | `4` | `SRR10238607.28692` | `intron_present` | `elsewhere` |

| Reading | `record_number` | `read_base_before` | `read_base_after` | `probe_before` | `probe_after` | `genome_before` | `genome_after` | `extra` | `records` | `record_before` | `record_after` | `intron_aligned` | `intron_skipped` | `explanations` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 4918732 | 4115 | 4114 | 4165 | 4064 | NC_004354.4:22192655 | NC_004354.4:22192756 | 0 | 1 | 16029 | 16029 | 0 | 0 | 1 |
| 2 | 4986538 | 10207 | 10208 | 10157 | 10258 | NC_004354.4:22158269 | NC_004354.4:22158370 | 0 | 1 | 15181 | 15181 | 0 | 0 | 1 |
| 3 | 2872059 | 11871 | 11872 | 11821 | 11922 | NC_004354.4:14253063 | NC_004354.4:14253163 | -1 | 1 | 8752 | 8752 | 0 | 0 | 1 |
| 4 | 2870756 | 22184 | 22185 | 22134 | 22235 | NC_004354.4:14252699 | NC_004354.4:14252798 | -2 | 1 | 8682 | 8682 | 0 | 0 | 1 |
| 5 | 1036742 | 3053 | 3054 | 3003 | 3104 | NC_004354.4:6283508 | NC_004354.4:6283407 | 0 | 1 | 4305 | 4305 | 0 | 0 | 1 |
| 6 | 1060243 | 10721 | 10720 | 10771 | 10670 | NC_004354.4:6280613 | NC_004354.4:6280512 | 0 | 1 | 4360 | 4360 | 0 | 0 | 1 |
| 7 | 3114729 | 1795 | 1794 | 1845 | 1744 | NC_004354.4:15555971 | NC_004354.4:15555870 | 0 | 1 | 9750 | 9750 | 0 | 0 | 1 |
| 8 | 4703159 | 2669 | 2670 | 2619 | 2720 | NC_004354.4:20213602 | NC_004354.4:20213501 | 0 | 1 | 13714 | 13714 | 0 | 0 | 1 |
| 9 | 4701612 | 13970 | 13971 | 13920 | 14021 | NC_004354.4:20213606 | NC_004354.4:20213504 | 1 | 1 | 13730 | 13730 | 0 | 0 | 1 |
| 10 | 4708253 | 9313 | 9312 | 9363 | 9262 | NC_004354.4:20174982 | NC_004354.4:20174881 | 0 | 1 | 13666 | 13666 | 0 | 0 | 1 |

`reads/probe50.for_review.records.txt`, whole, as `show_records.py` wrote it:

```
== lcl|NC_004354.4_mrna_NM_001110601.3_5915 junction 1, read SRR10238607.123667: intron NC_004354.4:22143418-22143490, read bases 4165 and 4064
  record 14952: flag 272, secondary, NC_004354.4:22140342-22162431, reverse strand, 146 operations
    841M	reference 22142991-22143831	read 16683-17523
    19D	reference 22158220-22158238	read -
    1899M	reference 22158239-22160137	read 2297-4195
  record 16029: flag 16, NC_004354.4:22174207-22196682, reverse strand, 131 operations
    19D	reference 22192606-22192624	read -
    526M	reference 22192625-22193150	read 3670-4195
== lcl|NC_004354.4_mrna_NM_001110620.3_5935 junction 1, read SRR10238607.28028: intron NC_004354.4:22251942-22252014, read bases 10157 and 10258
  record 15181: flag 0, NC_004354.4:22146647-22168784, forward strand, 53 operations
    19D	reference 22158220-22158238	read -
    1899M	reference 22158239-22160137	read 10127-12025
  record 16087: flag 256, secondary, NC_004354.4:22176371-22198303, forward strand, 72 operations
    19D	reference 22187703-22187721	read -
    526M	reference 22187722-22188247	read 10127-10652
  record 16307: flag 256, secondary, NC_004354.4:22181352-22203312, forward strand, 75 operations
    19D	reference 22192606-22192624	read -
    526M	reference 22192625-22193150	read 10127-10652
  record 16987: flag 256, secondary, NC_004354.4:22225437-22247729, forward strand, 65 operations
    19D	reference 22236898-22236916	read -
    1738M	reference 22236917-22238654	read 10127-11864
  record 17368: flag 256, secondary, NC_004354.4:22233525-22252682, forward strand, 52 operations
    19D	reference 22241905-22241923	read -
    1168M	reference 22241924-22243091	read 10127-11294
    566M	reference 22251756-22252321	read 17799-18364
== lcl|NC_004354.4_mrna_NM_001272615.2_3765 junction 6, read SRR10238607.1017088: intron NC_004354.4:14252876-14252935, read bases 11821 and 11922
  record 8752: flag 0, NC_004354.4:14241208-14269351, forward strand, 235 operations
    358M	reference 14252734-14253091	read 11492-11849
    1I	reference -	read 11850-11850
    20M	reference 14253092-14253111	read 11851-11870
    125M	reference 14253132-14253256	read 11891-12015
== lcl|NC_004354.4_mrna_NM_001272616.1_3763 junction 6, read SRR10238607.15031: intron NC_004354.4:14252876-14253061, read bases 22134 and 22235
  record 8682: flag 0, NC_004354.4:14230438-14258238, forward strand, 404 operations
    126M	reference 14252631-14252756	read 22066-22191
    27M	reference 14252757-14252783	read 22193-22219
    1I	reference -	read 22220-22220
    59M	reference 14252784-14252842	read 22221-22279
    66M	reference 14252844-14252909	read 22280-22345
    125M	reference 14252983-14253107	read 22418-22542
== lcl|NC_004354.4_mrna_NM_001298008.1_1600 junction 1, read SRR10238607.1008832: intron NC_004354.4:6278754-6279135, read bases 3003 and 3104
  record 4305: flag 16, NC_004354.4:6263073-6286510, reverse strand, 57 operations
    781M	reference 6278051-6278831	read 7674-8454
    233M	reference 6278974-6279206	read 7299-7531
    1444M	reference 6282983-6284426	read 2085-3528
== lcl|NC_004354.4_mrna_NM_001298009.1_1604 junction 3, read SRR10238607.101819: intron NC_004354.4:6285368-6285431, read bases 10771 and 10670
  record 4360: flag 0, NC_004354.4:6269840-6291172, forward strand, 193 operations
    379M	reference 6280299-6280677	read 10457-10835
    156M	reference 6285261-6285416	read 15414-15569
    182M	reference 6285417-6285598	read 15571-15752
== lcl|NC_004354.4_mrna_NM_001298349.1_4056 junction 1, read SRR10238607.1009427: intron NC_004354.4:15577766-15577810, read bases 1845 and 1744
  record 9750: flag 0, NC_004354.4:15554128-15582911, forward strand, 153 operations
    1528M	reference 15555477-15557004	read 1351-2878
    1111M	reference 15576901-15578011	read 22802-23912
== lcl|NC_004354.4_mrna_NM_001298551.2_5584 junction 4, read SRR10238607.1803: intron NC_004354.4:20182692-20182758, read bases 2619 and 2720
  record 13684: flag 272, secondary, NC_004354.4:20177544-20200848, reverse strand, 357 operations
    959M	reference 20182399-20183357	read 17373-18331
    99M	reference 20198026-20198124	read 2678-2776
    71M	reference 20198147-20198217	read 2607-2677
    12D	reference 20198218-20198229	read -
    265M	reference 20198230-20198494	read 2342-2606
  record 13698: flag 272, secondary, NC_004354.4:20185366-20208572, reverse strand, 347 operations
    99M	reference 20205750-20205848	read 2678-2776
    71M	reference 20205871-20205941	read 2607-2677
    12D	reference 20205942-20205953	read -
    265M	reference 20205954-20206218	read 2342-2606
  record 13714: flag 16, NC_004354.4:20193095-20216228, reverse strand, 341 operations
    435M	reference 20213445-20213879	read 2342-2776
  record 13731: flag 272, secondary, NC_004354.4:20200811-20223910, reverse strand, 353 operations
    433M	reference 20221129-20221561	read 2342-2774
  record 13751: flag 272, secondary, NC_004354.4:20208535-20231016, reverse strand, 344 operations
    97M	reference 20228969-20229065	read 2678-2774
    71M	reference 20229088-20229158	read 2607-2677
    12D	reference 20229159-20229170	read -
    265M	reference 20229171-20229435	read 2342-2606
== lcl|NC_004354.4_mrna_NM_001298552.2_5583 junction 4, read SRR10238607.25993: intron NC_004354.4:20182692-20182758, read bases 13920 and 14021
  record 13683: flag 272, secondary, NC_004354.4:20176183-20204303, reverse strand, 157 operations
    1423M	reference 20182399-20183821	read 20538-21960
    902M	reference 20189507-20190408	read 13982-14883
    56M	reference 20190446-20190501	read 13912-13967
    12D	reference 20190502-20190513	read -
    1030M	reference 20190514-20191543	read 12882-13911
  record 13697: flag 272, secondary, NC_004354.4:20184005-20211998, reverse strand, 143 operations
    902M	reference 20197223-20198124	read 13982-14883
    56M	reference 20198162-20198217	read 13912-13967
    12D	reference 20198218-20198229	read -
    1030M	reference 20198230-20199259	read 12882-13911
  record 13713: flag 272, secondary, NC_004354.4:20191734-20219650, reverse strand, 125 operations
    902M	reference 20204947-20205848	read 13982-14883
    56M	reference 20205886-20205941	read 13912-13967
    12D	reference 20205942-20205953	read -
    1030M	reference 20205954-20206983	read 12882-13911
  record 13730: flag 16, NC_004354.4:20199450-20227385, reverse strand, 105 operations
    916M	reference 20212642-20213557	read 13968-14883
    1750M	reference 20213559-20215308	read 12218-13967
  record 13750: flag 272, secondary, NC_004354.4:20207174-20231016, reverse strand, 104 operations
    300M	reference 20220940-20221239	read 13968-14267
    1750M	reference 20221241-20222990	read 12218-13967
== lcl|NC_004354.4_mrna_NM_001298553.2_5587 junction 4, read SRR10238607.28692: intron NC_004354.4:20190416-20190482, read bases 9363 and 9262
  record 13666: flag 0, NC_004354.4:20165601-20193095, forward strand, 337 operations
    15M	reference 20174842-20174856	read 9224-9238
    1D	reference 20174857-20174857	read -
    380M	reference 20174858-20175237	read 9239-9618
    1042M	reference 20189911-20190952	read 24105-25146
```
