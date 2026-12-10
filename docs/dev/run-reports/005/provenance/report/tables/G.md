#### G1. Flanks by outcome, the eight files side by side

| Setting | Assembly | Places | Flanks written | `flanks_not_written` | `placed_once` | `several_full_placements` | `a_second_copy_of_part_of_the_flank` | `no_alignment` | `own_place_not_among_the_alignments` | `own_alignment_too_short` | `own_alignment_identity_low` | `own_alignment_clipped` | Places with `both_flanks_placed_once` |
|---|---|---:|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `ref` | 953 | 1,854 | {"contig_end": 42, "gap": 10} | 972 | 711 | 105 | 66 | 0 | 0 | 0 | 0 | 365 |
| `k11_w3` | `iso1` | 1,693 | 3,375 | {"contig_end": 11} | 1,013 | 1,758 | 131 | 473 | 0 | 0 | 0 | 0 | 364 |
| `k11_w3` | `a4` | 1,680 | 3,348 | {"contig_end": 12} | 1,056 | 1,860 | 115 | 317 | 0 | 0 | 0 | 0 | 389 |
| `k11_w3` | `a4old` | 1,369 | 2,716 | {"contig_end": 19, "gap": 3} | 1,048 | 1,440 | 74 | 154 | 0 | 0 | 0 | 0 | 388 |
| `k13_w5` | `ref` | 793 | 1,537 | {"contig_end": 40, "gap": 9} | 738 | 641 | 87 | 71 | 0 | 0 | 0 | 0 | 259 |
| `k13_w5` | `iso1` | 1,573 | 3,135 | {"contig_end": 11} | 814 | 1,732 | 113 | 476 | 0 | 0 | 0 | 0 | 267 |
| `k13_w5` | `a4` | 1,571 | 3,130 | {"contig_end": 12} | 876 | 1,833 | 104 | 317 | 0 | 0 | 0 | 0 | 298 |
| `k13_w5` | `a4old` | 1,251 | 2,481 | {"contig_end": 18, "gap": 3} | 869 | 1,380 | 77 | 155 | 0 | 0 | 0 | 0 | 298 |

An outcome that a file does not name is shown as 0. **[ran]**

#### G2. The eight `diagnosis/*.flanks.json` files as they are

`diagnosis/k11_w3.ref.flanks.json`

```json
{
  "places": 953,
  "flanks_written": 1854,
  "flanks_not_written": {
    "contig_end": 42,
    "gap": 10
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 105,
    "no_alignment": 66,
    "placed_once": 972,
    "several_full_placements": 711
  },
  "flanks_by_full_placements": {
    "0": 66,
    "1": 1077,
    "101+": 2,
    "11-100": 449,
    "2": 67,
    "3-10": 193
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 10,
    "a_second_copy_of_part_of_the_flank and no_alignment": 1,
    "a_second_copy_of_part_of_the_flank and not_written_contig_end": 4,
    "a_second_copy_of_part_of_the_flank and not_written_gap": 1,
    "a_second_copy_of_part_of_the_flank and placed_once": 24,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 55,
    "both_flanks_placed_once": 365,
    "no_alignment and placed_once": 52,
    "no_alignment and several_full_placements": 13,
    "not_written_contig_end": 1,
    "not_written_contig_end and placed_once": 2,
    "not_written_contig_end and several_full_placements": 34,
    "not_written_gap and placed_once": 2,
    "not_written_gap and several_full_placements": 7,
    "placed_once and several_full_placements": 162,
    "several_full_placements": 220
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k11_w3.iso1.flanks.json`

```json
{
  "places": 1693,
  "flanks_written": 3375,
  "flanks_not_written": {
    "contig_end": 11
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 131,
    "no_alignment": 473,
    "placed_once": 1013,
    "several_full_placements": 1758
  },
  "flanks_by_full_placements": {
    "0": 473,
    "1": 1144,
    "101+": 1016,
    "11-100": 460,
    "2": 62,
    "3-10": 220
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 14,
    "a_second_copy_of_part_of_the_flank and placed_once": 23,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 80,
    "both_flanks_placed_once": 364,
    "no_alignment": 106,
    "no_alignment and not_written_contig_end": 8,
    "no_alignment and placed_once": 4,
    "no_alignment and several_full_placements": 249,
    "not_written_contig_end and several_full_placements": 3,
    "placed_once and several_full_placements": 258,
    "several_full_placements": 584
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k11_w3.a4.flanks.json`

```json
{
  "places": 1680,
  "flanks_written": 3348,
  "flanks_not_written": {
    "contig_end": 12
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 115,
    "no_alignment": 317,
    "placed_once": 1056,
    "several_full_placements": 1860
  },
  "flanks_by_full_placements": {
    "0": 317,
    "1": 1171,
    "101+": 926,
    "11-100": 652,
    "2": 81,
    "3-10": 201
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 14,
    "a_second_copy_of_part_of_the_flank and no_alignment": 1,
    "a_second_copy_of_part_of_the_flank and placed_once": 21,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 65,
    "both_flanks_placed_once": 389,
    "no_alignment": 35,
    "no_alignment and not_written_contig_end": 9,
    "no_alignment and placed_once": 4,
    "no_alignment and several_full_placements": 233,
    "not_written_contig_end and several_full_placements": 3,
    "placed_once and several_full_placements": 253,
    "several_full_placements": 653
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k11_w3.a4old.flanks.json`

```json
{
  "places": 1369,
  "flanks_written": 2716,
  "flanks_not_written": {
    "contig_end": 19,
    "gap": 3
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 74,
    "no_alignment": 154,
    "placed_once": 1048,
    "several_full_placements": 1440
  },
  "flanks_by_full_placements": {
    "0": 154,
    "1": 1122,
    "101+": 645,
    "11-100": 485,
    "2": 108,
    "3-10": 202
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 9,
    "a_second_copy_of_part_of_the_flank and placed_once": 18,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 38,
    "both_flanks_placed_once": 388,
    "no_alignment": 31,
    "no_alignment and not_written_contig_end": 7,
    "no_alignment and placed_once": 9,
    "no_alignment and several_full_placements": 76,
    "not_written_contig_end and placed_once": 2,
    "not_written_contig_end and several_full_placements": 10,
    "not_written_gap and several_full_placements": 3,
    "placed_once and several_full_placements": 243,
    "several_full_placements": 535
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k13_w5.ref.flanks.json`

```json
{
  "places": 793,
  "flanks_written": 1537,
  "flanks_not_written": {
    "contig_end": 40,
    "gap": 9
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 87,
    "no_alignment": 71,
    "placed_once": 738,
    "several_full_placements": 641
  },
  "flanks_by_full_placements": {
    "0": 71,
    "1": 825,
    "101+": 2,
    "11-100": 398,
    "2": 58,
    "3-10": 183
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 6,
    "a_second_copy_of_part_of_the_flank and no_alignment": 4,
    "a_second_copy_of_part_of_the_flank and not_written_contig_end": 3,
    "a_second_copy_of_part_of_the_flank and not_written_gap": 1,
    "a_second_copy_of_part_of_the_flank and placed_once": 16,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 51,
    "both_flanks_placed_once": 259,
    "no_alignment and placed_once": 53,
    "no_alignment and several_full_placements": 14,
    "not_written_contig_end": 1,
    "not_written_contig_end and placed_once": 2,
    "not_written_contig_end and several_full_placements": 33,
    "not_written_gap and placed_once": 1,
    "not_written_gap and several_full_placements": 7,
    "placed_once and several_full_placements": 148,
    "several_full_placements": 194
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k13_w5.iso1.flanks.json`

```json
{
  "places": 1573,
  "flanks_written": 3135,
  "flanks_not_written": {
    "contig_end": 11
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 113,
    "no_alignment": 476,
    "placed_once": 814,
    "several_full_placements": 1732
  },
  "flanks_by_full_placements": {
    "0": 476,
    "1": 927,
    "101+": 1021,
    "11-100": 461,
    "2": 60,
    "3-10": 190
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 11,
    "a_second_copy_of_part_of_the_flank and placed_once": 22,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 69,
    "both_flanks_placed_once": 267,
    "no_alignment": 107,
    "no_alignment and not_written_contig_end": 8,
    "no_alignment and placed_once": 5,
    "no_alignment and several_full_placements": 249,
    "not_written_contig_end and several_full_placements": 3,
    "placed_once and several_full_placements": 253,
    "several_full_placements": 579
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k13_w5.a4.flanks.json`

```json
{
  "places": 1571,
  "flanks_written": 3130,
  "flanks_not_written": {
    "contig_end": 12
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 104,
    "no_alignment": 317,
    "placed_once": 876,
    "several_full_placements": 1833
  },
  "flanks_by_full_placements": {
    "0": 317,
    "1": 980,
    "101+": 926,
    "11-100": 643,
    "2": 76,
    "3-10": 188
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 14,
    "a_second_copy_of_part_of_the_flank and no_alignment": 1,
    "a_second_copy_of_part_of_the_flank and placed_once": 23,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 52,
    "both_flanks_placed_once": 298,
    "no_alignment": 35,
    "no_alignment and not_written_contig_end": 9,
    "no_alignment and placed_once": 4,
    "no_alignment and several_full_placements": 233,
    "not_written_contig_end and several_full_placements": 3,
    "placed_once and several_full_placements": 253,
    "several_full_placements": 646
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

`diagnosis/k13_w5.a4old.flanks.json`

```json
{
  "places": 1251,
  "flanks_written": 2481,
  "flanks_not_written": {
    "contig_end": 18,
    "gap": 3
  },
  "flanks_by_outcome": {
    "a_second_copy_of_part_of_the_flank": 77,
    "no_alignment": 155,
    "placed_once": 869,
    "several_full_placements": 1380
  },
  "flanks_by_full_placements": {
    "0": 155,
    "1": 946,
    "101+": 627,
    "11-100": 459,
    "2": 100,
    "3-10": 194
  },
  "places_by_the_outcomes_of_their_flanks": {
    "a_second_copy_of_part_of_the_flank": 9,
    "a_second_copy_of_part_of_the_flank and placed_once": 21,
    "a_second_copy_of_part_of_the_flank and several_full_placements": 38,
    "both_flanks_placed_once": 298,
    "no_alignment": 31,
    "no_alignment and not_written_contig_end": 7,
    "no_alignment and placed_once": 9,
    "no_alignment and several_full_placements": 77,
    "not_written_contig_end and placed_once": 2,
    "not_written_contig_end and several_full_placements": 9,
    "not_written_gap and several_full_placements": 3,
    "placed_once and several_full_placements": 241,
    "several_full_placements": 506
  },
  "settings": {
    "min_placed": 200,
    "max_inner_clip": 20,
    "min_identity": 0.9,
    "rival_share": 0.5,
    "rival_identity": 0.8
  }
}
```

#### G3. Outcomes of the flanks of `k11_w3.a4`, by whether the place is set aside

| Outcome | Flanks of places not set aside | Flanks of places set aside | All |
|---|---:|---:|---:|
| `several_full_placements` | 1,848 | 12 | 1,860 |
| `placed_once` | 940 | 116 | 1,056 |
| `no_alignment` | 317 | 0 | 317 |
| `a_second_copy_of_part_of_the_flank` | 115 | 0 | 115 |
| all flanks written | 3,220 | 128 | 3,348 |

Places of `k11_w3.a4` with a flank in this table: 1680. Both flanks written and `placed_once`: 332 of 1616 places that are not set aside, and 57 of 64 that are set aside. **[ran]**

#### G4. Ten flanks of each outcome other than `placed_once`, `diagnosis/k11_w3.a4.flanks.tsv`, in the order of the file

##### `several_full_placements`: 1,860 flanks, the first 10

| `place_id` | `side` | `set_aside` | `outcome` | `locus_outcome` | `at_home` | `alignments` | `full_placements` | `rivals` | `own_aligned` | `own_identity` | `own_clip_toward_place` | `best_other_place` | `best_other_aligned` | `best_other_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:11937-12632 | left | . | several_full_placements | not_unique | no | 2 | 2 | 0 | 500 | 1.0000 | 0 | CM090841.1:17136956-17137455:+ | 500 | 1.0000 |
| a4:CM090839.1:11937-12632 | right | . | several_full_placements | not_unique | no | 205 | 163 | 0 | 500 | 1.0000 | 0 | CM090842.1:4575782-4576281:- | 500 | 1.0000 |
| a4:CM090839.1:20510-21164 | left | . | several_full_placements | not_unique | no | 184 | 179 | 0 | 500 | 1.0000 | 0 | CM090840.1:22807531-22808030:- | 500 | 1.0000 |
| a4:CM090839.1:20510-21164 | right | . | several_full_placements | not_unique | no | 55 | 33 | 0 | 500 | 1.0000 | 0 | JBEUIN010000156.1:7885-8384:- | 500 | 1.0000 |
| a4:CM090839.1:365225-365683 | left | . | several_full_placements | not_unique | no | 3 | 2 | 0 | 500 | 1.0000 | 0 | CM090839.1:362167-362573:+ | 409 | 0.9707 |
| a4:CM090839.1:606785-607776 | left | . | several_full_placements | not_unique | no | 177 | 158 | 0 | 500 | 1.0000 | 0 | CM090841.1:12969158-12969657:+ | 500 | 1.0000 |
| a4:CM090839.1:3403762-3404441 | right | . | several_full_placements | not_unique | no | 205 | 171 | 0 | 500 | 1.0000 | 0 | CM090840.1:9895278-9895777:- | 500 | 1.0000 |
| a4:CM090839.1:3407666-3410451 | left | . | several_full_placements | not_unique | no | 193 | 185 | 0 | 500 | 1.0000 | 0 | CM090839.1:10262103-10262602:- | 500 | 1.0000 |
| a4:CM090839.1:3407666-3410451 | right | . | several_full_placements | not_unique | no | 187 | 167 | 0 | 500 | 1.0000 | 0 | CM090840.1:10714127-10714626:- | 500 | 1.0000 |
| a4:CM090839.1:3413978-3417009 | left | . | several_full_placements | not_unique | no | 369 | 169 | 0 | 500 | 1.0000 | 0 | CM090839.1:18249533-18249931:- | 398 | 0.9975 |

##### `no_alignment`: 317 flanks, the first 10

| `place_id` | `side` | `set_aside` | `outcome` | `locus_outcome` | `at_home` | `alignments` | `full_placements` | `rivals` | `own_aligned` | `own_identity` | `own_clip_toward_place` | `best_other_place` | `best_other_aligned` | `best_other_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:27324482-27325799 | left | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27339614-27343585 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27351268-27355235 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27369487-27372187 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27412627-27415332 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27438275-27442242 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27471942-27473629 | left | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27496400-27499075 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27506997-27510964 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |
| a4:CM090839.1:27526458-27529158 | right | . | no_alignment | not_placed | no | 0 | 0 | 0 | . | . | . | . | . | . |

##### `a_second_copy_of_part_of_the_flank`: 115 flanks, the first 10

| `place_id` | `side` | `set_aside` | `outcome` | `locus_outcome` | `at_home` | `alignments` | `full_placements` | `rivals` | `own_aligned` | `own_identity` | `own_clip_toward_place` | `best_other_place` | `best_other_aligned` | `best_other_identity` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:6251431-6252676 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 34 | 1 | 31 | 500 | 1.0000 | 0 | JBEUIN010000129.1:22191-22625:- | 435 | 1.0000 |
| a4:CM090839.1:20061387-20061713 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 239 | 1 | 227 | 500 | 1.0000 | 0 | CM090843.1:1895130-1895576:+ | 447 | 1.0000 |
| a4:CM090839.1:21312983-21313495 | left | . | a_second_copy_of_part_of_the_flank | not_unique | no | 26 | 1 | 25 | 500 | 1.0000 | 0 | CM090839.1:22280878-22281168:- | 295 | 0.9119 |
| a4:CM090839.1:22259060-22259362 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 63 | 1 | 49 | 500 | 1.0000 | 0 | CM090839.1:22495439-22495970:+ | 500 | 0.8058 |
| a4:CM090839.1:23574721-23576011 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 62 | 1 | 60 | 500 | 1.0000 | 0 | CM090839.1:23632498-23632840:- | 342 | 0.9621 |
| a4:CM090839.1:23633702-23634702 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 44 | 1 | 22 | 500 | 1.0000 | 0 | CM090844.1:325222-325494:- | 273 | 0.8986 |
| a4:CM090839.1:23637693-23638132 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 71 | 1 | 70 | 500 | 1.0000 | 0 | CM090841.1:6443864-6444282:- | 419 | 0.9976 |
| a4:CM090839.1:27187295-27187525 | left | . | a_second_copy_of_part_of_the_flank | not_unique | no | 8 | 1 | 7 | 500 | 1.0000 | 0 | CM090839.1:24271589-24272147:+ | 499 | 0.8855 |
| a4:CM090839.1:27386796-27389525 | right | . | a_second_copy_of_part_of_the_flank | not_unique | no | 121 | 1 | 56 | 500 | 1.0000 | 0 | CM090842.1:28343624-28343981:- | 359 | 0.9972 |
| a4:CM090839.1:27576563-27579285 | left | . | a_second_copy_of_part_of_the_flank | not_unique | no | 126 | 1 | 123 | 500 | 1.0000 | 0 | CM090839.1:27589101-27589403:+ | 303 | 1.0000 |

#### G5. Not asked for: the flanks of `k11_w3.a4` by outcome and by the lowercase share of the flank itself (`lowercase_left_flank` or `lowercase_right_flank` of `strata/k11_w3.a4.strata.tsv`)

| Outcome | Lowercase under 0.1 | Lowercase 0.1 to under 0.5 | Lowercase 0.5 to under 0.9 | Lowercase 0.9 or more | All |
|---|---:|---:|---:|---:|---:|
| `several_full_placements` | 263 | 499 | 294 | 804 | 1,860 |
| `placed_once` | 434 | 593 | 14 | 15 | 1,056 |
| `no_alignment` | 3 | 252 | 0 | 62 | 317 |
| `a_second_copy_of_part_of_the_flank` | 22 | 49 | 23 | 21 | 115 |

#### G5. Not asked for: the same flanks by outcome and by the gene group of their place (the five groups of the report of run 004, by `gene_ids`)

| Outcome | `lncRNA:CR46482` | `lncRNA:flam` | 28S rRNA pseudogenes `CR40596`, `CR45851` | `His3.3A`, `His3.3B`, `His4r` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | all other genes | All |
|---|---:|---:|---:|---:|---:|---:|---:|
| `several_full_placements` | 449 | 519 | 331 | 442 | 18 | 101 | 1,860 |
| `placed_once` | 221 | 45 | 27 | 0 | 12 | 751 | 1,056 |
| `no_alignment` | 9 | 6 | 302 | 0 | 0 | 0 | 317 |
| `a_second_copy_of_part_of_the_flank` | 13 | 64 | 8 | 4 | 0 | 26 | 115 |
