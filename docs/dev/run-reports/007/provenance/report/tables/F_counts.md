#### F1. `found_by_a_junction`, the primary endpoint (`panel/truth.SETTING.summary.json`)

| Entries | Setting | Entries | `yes` | `no` | dot |
|---|---|---:|---:|---:|---:|
| the 65 verified entries | `k11_w3` | 65 | 34 | 31 | 0 |
| the 65 verified entries | `k13_w5` | 65 | 28 | 37 | 0 |
| the 13 ambiguous entries | `k11_w3` | 13 | 5 | 8 | 0 |
| the 13 ambiguous entries | `k13_w5` | 13 | 2 | 11 | 0 |
| the 62 verified entries of the strict reading | `k11_w3` | 62 | 33 | 29 | 0 |
| the 62 verified entries of the strict reading | `k13_w5` | 62 | 27 | 35 | 0 |

#### F2. `place_at_the_retrogene`, the secondary measure

| Entries | Setting | Entries | `place_of_the_parent` | `place_of_another_gene` | `place_that_is_set_aside` | `no_place` |
|---|---|---:|---:|---:|---:|---:|
| the 65 verified entries | `k11_w3` | 65 | 34 | 0 | 0 | 31 |
| the 65 verified entries | `k13_w5` | 65 | 28 | 2 | 0 | 35 |
| the 13 ambiguous entries | `k11_w3` | 13 | 5 | 0 | 0 | 8 |
| the 13 ambiguous entries | `k13_w5` | 13 | 2 | 0 | 0 | 11 |
| the 62 verified entries of the strict reading | `k11_w3` | 62 | 33 | 0 | 0 | 29 |
| the 62 verified entries of the strict reading | `k13_w5` | 62 | 27 | 2 | 0 | 33 |

#### F3. For the entries with a place of the parent: the state of that place in the other assemblies, as counted

| Entries | Setting | Column | Entries with a place of the parent | States | Entries with a dot |
|---|---|---|---:|---|---:|
| the 65 verified entries | `k11_w3` | `state_in_iso1` | 34 | `occupied` 33, `unknown` 1 | 31 |
| the 65 verified entries | `k11_w3` | `state_in_a4` | 34 | `occupied` 32, `unknown` 1, `unresolved` 1 | 31 |
| the 65 verified entries | `k11_w3` | `state_in_a4old` | 34 | `occupied` 31, `unknown` 2, `unresolved` 1 | 31 |
| the 65 verified entries | `k13_w5` | `state_in_iso1` | 28 | `occupied` 28 | 37 |
| the 65 verified entries | `k13_w5` | `state_in_a4` | 28 | `occupied` 27, `unresolved` 1 | 37 |
| the 65 verified entries | `k13_w5` | `state_in_a4old` | 28 | `occupied` 27, `unresolved` 1 | 37 |
| the 13 ambiguous entries | `k11_w3` | `state_in_iso1` | 5 | `occupied` 5 | 8 |
| the 13 ambiguous entries | `k11_w3` | `state_in_a4` | 5 | `occupied` 4, `unknown` 1 | 8 |
| the 13 ambiguous entries | `k11_w3` | `state_in_a4old` | 5 | `occupied` 4, `unknown` 1 | 8 |
| the 13 ambiguous entries | `k13_w5` | `state_in_iso1` | 2 | `occupied` 2 | 11 |
| the 13 ambiguous entries | `k13_w5` | `state_in_a4` | 2 | `occupied` 2 | 11 |
| the 13 ambiguous entries | `k13_w5` | `state_in_a4old` | 2 | `occupied` 2 | 11 |
| the 62 verified entries of the strict reading | `k11_w3` | `state_in_iso1` | 33 | `occupied` 32, `unknown` 1 | 29 |
| the 62 verified entries of the strict reading | `k11_w3` | `state_in_a4` | 33 | `occupied` 31, `unknown` 1, `unresolved` 1 | 29 |
| the 62 verified entries of the strict reading | `k11_w3` | `state_in_a4old` | 33 | `occupied` 30, `unknown` 2, `unresolved` 1 | 29 |
| the 62 verified entries of the strict reading | `k13_w5` | `state_in_iso1` | 27 | `occupied` 27 | 35 |
| the 62 verified entries of the strict reading | `k13_w5` | `state_in_a4` | 27 | `occupied` 27 | 35 |
| the 62 verified entries of the strict reading | `k13_w5` | `state_in_a4old` | 27 | `occupied` 27 | 35 |

#### F4. The 185 junctions that the panel shows as a retrocopy (`retrocopy_junctions` of the summary)

| Count | `k11_w3` | `k13_w5` |
|---|---:|---:|
| `all` | 185 | 185 |
| `eligible` | 185 | 185 |
| `joined` | 92 | 69 |
| `joined_exactly` | 86 | 65 |
| `joined_within_3` | 92 | 69 |
| `joined`, within 10 bases (`distance` of `panel/truth.SETTING.junctions.tsv`) | 92 | 69 |
| `joined_on_the_other_strand` | 0 | 0 |
| `joined_in_a_row_that_is_set_aside` | 0 | 0 |
| `row_in_another_state` | 0 | 0 |
| `row_elsewhere_in_the_retrogene` | 0 | 0 |
| `no_row` | 93 | 116 |
| `intron_not_in_the_junction_table` | 0 | 0 |
| `intron_only_under_another_gene` | 0 | 0 |
| `set_aside` | 0 | 0 |
| `uninformative` | 0 | 0 |
| `joined_only_in_a_row_of_another_gene` | 0 | 0 |
| `introns_that_another_gene_has_as_well` | 0 | 0 |

The `distance` of the joined junctions: `k11_w3`: 0 bases 86, 1 bases 2, 2 bases 2, 3 bases 2; `k13_w5`: 0 bases 65, 1 bases 2, 2 bases 1, 3 bases 1. **[ran]**

The 185 junctions by the outcome of their entry and their result, from `panel/truth.SETTING.junctions.tsv`:

| Setting | Outcome of the entry | `result` | Junctions |
|---|---|---|---:|
| `k11_w3` | `ambiguous` | `joined` | 14 |
| `k11_w3` | `ambiguous` | `no_row` | 25 |
| `k11_w3` | `verified` | `joined` | 78 |
| `k11_w3` | `verified` | `no_row` | 68 |
| `k13_w5` | `ambiguous` | `joined` | 9 |
| `k13_w5` | `ambiguous` | `no_row` | 30 |
| `k13_w5` | `verified` | `joined` | 60 |
| `k13_w5` | `verified` | `no_row` | 86 |

`joined_only_in_a_row_of_another_gene`, `k11_w3`: 0. Junctions that are not `joined` and have a joined row of another gene, listed from the table of junctions: none. **[ran]**

`intron_only_under_another_gene`, `k11_w3`: 0 junctions. **[ran]**

`joined_only_in_a_row_of_another_gene`, `k13_w5`: 0. Junctions that are not `joined` and have a joined row of another gene, listed from the table of junctions: none. **[ran]**

`intron_only_under_another_gene`, `k13_w5`: 0 junctions. **[ran]**

`other_junctions` as it is:

| Setting | `other_junctions` |
|---|---|
| `k11_w3` | `{"joined_at_an_end_of_the_stretch": 1, "no_row": 13, "nothing_at_the_stretch": 1}` |
| `k13_w5` | `{"no_row": 13, "nothing_at_the_stretch": 2}` |

In both settings, the junctions that do not show a retrocopy and have another result than `no_row` are 36.2 and 86.2 and no other. **[ran]**

The two junctions over a longer stretch, 36.2 and 86.2, with every column of `panel/truth.SETTING.junctions.tsv`:

| Setting | `entry` | `junction` | `outcome` | `junction_shows` | `control` | `intron` | `junction_interval` | `retrogene_strand` | `annotation_junctions` | `junctions_of_other_genes` | `other_genes` | `set_aside` | `informative` | `result` | `distance` | `rows_at_the_junction` | `states_at_the_junction` | `joined_rows_on_the_other_strand` | `joined_rows_of_other_genes` | `rows_elsewhere_in_the_retrogene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `k11_w3` | 36 | 36.2 | verified | intron | exact | NT_037436.4:13841316-13841389 | 6067809-6067865 | - | NM_140407.2:2 | . | . | no | yes | nothing_at_the_stretch | . | 0 | . | 0 | 0 | 0 |
| `k11_w3` | 86 | 86.2 | verified | nothing | exact | NT_033778.4:24048451-24048638 | 10121267-10121287 | - | NM_058121.4:2 | . | . | no | yes | joined_at_an_end_of_the_stretch | . | 0 | . | 0 | 0 | 0 |
| `k13_w5` | 36 | 36.2 | verified | intron | exact | NT_037436.4:13841316-13841389 | 6067809-6067865 | - | NM_140407.2:2 | . | . | no | yes | nothing_at_the_stretch | . | 0 | . | 0 | 0 | 0 |
| `k13_w5` | 86 | 86.2 | verified | nothing | exact | NT_033778.4:24048451-24048638 | 10121267-10121287 | - | NM_058121.4:2 | . | . | no | yes | nothing_at_the_stretch | . | 0 | . | 0 | 0 | 0 |
