
<!-- section: artifacts -->

#### Places of `ref` that lie at the annotated gene (`at_annotated_locus` is `yes`), `k11_w3`

77 of 953 places of `ref` lie at the annotated gene of one of their junctions. On the annotated assembly such a junction has its intron, so each of these places is one of the errors that the control counts.

| Looked up in | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` |
|---|---:|---:|---:|---:|---:|
| `iso1` | 62 | 0 | 0 | 2 | 13 |
| `a4` | 59 | 0 | 0 | 2 | 16 |
| `a4old` | 58 | 0 | 0 | 2 | 17 |

`k15_w5`: 78 of 552 places of `ref` lie at the annotated gene.

`k13_w5`: 75 of 793 places of `ref` lie at the annotated gene.

`k11_w3`: 77 of 953 places of `ref` lie at the annotated gene.

The same 77 places by the control outcomes of their member junctions, and by whether a member junction lies next to an exon under 20 bases:

| Places at the annotated gene | Places | `occupied` in `iso1` | `occupied` in `a4` | `occupied` in `a4old` |
|---|---:|---:|---:|---:|
| a member junction with the control outcome `no_intron_at_gene` | 74 | 62 | 59 | 58 |
| only member junctions with the control outcome `exact` | 2 | 0 | 0 | 0 |
| other control outcomes: `exact`, `no_row_at_gene`, `other_gap_at_gene` | 1 | 0 | 0 | 0 |
| a member junction next to an exon under 20 bases | 55 | 53 | 49 | 48 |
| no member junction next to an exon under 20 bases | 22 | 9 | 10 | 10 |
| all | 77 | 62 | 59 | 58 |

The places without a `no_intron_at_gene` member:

| Place | Gene | Members and their control outcomes | State in `iso1` |
|---|---|---|---|
| `ref:NC_004354.4:14278204-14287905` | `Dmel_CG32602` | `NM_001382061.1:1` `exact`; `NM_001382061.1:2` `exact`; `NM_001382061.1:3` `exact` | `unresolved` |
| `ref:NC_004354.4:16015692-16036421` | `Dmel_CG32580` | `NM_167482.4:3` `no_row_at_gene`; `NM_167482.4:4` `exact`; `NM_167482.4:7` `exact`; `NM_167482.4:8` `other_gap_at_gene` | `unknown` |
| `ref:NT_033779.5:4538605-4543460` | `Dmel_CG33196` | `NM_001258946.1:13` `exact`; `NM_001258947.3:15` `exact`; `NM_001273101.1:14` `exact`; `NM_001273103.1:13` `exact`; `NM_001273106.1:13` `exact`; `NM_001273107.1:13` `exact`; `NM_001273108.1:11` `exact` | `unknown` |
