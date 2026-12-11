`panel/legacy.run001.summary.json`, whole:

```json
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "calls",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "calls": "39682980353f7f49a5622caa950221fed5b1726c57e5bb13855362c3ad98a04b"
  },
  "entries": 97,
  "entries_by_outcome": {
    "verified": 65,
    "ambiguous": 13,
    "intron_present": 0,
    "not_assessable": 19
  },
  "entries_with_mixed_junction_evidence": [
    "36"
  ],
  "calls": 145,
  "calls_on_a_contig_that_the_panel_names": 144,
  "calls_at_a_retrogene_of_the_panel": 21,
  "call": {
    "verified": {
      "call_at_the_retrogene_of_another_gene": 2,
      "call_at_the_retrogene_of_the_parent": 14,
      "no_call": 49
    },
    "ambiguous": {
      "call_at_the_retrogene_of_the_parent": 1,
      "no_call": 11,
      "parent_called_elsewhere_only": 1
    },
    "intron_present": {},
    "not_assessable": {
      "call_at_the_retrogene_of_the_parent": 4,
      "no_call": 15
    },
    "verified_without_the_parents_that_no_list_holds": {
      "call_at_the_retrogene_of_another_gene": 2,
      "call_at_the_retrogene_of_the_parent": 14,
      "no_call": 46
    }
  }
}
```

#### H1. `call` (`panel/legacy.run001.summary.json`)

| Entries | Entries | `call_at_the_retrogene_of_the_parent` | `call_at_the_retrogene_of_another_gene` | `parent_called_elsewhere_only` | `no_call` |
|---|---:|---:|---:|---:|---:|
| the 65 verified entries | 65 | 14 | 2 | 0 | 49 |
| the 13 ambiguous entries | 13 | 1 | 0 | 1 | 11 |
| the 62 verified entries of the strict reading | 62 | 14 | 2 | 0 | 46 |

| Count | Value |
|---|---:|
| `calls` | 145 |
| `calls_on_a_contig_that_the_panel_names` | 144 |
| `calls_at_a_retrogene_of_the_panel` | 21 |
