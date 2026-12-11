`panel/detector.run003.summary.json`, whole:

```json
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "support",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "support": "0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd",
    "junction_table": "4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a"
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
  "the_table_tells_resolved_support": false,
  "the_table_tells_support_before_the_genome_evidence": false,
  "retrocopy_junctions": {
    "all": 185,
    "called": 52,
    "support_below_the_minimum": 2,
    "no_support": 131,
    "intron_not_in_the_junction_table": 0
  },
  "parent_detected": {
    "verified": {
      "no": 49,
      "yes": 16
    },
    "ambiguous": {
      "no": 10,
      "yes": 3
    },
    "intron_present": {},
    "not_assessable": {
      ".": 19
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no": 46,
      "yes": 16
    }
  }
}
```

#### G1. `parent_detected` (`panel/detector.run003.summary.json`)

| Entries | Entries | The junction table could assess | `intron_not_in_the_junction_table` | `parent_detected` `yes` | `no` | dot |
|---|---:|---:|---:|---:|---:|---:|
| the 65 verified entries | 65 | 65 | 0 | 16 | 49 | 0 |
| the 13 ambiguous entries | 13 | 13 | 0 | 3 | 10 | 0 |
| the 62 verified entries of the strict reading | 62 | 62 | 0 | 16 | 46 | 0 |

#### G2. The 185 junctions that the panel shows as a retrocopy

| Count | Junctions |
|---|---:|
| all | 185 |
| `called` | 52 |
| `support_below_the_minimum` | 2 |
| `no_support` | 131 |
| `intron_not_in_the_junction_table` | 0 |

By the outcome of the entry, from `panel/detector.run003.junctions.tsv`:

| Outcome of the entry | `result` | Junctions |
|---|---|---:|
| `ambiguous` | `called` | 11 |
| `ambiguous` | `no_support` | 28 |
| `verified` | `called` | 41 |
| `verified` | `no_support` | 103 |
| `verified` | `support_below_the_minimum` | 2 |

`parent_detected_on_resolved` in `panel/detector.run003.entries.tsv`: a dot for 97 entries. The summary has `the_table_tells_resolved_support` false and no count of it. **[ran]**

`other_junctions_called` in the table of entries: 0 for 97 entries. **[ran]**
