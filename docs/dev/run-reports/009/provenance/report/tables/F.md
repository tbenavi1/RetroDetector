`panel/evidence.w10.check.json`, whole: **[ran]**

```
{
  "published": "/scratch/rranallo-benavidez/retrodetector-work/run009/RetroDetector/docs/dev/run-reports/007/panel/detector.run003.summary.json",
  "made": "panel/evidence.w10.summary.json",
  "checks": {
    "rule": true,
    "rule_version": true,
    "mode": true,
    "tolerance": true,
    "panel_digest": true,
    "entries": true,
    "entries_by_outcome": true,
    "retrocopy_junctions": true,
    "parent_detected": true,
    "junction_table_sha256": true,
    "support_sha256_is_the_one_given": true,
    "every_other_field_of_the_summary": true,
    "the_entries_table_whole": true,
    "the_junctions_table_whole": true,
    "every_entry": true,
    "every_junction": true
  },
  "verified_entries": 65,
  "verified_entries_with_parent_detected": 16,
  "verified_junctions_that_show_the_copy": 146,
  "of_those_called": 41,
  "same": true
}
```

16 of 16 checks hold, and `same` is `true`. **[ran]**

The result, from the check and from `panel/evidence.w10.summary.json`, beside what run 007 published (`docs/dev/run-reports/007/panel/detector.run003.summary.json`): **[ran]**

|  | This run, window of 10 | Run 007, as published |
|---|---:|---:|
| Verified entries | 65 | 65 |
| Verified entries with the parent detected | 16 | 16 |
| Junctions of verified entries that show the copy | 146 | (by grouping the table) |
| Of those, called | 41 | (by grouping the table) |
| Retrocopy junctions of all entries | 185 | 185 |
| Of those, called | 52 | 52 |
| Ambiguous entries with the parent detected | 3 | 3 |
| SHA-256 of the support table that was scored | `8afe5694b367c24f…` | `0edcd690d6a08259…` |

`panel/evidence.w10.summary.json`, whole: **[ran]**

```
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "support",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "support": "8afe5694b367c24fd3a98543a71bc51a9ec6ab2c0e86b87f615eb183b75075a5",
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
