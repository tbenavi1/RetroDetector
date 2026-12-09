
<!-- section: panel -->

`panel/a4.panel.json`

```json
{
  "first": "alleles/a4.at_ref.alleles.tsv",
  "second": "alleles/a4.at_iso1.alleles.tsv",
  "sample": 100,
  "seed": 4,
  "places": 1680,
  "places_by_group": {
    "concordant_empty": 8,
    "concordant_occupied": 292,
    "concordant_with_introns": 28,
    "discordant": 3,
    "not_assessed": 1313,
    "unresolved": 36
  },
  "in_panel_by_group": {
    "concordant_empty": 8,
    "concordant_occupied": 100,
    "concordant_with_introns": 28,
    "discordant": 3,
    "unresolved": 36
  },
  "in_panel": 175
}
```

`panel/a4.panel_report.json`

```json
{
  "panel": "panel/a4.panel.tsv",
  "older": "alleles/a4.at_a4old.alleles.tsv",
  "places": 175,
  "state_at_older_by_group": {
    "concordant_empty": {
      "occupied": 7,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 1,
      "unknown": 0
    },
    "concordant_occupied": {
      "occupied": 99,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 0,
      "unknown": 1
    },
    "concordant_with_introns": {
      "occupied": 27,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 0,
      "unknown": 1
    },
    "discordant": {
      "occupied": 3,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 0,
      "unknown": 0
    },
    "unresolved": {
      "occupied": 29,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 7,
      "unknown": 0
    }
  }
}
```

The same as a table:

| Group | Places | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` |
|---|---:|---:|---:|---:|---:|---:|
| `concordant_empty` | 8 | 7 | 0 | 0 | 1 | 0 |
| `concordant_occupied` | 100 | 99 | 0 | 0 | 0 | 1 |
| `concordant_with_introns` | 28 | 27 | 0 | 0 | 0 | 1 |
| `discordant` | 3 | 3 | 0 | 0 | 0 | 0 |
| `unresolved` | 36 | 29 | 0 | 0 | 7 | 0 |
