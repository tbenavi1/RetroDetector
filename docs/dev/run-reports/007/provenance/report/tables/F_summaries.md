`panel/truth.k11_w3.summary.json`, whole:

```json
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "rows",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "rows": "75b8d2d30ba0b82b285011dbe2cbb375655c00f11c26d0c9ff8b1dc0dcc4e508",
    "per_junction": "0b88984e17d74b1bcc4b03bba20c47e2cac847e194e0f8b3ee40f783c0ebbdca",
    "junction_table": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
    "places": "8a0bf6e0c0ce4ed945c68f258008108bc46d378c41982c6bb931edcf3b32d45e",
    "alleles:iso1": "04fb83fb1bc4ee18932aadf491adadb3804526f30e798827b0a2955d0385a2a6",
    "alleles:a4": "369dcc4fa42aaf944b882cec35951eafb6205960e7a6bbdd60c6a6d19c4a9985",
    "alleles:a4old": "7ebd14cae1bd855eab23d2786b9c3b27b30afdfac1ae89f1f0d9f2974fa02cf5"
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
  "retrocopy_junctions": {
    "all": 185,
    "eligible": 185,
    "joined": 92,
    "joined_exactly": 86,
    "joined_within_3": 92,
    "joined_on_the_other_strand": 0,
    "joined_in_a_row_that_is_set_aside": 0,
    "row_in_another_state": 0,
    "row_elsewhere_in_the_retrogene": 0,
    "no_row": 93,
    "intron_not_in_the_junction_table": 0,
    "intron_only_under_another_gene": 0,
    "set_aside": 0,
    "uninformative": 0,
    "joined_only_in_a_row_of_another_gene": 0
  },
  "other_junctions": {
    "joined_at_an_end_of_the_stretch": 1,
    "no_row": 13,
    "nothing_at_the_stretch": 1
  },
  "introns_that_another_gene_has_as_well": 0,
  "found_by_a_junction": {
    "verified": {
      "no": 31,
      "yes": 34
    },
    "ambiguous": {
      "no": 8,
      "yes": 5
    },
    "intron_present": {},
    "not_assessable": {
      ".": 19
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no": 29,
      "yes": 33
    }
  },
  "place_at_the_retrogene": {
    "verified": {
      "no_place": 31,
      "place_of_the_parent": 34
    },
    "ambiguous": {
      "no_place": 8,
      "place_of_the_parent": 5
    },
    "intron_present": {},
    "not_assessable": {
      "no_place": 14,
      "place_of_another_gene": 1,
      "place_of_the_parent": 4
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no_place": 29,
      "place_of_the_parent": 33
    }
  },
  "state_in_iso1": {
    "verified": {
      ".": 31,
      "occupied": 33,
      "unknown": 1
    },
    "ambiguous": {
      ".": 8,
      "occupied": 5
    },
    "intron_present": {},
    "not_assessable": {
      ".": 15,
      "occupied": 4
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 29,
      "occupied": 32,
      "unknown": 1
    }
  },
  "state_in_a4": {
    "verified": {
      ".": 31,
      "occupied": 32,
      "unknown": 1,
      "unresolved": 1
    },
    "ambiguous": {
      ".": 8,
      "occupied": 4,
      "unknown": 1
    },
    "intron_present": {},
    "not_assessable": {
      ".": 15,
      "occupied": 3,
      "unknown": 1
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 29,
      "occupied": 31,
      "unknown": 1,
      "unresolved": 1
    }
  },
  "state_in_a4old": {
    "verified": {
      ".": 31,
      "occupied": 31,
      "unknown": 2,
      "unresolved": 1
    },
    "ambiguous": {
      ".": 8,
      "occupied": 4,
      "unknown": 1
    },
    "intron_present": {},
    "not_assessable": {
      ".": 15,
      "occupied": 3,
      "unknown": 1
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 29,
      "occupied": 30,
      "unknown": 2,
      "unresolved": 1
    }
  }
}
```

`panel/truth.k13_w5.summary.json`, whole:

```json
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "rows",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "rows": "2f77a939bf063681fcd201debde8607f4d04d26054d179363476068518e96929",
    "per_junction": "da0d4fb7ced504f29836a9473e3a779966d7479814e6c0c3400f7aacb98cc925",
    "junction_table": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
    "places": "efc0f49d372752e0e6ea49ceb9107bea0798b5ad25fdabd26b8894315de9b8a9",
    "alleles:iso1": "aa16733c2303298acc5fed2fbd77faaa482f9f255e1e1e27046644f047ad77f2",
    "alleles:a4": "266ea2f2ab87a7496b0032942666b3b2720d1fbce7b6b5fad4f7a113366cb6a0",
    "alleles:a4old": "e2f84b21145166cec6a95f76d5b396ae987017fc0913c89375c50a1bd9ad98b4"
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
  "retrocopy_junctions": {
    "all": 185,
    "eligible": 185,
    "joined": 69,
    "joined_exactly": 65,
    "joined_within_3": 69,
    "joined_on_the_other_strand": 0,
    "joined_in_a_row_that_is_set_aside": 0,
    "row_in_another_state": 0,
    "row_elsewhere_in_the_retrogene": 0,
    "no_row": 116,
    "intron_not_in_the_junction_table": 0,
    "intron_only_under_another_gene": 0,
    "set_aside": 0,
    "uninformative": 0,
    "joined_only_in_a_row_of_another_gene": 0
  },
  "other_junctions": {
    "no_row": 13,
    "nothing_at_the_stretch": 2
  },
  "introns_that_another_gene_has_as_well": 0,
  "found_by_a_junction": {
    "verified": {
      "no": 37,
      "yes": 28
    },
    "ambiguous": {
      "no": 11,
      "yes": 2
    },
    "intron_present": {},
    "not_assessable": {
      ".": 19
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no": 35,
      "yes": 27
    }
  },
  "place_at_the_retrogene": {
    "verified": {
      "no_place": 35,
      "place_of_another_gene": 2,
      "place_of_the_parent": 28
    },
    "ambiguous": {
      "no_place": 11,
      "place_of_the_parent": 2
    },
    "intron_present": {},
    "not_assessable": {
      "no_place": 15,
      "place_of_another_gene": 1,
      "place_of_the_parent": 3
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no_place": 33,
      "place_of_another_gene": 2,
      "place_of_the_parent": 27
    }
  },
  "state_in_iso1": {
    "verified": {
      ".": 37,
      "occupied": 28
    },
    "ambiguous": {
      ".": 11,
      "occupied": 2
    },
    "intron_present": {},
    "not_assessable": {
      ".": 16,
      "occupied": 3
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 35,
      "occupied": 27
    }
  },
  "state_in_a4": {
    "verified": {
      ".": 37,
      "occupied": 27,
      "unresolved": 1
    },
    "ambiguous": {
      ".": 11,
      "occupied": 2
    },
    "intron_present": {},
    "not_assessable": {
      ".": 16,
      "occupied": 2,
      "unknown": 1
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 35,
      "occupied": 27
    }
  },
  "state_in_a4old": {
    "verified": {
      ".": 37,
      "occupied": 27,
      "unresolved": 1
    },
    "ambiguous": {
      ".": 11,
      "occupied": 2
    },
    "intron_present": {},
    "not_assessable": {
      ".": 16,
      "occupied": 2,
      "unknown": 1
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 35,
      "occupied": 27
    }
  }
}
```
