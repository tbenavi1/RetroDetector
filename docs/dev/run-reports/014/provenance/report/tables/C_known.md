Step C printed (`provenance/run-logs/C.molecules.txt` and `C.records.txt`): **[ran]**

```
3 drawn introns, 7 sites, 2 drawn introns with a candidate, 1 with a context site
118 transcript records and 42 genome records of 15 molecules
```

Neither command stopped: the script's own counts at each of the 7 sites of the pairs are those of run 012, and every record of the examples was the one that they name. `--shared-only` took 3 lines of the draw: line 842 (`CG40196`, `draw`), line 480 (`CG2033`, `targeted`), line 533 (`CG3019`, `targeted`). **[ran]**

**What is known beforehand, from the committed tables,** statement by statement: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| 7 sites in all, 2 drawn introns with a candidate, and 1 with a context site | 7, 2, and 1 | holds |
| `CG40196`: 120, 0, and 120 molecules that count, direct ones, and shifted ones | 120, 0, and 120 | holds |
| `CG2033`: 58, 1, and 57 molecules that count, direct ones, and shifted ones | 58, 1, and 57 | holds |
| `CG3019`: 46, 0, and 46 molecules that count, direct ones, and shifted ones | 46, 0, and 46 | holds |
| The two candidates of `CG2033` have 59 and 38 molecules that count and its context site has 56, all of them direct | 59 (59 direct), 38 (38 direct), and 56 (56 direct) | holds |
| Without an inserted base, the direct molecules are 59 of the 59 at the candidate 4 bases on and 1 of the 38 at the one 8 bases on | 59 of 59, and 1 of 38 | holds |
| The candidate of `CG3019` has 46, all direct | candidate: 46 that count, 46 direct | holds |
