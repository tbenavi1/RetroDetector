Step D printed (`provenance/run-logs/D.molecules.txt` and `D.records.txt`): **[ran]**

```
1 drawn introns, 1 sites, 0 drawn introns with a candidate, 0 with a context site
6 transcript records and 10 genome records of 5 molecules
```

Neither command stopped. `--lines 669` took the one line. **[ran]**

**What is known beforehand, from the committed table of run 012,** statement by statement: **[ran]**

| The specification says | The run found |  |
|---|---|---|
| The intron is line 439 of the short table | line 439 of `docs/dev/run-reports/012/short/aligned.introns.tsv`, with the header as line 1 | holds |
| On the pairs the intron has 599 molecules, of which 585 count | 599 molecules, 585 that count | holds |
| None is direct | 0 direct | holds |
| `aligned_5` leaves 0, `boundary_aligned` 161, and `not_crossed` 208 (the table of run 012) | 0, 161, and 208 in that table | holds |
| No molecule can be of the class `possible_shift` | 0 of that class | holds |
| There is no other site | 0 candidates and 0 context sites | holds |
| On the long reads the same intron has 162 molecules that count and 4 direct ones (step A) | 162 and 4 | holds |
