The inputs on scratch, each against the manifest that lists it (`provenance/run-logs/check.run005_work.txt` and `check.run006_work.txt`; the digests asked for are in `run005.expected.sha256` and `run006.expected.sha256`): **[ran]**

| Name | File | Bytes | SHA-256 asked for | Manifest | `sha256sum -c` |
|---|---|---:|---|---|---|
| `J` | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | 11,729,494 | `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` | `left-on-cluster.tsv` of run report 005 | OK |
| `T` | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.transcripts.tsv` | 6,938,040 | `d0e0308cb33fa28cef3c883c6659362462799c7e07c6ed8efbf848254d44f6dc` | `left-on-cluster.tsv` of run report 005 | OK |
| `E` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 110,496,888 | `3f36a76f3e7f015497bc0a12198e1e9566d7aaeed0dec8a480c63b707acd5eaa` | `left-on-cluster.tsv` of run report 006 | OK |
| `G` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam` | 3,147,288,483 | `d60c3f20da9d762a556f764c2354ec6e4f8c75a4b045e73a2f4a41e2b642fe92` | `left-on-cluster.tsv` of run report 006 | OK |
| `ALL` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/ont_run001.probe50/ont_run001.probe50.genome_evidence.tsv` | 142,109,840 | `1411a6b6f5599948fa864ed52dc792cad58ce14cc1149275836a0f43e3a4abb0` | `left-on-cluster.tsv` of run report 006 | OK |

`ALL` has 673,273 lines (`wc -l`, `provenance/run-logs/check.lines_of_ALL.txt`), as the specification gives. **[ran]**

The tables of runs 003 and 006 that the steps read are in the checkout. Every file of the two reports was checked against the report's own `files.sha256` (`provenance/run-logs/check.reports.txt`; every line of `check.report003.txt` and `check.report006.txt` ends with `OK`): **[ran]**

```
report 003: 101 files listed, 101 hold
report 006: 128 files listed, 128 hold
```

The three summaries of `reading_places.py` hold the checksums of what they read (`inputs_sha256`). `junctions` is `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` and `transcripts` is `d0e0308cb33fa28cef3c883c6659362462799c7e07c6ed8efbf848254d44f6dc` in all three, which are the digests of `J` and `T` above, and `calls` is `ea364b6b6e61fc91c2fa4371f2982d0633cbb6db87760da66c5bc202a04a19ac`: the three are the same in the three summaries. **[ran]**
