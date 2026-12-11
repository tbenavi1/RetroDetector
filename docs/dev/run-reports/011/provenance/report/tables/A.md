`provenance/run-logs/A.comparison.txt`, what the three `cmp` commands gave: **[ran]**

```
opposed/probe50.rows.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/benchmarks/opposed_readings/probe50.rows.tsv, byte for byte
opposed/probe50.introns.tsv is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/benchmarks/opposed_readings/probe50.introns.tsv, byte for byte
opposed/probe50.summary.json is /scratch/rranallo-benavidez/retrodetector-work/run011/RetroDetector/docs/dev/benchmarks/opposed_readings/probe50.summary.json, byte for byte
```

The three files, as made on the cluster (`provenance/run-logs/sizes_and_lines.tsv`): **[ran]**

| File | Bytes | Lines |
|---|---:|---:|
| `opposed/probe50.rows.tsv` | 3,149,018 | 11,310 |
| `opposed/probe50.introns.tsv` | 15,880 | 121 |
| `opposed/probe50.summary.json` | 8,680 | 330 |

The summary has 11,309 rows, 4,771 read names, 120 introns, and 94 genes, with 0 rows that the annotation does not have and 0 with another gene there. **[ran]**
