Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it): **[ran]**

```
report 009: 121 files listed, 121 hold
report 013: 146 files listed, 146 hold
report 015: 180 files listed, 180 hold
```

The checkout: its commit, the number of changed files, and the checksums and line counts of the two scripts, the draw, and the list of introns of part S (`provenance/run-logs/check.checkout.txt`): **[ran]**

```
e4ded5947426d4551ff9ef831e07b1db40c071ca
0
865605d622147df027fca872d295a771be56e327321eb9a335f70a45fb9fec85  $C/docs/dev/benchmarks/aligned_at_junction.py
60c8895f541336d154ccdc39c14fedc76293c58641b3052cee4f55e835c5f64a  $C/docs/dev/run-specs/016/lost_adds_up.py
c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384  $C/docs/dev/run-specs/014/draw.tsv
b05208a7d684aaaa27c110b43c967bec50e0086b6c7f34aa93092e2c078cd785  $C/docs/dev/run-specs/015/introns_of_part_s.tsv
  16 $C/docs/dev/run-specs/014/draw.tsv
   5 $C/docs/dev/run-specs/015/introns_of_part_s.tsv
  21 total
```

**Part L,** the records table of run 015 and the rows of run 009, against the manifests that the specification names (`provenance/run-logs/check.inputs_L.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run015/work/long/records.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
```

Their lines, of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run015/work/long/records.tsv` | 673,273 | 673,273 | 673,273 |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | 673,273 | 673,273 | 673,273 |

**Part S,** the records table of run 015 and the rows of run 013, against the manifests that the specification names (`provenance/run-logs/check.inputs_S.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run015/work/short/records.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv: OK
```

Their lines, of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run015/work/short/records.tsv` | 100,270 | 100,270 | 100,270 |
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv` | 100,270 | 100,270 | 100,270 |

The result of the check of part S is `ok` (`provenance/run-logs/part_S.inputs.txt`). The checksums that the two manifests give for the two records tables and for `ROWS13` are those that the specification gives. **[ran]**
