Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it): **[ran]**

```
report 009: 121 files listed, 121 hold
report 013: 146 files listed, 146 hold
report 015: 180 files listed, 180 hold
report 016: 88 files listed, 88 hold
```

The checkout: its commit, the number of changed files, and the checksums and line counts of the scripts, the groups, and the draw (`provenance/run-logs/check.checkout.txt`): **[ran]**

```
fe838ca58e52367ce09b226bf13b6859a6e10b8d
0
488ad06c7445434ebe108ccdad392dde88d5976e018d3a5afb19ca9ad7ed5475  $C/docs/dev/benchmarks/shared_loss.py
03f7bebab0d78ef509952e2a0fd6ff60115b51f90b3f480ed22181270ba68202  $C/docs/dev/benchmarks/aligned_at_junction.py
90ba4befab0e2ad9e54b7ddabcb46ba200977034dcc87247263e1a4256067d64  $C/docs/dev/run-specs/017/shared_adds_up.py
273e58e300e3dfc65e2a64de4503120b59dcd9b5edd0d443da2160d68782b753  $C/docs/dev/run-specs/017/groups_of_run_016.py
5123672e11df226e5ad8f82b2a75589d1804a3dcd3391547fee76a511c9b174d  $C/docs/dev/run-specs/017/groups.tsv
14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5  $C/docs/dev/run-specs/017/provisional_draw.tsv
   43 $C/docs/dev/run-specs/017/groups.tsv
   94 $C/docs/dev/run-specs/017/provisional_draw.tsv
  137 total
```

**The draw of the review agent,** against the SHA-256 that the specification gives, `14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5` (`provenance/run-logs/check.draw.txt`): **[ran]**

```
$C/docs/dev/run-specs/017/provisional_draw.tsv: OK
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

The result of the check of part S is `ok` (`provenance/run-logs/part_S.inputs.txt`). The checksums that the manifests give for the two records tables and for `ROWS13` are those that the specification gives. **[ran]**
