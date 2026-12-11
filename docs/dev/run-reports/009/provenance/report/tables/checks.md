The inputs on scratch, each against the manifest that lists it (`provenance/run-logs/check.tx_bam.txt`, `check.run003_work.txt`, `check.run006_work.txt`; the digests asked for are in `not-copied.expected.sha256` and `left-on-cluster.expected.sha256`): **[ran]**

| Name | File | Bytes | SHA-256 asked for | Manifest | `sha256sum -c` |
|---|---|---:|---|---|---|
| `TX_BAM` | `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam` | 645,151,447 | `f7393ad535a7488c7ea5c1953cd96d22656c4605135c374cb97d17c2c022bc04` | `provenance/counts/merged_bams.sha256` of run report 001 | OK |
| `J` | `/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv` | 13,391,317 | `4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a` | `not-copied.tsv` of run report 003 | OK |
| `OLD_SUPPORT` | `/scratch/rranallo-benavidez/retrodetector-work/run003/work/replay/ont_run001/ont_run001.junction_support.tsv` | 220,337 | `0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd` | `not-copied.tsv` of run report 003 | OK |
| `BASE` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 110,496,888 | `3f36a76f3e7f015497bc0a12198e1e9566d7aaeed0dec8a480c63b707acd5eaa` | `left-on-cluster.tsv` of run report 006 | OK |
| `BASE_SUPPORT` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_support.tsv` | 226,764 | `8afe5694b367c24fd3a98543a71bc51a9ec6ab2c0e86b87f615eb183b75075a5` | `left-on-cluster.tsv` of run report 006 | OK |
| `GENOME` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam` | 3,147,288,483 | `d60c3f20da9d762a556f764c2354ec6e4f8c75a4b045e73a2f4a41e2b642fe92` | `left-on-cluster.tsv` of run report 006 | OK |

The two reports in the checkout against their own `files.sha256` (`provenance/run-logs/check.reports.txt`; every line of `check.report006.txt` and `check.report007.txt` ends with `OK`): **[ran]**

```
report 006: 128 files listed, 128 hold, 128 files in the folder but files.sha256
report 007: 176 files listed, 176 hold, 176 files in the folder but files.sha256
```
