Each report against its own `files.sha256` (`provenance/run-logs/check.reports.txt`, and one file for each report beside it): **[ran]**

```
report 006: 128 files listed, 128 hold
report 009: 121 files listed, 121 hold
report 010: 113 files listed, 113 hold
report 012: 80 files listed, 80 hold
report 013: 146 files listed, 146 hold
report 014: 141 files listed, 141 hold
```

The report of run 001 has no `files.sha256`. Its `merged_bams.sha256` is a tracked file of the clean checkout, without a change (`provenance/run-logs/check.report001.txt`; an empty status, then the path): **[ran]**

```
docs/dev/run-reports/001/provenance/counts/merged_bams.sha256
```

The checkout: its commit, the number of changed files, and the checksums and line counts of the two scripts, the list of introns of part S, and the draw (`provenance/run-logs/check.checkout.txt`): **[ran]**

```
6812005661447ece1b4d973fa024ca54192fd90a
0
f0dc4af35f0c00e60e27628051d7c4b0ae10a2038411dd0e31bca75ca0772fab  $C/docs/dev/run-specs/015/same_as_run_012.py
b05208a7d684aaaa27c110b43c967bec50e0086b6c7f34aa93092e2c078cd785  $C/docs/dev/run-specs/015/introns_of_part_s.tsv
df9d0c733f5f329860632fb66f1a0bd6ab3cec1118c6a5842f989b847be11076  $C/docs/dev/benchmarks/aligned_at_junction.py
c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384  $C/docs/dev/run-specs/014/draw.tsv
   5 $C/docs/dev/run-specs/015/introns_of_part_s.tsv
  16 $C/docs/dev/run-specs/014/draw.tsv
  21 total
```

The two checksums that the job scripts carry are those that `left-on-cluster.tsv` of run report 012 gives for its two records tables, and that of run report 013 for its own (`provenance/run-logs/check.records_sums.txt`): **[ran]**

```
70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c  /scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv
c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763  /scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv
c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763  /scratch/rranallo-benavidez/retrodetector-work/run013/work/short/records.tsv
```

**Part L,** three files against the manifests that the specification names (`provenance/run-logs/check.inputs_L.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
```

Their lines, of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 673,273 | 673,273 | 673,273 |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | 673,273 | 673,273 | 673,273 |

**Part S, `bam/transcripts.bam` and the evidence table of run 010, which step C reads:** the result of the check is `ok` (`provenance/run-logs/part_S.records.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv: OK
```

Lines of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv` | 100,270 | 100,270 | 100,270 |

**Part S, the rows of the genome stage of run 010, which step D reads:** the result of the check is `ok` (`provenance/run-logs/part_S.rows010.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv: OK
```

Lines of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv` | 100,270 | 100,270 | 100,270 |

**Part S, the rows of the genome stage of run 013 (`ROWS13`), which step E reads:** the result of the check is `ok` (`provenance/run-logs/part_S.rows013.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv: OK
```

Lines of the file, of the manifest, and of the specification: **[ran]**

| File | Lines of the file | Of the manifest | Of the specification |
|---|---:|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv` | 100,270 | 100,270 | 100,270 |
