The reports in the checkout that this run reads, each against its own `files.sha256` (`provenance/run-logs/check.reports.txt`): **[ran]**

```
report 006: 128 files listed, 128 hold
report 009: 121 files listed, 121 hold
report 010: 113 files listed, 113 hold
report 012: 80 files listed, 80 hold
report 013: 146 files listed, 146 hold
```

Among them, the manifests and tables that this run reads (`check.tables_read.txt`): **[ran]**

```
left-on-cluster.tsv: OK
long/aligned.introns.tsv: OK
short/aligned.introns.tsv: OK
left-on-cluster.tsv: OK
left-on-cluster.tsv: OK
left-on-cluster.tsv: OK
compare/rule.changed_rows.tsv: OK
```

The report of run 001 has no `files.sha256`. Its `provenance/counts/merged_bams.sha256` is a tracked file of a clean checkout: `git status --porcelain` of that folder printed nothing, and `git ls-files` names the file (`check.report001.txt`): **[ran]**

```
docs/dev/run-reports/001/provenance/counts/merged_bams.sha256
```

The draw (`draw.expected.sha256`, `check.draw.txt`, and `check.draw.lines.txt`): the SHA-256 of the specification, and 16 lines: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run014/RetroDetector/docs/dev/run-specs/014/draw.tsv: OK
16
```

The four files of part L against their manifests (`inputs_L.expected.sha256` and `check.inputs_L.txt`): `RECORDS_L` by `left-on-cluster.tsv` of run report 012, `ROWS_L` by that of run report 009, `TX_BAM` by `provenance/counts/merged_bams.sha256` of run report 001, and `GENOME_L` by `left-on-cluster.tsv` of run report 006: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam: OK
```

The digest that the manifest of run report 012 gives for `RECORDS_L` is the one that the specification gives: the job compared the two before it took a checksum. The line counts of part L (`check.lines_L.tsv`: the file, its lines, the lines of its manifest, and the lines of the specification): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run012/work/long/records.tsv	673273	673273	673273
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv	673273	673273	673273
/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam	83467	83467	83467
```

The four files of part S against their manifests (`inputs_S.expected.sha256` and `check.inputs_S.txt`): `RECORDS_S` by `left-on-cluster.tsv` of run report 012, with the digest of the specification, and the three files of `W10` by `left-on-cluster.tsv` of run report 010: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam: OK
```

The line counts of part S (`check.lines_S.tsv`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run012/work/short/records.tsv	100270	100270	100270
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv	100270	100270	100270
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam	107090	107090	107090
```

The result that the job of the checks wrote for part S (`part_S.inputs.txt`) is `ok`, so steps C and D ran. **[ran]**

The table of the rows that run 013 changed (`check.changed_rows.txt`): `in the checkout: /scratch/rranallo-benavidez/retrodetector-work/run014/RetroDetector/docs/dev/run-reports/013/compare/rule.changed_rows.tsv`. **[ran]**
