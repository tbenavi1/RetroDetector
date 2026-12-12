The nine files on scratch against the manifests that the specification names (`sha256sum -c`, `provenance/run-logs/check.inputs.txt`; the digests that were expected are in `provenance/run-logs/inputs.expected.sha256`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_intron_support.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_support.tsv: OK
```

The digest that the specification itself gives for `PLACES`, `84fcecf1...5a9e`, is on 1 line of the digests that were expected, so it is the digest of `left-on-cluster.tsv` of run report 011 and of the file. **[ran]**

Sizes and lines of `E`, `ROWS`, and `PLACES` (`provenance/run-logs/check.lines.tsv`): **[ran]**

| File | Bytes | Lines |
|---|---:|---:|
| `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 110,496,888 | 673,273 |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | 142,109,840 | 673,273 |
| `/scratch/rranallo-benavidez/retrodetector-work/run011/work/all/probe50.rows.tsv` | 159,393,199 | 673,273 |

The reports in the checkout against their own `files.sha256` (`provenance/run-logs/check.reports.txt`): **[ran]**

```
report 006: 128 files listed, 128 hold
report 009: 121 files listed, 121 hold
report 010: 113 files listed, 113 hold
report 011: 75 files listed, 75 hold
```

The five tables of those reports that this run reads (`provenance/run-logs/check.tables_read.txt`): **[ran]**

```
genome/cli.w10/cli.w10.genome_intron_support.tsv: OK
genome/cli.w10/cli.w10.genome_support.tsv: OK
compare/probe50.junctions.tsv: OK
all/probe50.summary.json: OK
genome/iso1/iso1.genome_evidence.summary.json: OK
```
