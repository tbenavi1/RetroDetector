The files of part S against their manifests (`provenance/run-logs/inputs_S.expected.sha256` and `check.inputs_S.txt`). The first is the junction table `J` by the digest of the specification, the next eight are the files of `W10` by `left-on-cluster.tsv` of run report 010, and the last two are the summary of the evidence of run 010, on scratch and in the checkout, by the digest of the specification: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/transcripts.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/bam/genome.bam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_support.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/compare/distances.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/read_names.txt: OK
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.summary.json: OK
/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector/docs/dev/run-reports/010/evidence/iso1/iso1.junction_evidence.summary.json: OK
```

The job wrote: "the seven digests of the specification are those of left-on-cluster.tsv of run report 010". `cmp` found the summary on scratch and the one in the checkout the same. **[ran]**

The line counts of part S that the specification gives (`check.lines_S.tsv`: the file, its lines, and the lines of the specification): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_evidence.tsv	100270	100270
/scratch/rranallo-benavidez/retrodetector-work/run010/work/evidence/iso1/iso1.junction_support.tsv	2403	2403
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/supporting.sam	107090	107090
/scratch/rranallo-benavidez/retrodetector-work/run010/work/genome/iso1/iso1.genome_evidence.tsv	100270	100270
/scratch/rranallo-benavidez/retrodetector-work/run010/work/compare/distances.tsv	99436	99436
```

The files of part L against their manifests (`inputs_L.expected.sha256` and `check.inputs_L.txt`): the evidence and the genome records of run 006 by `left-on-cluster.tsv` of run report 006, `JL` by `not-copied.tsv` of run report 003, `ROWS9` by `left-on-cluster.tsv` of run report 009, and the summary of the evidence of run 006, on scratch and in the checkout, by the digest of the specification: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam: OK
/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.summary.json: OK
/scratch/rranallo-benavidez/retrodetector-work/run013/RetroDetector/docs/dev/run-reports/006/evidence/ont_run001.junction_evidence.summary.json: OK
```

The line counts of part L (`check.lines_L.tsv`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv	673273	673273
/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam	83467	83467
/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv	673273	673273
```

The result that the job of the checks wrote for part L (`part_L.inputs.txt`) is `ok`, so part L ran. **[ran]**

The reports in the checkout that this run reads, each against its own `files.sha256` (`check.reports.txt`): **[ran]**

```
report 006: 128 files listed, 128 hold
report 009: 121 files listed, 121 hold
report 010: 113 files listed, 113 hold
report 012: 80 files listed, 80 hold
```

Among them, the tables that part S reads from the reports of runs 010 and 012 (`check.tables_read_S.txt`): **[ran]**

```
compare/between_genes.gene_pairs.tsv: OK
compare/between_genes.introns.tsv: OK
compare/between_genes.legacy.tsv: OK
compare/between_genes.summary.json: OK
genome/iso1/iso1.genome_evidence.summary.json: OK
genome/iso1/iso1.genome_intron_support.tsv: OK
genome/iso1/iso1.genome_support.tsv: OK
short/aligned.conditions.tsv: OK
short/aligned.introns.tsv: OK
short/aligned.junctions.tsv: OK
short/aligned.kinds.tsv: OK
short/aligned.summary.json: OK
```
