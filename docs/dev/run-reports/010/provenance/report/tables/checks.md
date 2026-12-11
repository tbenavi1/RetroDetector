The two files of reads, against `downloads.sha256` of run report 001 (`provenance/run-logs/check.reads.txt`): **[ran]**

```
SRR10728584_1.fastq.gz: OK
SRR10728584_2.fastq.gz: OK
```

`TX` and `J`, against `left-on-cluster.tsv` of run report 005 (the digests asked for are in `run005.expected.sha256`) (`provenance/run-logs/check.run005_work.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa: OK
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv: OK
```

The same two digests against those that the specification gives (`provenance/run-logs/check.specification.txt`): **[ran]**

```
the digests of TX and J in left-on-cluster.tsv of run report 005 are those of the specification
```

`GENOME`, against `left-on-cluster.tsv` of run report 004 (`run004.expected.sha256`) (`provenance/run-logs/check.run004_work.txt`): **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa: OK
```

`OLD_TX_BAM`, against `merged_bams.sha256` of run report 001 (`provenance/run-logs/check.old_tx_bam.txt`): **[ran]**

```
results/BAMS/ncbi_dmel/ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam: OK
```

The three legacy lists, against `result-files.sha256` of run report 001 (`provenance/run-logs/check.legacy.txt`): **[ran]**

```
result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads.no_alternate.numspannedjunctions.tsv: OK
result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads.no_non_overlapping.numspannedjunctions.tsv: OK
result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads.numspannedjunctions.tsv: OK
```

9 of 9 files hold. The inputs as `ls -l` gave them are in `provenance/run-logs/inputs.ls.txt`. **[ran]**
