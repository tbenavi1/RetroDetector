The records of the two files, from `samtools flagstat`. Both files hold mapped records only (`samtools view -F 4`): **[ran]**

|  | `bam/transcripts.bam` | `bam/genome.bam` |
|---|---:|---:|
| Records | 87,315,431 | 78,941,969 |
| Primary | 30,694,240 | 78,362,603 |
| Secondary | 0 | 0 |
| Supplementary | 56,621,191 | 579,366 |
| Paired in sequencing | 30,694,240 | 78,362,603 |
| Properly paired | 21,222,334 | 77,629,280 |
| With mate mapped to a different reference | 7,925,974 | 329,724 |

**No secondary record in either file,** as the specification expects. In the alignment to the transcripts, 56,621,191 of 87,315,431 records (64.8%) are supplementary. **[ran]** `between_genes.py` says of this: with the workflow's options `bwa mem` writes every place of a read as a record. **[read]**

`bam/transcripts.flagstat.txt`, whole: **[ran]**

```
87315431 + 0 in total (QC-passed reads + QC-failed reads)
30694240 + 0 primary
0 + 0 secondary
56621191 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
87315431 + 0 mapped (100.00% : N/A)
30694240 + 0 primary mapped (100.00% : N/A)
30694240 + 0 paired in sequencing
15379578 + 0 read1
15314662 + 0 read2
21222334 + 0 properly paired (69.14% : N/A)
29292716 + 0 with itself and mate mapped
1401524 + 0 singletons (4.57% : N/A)
7925974 + 0 with mate mapped to a different chr
7917683 + 0 with mate mapped to a different chr (mapQ>=5)
```

`bam/genome.flagstat.txt`, whole: **[ran]**

```
78941969 + 0 in total (QC-passed reads + QC-failed reads)
78362603 + 0 primary
0 + 0 secondary
579366 + 0 supplementary
0 + 0 duplicates
0 + 0 primary duplicates
78941969 + 0 mapped (100.00% : N/A)
78362603 + 0 primary mapped (100.00% : N/A)
78362603 + 0 paired in sequencing
39219258 + 0 read1
39143345 + 0 read2
77629280 + 0 properly paired (99.06% : N/A)
78278802 + 0 with itself and mate mapped
83801 + 0 singletons (0.11% : N/A)
329724 + 0 with mate mapped to a different chr
113808 + 0 with mate mapped to a different chr (mapQ>=5)
```

The last lines of the standard error of `bwa mem` for the transcripts (`provenance/run-logs/B.bwa_mem.transcripts.stderr.txt` has all of it): **[ran]**

```
[main] Version: 0.7.17-r1188
[main] CMD: bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t 32 -R @RG\tID:SRR10728584\tSM:ISO1\tPL:ILLUMINA index/transcripts /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_1.fastq.gz /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_2.fastq.gz
[main] Real time: 666.376 sec; CPU: 9972.779 sec
```

The last lines of the standard error of `bwa mem` for the genome (`provenance/run-logs/B.bwa_mem.genome.stderr.txt` has all of it): **[ran]**

```
[main] Version: 0.7.17-r1188
[main] CMD: bwa mem -K 100000000 -t 32 -R @RG\tID:SRR10728584\tSM:ISO1\tPL:ILLUMINA index/genome /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_1.fastq.gz /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_2.fastq.gz
[main] Real time: 673.337 sec; CPU: 13910.886 sec
```
