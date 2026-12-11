The counts of `genome/supporting.sam` and `genome/read_names.txt` (`provenance/run-logs/B.counts.txt`):

```
names: 60986
records: 83467
names with a record: 60985
secondary (flag 256): 13824
supplementary (flag 2048): 8658
unmapped (flag 4): 0
supplementary with hard clips only: 8658
supplementary with soft clips only: 0
supplementary with both: 0
supplementary with neither: 0
primary records: 60985
primary records with a hard clip: 0
secondary records with a hard clip: 0
secondary records without a sequence: 13824
```

The `@PG` lines of `GENOME_BAM` (`provenance/run-logs/B.pg_lines.txt`). The last one is the `samtools view -H` of this step itself:

```
@PG	ID:minimap2	PN:minimap2	VN:2.24-r1122	CL:minimap2 -x map-hifi -t 31 -a results/Genome/ncbi_dmel/ncbi_dmel.genome.pacbio_hifi.mmi Downloads/SRR10238607.fastq.gz
@PG	ID:samtools	PN:samtools	PP:minimap2	VN:1.16.1	CL:samtools view -F 4 -@ 32 -b -o results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.bam results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.sam
@PG	ID:samtools.1	PN:samtools	PP:samtools	VN:1.16.1	CL:samtools sort -@ 32 -o results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.sorted.bam results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.bam
@PG	ID:samtools.2	PN:samtools	PP:samtools.1	VN:1.16.1	CL:samtools merge -@ 32 -o results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam results/BAMS/ncbi_dmel/A4xISO1_F1/genome/pacbio_hifi/ncbi_dmel.A4xISO1_F1.genome.pacbio_hifi.1.sorted.bam
@PG	ID:samtools.3	PN:samtools	PP:samtools.2	VN:1.16.1	CL:samtools view -H /scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam
```

The read groups of the evidence table, `cut -f2` of it without the header, counted (`provenance/run-logs/B.read_groups.txt`). The one value is the empty string:

```
 673272
```
