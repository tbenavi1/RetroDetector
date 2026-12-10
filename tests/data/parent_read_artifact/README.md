# Saved alignments: parent reads that support a junction

These files hold one observed case of a defect in the long-read junction rule, saved so
that its regression test does not change with the minimap2 version.

**What it shows.** Gene `gene017` (transcript `tx017`) has no retrocopy and no other
event in this simulation. Its reads still contain every intron. The junction stage
nevertheless reports 23 supporting reads for junction 4 (transcript position 819), which
is above the default calling threshold of 10. In every one of the 23 reads, the
alignment that counts starts at transcript position 809 with `5M1I2M1D`, and in 20 of
them it is exactly `5M1I2M1D207M`. It is the alignment of the exon after the junction.
The exon itself starts at position 820. The alignment reaches 11 bases further left,
across the junction, into read sequence that is really the end of the intron.

**How it was made.** `retrodetector simulate` with seed 14, long-read depth 30, and no
short reads. Reads were aligned to the spliced transcripts with minimap2 2.31 through
mappy, with the `map-ont` preset and all chains kept (`-P`). `make.py` in this directory
repeats this.

| File | Contents |
|---|---|
| `alignments.sam` | The 31 alignments of the 23 reads to `tx017`, without sequences or a header |
| `junctions.tsv` | The row for `tx017` from the legacy junction table: gene, transcript, and the transcript position of each junction |
| `reads.tsv` | The truth row of each read, as in `truth.reads.long.tsv.gz`, with three more columns: the contig of the parent gene, and the last exon base and first intron base at the end of the intron that the read contains, on the haplotype of the read |
| `genome.sam` | The alignments of the same 23 reads to the simulated reference genome (`map-ont`), one record each, without sequences or a header |
| `junctions.genome.tsv` | The rows for `tx017` from the junction table of `prepare-annotation`, which say where each intron lies in the genome |
| `make.py` | Regenerates the five files |
