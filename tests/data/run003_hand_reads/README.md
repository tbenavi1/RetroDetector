# Twenty real reads, with their alignments

The alignments of the twenty reads that run 003 looked at by hand (`docs/dev/run-reports/003/hand-reads/`, section 8.2 of its report). They are reads of the public fly sample SRR10238607 that support a called junction in run 001: ten at junctions of the group `parent_only` with a median reach of 15 bases or less, and ten at junctions of the group `distant`. Run 003 found, read by read, that the first ten hold the intron of their junction at the parent gene, and that the other ten align somewhere else.

| File | Contents |
|---|---|
| `transcript.sam` | The record of each read on the transcript of its junction, from the transcript alignments of run 001 (minimap2 2.24, `map-ont`): read name, flag, transcript, position, mapping quality, and CIGAR. No sequence and no header. |
| `genome.sam` | The 26 records of the same reads in the genome alignments of run 001, with the same six columns. Five of them are secondary. |

Which junction each read was chosen for, and where its intron lies, is in `docs/dev/run-reports/003/hand-reads/chosen.json`.

The two files were cut from `work/hand/tx.records.tsv` and `work/hand/genome.sam` of run 003 on the cluster, which hold the same records with one more column and with the read sequences. Nothing else was changed.
