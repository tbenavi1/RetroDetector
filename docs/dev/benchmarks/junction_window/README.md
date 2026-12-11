# A wider window around the junction, on reads of known copies

`windows.tsv` is made by `docs/dev/benchmarks/junction_window.py`, whose first lines explain the columns. Ten simulated samples at 30x in long reads, mapped to the transcripts with `map-ont` and every chain kept. `junction-evidence` then runs with an overhang of 10, 25, 50, and 100 transcript bases on each side of a junction. The insertion allowance stays 10.

## Why

On the real long reads of run 001, the review agent's draw showed reads of a neighboring gene that holds an intron of its own 10 to 20 bases from the junction. They pass the test of 10 bases on each side with at most 10 inserted. A wider window would leave them out. This table is the other side: what a wider window loses of true copies. The cluster run on the real reads is run specification 009.

## What came out

Totals over ten samples. The rows of copies count a read, an event, and one of its junctions together. The detector's row counts a read and a junction of a transcript, with the reads of every event together.

| Overhang | 10 | 25 | 50 | 100 |
|---|---:|---:|---:|---:|
| Counted for a junction that the read does not span by 10 bases, by the simulator | 120 | 0 | 0 | 0 |
| **Retrocopies identical to their parent:** reads that hold the overhang on each side, of 6,579 that hold 10 | 6,579 | 6,499 | 6,386 | 5,935 |
| Of those, counted | 6,579 | 6,499 | 6,386 | 5,934 |
| Event-junctions with 10 counted reads of the event, of 288 | 288 | 287 | 286 | 269 |
| **The detector's own count:** junctions with 10 counted reads of any origin (269 have 10 that span) | 271 | 268 | 268 | 249 |
| **Copies at 90% identity:** reads counted, of 615 | 594 | 590 | 581 | 540 |
| Event-junctions with 10 counted reads, of 22 | 21 | 21 | 21 | 20 |
| **Copies at 80%:** reads counted, of 821 | 615 | 610 | 604 | 551 |
| Event-junctions with 10 counted reads, of 27 | 23 | 23 | 23 | 21 |
| **Copies at 75%:** reads counted, of 1,052 | 485 | 483 | 478 | 263 |
| Event-junctions with 10 counted reads, of 35 | 21 | 21 | 21 | 11 |
| **The control, an intron deleted at the parent gene:** reads counted, of 147 | 134 | 133 | 130 | 99 |
| Event-junctions with 10 counted reads, of 8 | 7 | 7 | 7 | 5 |

- **An overhang of 25 counts none of the 120.** They are (read, junction) that the stage counts at an overhang of 10 and that the simulator does not have among the reads that span. This table does not ask where they come from. The benchmark `parent_reads` found them to be what the genome stage leaves out as reads that hold the intron.
- **For retrocopies identical to their parent, what is lost up to 50 bases is the reads that do not hold the window.** Every read that holds it by the simulator is counted: 6,499 of 6,499 at 25, and 6,386 of 6,386 at 50. One event-junction of 288 falls below ten reads at 25, and one more at 50.
- **For diverged copies the cause is not separated here.** They lose few reads up to 50 (485 to 478 at 75% identity) and no event-junction. The simulator counts the bases of the copy and the stage counts the transcript bases that an alignment covers, and with insertions and deletions the two differ: in one sample 172 reads are counted where 171 hold the window by the simulator, and in another 73 hold it and 72 are counted. Whether a lost read was too short or had too many inserted bases would need the records, as step C of run specification 009 gives them for the real reads.
- **At 100 bases diverged copies are lost:** 263 of 485 reads at 75%, and 11 event-junctions where 21 remained through 50.
- **The intron deletion is kept apart.** It is no retrocopy. An earlier version of this table had it among the exact copies (one junction in each sample), which the review of pull request 40 found.

## What this does not show

- **No neighbor of the same family.** The simulated genome has no gene families, so the reads that prompted this are not in it. What a wider window removes of them is measured on the real reads only, where the truth is not known.
- **Exons are long here.** A junction next to an exon shorter than the overhang can still be counted, since the overhang is counted in transcript bases, but a copy that ends inside the overhang cannot. How many real junctions that touches is for run 009.
- **One aligner preset and one depth.** `map-ont`, 30x.
- The simulated copies diverge evenly along their length. A real old copy need not.
