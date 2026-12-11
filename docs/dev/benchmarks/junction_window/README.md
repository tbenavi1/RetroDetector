# A wider window around the junction, on reads of known copies

`windows.tsv` is made by `docs/dev/benchmarks/junction_window.py`, whose first lines explain the columns. Ten simulated samples at 30x in long reads, mapped to the transcripts with `map-ont` and every chain kept. `junction-evidence` then runs with an overhang of 10, 25, 50, and 100 transcript bases on each side of a junction. The insertion allowance stays 10.

## Why

On the real long reads of run 001, the review agent's draw showed reads of a neighboring gene that holds an intron of its own 10 to 20 bases from the junction. They pass the test of 10 bases on each side with at most 10 inserted. A wider window would leave them out. This table is the other side: what a wider window loses of true copies. The cluster run on the real reads is run specification 009.

## What came out

Totals over ten samples, counted as (read, junction).

| Overhang | 10 | 25 | 50 | 100 |
|---|---:|---:|---:|---:|
| Reads of the parent gene, which hold the intron, counted | 120 | 0 | 0 | 0 |
| **Exact copies:** reads that hold the overhang on each side, of 6,726 that hold 10 | 6,726 | 6,644 | 6,527 | 6,045 |
| Of those, counted | 6,713 | 6,632 | 6,516 | 6,033 |
| Junctions called, of 296 with 10 reads | 295 | 294 | 293 | 274 |
| **Copies at 90% identity:** reads counted, of 615 | 594 | 590 | 581 | 540 |
| Junctions called, of 22 | 21 | 21 | 21 | 20 |
| **Copies at 80%:** reads counted, of 821 | 615 | 610 | 604 | 551 |
| Junctions called, of 27 | 23 | 23 | 23 | 21 |
| **Copies at 75%:** reads counted, of 1,052 | 485 | 483 | 478 | 263 |
| Junctions called, of 35 | 21 | 21 | 21 | 11 |

- **An overhang of 25 already counts none of the 120 reads of a parent gene.** Those are the reads that the genome stage leaves out at an overhang of 10.
- **Up to 50 bases the cost on copies is small, and it is geometry.** A read that does not hold the overhang on each side cannot be counted. Of the reads that hold it, nearly all are counted: 6,516 of 6,527 exact ones at 50. Three of 296 junctions lose their call at 50.
- **Diverged copies lose little up to 50,** also with a fifth of their changes as insertions and deletions: 485 to 478 reads at 75% identity, and no call.
- **At 100 bases diverged copies are lost:** 263 of 485 reads and 11 of 21 calls at 75%.

## What this does not show

- **No neighbor of the same family.** The simulated genome has no gene families, so the reads that prompted this are not in it. What a wider window removes of them is measured on the real reads only, where the truth is not known.
- **Exons are long here.** A junction next to an exon shorter than the overhang can still be counted, since the overhang is counted in transcript bases, but a copy that ends inside the overhang cannot. How many real junctions that touches is for run 009.
- **One aligner preset and one depth.** `map-ont`, 30x.
- The simulated copies diverge evenly along their length. A real old copy need not.
