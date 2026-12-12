# The genome stage before and after the change of 11 December 2026, on reads of known origin

`retrodetector genome-evidence` leaves out a read that holds the intron between two read bases, each `--probe` bases out from the junction. The dev code review of 11 December 2026 (point 1) found that the stage measured its slack against the whole intron. At a probe of 10 with the slack of 10, one aligned base of the intron between the two read bases was enough to leave a read out, also when the record had the junction itself in an insertion.

The rule now (`intron_bases_needed`, `one_record`, and `two_records` in `src/retrodetector/genome_evidence.py`):

- The read can show `r` bases of the intron: the distance at which the two read bases were found, or all of a shorter intron. It must have all of them aligned but a fifth, and no more than the slack: 4 of 5, 8 of 10, 16 of 20, and 40 of 50.
- A distance below 5 bases shows nothing of the intron. No row is `parent_with_intron` at such a distance. The distance is the one at which the read bases were found: when a read base is not aligned, the stage goes up to three bases further out. So a probe of 0 or 1 can leave out no read, and a probe of 2 to 4 can, for a row whose read bases were found at 5 or more. The floor is a cautious choice of the review (11 December 2026) and no measured optimum.
- One record must align the read from one of the two bases to the other, all but the slack, before it shows that the read holds the intron. That was already asked before a record shows that the read lacks it.

The two cases of the review are tests now, and both come out `unclear` (`tests/test_short_probe.py`). This folder asks what else the change moves, on simulated reads whose origin is known. Everything here is simulation (ran). The simulated genome is random sequence without repeats or gene families.

## The tables

Both are made by `docs/dev/benchmarks/short_probe.py`, which runs the rule of commit `c260bc5` and the rule of this checkout on the same alignments and counts every row by its category before and after. The head of each table gives its command, and the top of the script explains the columns.

- `long_reads.tsv`: the long reads of the test suite, ten samples (seeds 11 to 20), mapped with `map-ont`, at probes of 0, 5, 10, 20, and 50. They hold 120 reads of a parent gene that pass the junction stage and 6,713 rows of reads of copies.
- `diverged_pairs.tsv`: pairs of 150 and of 76 bases from copies at 95%, 90%, and 85% identity with insertions and deletions, four samples each (seeds 11 to 14), with the annotation as simulated and with other forms of each gene added, at probes of 0, 5, 10, and 20.

## What the tables show

- **At a probe of 5, 10, 20, or 50 the two rules agree on every row.** That is 27,332 rows of long reads at four probes and 89,643 rows of pairs at three. All 120 reads of a parent gene are left out before and after, at every one of those probes. The published tables of `docs/dev/benchmarks/short_read_genome_evidence/` are also the same at those probes, number for number.
- **So these simulations do not hold the reads that the change is for.** No row of them is decided otherwise at those probes, and the two cases of the review are made by hand. How many rows of real reads the change moves is not known from here. Run specification 013 counts them on the reads of run 010.
- **At a probe of 0 the stage leaves out nothing.** Before, it left out 409 of the 6,713 rows of reads of copies on long reads (6%), and 32%, 28%, and 14% of the pairs of copies that the reference lacks at 150, 76, and 45 bases. After, those rows are `unclear` and count. Of the pairs of diverged copies, 2,738 rows at a probe of 0 go from `parent_with_intron` to `unclear` (2,368 of pairs that span the junction and 370 of pairs that do not), and no other row changes. The 120 reads of a parent gene are `unclear` as well and count, so with `--probe 0` the stage removes no read of a gene. That no row is left out there says nothing on whether reads of a gene were among them.
- **Why the floor is at the distance that was found, and not at the probe.** Without it, one of the 409 rows was still left out at a probe of 0, on one aligned base of the intron (the table of this folder at commit `bef81d7`). The read base right after the junction is inserted in the genome record of that read at the parent gene (`3094S181M1I4M13S`), so the stage went one base further out on each side, found the two read bases at a distance of 1, and asked for one aligned base of the intron, which the record has. That is the pattern of the review's first case at the smallest distance. With the floor the row is `unclear`, as the other 408 are.
- **At a probe of 5, four rows of reads of copies are left out before and after.** All four are reads of one copy at one junction in one sample. Their records at the parent gene run 6 aligned bases and one deleted base into the intron and are clipped there, so over 5 bases they look like a read of the gene. At 10 bases and more none is left out. Four rows at one junction are a reason for care with a probe of 5. They are one event, and say little about how often it happens.

## What follows

- At probes of 5, 10, 20, and 50 the two rules agree on every row of these simulations. That is agreement on these reads, at these distances. It is no measurement of what the change does, and no statement about reads that the simulations lack. The measurement on real reads is run specification 013.
- A probe of 0 or 1 is of no use for leaving out reads of a gene. Small values stay available for looking at a sample.
- The probe of the planned comparison on short pairs stays 10, as the rule for Tan et al. names it.
