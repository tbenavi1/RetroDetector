# Two transcripts that share an intron: a call for a junction, and a call for the intron

`retrodetector junction-evidence` and `genome-evidence` count the molecules of each junction of each transcript. A real annotation has genes with many transcripts that share an intron. This folder asks whether the pairs of one copy are then divided among the rows, and what the row for the intron of the gene does, which `genome-evidence` writes since this change (`genome_intron_support.tsv`).

Everything here is simulation (ran): the samples of `docs/dev/benchmarks/short_read_genome_evidence/`, with a second transcript added to every gene of three or more exons, which lacks the first exon and shares every other intron. The reads and the copies are those of the first transcript. The second transcripts are made by one rule, and the genome is random sequence.

## The tables

`calls_150.tsv`, `calls_76.tsv`, and `calls_45.tsv`, made by `docs/dev/benchmarks/shared_introns.py` with seeds 11 to 15, bwa 0.7.17, and samtools 1.16.1. The head of each gives its command. `genome-evidence` runs with a probe of 10.

Three arms:

- `one_transcript`: the control, which gives the totals of the other benchmark.
- `two_transcripts`: the pairs are mapped to the transcripts as the workflow maps them, with `-B 3 -D 0.0 -X 10.0 -h 1000`.
- `two_transcripts_bwa_defaults`: the same annotation, mapped with the defaults of `bwa mem`.

## The 56 introns that two transcripts share

Introns of copies that the reference lacks, of parents with no copy in the reference. Totals over five samples. The calls are read after `genome-evidence`. The pairs are counted before it, in the evidence table of `junction-evidence`, as (pair, intron) over all 56 introns, also those with fewer than ten pairs.

| | Pairs of 150 | Pairs of 76 | Pairs of 45 |
|---|---|---|---|
| Introns with 10 pairs that span by a mate | 52 | 44 | 32 |
| Pairs that span by a mate, over all 56 introns | 917 | 768 | 622 |
| **Workflow's options:** called by a junction, called by the intron | 52, 52 | 44, 44 | 32, 32 |
| Pairs with a row at any junction, at the junction with the most, at every junction | 917, 917, 917 | 768, 768, 768 | 622, 622, 622 |
| **bwa's defaults:** called by a junction, called by the intron | 24, 52 | 17, 44 | 10, 32 |
| Pairs with a row at any junction, at the junction with the most, at every junction | 917, 586, 0 | 768, 490, 0 | 622, 388, 0 |

The 18 introns that only the first transcript has come out the same in all three arms: 17, 13, and 13 called.

## What the tables show

- **With the workflow's options nothing is divided.** Every pair that spans has a row at both junctions of its intron, and a call for a junction and a call for the intron are the same. bwa then writes the place of a read on the other transcript as a supplementary record, and the package reads records. In one sample of pairs of 76 bases, 9,235 of 22,542 records were supplementary and none had an `XA` tag.
- **With bwa's defaults the pairs are divided, and calls are lost.** No pair has a row at both junctions of its intron. (An earlier version of this table had 9 such pairs at 76 bases. They came from a counter that left out a junction without any row, which the second review of pull request 36 found. A junction without a row now counts as an empty set.) bwa then writes one record and names the other place in an `XA` tag, which the package does not read. In the same sample 9,366 of 13,480 records had an `XA` tag and none was supplementary. Of the introns that have ten pairs, a junction of a transcript reaches the minimum for 24 of 52, 17 of 44, and 10 of 32.
- **The row for the intron is the same in both.** It counts a molecule once over the transcripts of the gene, so pairs that lie on one transcript and pairs that lie on the other add up: 52, 44, and 32 in both arms.
- **The two arms differ in four options at once** (`-B 3 -D 0.0 -X 10.0 -h 1000`). Which of them makes bwa write the other place as a record is not measured here.
- **I had this wrong before measuring it.** I had written that the molecules of an intron may be divided because the package does not read `XA`. That is so with bwa's defaults. With the options that the workflow uses, and that the scoring rule for the data of Tan et al. names, it is not.

## What follows

- **The calls of the package depend on how the reads were mapped.** For a BAM file that somebody else made with bwa's defaults, a call for a junction of a transcript can be lost where a call for the intron is not. The row for the intron is the safer unit, and the one that the scoring rule for the data of Tan et al. uses.
- **The row for the intron does not bring back a place that is only in an `XA` tag.** It adds up the records that exist. That is enough here, because every pair of a copy has a record on one of the two transcripts of the gene. When every place of a read at the gene is only in a tag, no row exists and nothing is added up. The review agent showed that case with ten made-up reads: no evidence row and no call.
- **Not covered:** a close paralog, where the other place of a read is another gene and adding up would be wrong, long reads, and more than two transcripts.

## Checked by

`tests/test_shared_introns.py` reads the numbers of the table above from the three files, checks that the totals are the sums of the seeds and that the control equals the other benchmark, and makes one sample of the arm with bwa's defaults again. The counts of records of one sample are from a run by hand (seed 11, pairs of 76 bases) and are in no test.
