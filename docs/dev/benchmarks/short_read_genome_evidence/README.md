# Short read pairs through the two evidence stages of the package

The legacy short-read stage leaves out every pair with a genome alignment in the span of the parent gene. For a copy that the reference lacks, that is every pair of the copy (`docs/dev/benchmarks/short_read_simulation/`). This folder asks what the package does with the same pairs: `retrodetector junction-evidence`, which has no such filter, and `retrodetector genome-evidence` after it, at five probe distances.

Everything here is simulation (ran). The simulated genome is random sequence without repeats or gene families, its copies are whole and identical to their parents, and every sample is at 30x. What the stages do on real short reads is not measured.

## The tables

- `rules.tsv`: pairs of 150 and of 76 bases, seeds 11 to 15.
- `rules_45.tsv`: pairs of 45 bases, the same seeds.

Both are made by `docs/dev/benchmarks/short_read_genome_evidence.py` with bwa 0.7.17 and samtools 1.16.1, and the head of each table gives its command. The columns are explained at the top of the script. The pairs are mapped as the workflow maps them. A pair "spans by a mate" when one mate holds at least 10 transcript bases of a copy on each side of the junction, and "spans by its fragment" when the junction lies between the two mates.

## Junctions of copies that the reference lacks

74 junctions in the five samples, of parents with no copy in the reference. Totals:

| | Pairs of 150 | Pairs of 76 | Pairs of 45 |
|---|---|---|---|
| Junctions with 10 pairs that span by a mate | 69 | 57 | 45 |
| Those pairs | 1,234 | 995 | 834 |
| **`junction-evidence`:** junctions called, pairs counted | 69, 1,234 | 57, 995 | 45, 834 |
| **`genome-evidence`, probe of 50, 20, 10, or 5:** the same | 69, 1,234 | 57, 995 | 45, 834 |
| `genome-evidence`, probe of 0 | 42, 839 | 32, 717 | 37, 720 |
| Resolved at a probe of 50: junctions with 10, pairs | 11, 443 | 0, 0 | 0, 0 |
| Resolved at a probe of 20, 10, or 5 | 39, 848 | 1, 292 | 0, 0 |
| Legacy stage with its parent filter: junctions called | 0 | 0 | 0 |
| Legacy stage without it: junctions called | 72 | 74 | 74 |
| Pairs it counts that span only by their fragment | 333 | 1,608 | 3,227 |

## What the tables show

- **Without a parent filter, the junction stage loses nothing and adds nothing.** It counts every pair that spans by a mate, apart from one pair of 2,158 at 45 bases (a copy in the reference), and at no read length does it count a pair for a junction that no mate of the pair spans. That holds in all five groups of junctions, the 285 junctions without a copy among them.
- **`genome-evidence` leaves out no pair of a copy at a probe of 5 bases or more.** At a probe of 0 it leaves out a third of them at 150 bases (395 of 1,234). bwa aligns a mate of the copy to the exon of the gene and a few bases on into the intron, as minimap2 does with long reads, and two read bases right at the junction then look like a held intron.
- **In this simulation `genome-evidence` has nothing to remove.** No pair of a gene with its intron passes the junction stage here, so the stage is tested only for what it wrongly leaves out. Whether pairs of a gene pass the junction stage on real short reads is not known.
- **Resolved support is not usable as a requirement for short pairs.** A mate of a copy that the reference lacks mostly aligns to one exon of the gene and is clipped at the junction, which shows neither the intron nor its absence. At 150 bases 848 of 1,234 pairs are resolved at a probe of 5 to 20, at 76 bases 292 of 995, and at 45 bases none.
- **The probe distance from 5 to 20 changes what is resolved, and not what counts.** For copies in the reference the resolved pairs fall as the probe grows: at 76 bases 959 of 959 at a probe of 5, 922 at 10, and 582 at 20.
- **The legacy stage calls junctions that the package cannot call, from pairs that span only by their fragment.** Without its filter it calls 72, 74, and 74 of the 74 junctions, where 69, 57, and 45 have ten pairs that span by a mate. The shorter the reads, the more of the evidence is of that kind: 3,227 such pairs against 834 at 45 bases. The package does not count such pairs. The legacy stage counts a pair from the ends of its two alignments alone, and that also reports pairs that do not span at all: 232, 453, and 732 at the 285 junctions of the `no_copy` group, with one of those junctions called at each read length.

## What follows

- For paired short reads, `junction-evidence` needs no parent filter in this simulation, and `genome-evidence` should be run with a probe of 5 to 20 bases if it is run. The default of 50 needs a read of 102 bases.
- Pairs that span a junction only by their fragment are a separate and weaker kind of evidence. They are not built yet. With pairs of 45 to 76 bases they are most of what there is.

## Checked by

`tests/test_short_read_genome_evidence.py` makes the sample of seed 11 at 150 bases again and compares it with its rows of `rules.tsv`, sets the legacy rows at 150 bases beside the totals of `docs/dev/benchmarks/short_read_simulation/junctions.tsv`, which another script counts from the same runs, and reads every number of this page from the two tables.

A first version of `rules.tsv`, which was never merged, gave the legacy stage a call at ten reported pairs. The legacy stage also asks for one strong pair, and by its own rule it calls one junction without a copy and not eleven. The comparison with the other table is there so that this cannot come back.
