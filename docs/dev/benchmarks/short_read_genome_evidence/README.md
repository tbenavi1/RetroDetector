# Short read pairs through the two evidence stages of the package

The legacy short-read stage leaves out every pair with a genome alignment in the span of the parent gene. With that filter it calls no junction of a copy that the reference lacks, when the parent has no copy in the reference (`docs/dev/benchmarks/short_read_simulation/`). When the reference has another copy of the same parent, it calls all 20 such junctions at every read length, and the call cannot say which copy the pairs came from. This folder asks what the package does with the same pairs: `retrodetector junction-evidence`, which has no such filter, and `retrodetector genome-evidence` after it, at five probe distances.

Everything here is simulation (ran). The simulated genome is random sequence without repeats or gene families. Its copies are full-length or truncated, with the transcript sequence that they keep unchanged, and every sample is at 30x. What the stages do on real short reads is not measured.

## The tables

- `rules.tsv`: pairs of 150 and of 76 bases, seeds 11 to 15.
- `rules_45.tsv`: pairs of 45 bases, the same seeds.

Both are made by `docs/dev/benchmarks/short_read_genome_evidence.py` with bwa 0.7.17 and samtools 1.16.1, and the head of each table gives its command. The columns are explained at the top of the script. The pairs are mapped as the workflow maps them.

- A pair **spans by a mate** when one mate holds at least 10 transcript bases of a copy on each side of the junction.
- A pair **spans by no mate** when its fragment spans the junction while neither mate does that. The junction then lies in the part between the mates that is not sequenced, or a mate reads fewer than 10 bases across it. The tables do not tell these two apart.
- A count of pairs is a count of (pair, junction), so a pair can count at more than one junction.
- **A junction is called when the stage itself calls it:** `meets_min_support` and `resolved_meets_min_support` in the support tables of the package, and for the legacy stage its own rule, ten reported pairs of which one is strong.

## Junctions of copies that the reference lacks

74 junctions in the five samples, of parents with no copy in the reference. Totals:

| | Pairs of 150 | Pairs of 76 | Pairs of 45 |
|---|---|---|---|
| Junctions with 10 pairs that span by a mate | 69 | 57 | 45 |
| Those pairs | 1,234 | 995 | 834 |
| **`junction-evidence`:** junctions called, pairs counted | 69, 1,234 | 57, 995 | 45, 834 |
| **`genome-evidence`, probe of 50, 20, 10, 5, or 0:** the same | 69, 1,234 | 57, 995 | 45, 834 |
| Resolved at a probe of 50: junctions with 10 resolved, pairs | 11, 443 | 0, 0 | 0, 0 |
| Resolved at a probe of 20, 10, or 5 | 39, 848 | 1, 292 | 0, 0 |
| Legacy stage with its parent filter: junctions called | 0 | 0 | 0 |
| Pairs it still counts: spanning by a mate, and by no mate | 0, 0 | 0, 0 | 115, 1 |
| Legacy stage without its filter: junctions called | 72 | 74 | 74 |
| Pairs it counts that span by no mate | 333 | 1,608 | 3,227 |

## What the tables show

- **The legacy parent filter prevented every call of such a junction, at all three read lengths.** At 150 and 76 bases it left no pair of such a copy. At 45 bases 116 got through, which were too few for a call.
- **Without a parent filter, the junction stage kept the true support and added nothing.** It counts every pair that spans by a mate, apart from one pair of 2,158 at 45 bases (a copy in the reference), and at no read length does it count a pair that spans by no mate or does not span. That holds in all five groups of junctions, the 285 junctions without a copy among them.
- **`genome-evidence` leaves out no pair of a copy at any of the five probes.** Until 11 December 2026 a probe of 0 left out 395 of 1,234 at 150 bases (32%), 278 of 995 at 76 (28%), and 114 of 834 at 45 (14%): bwa aligns a mate of the copy to the exon of the gene and a few bases on into the intron, as minimap2 does with long reads, and two read bases right at the junction then passed for a held intron. The stage now takes read bases nearer to the junction than five bases to show nothing of the intron (`intron_bases_needed` in `genome_evidence.py`), so at a probe of 0 it leaves out no pair at all, and it would leave out no pair of a gene either. The tables at probes of 5, 10, 20, and 50 are the same before and after that change, number for number (`docs/dev/benchmarks/short_probe/`).
- **What this comparison cannot say.** No pair of an intact gene passed the junction stage in this panel. So the tables measure how much true support of a copy is kept and how much of it is resolved. They do not measure how well a probe of 5 to 20 bases removes false support from a gene, and whether pairs of a gene pass the junction stage on real short reads is not known.
- **Asking for resolved support costs most of the calls.** With ten resolved molecules asked for, 39, 1, and 0 of the 74 junctions are called at 150, 76, and 45 bases (probes of 5, 10, and 20 alike). A mate of a copy that the reference lacks mostly aligns to one exon of the gene and is clipped at the junction, which shows neither the intron nor its absence. Resolved support stays a count of its own.
- **The probe distance from 5 to 20 changes what is resolved, and not what counts.** For copies in the reference the resolved pairs fall as the probe grows: at 76 bases 959 of 959 at a probe of 5, 922 at 10, and 582 at 20.
- **The legacy stage calls junctions that the package cannot call, from pairs that span by no mate.** Without its filter it calls 72, 74, and 74 of the 74 junctions, where 69, 57, and 45 have ten pairs that span by a mate. The shorter the reads, the more of the evidence is of that kind: 3,227 such pairs against 834 at 45 bases. The package does not count such pairs. How many of them have the junction in the part that is not sequenced, and how many have a mate that reads a few bases across it, these tables do not say.
- **The same way of counting also reports pairs that do not span at all.** The legacy stage counts a pair from the ends of its two alignments alone: 232, 453, and 732 such pairs at the 285 junctions of the `no_copy` group, with one of those junctions called at each read length.

## What follows

- **For this simulation**, `junction-evidence` needs no parent filter for paired short reads. Before that is relied on for real short reads, the review agent asks for cases that the panel lacks: a gene alone with an intact short intron that one mate can read through, with the intron on either side of the allowance of ten inserted bases, and a close paralog that shares the flanks of a junction, in a sample that also has a true copy. Wrong assignments to a parent and the true evidence that is kept are then scored.
- **The probe for short reads.** The default of 50 needs a read of 102 bases. A probe of 5 to 20 keeps the true support here. Which of them best removes pairs of a gene is open, as said above.
- **Pairs that span by no mate** are a separate and weaker kind of evidence, and they are not built yet. With pairs of 45 to 76 bases they are most of what there is. On the review agent's advice they will be reported apart: the cutoff of ten stays a cutoff of direct molecules, a molecule counts once at a junction and as direct when either mate qualifies, and a mate that reads a few bases across is told apart from a junction that lies wholly in the gap. A length of fragment that suggests a missing intron depends on the library and can also come from an intact gene, so a cutoff on both kinds together would need its own calibration.

## Checked by

`tests/test_short_read_genome_evidence.py` makes the sample of seed 11 at 150 bases again and compares it with its rows of `rules.tsv`, sets the legacy rows at 150 bases beside the totals of `docs/dev/benchmarks/short_read_simulation/junctions.tsv`, which another script counts from the same runs, and reads every number of this page from the two tables.

Two mistakes of earlier versions are kept out by tests:

- A first version, which was never merged, gave the legacy stage a call at ten reported pairs. The legacy stage also asks for one strong pair, and by its own rule it calls one junction without a copy and not eleven.
- The version that was first reviewed counted to ten itself for the package as well. The review showed ten molecules across an intron of eight bases, which the package counts and does not call. The calls are now read from the support tables. No number of the tables changed, since the simulated introns are 60 bases and longer.
