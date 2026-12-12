# Direct support at a junction, on long reads of known origin

Made by `docs/dev/benchmarks/direct_support.py --seeds 11 12 13 14 15`, with mappy 2.31. The script's own description says what the scenarios, the forms, the classes, and the origins are. `tests/test_direct_support_benchmark.py` ties every number below to the three tables.

**Simulated reads on random sequence. It measures no accuracy on real data, changes no call of the package, and chooses no condition.**

## The question

Run 012 nominated a condition for direct support: five aligned bases on each side of the junction and a read base at each of the two bases that meet there (`aligned_5_and_boundary_aligned`). Open was whether a record with read bases inserted between the two bases counts (`aligned_5_and_junction_held` says no).

Every copy here was made from the annotated transcript. Four more forms of one intron of each gene with a copy were added to the annotation, with the intron beginning 8 or 4 bases earlier or later. **A call at one of those forms is a call at a boundary that no copy of the sample has.**

The motive is CG2033 in runs 012 and 014, where the annotation has three forms of one intron and the same molecules have rows at all three. Where those molecules came from, and which form was copied, is not known. The forms here move the **start** of an intron in the genome, and the forms of CG2033 differ at the end. The benchmark is a model of a similar ambiguity of alignment, and no model of that gene.

## What the tables say

**Introns** (`introns.tsv`, totals of five seeds, exact copies). "Eligible" are the introns with ten reads of a copy that hold the junction, of all the introns of the group. For another form the junction is that of the annotated transcript. Each cell after it is a count of introns that would be called under one rule. **The columns are counted apart:** the table does not say that every called intron is an eligible one.

| Reads | Boundary | Eligible of all | As now | `boundary_aligned` | `junction_held` | `gapless` |
|---|---|---:|---:|---:|---:|---:|
| 0.2% changed | Of the copy | 135 of 137 | 135 | 135 | 135 | 135 |
| 0.2% changed | 4 or 8 bases off | 160 of 160 | 160 | 82 | 27 | 1 |
| 3% changed | Of the copy | 130 of 137 | 130 | 130 | 130 | 129 |
| 3% changed | 4 or 8 bases off | 152 of 160 | 152 | 78 | 26 | 1 |

The two scenarios have the same genome and copies, and other reads. Compare the rules within a line, and not one line of reads with the other.

1. **The nominated condition still calls half of the boundaries that no copy has, and the direction decides.** With 0.2% of the bases changed it calls 80 of the 80 forms that have fewer bases than the copy, and 2 of the 80 that have more. At a form with fewer bases the read can have an insertion at the junction and a read base at both boundary bases. Not every such read does: some are `held` or `gapless` there.
2. **Leaving out inserted bases is not enough.** `junction_held` calls 25 of the 80 forms with fewer bases and 2 of the 80 with more. In the records of the class `held` an insertion or a deletion lies within five bases of the junction and not at it. Inferred: the aligner can place the same difference beside the junction where the sequence allows it.
3. **Asking for one stretch without an insertion, a deletion, or a skip, with five bases on each side (`gapless`), calls 1 and 0.** The 27 of `junction_held` include that 1.
4. **The 160 are not 160 independent cases.** They are four forms each of 40 pairs of a gene and a seed.

**Pairs of a read and an intron** (`spanning.tsv` and `molecules.tsv`). A read that holds three junctions is three pairs.

5. **Every pair of a read of an exact copy and a junction that it holds has a row here:** 3,624 of 3,624 with 0.2% of the bases changed, and 3,647 of 3,647 with 3%. So in this simulation the pairs with a row are all the pairs. That need not be so elsewhere, and at another form up to 7 of about a thousand pairs have no row.
6. **Among the pairs at annotated junctions where the read holds ten bases on each side in an exact copy, 3,582 of 3,624 (98.8%) pass `gapless` with 0.2% of the bases changed.** With 3% changed, 3,044 of 3,647 (83.5%) pass, against 97.2% for `junction_held` and 98.2% for `boundary_aligned`.
7. **`gapless` kept 33 of the 38 calls at junctions of diverged copies:** 9 of 10 at a target identity of 0.9, 10 of 14 at 0.95, and 14 of 14 at 0.99. The two looser conditions kept all 38. An insertion or a deletion of the copy near the junction is one possible cause of a loss. The benchmark does not test that: the tables do not say where the differences of a copy lie, and a gap in an alignment can also come from an error of the read or from the placement.
8. **A copy can lose its only call.** The diverged copy of seed 14 at 0.95 has one junction, with 31 pairs of the class `held` and none that is `gapless`. Under `gapless` it is not called, at the annotated form or at any other. This panel shows that it can happen, and gives no rate.
9. **The class `possible_shift` is narrow.** It has ten molecules at 30 of the 40 introns where the annotated form has four bases more than the copy, and at none of the other 120.
10. **All pairs of the origin `no_copy_of_this_junction` that have a row were left out by the genome stage** (78 at annotated junctions with 0.2% changed, 99 with 3%). The origin is what is left over. The tables cannot show how many reads of a gene itself reached the junction stage.
11. **The gene that lost an intron is a control of its own,** and is in none of the numbers above. With 0.2% changed, 3 of its 5 introns are called at the annotated form under every rule.

## What it does not say

- How much `gapless` costs on real reads. That needs the CIGARs of run 012 on the cluster. The changed bases here are a third each of substitutions, insertions, and deletions, which is the error of no real platform.
- How often an annotation has two forms of an intron a few bases apart.
- Whether five is the right flank. No other value was measured.
- Anything about shifts of one or two bases, the end of an intron, pairs of short reads, a paralog next to its gene, or reads of the gene itself that pass the junction stage.
