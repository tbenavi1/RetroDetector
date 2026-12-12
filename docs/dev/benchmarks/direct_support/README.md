# Direct support at a junction, on long reads of known origin

Made by `docs/dev/benchmarks/direct_support.py --seeds 11 12 13 14 15`, with mappy 2.31. The script's own description says what the scenarios, the forms, the classes, and the origins are. `tests/test_direct_support_benchmark.py` ties every number below to the two tables.

**Simulated reads on random sequence. It measures no accuracy on real data, changes no call of the package, and chooses no condition.**

## The question

Run 012 nominated a condition for direct support: five aligned bases on each side of the junction and a read base at each of the two bases that meet there (`aligned_5_and_boundary_aligned`). Open was whether a record with read bases inserted between the two bases counts (`aligned_5_and_junction_held` says no).

Every copy here was made from the annotated transcript. Four more forms of one intron of each gene with a copy were added to the annotation, with the intron beginning 8 or 4 bases earlier or later. **A call at one of those forms is a call at a boundary that no copy of the sample has.** That is the case of CG2033 in run 012, where the annotation has three forms of one intron.

## What the tables say

Introns that would be called, of those with ten reads of an exact copy that hold the junction (totals of five seeds):

| Where | Reads | As now | `boundary_aligned` | `junction_held` | `gapless` |
|---|---|---:|---:|---:|---:|
| The boundary of the copy | 0.2% changed | 135 of 135 | 135 | 135 | 135 |
| The boundary of the copy | 3% changed | 130 of 130 | 130 | 130 | 129 |
| A boundary 4 or 8 bases off | 0.2% changed | 160 of 160 | 82 | 27 | 1 |
| A boundary 4 or 8 bases off | 3% changed | 152 of 152 | 78 | 26 | 1 |

1. **The nominated condition still calls half of the boundaries that no copy has** (82 of 160). Where the annotated form has fewer bases than the copy, the read has an insertion at the junction and a read base at both boundary bases. All 80 such introns are called.
2. **Leaving out inserted bases is not enough** (27 of 160 are still called). In those records the insertion or deletion lies within five bases of the junction and not at it (the class `held`). The record then has both boundary bases, nothing inserted between them, and five aligned bases on each side. Inferred: the aligner can place the same difference beside the junction where the sequence allows it.
3. **Asking for one stretch without an insertion, a deletion, or a skip, with five bases on each side (`gapless`), leaves 1 of 160.** That one is at a form with four bases fewer than the copy.
4. **At the boundary of the copy, `gapless` costs reads and few calls.** With 0.2% of the bases changed, 3,582 of 3,624 reads of an exact copy are gapless there (98.8%). With 3% changed, 3,044 of 3,647 are (83.5%), where `junction_held` keeps 97.2% and `boundary_aligned` 98.2%. At 30x that is one call of 130.
5. **A copy with its own insertion or deletion within five bases of a junction loses that junction under `gapless`.** Of the introns of the diverged copies, 9 of 10 keep their call at an identity of 0.9, 10 of 14 at 0.95, and 14 of 14 at 0.99. The two looser conditions keep all 38. Such a copy and a copy with another boundary look the same in one read.
6. **The class `possible_shift` catches one of the four shifts.** It has ten molecules at 30 of the 40 introns where the annotated form has four bases more than the copy, and at none of the other 120. An insertion is `inserted` or `held`, a deletion that the aligner moved over both bases is `crossed`, and with eight bases missing fewer than five aligned bases are left on that side (`other`).
7. No read of a gene itself counts at any form: the genome stage leaves all of them out here.

## What it does not say

- How much `gapless` costs on real reads. That needs the CIGARs of run 012 on the cluster. Real long reads have more insertions and deletions than 0.2%, and real pairs have fewer.
- How often an annotation has two forms of an intron a few bases apart. Run 014 counts the molecules at two such introns.
- Anything about pairs of short reads, a paralog next to its gene, or reads of the gene itself that pass the junction stage, which this random sequence does not produce.
