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

## The molecules that a flank takes away, where the origin is known (13 December 2026)

Run 016 found on real long reads that at 84 of the 100 introns that lose their call from `gapless_1` to `gapless_5`, one break is on 90% or more of the lost molecules. `docs/dev/benchmarks/anchored_support/README.md` has the same counter on simulated read pairs mapped with `bwa mem`. This is the counter on the long-read controls here, mapped with `map-ont` as the long reads of the run were (review agent, 13 December 2026). **It describes simulated reads. It proposes no rule, and a share in it says nothing of a real read.**

`docs/dev/benchmarks/lost_on_long_controls.py` counts the three scenarios above, five seeds each, with two annotations apart: the annotation as simulated, and the one with four other forms of an intron. `lost_exact_copies.tsv`, `lost_exact_copies_noisy_reads.tsv`, and `lost_diverged_copies.tsv` have a line for every intron that the first rule of a pair calls, and `lost_summary.tsv` adds them up over the seeds. The calls under the nominated condition and under `gapless_5` are those of `introns.tsv` above, for every scenario, seed, form, and kind of copy.

### From `gapless_1` to `gapless_5`

The three numbers of a cell are for `exact_copies`, `exact_copies_noisy_reads`, and `diverged_copies`. A junction of the annotation, which is a **source junction** below, has the same line in both annotations, in every scenario.

**`diverged_copies` is `exact_copies` with copies added, and is no second trial of it** (review agent). All 987 lines of `exact_copies` are lines of `diverged_copies`, word for word but for the scenario. What `diverged_copies` adds is 38 source junctions on diverged copies and the forms of 11 of them.

**The control with an intron deleted in a parent is in the second row, and its forms are in the third.** Apart, as calls lost of calls under `gapless_1` (review agent):

| Scenario | Source junction of a retrocopy | Source junction of the control | Form, of a retrocopy | Form, of the control |
|---|---:|---:|---:|---:|
| `exact_copies` | 0 of 135 | 0 of 3 | 29 of 30 | 5 of 5 |
| `exact_copies_noisy_reads` | 1 of 130 | 1 of 3 | 28 of 29 | 2 of 2 |
| `diverged_copies` | 5 of 173 | 0 of 3 | 45 of 46 | 5 of 5 |

| Kind of site | Called under `gapless_1` | Lose the call | Of those, the top break on 90% or more of two or more lost molecules | Keep the call with a loss | Keep it without a loss |
|---|---:|---:|---:|---:|---:|
| A copy with an indel of its own within five bases | 0, 0, 5 | 0, 0, 5 | 0, 0, 5 | 0 | 0 |
| Every other source junction, the control among them | 138, 133, 171 | 0, 2, 0 | 0 | 31, 126, 37 | 107, 5, 134 |
| Another form of an intron, 4 or 8 bases off | 35, 31, 51 | 34, 30, 50 | 34, 6, 50 | 0, 1, 0 | 1, 0, 1 |

- **With few read errors the long reads say what the pairs said.** In `exact_copies` and `diverged_copies`, a top break on 90% or more is at every form that loses the call, and at all 5 source junctions with an indel of the copy within five bases, which are right calls that the flank takes away. **Those 5 junctions are on 4 diverged copies,** two of them on one copy. The reported top break matched the recorded indel of the copy in side, type, length, and run at 4 of the 5, and at the fifth the run differed by one base. No other source junction loses the call.
  - The 16 forms that `diverged_copies` adds to the lost forms are forms of 11 source junctions, and all 16 have the top break on 90% or more.
  - At the other source junctions the flank takes 34 of 3,641, 497 of 3,529, and 41 of 4,637 of the molecules that count under `gapless_1`, over all of them, whatever became of the call. In the two scenarios with few read errors, 28 of 31 and 33 of 37 of those that keep the call with a loss lose one molecule, which are shown apart, since one lost molecule has its top break on 100% of what is lost whatever the cause.
- **With reads in which 3% of the bases are changed, nearly every source junction loses molecules, and a break on 90% or more is rare.** Of 133, 126 keep the call with a loss (487 of their 3,415 molecules), 2 lose it (10 molecules), and 5 lose nothing. Of the 126, 18 lose one molecule, and of the 108 others the top break is on 90% or more at 3, on 50% to 90% at 40, and on less than half at 65. Each of the 3 loses two molecules.
  - The two that lose the call are an exact copy and the control with an intron deleted in a parent. They lose 7 of 16 and 3 of 11 molecules, with the top break on 4 of the 7 and on 1 of the 3.
- **With those reads a form of an intron still loses the call, and its top break is seldom on 90% or more.** 30 of 31 lose the call, with the top break on 90% or more at only 6 of the 30, and on 50% to 90% at the other 24. No form that loses the call loses fewer than 11 molecules.
- **What matched.** The reported top break matched the expected type and length of the shift at 34 of 34, 30 of 30, and 48 of 50 lost forms. The lost forms are forms of 24, 22, and 35 distinct junctions. These are matches of signatures, and the counts alone assign no cause to a break.

**So on these long reads a high share does not tell a junction that a copy has from a shifted boundary, and with many read errors a shifted boundary seldom has a high share.** Why the share of a form falls with the errors of the reads was not looked at: no read was traced.

### The other two pairs of rules

- **From `gapless_1` to `gapless_3`:** 1 of the 5 junctions of a copy with an indel loses the call, and 1 other junction, in the scenario with noisy reads. The other junctions lose 16, 282, and 20 molecules. Of the forms, 31 of 35, 27 of 31, and 47 of 51 lose the call.
- **From the nominated condition to `gapless_5`:** all 5 junctions of a copy with an indel lose the call, and 0, 2, and 0 others. Of the forms, 88 of 89, 85 of 86, and 119 of 120 lose it, with the top break on 90% or more at 87, 9, and 118.

### What this part does not show

- **Why a break recurs on a real read.** The 84 of 100 of run 016 are of real reads whose errors are those of no scenario here. The changed bases here are a third each of substitutions, insertions, and deletions, at 0.2% or 3% of the bases.
- A form 1 or 2 bases off, and the end of an intron. The forms here move the start of an intron by 4 or 8 bases.
- Many copies with an indel beside a junction: 5 source junctions on 4 diverged copies have one within five bases, in one scenario.
- How many molecules these are. The numbers are molecules at an intron, and a long read can have rows at several junctions.
