# Read bases aligned at the junction, on pairs of known origin

`controls_150.tsv`, `controls_76.tsv`, and `controls_45.tsv` are made by `docs/dev/benchmarks/anchored_support.py`, whose first lines explain the columns. Ten simulated samples for each read length, each mapped to two annotations, and each counted under eleven conditions by `docs/dev/benchmarks/aligned_at_junction.py`. They were made in my own environment and not on the cluster, with bwa 0.7.17 and samtools 1.16.1.

**Nothing here is in the package.** The conditions are candidates that are measured. Which one, if any, becomes a rule is not decided here.

## Why

`retrodetector junction-evidence` counts a record for a junction when the record covers ten transcript bases on each side of it, with at most ten read bases inserted there. It does not ask that a read base is aligned to any of them. Run 009 counted 235,448 of 673,272 rows of long reads with no aligned base on one side. The review agent made ten made-up molecules with a deletion over the junction, and the package called the intron. It held the freeze of the rule for Tan et al. and asked for this: a minimum of 1, 5, and 10 aligned bases on each side, and apart from that whether a deletion or a skip crosses the junction itself, on controls of known origin with genuine small insertions and deletions, other forms of a gene, several read lengths, and diverged copies, applied to records before molecules are counted again.

## The controls

- **What a condition costs: copies.** Every sample has the panel of the simulator and three more copies that have diverged from their parents, at 95%, 90%, and 85% identity, with a fifth of the changes insertions or deletions of one to three bases. A copy with a small deletion at a junction is still a copy.
- **What a condition removes: other forms of a gene.** The second annotation has up to three more transcripts for every gene, each one change away from the first: the second exon 3 or 6 bases longer at its first junction, the same exon 3 or 6 bases shorter, or an exon of 6, 12, 20, or 30 bases added inside the last intron. The simulator knows nothing of them. **No copy holds a junction that only one of them has, so every molecule that counts there counts for a junction that it does not hold, and every call there is a call for a junction that no copy holds.** A real annotation has such forms for most genes.

A read of a copy shows on such a transcript as follows. On the longer exon it lacks 3 or 6 bases, which is a deletion that begins at the junction. On the added exon it lacks the whole exon, which is a deletion from one of its junctions to the other. On the shorter exon it has 3 or 6 bases more, which are read bases inserted at the junction, within the allowance of ten.

## What is counted as right

**An intron is eligible when a copy holds it and ten pairs span it by one mate, with ten bases of the copy on each side, by the simulator.** The set is made for each sample before anything is tallied. A right call is a called intron of that set, in the annotation as simulated.

With the annotation as simulated, no intron outside that set is called in any of the 30 samples, under any condition. No gene without a copy has a single row. Of the molecules that count, 1 of 7,934, 0 of 6,537, and 3 of 4,811 do not span the junction by the simulator.

## The conditions

`as_now` is the package. The others leave a row when

- `aligned_1`, `aligned_5`, `aligned_10`: that many read bases are aligned on each side, of the ten there
- `not_crossed`: no deletion or skip covers both bases that meet at the junction, which is the review's `9M2D9M`
- `boundary_aligned`: a read base is aligned to each of those two bases
- `junction_held`: `boundary_aligned`, and no read base is inserted between the two

and when two of them hold together. The first three kinds leave the insertion allowance as it is, as the review asked. **`junction_held` does not, and is an addition of mine,** measured because nothing else reaches the control of the shorter exon.

## What they cost: right calls, with the annotation as simulated

| Pairs of | Eligible | `as_now` | `aligned_1`, `aligned_5`, `not_crossed`, and their pairs | `boundary_aligned`, and with `aligned_5` | `junction_held`, and with `aligned_5` | `aligned_10` |
|---|---:|---:|---:|---:|---:|---:|
| 150 | 339 | 338 | 338 | 336 | 335 | 325 |
| 76 | 324 | 313 | 313 | 313 | 312 | 303 |
| 45 | 277 | 239 | 239 | 239 | 239 | 233 |

- **A minimum of 1 or 5 aligned bases, and `not_crossed`, cost nothing:** no right call and not one molecule of a copy, at any read length.
- **`boundary_aligned` costs two right calls in all:** both with pairs of 150 bases, both of the copy at 85% identity (21 of its 22 eligible introns are called now, and 19 then). It takes 56 of 7,933 molecules of copies at 150 bases, 15 of 6,537 at 76, and 5 of 4,808 at 45.
- **`aligned_10` costs most:** 13, 10, and 6 right calls, and 349, 213, and 112 molecules of copies. By identity with pairs of 150 bases: 254 of 254 for identical copies, 31 of 33 at 95%, 25 of 30 at 90%, and 15 of 21 at 85%.
- `junction_held` costs one right call more than `boundary_aligned` at 150 bases and one at 76.

The eligible introns that `as_now` does not call are of diverged copies, and no condition is the reason: 1, 11, and 38, with pairs of 150, 76, and 45 bases.

## What they remove: calls for a junction that no copy holds

Each sample has 48 introns beside an added exon, 24 of a longer exon, and 24 of a shorter one, so 480, 240, and 240 for a read length. A third to two fifths of them are made from an intron that a copy holds with ten spanning pairs (394, 382, and 328 of the 960).

| Pairs of | Condition | Beside an added exon | Of a longer exon | Of a shorter exon |
|---|---|---:|---:|---:|
| 150 | `as_now` | **166** | **92** | **93** |
| 150 | `aligned_1` | 67 | 92 | 93 |
| 150 | `aligned_5` | 9 | 54 | 93 |
| 150 | `aligned_10` | 0 | 0 | 91 |
| 150 | `not_crossed` | 142 | 83 | 93 |
| 150 | `boundary_aligned` | 24 | 13 | 92 |
| 150 | `aligned_5_and_not_crossed` | 4 | 45 | 93 |
| 150 | `aligned_5_and_boundary_aligned` | 2 | 7 | 92 |
| 150 | `aligned_5_and_junction_held` | 2 | 7 | 29 |
| 76 | `as_now` | **116** | **85** | **78** |
| 76 | `aligned_1` | 58 | 85 | 78 |
| 76 | `aligned_5` | 5 | 48 | 78 |
| 76 | `aligned_10` | 0 | 0 | 78 |
| 76 | `not_crossed` | 98 | 76 | 78 |
| 76 | `boundary_aligned` | 17 | 13 | 78 |
| 76 | `aligned_5_and_not_crossed` | 0 | 39 | 78 |
| 76 | `aligned_5_and_boundary_aligned` | 0 | 7 | 78 |
| 76 | `aligned_5_and_junction_held` | 0 | 7 | 27 |
| 45 | `as_now` | **21** | **55** | **16** |
| 45 | `aligned_1` | 21 | 55 | 16 |
| 45 | `aligned_5` | 3 | 31 | 16 |
| 45 | `aligned_10` | 0 | 0 | 16 |
| 45 | `not_crossed` | 18 | 48 | 16 |
| 45 | `boundary_aligned` | 3 | 4 | 16 |
| 45 | `aligned_5_and_not_crossed` | 0 | 24 | 16 |
| 45 | `aligned_5_and_boundary_aligned` | 0 | 1 | 16 |
| 45 | `aligned_5_and_junction_held` | 0 | 1 | 3 |

- **The package calls junctions that no copy holds, wherever the annotation has another form of a gene with a copy:** 351 with pairs of 150 bases, 279 with 76, and 92 with 45. Not one of the molecules there spans the junction, and all but 1 and 2 of those calls (at 76 and 45 bases) stand beside an intron that a copy holds with ten spanning pairs. The shorter the mates, the fewer, since a mate of 45 bases rarely aligns across a deletion of 12 bases or more.
- **A count of aligned bases does not do it by itself.** A deletion of 3 bases that begins at the junction leaves 7 aligned bases, so `aligned_5` keeps the longer exon of 3 bases whole (49, 43, and 26 calls). Only `aligned_10` removes all, at the cost above.
- **The review's `not_crossed` removes little by itself:** 33, 27, and 10 of the 258, 201, and 76 calls of the first two columns. A deletion that begins at a junction covers one of its two bases and crosses nothing.
- **`boundary_aligned` does not do it by itself either.** When `bwa` writes the deletion of an added exon one base to the side, the junction at the other end of the exon has both of its bases aligned and one aligned base before them. 24, 17, and 3 calls beside an added exon are left.
- **The two together leave 9, 7, and 1 of 258, 201, and 76,** which is 518 of 535 removed. Over all three columns they remove 519 of 722, since the shorter exon stays. `aligned_5_and_boundary_aligned` leaves 2 calls beside an added exon in all 30 samples, both with pairs of 150 bases and both of a diverged copy. In both, `bwa` writes the deletion of the exon of 30 bases so that five bases before one of its junctions stay aligned: as one deletion of 28 bases, and as one of 26 with one of 4 after it (looked at, seeds 15 and 17).
- **What stays under every test of the two bases is 7, 7, and 1 calls of a longer exon of 3 bases.** In the three samples that I looked at (seeds 11 to 13, pairs of 150 bases), each of the 3 introns that keep their call has a base beside the three that equals the base at their other end, so that the deletion can be written one base to the side with the same result. None of the 13 called introns without such a base keeps its call, and 2 with one do not either. The read then does have the two bases that meet at the junction, next to each other, and lacks three bases beside them. No test of a record can tell such a read from one that holds the junction, short of asking for the whole window.
- **None of the conditions that the review asked for reaches the shorter exon,** where the read has 3 or 6 bases more at the junction, since they leave the insertion allowance alone. `junction_held` brings those calls from 93, 78, and 16 to 29, 27, and 3. What is left is again what `bwa` can write one base to the side.

## The same within the annotation with other forms

The cost above is counted with the annotation as simulated, and the calls that are removed with the other forms in it. Both counted within the annotation with the other forms, `as_now` and then five aligned bases with both bases of the junction (the review agent's table, 11 December 2026):

| Pairs of | Right calls | At an added or a longer exon | At a shorter exon | All calls at introns that only another form has |
|---|---:|---:|---:|---:|
| 150 | 338, then 336 | 258, then 9 | 93, then 92 | 351, then 101 |
| 76 | 312, then 312 | 201, then 7 | 78, then 78 | 279, then 85 |
| 45 | 229, then 229 | 76, then 1 | 16, then 16 | 92, then 17 |

**The columns are named by how the other form was made, and not by what a record shows.** The script puts an intron into its group by the annotation. That a call at a longer exon rests on a deletion at the junction is what such a form must give for a read of a copy, and I looked at records in five samples only. A group alone does not prove which operation of a record made each call.

## What mapping to several forms does before any condition

With the other forms in the annotation, the molecules of copies that count under `as_now` are 7,933, 6,473, and 4,594, against 7,933, 6,537, and 4,808 with the annotation as simulated, and the right calls are 338, 312, and 229 against 338, 313, and 239. So with short mates some pairs of a copy are lost when a gene has up to four transcripts to map to, before any condition. I have not looked into which.

## What I take from this (proposed)

1. "Direct support" as the package counts it now includes pairs that do not hold the junction, whenever the annotation has a form of the gene with a few bases more at that junction or a short exon more. That is so with mates of 45 to 150 bases, and it is support for the gene having a copy, and not for that junction.
2. Of the conditions measured, **`aligned_5_and_boundary_aligned` removes nearly all of that at nearly no cost:** 249 of 258, 194 of 201, and 75 of 76 calls at an added or a longer exon, for 2 of 338, 0 of 313, and 0 of 239 right calls. It is my candidate for what "direct" should mean, and the review agent nominated it too (11 December 2026), to be decided after run 012 and the controls below. It is one candidate on one simulator, with one aligner, and with other forms that I made up.
3. Read bases inserted at the junction are a question of their own, which the review asked to leave alone here. The numbers of `junction_held` are there for when it is asked.
4. Before anything goes into the package or into the rule for Tan et al., the same conditions are to be counted on the real pairs of ISO1 and on the long reads of run 001 (run specification 012), where a real annotation and real gene families decide how much there is to remove.

## What this does not show

- Simulated genes, one aligner, substitution errors in the reads, and no repeats or gene families. The other forms are three kinds that I chose, at sizes that I chose, and a real annotation has others.
- Short pairs only. The rows that run 009 counted are of long reads, and nothing here says what they are.
- A deletion of an exon is counted at both of its junctions, so the calls beside an added exon come in pairs.
- The diverged copies have few insertions or deletions at a junction: the cost of `boundary_aligned` rests on 76 molecules in all.
- No negative control here has a read through an intact short intron, and none has a paralog. Those are in the plan, and `docs/dev/benchmarks/paralog_places/` has the second.
- **Controls that the review asked for before a rule is frozen, and that are not here yet:** a copy that was made from another form of the gene while the first form is in the annotation too, more genuine insertions and deletions at the two bases of a junction, intact introns of the parent, a paralog nearby, and for a default of the package long reads of known origin.

## One stretch without a gap, and forms 1 to 8 bases off (12 December 2026)

`shifted_forms_150.tsv`, `shifted_forms_76.tsv`, and `shifted_forms_45.tsv` are made by the same script with `--annotations as_simulated with_shifted_forms --gapless 1 3 4 5 6 8 10`, on the same ten seeds. The reads of a seed are the reads of the tables above, so the lines of `as_simulated` under the eleven conditions are those of `controls_*.tsv`, and a test compares them.

**Two things are new.** The conditions `gapless_K` (`docs/dev/benchmarks/aligned_at_junction.py`): the two bases that meet at the junction lie in one stretch of the alignment without an insertion, a deletion, or a skip, with K transcript bases of that stretch on each side. And a third annotation, `with_shifted_forms` (`tests/short_read_stage.py`, `add_shifted_forms`): sixteen more transcripts for every gene of two or more exons, each with the first intron of the gene and one of its ends moved by 1, 2, 4, or 8 bases, earlier or later. No copy was made from such a form, so **a call at one of those introns is a call at a boundary that no copy of the sample has.** It is the control of `docs/dev/benchmarks/direct_support/` on pairs, at both ends of an intron and with shifts of 1 and 2.

**One row of one mate must pass the whole condition** (review agent, 12 December 2026). An intron is eligible as above: a copy holds it, and ten pairs span it by one mate.

### What the rules cost: right calls, with the annotation as simulated

| Pairs of | Eligible | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 150 | 339 | 338 | 336 | 335 | 332 | 327 | 325 | 322 | 317 | 312 |
| 76 | 324 | 313 | 313 | 312 | 310 | 304 | 303 | 300 | 296 | 292 |
| 45 | 277 | 239 | 239 | 239 | 238 | 236 | 234 | 233 | 232 | 231 |

No intron outside the eligible set is called under any rule, in any of the 30 samples.

- **`gapless_5` costs 13, 10, and 5 right calls, nearly all of diverged copies.** Of identical copies it keeps 253 of 254, 237 of 239, and 192 of 193 calls, and 5,639 of 5,673, 4,689 of 4,711, and 3,307 of 3,329 molecules (99.3% to 99.5%).
- With pairs of 150 bases the right calls of diverged copies under `as_now`, `aligned_5_and_junction_held`, and `gapless_5` are 33, 33, and 31 at 95% identity, 30, 30, and 24 at 90%, and 21, 18, and 17 at 85%. Why a call is lost was not tested: the tables do not say where the differences of a copy lie.
- `gapless_5` leaves the right calls that `aligned_10` leaves, to one or two: 325, 303, and 234 against 325, 303, and 233.

### What they remove: calls at a boundary that no copy has

Each sample has 384 such introns, 3,840 for a read length. Of those, the introns made from one that an identical copy holds with ten spanning pairs are 1,056, 1,024, and 800, with 96, 128, and 352 more from one with fewer spanning pairs, and 480 are made from one of a diverged copy. 2,208 are of genes without a copy, and none of them is called under any rule.

Calls at the introns made from one of an **identical** copy:

| Pairs of | Introns | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_3` | `gapless_5` | `gapless_10` |
|---|---:|---:|---:|---:|---:|---:|---:|
| 150 | 1,056 | 1,050 | 577 | 195 | 14 | 1 | 0 |
| 76 | 1,024 | 1,007 | 547 | 183 | 13 | 1 | 0 |
| 45 | 800 | 654 | 307 | 107 | 8 | 0 | 0 |

Calls at all 3,840, by whether the form has fewer bases than the gene's transcript or more:

| Pairs of | Form has | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_3` | `gapless_5` | `gapless_10` |
|---|---|---:|---:|---:|---:|---:|---:|
| 150 | fewer bases | 730 | 730 | 215 | 31 | 9 | 6 |
| 150 | more bases | 742 | 96 | 96 | 20 | 8 | 4 |
| 76 | fewer bases | 630 | 630 | 175 | 20 | 4 | 2 |
| 76 | more bases | 661 | 80 | 80 | 13 | 4 | 4 |
| 45 | fewer bases | 282 | 282 | 71 | 5 | 0 | 0 |
| 45 | more bases | 428 | 44 | 44 | 3 | 0 | 0 |

- **On pairs too, the nominated condition keeps every call at a form with fewer bases than the copy** (730 of 730, 630 of 630, and 282 of 282), and leaving out inserted bases still keeps 215, 175, and 71 of them.
- **`gapless_5` leaves 17, 8, and 0 calls of 3,840, and all but one of the 17 and of the 8 are at forms of a diverged copy.** Under `gapless_5`, by the shift: 10, 5, 2, and 0 with pairs of 150 bases for shifts of 1, 2, 4, and 8, and 6, 1, 1, and 0 with pairs of 76.
- **Inferred, not tested:** a diverged copy can have its own insertion or deletion of one or two bases at a junction, and then a form one or two bases off is the transcript that its reads fit without a gap. Such a call is at a boundary that the annotation of the sample does not have for that copy, and it is also what the copy's sequence is. The tables do not say where the differences of a copy lie.
- **A longer stretch than five removes little more here** (17, 15, 11, and 10 calls at 5, 6, 8, and 10 with pairs of 150 bases) and costs right calls (325, 322, 317, and 312).

### What mapping to seventeen forms does before any rule

With the shifted forms in the annotation the right calls under `as_now` are 338, 313, and 232, against 338, 313, and 239 with the annotation as simulated. With mates of 45 bases seven right calls are lost before any rule, as with the other forms above.

### What this part does not show

- What `gapless_K` costs on real pairs. Run specification 015 measures that on the pairs of ISO1.
- Pairs with insertions and deletions as errors: the reads have substitutions only, at 0.1%.
- A copy whose own differences are known by place, a paralog next to its gene, coverage near the threshold, and the end of the story for diverged copies. Those are the next controls.
- The forms move one end of the first intron of a gene. A form that differs at both ends, or in another intron, is not here.
