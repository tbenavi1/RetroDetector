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

**In these tables the set includes one intron that is no retrocopy** (review agent, 12 December 2026). The panel of the simulator deletes one intron from a parent on one haplotype in every sample, as a control. Pairs of that haplotype hold the junction, the script of 11 December counted it with the identical copies, and 9, 8, and 5 of the right calls below are of it. So `controls_*.tsv` measure whether a junction that the sample has is found, with the deletion in a parent among them. They are kept as they were made. The tables of 12 December at the end tell the two apart.

With the annotation as simulated, no intron outside that set is called in any of the 30 samples, under any condition. The introns that no event holds (the group `none` of these tables) have no row. Of the molecules that count, 1 of 7,934, 0 of 6,537, and 3 of 4,811 do not span the junction by the simulator.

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

- Simulated genes, one aligner, and no repeats or gene families. Each base of a mate has a 0.1% chance of an error, which is a substitution, one inserted base, or one deleted base, with equal chance (corrected 12 December 2026: this line said substitution errors). The other forms are three kinds that I chose, at sizes that I chose, and a real annotation has others.
- Short pairs only. The rows that run 009 counted are of long reads, and nothing here says what they are.
- A deletion of an exon is counted at both of its junctions, so the calls beside an added exon come in pairs.
- The diverged copies have few insertions or deletions at a junction: the cost of `boundary_aligned` rests on 76 molecules in all.
- No negative control here has a read through an intact short intron, and none has a paralog. Those are in the plan, and `docs/dev/benchmarks/paralog_places/` has the second.
- **Controls that the review asked for before a rule is frozen, and that are not here yet:** a copy that was made from another form of the gene while the first form is in the annotation too, more genuine insertions and deletions at the two bases of a junction, intact introns of the parent, a paralog nearby, and for a default of the package long reads of known origin.

## One stretch without a gap, and forms 1 to 8 bases off (12 December 2026)

`shifted_forms_150.tsv`, `shifted_forms_76.tsv`, and `shifted_forms_45.tsv` are made by the same script with `--annotations as_simulated with_shifted_forms --gapless 1 3 4 5 6 8 10 --events apart`, on the same ten seeds. The reads of a seed are the reads of the tables above.

**Three things are new.**

- **The conditions `gapless_K`** (`docs/dev/benchmarks/aligned_at_junction.py`): the two bases that meet at the junction lie in one stretch of the alignment without an insertion, a deletion, or a skip, with K transcript bases of that stretch on each side.
- **A third annotation, `with_shifted_forms`** (`tests/short_read_stage.py`, `add_shifted_forms`): sixteen more transcripts for every gene of two or more exons, each with the first intron of the gene and one of its ends moved by 1, 2, 4, or 8 bases, earlier or later. No copy was made from such a form, so **a call at one of those introns is a call at a boundary that the transcript that the copy was made from does not have.** It is the control of `docs/dev/benchmarks/direct_support/` on pairs, at both ends of an intron and with shifts of 1 and 2.
- **The kinds of event are told apart before anything is counted** (`--events apart`, review agent, 12 December 2026). `identical` is an intron that a retrocopy without changes holds. `parent_deletion` is the intron that the panel deletes from a parent on one haplotype: pairs of that haplotype hold the junction, and **it is a junction found in a parent, and no retrocopy.** `other_intron` is an intron that no event holds, in a gene where an event holds another (a truncated copy, or the deletion). `none` is an intron of a gene without any event that holds a junction. A form has the kind of the intron that it was made from. The first version of these tables had the deletion with the identical copies, as the tables of 11 December have it. Pooled again, the lines of `as_simulated` under the eleven conditions are those of `controls_*.tsv`, and a test compares them that way. The whole first version came out the same when the new tables were pooled, in every number (checked once, 12 December 2026).

**One row of one mate must pass the whole condition** (review agent, 12 December 2026). An intron is eligible when an event holds it and ten pairs span it by one mate, with ten bases on each side.

**The numbers 95, 90, and 85 are the identities that were asked for.** The identity that a copy came out with is another number, which these tables do not give.

### What the rules cost: right calls of retrocopies, with the annotation as simulated

| Pairs of | Eligible | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_3` | `gapless_4` | `gapless_5` | `gapless_6` | `gapless_8` | `gapless_10` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 150 | 330 | 329 | 327 | 326 | 323 | 318 | 316 | 313 | 308 | 303 |
| 76 | 316 | 305 | 305 | 304 | 302 | 296 | 295 | 292 | 288 | 284 |
| 45 | 272 | 234 | 234 | 234 | 233 | 231 | 229 | 228 | 227 | 226 |

No intron outside the eligible set is called under any rule, in any of the 30 samples.

- **The deletion in a parent, apart.** One intron in each of the ten samples of a read length. Ten pairs span it in 9, 8, and 5 of them, and it is called there under every rule, with the same 121, 91, and 57 molecules under `as_now` and under `gapless_5`. Where fewer pairs span it, no rule calls it. These calls are right as junctions and are no retrocopies, and they are not in the table above.
- **`gapless_5` costs 13, 10, and 5 right calls, nearly all of diverged copies.** Of identical copies it keeps 244 of 245, 229 of 231, and 187 of 188 calls, and 5,518 of 5,552, 4,598 of 4,620, and 3,250 of 3,272 molecules (99.3% to 99.5%). That share is of the molecules that count now at those introns.
- With pairs of 150 bases the right calls of diverged copies under `as_now`, `aligned_5_and_junction_held`, and `gapless_5` are 33, 33, and 31 where 95% was asked for, 30, 30, and 24 at 90%, and 21, 18, and 17 at 85%. Where those calls are lost is in the last section, by the edits of each copy.
- **The totals of `gapless_5` and of `aligned_10` are close, and the calls are not the same ones** (review agent). The totals are 316, 295, and 229 against 316, 295, and 228. Counted by sample and kind of copy, the two differ in 8, 8, and 5 groups, so at least that many calls differ.

### What they remove: calls at a boundary that the transcript of the copy does not have

Each sample has 384 such introns, sixteen for each of its 24 genes, and a read length has 3,840. By the intron that a form was made from:

| Made from an intron of | 150 | 76 | 45 |
|---|---:|---:|---:|
| an identical copy, with ten spanning pairs | 992 | 976 | 800 |
| an identical copy, with fewer | 96 | 112 | 288 |
| a diverged copy | 480 | 480 | 480 |
| the deletion in a parent, with ten spanning pairs | 64 | 48 | 0 |
| the deletion in a parent, with fewer | 0 | 16 | 64 |
| a gene where an event holds another intron (`other_intron`) | 288 | 288 | 288 |
| a gene without an event that holds a junction (`none`) | 1,920 | 1,920 | 1,920 |

**None of the 2,208 of the last two lines is called under any rule.** The 288 are of genes with a truncated copy that does not hold the first intron by position, and of the parent whose deleted intron is another one. The 1,920 are of the twelve genes of a sample where no event holds a junction, of which one has the duplication of the whole gene with its introns.

**The genes without a retrocopy have 2,080 of the forms** (review agent, 12 December 2026): the 1,920, and the 160 of the parents with the deletion. Of those 160, the 64 are made from the deleted intron itself (called 64, 39, and 0 times under `as_now`, and never under `gapless_5`), and the other 96 are among the 288.

Calls at the introns made from one of an **identical** copy with ten spanning pairs:

| Pairs of | Introns | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_3` | `gapless_5` | `gapless_10` |
|---|---:|---:|---:|---:|---:|---:|---:|
| 150 | 992 | 986 | 540 | 179 | 13 | 1 | 0 |
| 76 | 976 | 968 | 527 | 173 | 13 | 1 | 0 |
| 45 | 800 | 654 | 307 | 107 | 8 | 0 | 0 |

At the introns made from the one **deleted in a parent**, with ten spanning pairs:

| Pairs of | Introns | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_3` | `gapless_5` | `gapless_10` |
|---|---:|---:|---:|---:|---:|---:|---:|
| 150 | 64 | 64 | 37 | 16 | 1 | 0 | 0 |
| 76 | 48 | 39 | 20 | 10 | 0 | 0 | 0 |

At the 480 made from one of a **diverged** copy:

| Pairs of | Introns | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_3` | `gapless_5` | `gapless_10` |
|---|---:|---:|---:|---:|---:|---:|---:|
| 150 | 480 | 421 | 249 | 116 | 37 | 16 | 10 |
| 76 | 480 | 281 | 163 | 72 | 20 | 7 | 6 |
| 45 | 480 | 43 | 19 | 8 | 0 | 0 | 0 |

Calls at all 3,840, by whether the form has fewer bases than the gene's transcript or more:

| Pairs of | Form has | `as_now` | `aligned_5_and_boundary_aligned` | `aligned_5_and_junction_held` | `gapless_3` | `gapless_5` | `gapless_10` |
|---|---|---:|---:|---:|---:|---:|---:|
| 150 | fewer bases | 730 | 730 | 215 | 31 | 9 | 6 |
| 150 | more bases | 742 | 96 | 96 | 20 | 8 | 4 |
| 76 | fewer bases | 630 | 630 | 175 | 20 | 4 | 2 |
| 76 | more bases | 661 | 80 | 80 | 13 | 4 | 4 |
| 45 | fewer bases | 282 | 282 | 71 | 5 | 0 | 0 |
| 45 | more bases | 428 | 44 | 44 | 3 | 0 | 0 |

- **On pairs too, the nominated condition keeps every call at a form with fewer bases than the gene's transcript** (730 of 730, 630 of 630, and 282 of 282), and leaving out inserted bases still keeps 215, 175, and 71 of them. Of the forms of the deletion in a parent it keeps 32 of 32 and 16 of 16.
- **`gapless_5` leaves 17, 8, and 0 calls of 3,840.** One of the 17 and one of the 8 are at a form of an identical copy, both 4 bases off. The other 16 and 7 are at forms of a diverged copy: 2, 5, and 9 where 95%, 90%, and 85% were asked for with pairs of 150 bases, and 2, 2, and 3 with pairs of 76. None is at a form of the deletion in a parent. By the shift: 10, 5, 2, and 0 with pairs of 150 bases for shifts of 1, 2, 4, and 8, and 6, 1, 1, and 0 with pairs of 76.
- **Every one of them is counted as a call that disagrees with the transcript that the copy was made from** (review agent). Whether the sequence of a diverged copy fits a shifted form as well as its own is another question. The last section looks at it over ten bases.
- **What the tables cannot tell apart:** a difference that the copy itself has near the junction, an error of a read, and where the aligner placed a gap. A remaining call can come from any of the three. These tables do not say where the differences of a copy lie. The simulator keeps them since, and the last section counts with them.
- **A longer stretch than five removes little more here** (17, 15, 11, and 10 calls at 5, 6, 8, and 10 with pairs of 150 bases) and costs right calls (316, 313, 308, and 303).

### With the seventeen forms in the annotation: the introns of the gene's own transcript, and all the forms

Calls under `as_now` and under `gapless_5`, with the shifted forms in the annotation (review agent):

| Pairs of | Eligible introns of retrocopies | The deletion in a parent | All 3,840 shifted forms |
|---|---:|---:|---:|
| 150 | 329 to 316 | 9 to 9 | 1,472 to 17 |
| 76 | 305 to 295 | 8 to 8 | 1,291 to 8 |
| 45 | 227 to 224 | 5 to 5 | 710 to 0 |

**With mates of 45 bases two losses are apart.** The annotation with the forms takes 7 right calls before any rule (227 against 234 with the annotation as simulated), as with the other forms above. `gapless_5` then takes 3 of the 227, and 5 of the 234 with the annotation as simulated. With mates of 150 and 76 bases the totals under `as_now` are the same with both annotations.

**The column `spanning_molecules` is 0 at every shifted form,** since no copy holds such an intron, while `spanned` is of the intron that the form was made from. The 0 does not say where the pairs that count there came from.

### What this part does not show

- What `gapless_K` costs on real pairs. Run 015 counted that on the pairs of ISO1 (`docs/dev/run-reports/015/015-report.md`).
- **The errors of the reads are not those of a platform.** Each base of a mate has a 0.1% chance of an error, which is a substitution, one inserted base, or one deleted base, with equal chance. The 150, 76, and 45 bases are of the template, before errors. (Corrected 12 December 2026: the first version said substitutions only.)
- A paralog next to its gene, and coverage near the threshold. The differences of a copy by place and kind are in the last section.
- The forms move one end of the first intron of a gene. A form that differs at both ends, or in another intron, is not here.
- Which mate supports an intron, and which pairs span it by the simulator, as lists. The tables have counts.

## The copies, by what they have beside a junction (12 December 2026)

`copies_150.tsv`, `copies_76.tsv`, and `copies_45.tsv` are made with the tables above, by `--copies`. The tables above come out byte for byte as they were. **What is new is in the simulator:** it keeps every difference of a diverged copy from its transcript, by place and kind (`CopyEdit` in `src/retrodetector/simulate.py`, and `truth.copy_edits.tsv` of a simulation). Keeping them draws nothing, so the genome, the events, and the reads of a seed are those of before, and a test compares them with the commit before.

One line for every intron that a retrocopy holds, and for every shifted form made from one, in each annotation. The columns that are new:

- `event`: the label of one event that holds the intron. Two copies of one parent hold the same introns and are identical here, so the line stands for both, and 218 lines of each table are of such a parent. `spanning_pairs` are the pairs of every event that holds the junction.
- `run_left`, `run_right`: how many transcript bases next to the junction the copy has on each side before an inserted or a deleted base **of its own**, up to ten. `left_gap` and `right_gap` say what that is (`I2`, `D1`). Substitutions end nothing. This is the truth of the copy, and not what an alignment shows.
- `own_differences`, `form_differences`, `fits`: the ten bases around the junction of the gene's own transcript, and around the junction of the form, each set against the copy without a gap, within twelve bases of where the junction lies in the copy. The fewest differing bases of each, and `form`, `tie`, or `own` for the one that the copy fits better. **This looks at ten bases.** It does not say what a whole read fits. Each number is the fewest over the places that are tried, and the two can be at different places, so a `tie` does not say that the copy has both sequences at one place (review agent).
- `molecules_...`: the molecules that count at the intron under the package as it is, the nominated condition, `aligned_5_and_junction_held`, and `gapless_5`.

### Where the calls of diverged copies are lost

The junctions of diverged copies with ten spanning pairs, with the annotation as simulated, by whether the copy itself has an inserted or deleted base within five bases of the junction:

| Pairs of | The copy has one within five bases | Junctions | Called now | Under `aligned_5_and_junction_held` | Under `gapless_5` | Molecules now | Under `gapless_5` |
|---|---|---:|---:|---:|---:|---:|---:|
| 150 | yes | 14 | 13 | 10 | 1 | 302 | 15 |
| 150 | no | 71 | 71 | 71 | 71 | 1,815 | 1,803 |
| 76 | yes | 14 | 8 | 8 | 0 | 152 | 6 |
| 76 | no | 71 | 66 | 66 | 66 | 1,435 | 1,420 |
| 45 | yes | 14 | 4 | 4 | 0 | 89 | 1 |
| 45 | no | 70 | 42 | 42 | 42 | 827 | 821 |

- **Every right call of a diverged copy that `gapless_5` loses (12, 8, and 4) is at a junction where the copy itself has an inserted or deleted base within five bases.** What was inferred on 12 December and not tested is now counted. That is where the calls are lost in this panel. Why one alignment passed and another did not was not looked at.
- **Where the copy has none within five bases, `gapless_5` loses no call** and keeps 1,803 of 1,815, 1,420 of 1,435, and 821 of 827 molecules (99.3%, 99.0%, and 99.3%), which is what it keeps of identical copies.
- **The three read lengths are the same copies with the same edits.** The 8 and 4 junctions that lose the call with pairs of 76 and 45 bases are among the 12 with pairs of 150, so these are 12 junctions and not 24 (review agent).
- 14 of the 85 junctions of diverged copies have such a base within five. That share is of this simulator, with a fifth of the changes insertions or deletions of one to three bases, and is the share of no real genome.
- One of the 14 keeps its call with pairs of 150 bases, with all 14 of its molecules: the copy has two inserted bases one base after the junction, and set against its transcript without a gap it differs in 3 of the ten bases. Inferred, not looked at: its pairs are aligned with differing bases and no gap.

### The calls that `gapless_5` leaves at shifted forms, by what the copy fits

Of the 480 forms made from an intron of a diverged copy, by the ten bases around the junction the copy fits the form better at 17, ties at 23, and fits the gene's own transcript better at 440. Of the 1,088 forms of identical copies, 2 tie without any difference, and the rest fit the own transcript.

| Pairs of | Calls under `gapless_5` at forms | Of an identical copy, a tie | Of a diverged copy that fits the form better | A tie | That fits its own transcript better |
|---|---:|---:|---:|---:|---:|
| 150 | 17 | 1 | 5 | 3 | 8 |
| 76 | 8 | 1 | 1 | 2 | 4 |
| 45 | 0 | 0 | 0 | 0 | 0 |

- **The one call at a form of an identical copy is at a form whose ten bases around the junction are in the copy without a difference.** The other such form is never called under `gapless_5`, so those ten bases do not decide it.
- **8 of the 16 calls at forms of diverged copies, and 4 of the 7, are at forms that the copy fits less well than its own transcript.** At six of the eight, and at all four, the copy has six or fewer bases beside the junction before an inserted or deleted base of its own. At the other two, which are two forms of one junction, it has none within ten, and the form differs from the copy in 3 of the ten bases. Inferred, not looked at: there the pairs pass with differing bases and no gap. `gapless_K` asks nothing of the bases, and a count of differing bases beside the junction is not measured here.
- **The ten bases do not predict what the pairs do.** At one junction of a copy at 90% the gene's own transcript differs from the copy in 1 of the ten bases, and each of two forms one base off in 4. No molecule passes `gapless_5` at the junction itself, and 31 pass at each of the two forms with pairs of 150 bases, and 20 and 19 with pairs of 76. The tables do not say whether those are the same pairs.
- The 17 and 8 calls are at forms of 9 and 4 junctions, and all 8 of the calls with pairs of 76 bases are among the 17.
- Every call at a form stays a call that disagrees with the transcript that the copy was made from. The columns say which of them a sequence could excuse, over ten bases.

### What this part does not show

- What a whole read fits. The comparison is of ten bases, and a tie in it is no proof that two sequences are the same. For that the place of the best fit, the same bases around it, and the sequence of the mate that supports would have to be kept.
- Whether a rule on differing bases would remove the calls at forms that the copy fits less well, and what it would cost.
- Real copies. How often an old copy has an inserted or deleted base within five bases of a junction is not known from this.

## The bases that differ beside a junction (12 December 2026)

`differing_150.tsv`, `differing_76.tsv`, and `differing_45.tsv` are made by `docs/dev/benchmarks/differing_bases.py`, whose first lines explain the columns, on the same ten seeds and with the groups of `--events apart`. **It is a diagnostic that the review agent asked for (12 December 2026). No rule is proposed by it, and nothing in the package counts differing bases.**

`gapless_5` asks nothing of the bases. For every row that counts and passes it, the script counts, of the ten transcript bases around the junction, how many the record of the mate aligns another base to, with the read bases of that record and the bases of the transcript that the row is of. Both flanks are of one row. A molecule has the fewest of its rows and is counted once at an intron. An intron is called under an allowance of M when its junction is informative and ten molecules have a row with M differing bases or fewer, which is the rule of the package for a call. The tables carry `junction_informative` for that, and every junction in them is informative. No row lacked its read bases.

### What an allowance costs: right calls, with the annotation as simulated

The junctions that an event holds with ten spanning pairs. "All ten bases the same" is an allowance of 0.

| Pairs of | Group | Junctions | `gapless_5` | At most 4 differ | At most 3 | At most 2 | At most 1 | All ten bases the same |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 150 | identical retrocopies | 245 | 244 | 244 | 244 | 244 | 244 | 244 |
| 150 | diverged retrocopies | 85 | 72 | 72 | 72 | 68 | 56 | 33 |
| 150 | the deletion in a parent | 9 | 9 | 9 | 9 | 9 | 9 | 9 |
| 76 | identical retrocopies | 231 | 229 | 229 | 229 | 229 | 229 | 228 |
| 76 | diverged retrocopies | 85 | 66 | 66 | 66 | 64 | 52 | 32 |
| 76 | the deletion in a parent | 8 | 8 | 8 | 8 | 8 | 8 | 8 |
| 45 | identical retrocopies | 188 | 187 | 187 | 187 | 187 | 187 | 187 |
| 45 | diverged retrocopies | 84 | 42 | 42 | 42 | 41 | 38 | 26 |
| 45 | the deletion in a parent | 5 | 5 | 5 | 5 | 5 | 5 | 5 |

- **Three allowed differences removed no additional right call in this panel,** and four removed none either (wording of the review agent). "Additional" is beyond what `gapless_5` removes. A molecule is removed all the same: at one junction of a copy at 90%, with pairs of 150 bases, the one molecule left under `gapless_5` has more than four differing bases and is in no column of an allowance. That junction had no call to lose. At every other such junction, at the three read lengths, an allowance of 3 keeps every molecule of `gapless_5`.
- **An allowance of 2 costs 4, 2, and 1 calls, all of diverged copies.** One of 1 costs 16, 14, and 4, and asking for all ten bases costs 39, 34, and 16 of the 72, 66, and 42 calls of diverged copies.
- **Identical copies and the deletion in a parent lose one call at most,** a call of an identical copy with pairs of 76 bases and all ten bases asked for: the errors of these reads are few (0.1% of the bases). With it, asking for all ten bases costs 35 calls of retrocopies with pairs of 76 bases, 34 of diverged copies and 1 of an identical one, which is the 35 of the table side by side.
- The cost falls on the copies that differ from their parent, as the cost of `gapless_5` itself does. How much a real copy differs within ten bases of a junction is not known from this.

### What an allowance removes: calls at shifted forms

The 1,632 forms made from an intron that an event holds, with the shifted forms in the annotation.

| Pairs of | Forms of | Called under `as_now` | `gapless_5` | At most 4 differ | At most 3 | At most 2 | At most 1 | All ten bases the same |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| 150 | identical retrocopies | 987 | 1 | 1 | 1 | 1 | 1 | 1 |
| 150 | diverged retrocopies | 421 | 16 | 14 | 11 | 6 | 5 | 1 |
| 150 | the deletion in a parent | 64 | 0 | 0 | 0 | 0 | 0 | 0 |
| 76 | identical retrocopies | 971 | 1 | 1 | 1 | 1 | 1 | 1 |
| 76 | diverged retrocopies | 281 | 7 | 6 | 3 | 2 | 1 | 0 |
| 76 | the deletion in a parent | 39 | 0 | 0 | 0 | 0 | 0 | 0 |
| 45 | all | 710 | 0 | 0 | 0 | 0 | 0 | 0 |

- **The one call at a form of an identical copy stays under every allowance.** Its ten bases are in the copy without a difference, as the section before found, and no count of differing bases can remove it.
- **Of the 16 and 7 calls at forms of diverged copies, an allowance of 3 leaves 11 and 3, and one of 2 leaves 6 and 2.** Asking for all ten bases leaves 1 and 0.

### Side by side

The right calls of retrocopies that an allowance costs, of 316, 295, and 229 under `gapless_5`, and the calls at shifted forms that it leaves, of 17, 8, and 0:

| Allowance | Costs at 150 | Leaves at 150 | Costs at 76 | Leaves at 76 | Costs at 45 | Leaves at 45 |
|---|---:|---:|---:|---:|---:|---:|
| 4 | 0 | 15 | 0 | 7 | 0 | 0 |
| 3 | 0 | 12 | 0 | 4 | 0 | 0 |
| 2 | 4 | 7 | 2 | 3 | 1 | 0 |
| 1 | 16 | 6 | 14 | 2 | 4 | 0 |
| 0 | 39 | 2 | 35 | 1 | 16 | 0 |

**The three read lengths are the same copies with the same edits,** so the columns of two read lengths are no two trials.

**The two columns of a read length are of two annotations** (review agent). What an allowance costs is counted with the annotation as simulated, and what it leaves is counted with the shifted forms in the annotation. The two are kept apart here, because adding the forms is an effect of its own:

- With pairs of 150 and of 76 bases the right calls of retrocopies are the same junctions in both annotations, under `gapless_5` and under every allowance.
- **With pairs of 45 bases, adding the shifted forms itself takes the right calls under `gapless_5` from 229 to 224.** All five are of diverged copies, four of copies at 90% and one of a copy at 95%. An allowance of 3 keeps all 224, so "no additional call" holds in both annotations. Asking for all ten bases leaves 213 with the annotation as simulated and 212 with the forms.

### What this part does not show

- **Whether a limit on differing bases is worth having.** In this panel three allowed differences removed no additional right call, and removed 5 of 17 and 4 of 8 calls at shifted forms. The copies here differ from their parents by 5%, 10%, and 15% as asked for, and the errors of the reads are 0.1%. With copies that differ more, or reads with more errors, the same allowance could cost more, and this panel does not say how much.
- Long reads, whose errors are many times those of these pairs.
- Real reads. Nothing of this was counted on the cluster.
- A window other than the ten bases of `gapless_5`.

## The molecules that a flank takes away, where the origin is known (12 December 2026)

Run 016 found on real reads that at most introns that lose their call at a flank of five, one break is on nearly every lost molecule (84 of 100 on the long reads and 8 of 11 on the pairs of ISO1, from `gapless_1`). Nobody knows why there. The review agent asked for the same counter here, where the origin of every read and the edits of every copy are known. **This describes simulated pairs. It proposes no rule, and a share in it says nothing of a real read.**

`docs/dev/benchmarks/lost_on_controls.py` runs the counter of run 016 (`aligned_at_junction.lost_lines`) on the samples above: ten seeds, three read lengths, and the two annotations, each counted apart. `lost_150.tsv`, `lost_76.tsv`, and `lost_45.tsv` have a line for every intron that the first rule of a pair calls, and `lost_summary.tsv` adds them up over the seeds. Their first lines say how each was made.

**What the site is and what the copy has are two columns** (review agent). `site` is `simulated` or the kind of a shifted form. `copy_indel` is `within_5` when fewer than five bases of the copy lie between the junction and an inserted or a deleted base of its own, on either side: a run of 0 to 4, which a flank of five does not hold. It is `within_10` for a nearest run of 5 to 9, and `none` otherwise. A form carries the `copy` and the `copy_indel` of the junction that it was made from, and `source_start` and `source_end` name that junction.

### From `gapless_1` to `gapless_5`

The three numbers of a cell are for pairs of 150, 76, and 45 bases. They are the same copies with the same edits at the three lengths, so they are no three trials. A junction of the annotation as simulated is counted with that annotation, and a shifted form with the annotation that has the forms.

| Kind of site | Called under `gapless_1` | Lose the call | Of those, the top break on 90% or more of two or more lost molecules | Of those, one molecule lost | Keep the call with a loss | Keep it without a loss |
|---|---:|---:|---:|---:|---:|---:|
| A copy with an indel of its own within five bases | 10, 8, 4 | 9, 8, 4 | 9, 8, 4 | 0 | 0 | 1, 0, 0 |
| Every other junction that an event holds | 325, 304, 235 | 1, 1, 1 | 0 | 1, 1, 1 | 33, 28, 21 | 291, 275, 213 |
| A shifted form | 331, 272, 123 | 314, 264, 123 | 313, 264, 123 | 0 | 1, 0, 0 | 16, 8, 0 |

Every line is of an intron that an event holds with ten spanning pairs, or of a form made from one, at an informative junction. Neither `gapless_1` nor the nominated condition calls any other intron in these samples.

- **A junction that a copy really has, with an indel of the copy beside it, looks like a shifted form in these counts.** 9 of 10, 8 of 8, and 4 of 4 such junctions lose the call, each with one break on 90% or more of the molecules that it loses (15, 12, and 14 at the least). These are right calls that the flank takes away.
  - **The reported top break matched the recorded indel of the copy** in side, type, length, and run at 6 of 9, 5 of 8, and 3 of 4 of these lost calls. At the others the run or the length differed by one base (wording of the review agent). This is a match of two signatures, and the counts alone assign no cause to a break.
  - The 9, 8, and 4 are nine distinct junctions over the three read lengths, by seed, gene, and place.
  - One such junction keeps every molecule, with pairs of 150 bases. Its copy has two bases inserted one base after the junction, and no row of its reads has a gap within five bases there.
- **A junction without such an indel almost never has that pattern.** These are the identical copies, the deletion in a parent, and the diverged copies with no indel of their own within five bases, those with a nearest run of 5 to 9 among them: all 13, 10, and 2 of those keep the call, and one with pairs of 150 bases and one with pairs of 45 lose a molecule. The two at 45 bases are too few to show that they behave as the rest (review agent). Of 325, 304, and 235 called, one loses the call at each read length, an identical copy that goes from ten molecules to nine. Of the 33, 28, and 21 that keep the call with a loss, 31, 26, and 20 lose one molecule. **A site that loses one molecule has its top break on 100% of what it loses whatever the cause,** so these are shown apart and are in no share. The other 2, 2, and 1 lose two molecules, with two top breaks that tie. None has a top break on 90% or more of two or more lost molecules.
  - Why a molecule is lost at such a junction was not looked at. The reads have errors of their own, and no read was traced to one.
- **Nearly every shifted form that `gapless_1` calls loses the call,** at 314 of 331, 264 of 272, and 123 of 123, each with the top break on 90% or more but one form with pairs of 150 bases. No form that loses the call loses fewer than ten molecules. The reported top break matched the expected type and length of the shift at 286 of 314, 253 of 264, and 123 of 123. The lost forms are forms of 91, 80, and 50 distinct junctions.
  - **The two matches can overlap.** A form has the runs of the junction that it was made from, measured from that junction, and its break is measured from the shifted one. With pairs of 150 bases two forms of one junction match both the shift and a recorded indel of the copy. The copy of that junction has two indels beside it, a deletion of two bases on one side and an insertion of two on the other, and at the junction itself the two breaks are each on all 15 of the molecules that it loses, which is the one tie among such junctions.
  - The 16 forms that keep the call without a loss with pairs of 150 bases are all forms of diverged copies, and so are 7 of the 8 with pairs of 76 bases. The section on the copies above has what such a copy fits.

**So a high share does not tell the two apart** (the review agent's caution, 12 December 2026). In this panel a top break on 90% or more of two or more lost molecules is at all but 2, 1, and 1 of the lost calls: the identical copy that loses one molecule at each read length, and one form with pairs of 150 bases, whose share is between 50% and 90%. Those lost calls are 9, 8, and 4 junctions that a copy really has, beside 313, 264, and 123 forms that no copy has. **A top break can be tied with another that has as many molecules,** and the counter then names one by a fixed order: 1, 0, and 0 of those junctions and 9, 5, and 0 of those forms have a tie. Without them the lost calls with one top break on 90% or more are 8, 8, and 4 junctions beside 304, 259, and 123 forms (review agent). The proportion of the two is that of this panel, which has many forms by design, and is no estimate of anything.

### The other two pairs of rules

- **From `gapless_1` to `gapless_3`:** 3, 2, and 1 of the junctions of copies with an indel of their own lose the call, all with the indel within three bases, and no other junction that an event holds. Of the forms, 280 of 331, 239 of 272, and 115 of 123 lose it, 279, 239, and 115 with the top break on 90% or more.
- **From the nominated condition to `gapless_5`:** 10 of 11, 8 of 8, and 4 of 4 junctions of copies with an indel lose the call, and 1, 2, and 1 others, each by one molecule. Of the forms, 809 of 826, 702 of 710, and 326 of 326 lose it, 805, 700, and 326 with the top break on 90% or more. The nominated condition calls more than twice as many forms to begin with.

### The two annotations

A junction of the annotation as simulated has the same line in both annotations with pairs of 150 bases. With pairs of 76 and of 45 bases it has not: the forms take molecules from it, as the section on differing bases found. **With pairs of 45 bases the forms take calls from it already at a flank of one, before the flank is raised to five bases:** the junctions that `gapless_1` calls fall from 239 to 232 when the forms are added, and those of a copy with an indel within five bases from four to two (review agent). The tables have both, and the numbers above for such junctions are those of the annotation as simulated, which is why their denominators are not those of the other annotation.

### What this part does not show

- **Why a break recurs, here or on a real read.** The panel was built with two things that can make one, an indel of a copy and a shifted boundary, and the tables say which sites have which. They compare signatures, and assign no cause to a break: no read was traced. A real sample can also have a systematic read error, a repeat, or another placement by the aligner (review agent, on run 015).
- Long reads, and another aligner than `bwa mem`. The long reads of run 016 were mapped with minimap2.
- Copies other than these: the diverged copies differ from their parents by 5%, 10%, and 15%, with a fifth of their differences as indels, and the reads have errors at 0.1% of their bases.
- How many molecules these are. As in run 016 the numbers are molecules at an intron, and one pair can have rows at a junction and at its forms.
