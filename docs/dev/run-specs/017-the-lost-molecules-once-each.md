# Run specification 017: the lost molecules, once each

For: the HPC implementation agent
Written by: Claude, 12 December 2026
Plan reference: `docs/dev/PLAN.md`, Section 3 (the junction check counts reference span), run report 016 (`docs/dev/run-reports/016/016-report.md`), and the review of pull request 62 (12 December 2026)

**Run this only from a commit of `dev` that contains this specification, `docs/dev/benchmarks/shared_loss.py`, and run report 016, as merged after review.** If a pull request that brings one of them is still in review, wait.

## Purpose

Run 016 counted, for a rule to start from and a `gapless_K`, the molecules that every called intron loses, and what their rows have beside the junction. Its numbers are **molecules at an intron**, and a molecule with rows at several introns is counted at each. From `gapless_1` to `gapless_5` the long reads lose 14,695 molecules at an intron. These are at most 14,695 distinct molecules, and this run counts them (wording of the review agent). **A count of distinct molecules cannot by itself establish independent loci, or accuracy.**

Two things in its tables make that matter (review agent, 12 December 2026):

- On the long reads, 21 introns of 21 genes on `NC_004354.4`, between 22,143,418 and 22,252,014, lose their call with the same top break. Another 21 introns have a line that is the line of another intron in every column but the gene and the place, in groups of 14, 5, and 2. Only the group of 14 is in both sets. **We do not know how many independent observations these introns represent.** Equal counts cannot show that the molecules are the same.
- The genes that lose their last call at a flank of five are 94 of 219 on the long reads under the caller as it is, and 75 of 200 from `gapless_1` or from the nominated condition. If many of them lost the same molecules, they are fewer observations than genes.

**This run counts every lost molecule once.** For a pair of rules, the loss set of an intron that the first rule calls is the set of molecules that count there under the first rule and not under the second. The run gives the sum of the sizes of the loss sets beside the size of their union, at how many introns and genes a molecule is lost, which introns have the same loss set and which only overlap, and for every gene that loses its last call whether it shares a lost molecule with another gene.

Four pairs of rules, on both samples:

| From | To | Why |
|---|---|---|
| `as_now` | `gapless_5` | the caller as it is, which the 94 and 10 genes are counted from |
| `gapless_1` | `gapless_3` | a flank of three, which stays in the comparison |
| `gapless_1` | `gapless_5` | what a flank of five takes from `junction_held` |
| `aligned_5_and_boundary_aligned` | `gapless_5` | what it takes from the nominated condition |

**The pairs are counted apart and are never added,** and neither are the two samples.

**Part L** is the long reads of run 001, and **part S** the pairs of ISO1 on the rows of run 013, as in run 016.

On the long reads the run also **applies the provisional draw of the review agent** (`docs/dev/run-specs/017/provisional_draw.tsv`, 13 initial choices in six strata with ranked reserves) to the loss sets. **The draw prefers sites that lost different molecules, and records any sharing that it accepts in its second pass** (wording of the review agent). The order of the draw is fixed beforehand, so sharing that it accepts is not sharing that no other choice of sites could avoid.

**This run measures no accuracy, changes no call, and chooses no rule.** It aligns nothing, reads no sequence, and reads the records that run 015 wrote. Nobody knows where these reads came from.

**A set that two introns share has more than one possible cause:** a read that aligns to the transcripts of several genes that are alike, one read with rows at two introns of one gene, and two genes with one interval. The run tells none of them from another, and says of no gene that it is a copy of another.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.** It reads no file of run 008 and nothing under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The rule for those lines stands: until its freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.
4. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. **Look no gene up:** not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web.
5. Read only from the checkout and from the work directories of runs 009, 013, and 015. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run017/work`.
6. Choose no setting from what a table of this run shows. The pairs of rules, the groups, and the draw are those written here.
7. **No table of this run has a read name, and none is to be made that has.** The sets of molecules stay in the memory of the script. Do not commit SAM or BAM files, or the records tables.
8. **Look at no sequence.** The draw says which sites are looked at later, in a run of its own, after the review agent has checked the list.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification, in a clean clone. Record the exact commit.
- Python 3.10 or later. The scripts need nothing beyond the standard library. samtools is not needed.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `C` | The checkout of this run | yours | |
| `W15` | The work directory of run 015, with the two records tables | `/scratch/rranallo-benavidez/retrodetector-work/run015/work` | `left-on-cluster.tsv` of run report 015. `long/records.tsv`: SHA-256 `d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6`, 673,273 lines. `short/records.tsv`: SHA-256 `acb0e767db54d69a2a4799e50a2cb0d23e07dbaf7967266a6db2e854b87df41e`, 100,270 lines |
| `ROWS` | The rows of the genome stage of run 009, probe of 50 | `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 009. 673,273 lines |
| `ROWS13` | The rows of the genome stage of run 013 | `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 013: SHA-256 `0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b`, 100,270 lines |

These are the four files of run 016, which found each as its manifest has it. The support tables of runs 009 and 013, the tables of runs 015 and 016, the groups, and the draw are in the checkout. Verify the reports of runs 009, 013, 015, and 016 against their own `files.sha256`, the four files on scratch against the manifests named above, and `docs/dev/run-specs/017/provisional_draw.tsv` against SHA-256 `14c6f3f1d0729a8012c3c3f8bd09d9126cbb0cd57df0ae93f043ee611993b2b5`, before anything else. **If a file of part L is gone or differs, stop and report. If a file of part S is gone or differs, say so, leave step B out, and run step A.** Make no records table again: a table that differs is a finding.

**The rows of run 009 on scratch are purged on or after 15 January 2027** (run report 009). If this run cannot start before then, say so now.

## Steps

Run each command under `/usr/bin/time -v`, and record wall time and maximum resident set size. One core is enough. Each step can be a job script of its own. Use Bash, and start every job script with:

```sh
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/017
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
REP16=$C/docs/dev/run-reports/016
PAIRS="as_now:gapless_5 gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
```

### A. Part L: the lost molecules of the long reads, the groups, and the draw

```sh
python $B/shared_loss.py --records $W15/long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --gapless 1 3 5 --pairs $PAIRS --groups $S/groups.tsv \
    --draw $S/provisional_draw.tsv --out long/shared
python $S/shared_adds_up.py --now long/shared --before $REP15/long/aligned \
    --lost $REP16/long/aligned.lost.tsv --pairs $PAIRS --groups $S/groups.tsv \
    --draw $S/provisional_draw.tsv
```

The first command reads the records and the rows as step A of run 016 read them, counts the molecules of every intron under every rule again, and stops if a count is not that of the support table of run 009. It writes ten tables, which the first lines of `shared_loss.py` explain. The second command reads tables only. It stops at the first thing that does not hold, and prints a line for each that does, and then lines that begin with `counted:`.

**Known beforehand from the tables of runs 015 and 016, and checked by the second command:**

| Pair of rules | Introns called under the first | Lose the call | Molecules at an intron lost | At introns that lose the call | At introns that keep it | Genes called under the first | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 351 | 144 | 24,008 | 18,247 | 5,761 | 219 | 94 |
| `gapless_1` to `gapless_3` | 307 | 78 | 9,301 | 8,002 | 1,299 | 200 | 62 |
| `gapless_1` to `gapless_5` | 307 | 100 | 14,695 | 11,162 | 3,533 | 200 | 75 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 308 | 101 | 14,028 | 11,281 | 2,747 | 200 | 75 |

The two 75 are two sets of genes, with six in each that are not in the other: 69 lose their last call from both `gapless_1` and the nominated condition, and 81 from one or the other. Of the 94 from the caller as it is, 13 are among neither (review agent, recounted from the gene table of run 015). The second command prints these three numbers from the gene tables of this run, by the names of the genes, and they must come out the same. Of the genes that lose their last call, 26, 18, 23, and 22 have an informative intron with a molecule left under the second rule, under the minimum of ten.

**Not known beforehand, and what this run is for:** how many molecules those are, how many of them are lost at more than one intron and in more than one gene, which loss sets are the same, and how many genes that lose their last call share a lost molecule with another.

**The groups** (`docs/dev/run-specs/017/groups.tsv`, made by `groups_of_run_016.py` beside it from `long/aligned.lost.tsv` of run report 016, by rule and from counts alone) are of the introns that lose the call from `gapless_1` to `gapless_5`:

| Group | Introns | What it is |
|---|---:|---|
| `left_insertion_of_3_after_2` | 21 | the top break is on 90% or more of the lost molecules, without a tie, and is three read bases inserted on the left after two aligned bases. All are on `NC_004354.4` between 22,143,418 and 22,252,014 |
| `same_summary_of_14` | 14 | their lines are one line outside the gene and the place. All 14 are in the group above |
| `same_summary_of_5` | 5 | the same, on `NC_004354.4` between 20,182,692 and 20,229,139 |
| `same_summary_of_2` | 2 | the same: two genes with one interval, `NT_033777.3` from 8,246,401 to 8,246,454 |

The groups are counted under each of the four pairs of rules. **`gapless_1` to `gapless_5` is the comparison that they were made from, and the other three say how much the answer depends on the pair** (review agent). Every intron of every group is called under the first rule of each pair. Known beforehand, the molecules at an intron that each group loses:

| Group | `as_now` to `gapless_5` | `gapless_1` to `gapless_3` | `gapless_1` to `gapless_5` | `aligned_5_and_boundary_aligned` to `gapless_5` |
|---|---:|---:|---:|---:|
| `left_insertion_of_3_after_2` | 1,220 | 1,220 | 1,220 | 1,220 |
| `same_summary_of_14` | 854 | 854 | 854 | 854 |
| `same_summary_of_5` | 160 | 150 | 155 | 155 |
| `same_summary_of_2` | 112 | 0 | 112 | 112 |

**The two introns of `same_summary_of_2` lose nothing from `gapless_1` to `gapless_3`.** Say "both sets are empty" there, and not that they lost the same molecules. The tables count the empty set as one distinct set (`distinct_sets` is 1), and leave it out of `largest_same_set` and of the numbered same sets, which are of sets with a molecule.

**The draw.** `provisional_draw.tsv` is the table of the review agent, unchanged: 93 lines in six strata, 13 of them with the status `initial`. The rule, as the review agent confirmed it (12 December 2026):

- The script takes the strata in the order of the table and the ranks of a stratum in ascending order, until it has taken as many lines as the stratum has with `initial`. The lines after that are `not_reached`.
- It passes over a line when a line taken before it, **in any stratum,** has its gene, its interval, or the same summary outside the gene and the place. That is how the review agent chose the 13, **and with no molecule shared the script takes exactly those 13** (a test holds that).
- It also passes over a line **whose loss set shares a molecule with the loss set of a line taken before it,** which is what this run adds.
- When a stratum ends before it is full, the lines that were passed over for shared molecules alone are asked again in ascending rank. **Shared molecules no longer keep a line out. The gene, the interval, and the summary still do,** against every line taken by then, those taken in this second pass among them.
- A stratum that is still not full stays short. The script says so, and takes no line that the rule keeps out.

`long/shared.draw.tsv` has every line of the draw with what became of it (`after`), its place in the order of taking (`taken_order`), everything that a line passed over has of the lines taken by the end of its stratum (`passed_over_for`: **the conflicts when its stratum closed,** which can be more than kept it out when it was first asked), how many lines have a molecule of its loss set (`shares_with`), and how many of its molecules they have between them, each counted once (`shared_molecules`). `long/shared.draw_pairs.tsv` has those pairs of lines, with the sizes of the two loss sets and of what is in both. The second command applies the rule again from these two tables, and stops when a line comes out otherwise, when two lines taken have one gene, one interval, or one summary, or when a pair has more in both than a loss set holds.

**The sample stays provisional.** It is frozen when the review agent has checked both tables of the draw. Until then nobody looks at a sequence of any site.

If the check stops, report its message and stop.

Put all ten tables of `long/shared` in the report, whole. If `long/shared.shared_pairs.tsv` is over 5 MB, leave it on scratch and give its size, line count, and checksum.

**How to count, for every statement below** (review agent, 12 December 2026):

- **Each pair of rules apart, and each sample apart.**
- **Say "molecules at an intron" for a number that adds over introns,** and "molecules" for the size of a union. Give both wherever one is given.
- **An intron that the first rule does not call has no loss set and no line.** Say so where one is asked for, and do not write a zero for it.
- **The same set and an overlap are two things.** Two introns have the same set when every lost molecule of one is a lost molecule of the other, and every lost molecule of the other is one of the first. A component is every intron that is joined to another by an overlap, directly or through others, and **a chain of overlaps need not have a molecule in common**: `lost_in_all` says whether a component has.
- **An intron is a gene and an interval.** Two genes with one interval are two introns here. Give the introns and the distinct intervals wherever introns are counted in a group or a component.
- A gene that loses its last call can have molecules left under the second rule, at an intron under the minimum. Give `most_supporting_to` with it.

**The document stays short, and the tables carry the rest.** State in it:

- **Every line that begins with `counted:`,** beside the table above.
- **For each pair of rules, the molecules at an intron lost and the molecules lost,** in all, where the call is lost, and where it is kept, with how many molecules are lost at both. Then the molecules by where they are lost, from `long/shared.shared_molecules.tsv`: at one intron, at two, at three to five, and at more, and in one gene, in two, and in more, and how many still count under the second rule at another intron.
- **The same sets and the overlaps:** the pairs of introns that share a lost molecule, how many of them have the same set, the same sets with two introns or more and how many introns they hold, and the components. Give a line for every component of three introns or more, from `long/shared.shared_components.tsv`.
- **The four groups, under each pair of rules,** from `long/shared.shared_groups.tsv`: the introns and the distinct intervals, the sum of the loss sets, their union, what is in all of them, how many distinct sets they are, the largest number of introns with one set, and the smallest and the largest overlap of two of them. Then the six lines of `long/shared.shared_group_pairs.tsv` for the pair `gapless_1` to `gapless_5`. **Say for each group what the counts show and no more:** that its introns have one loss set, or several that overlap, or sets that share nothing.
- **The genes that lose their last call,** each pair apart: how many share a lost molecule with another gene that loses its last call, how many with any other gene, how many have a lost molecule that still counts at another intron of the gene, and how many have support left. Under `as_now` to `gapless_5` these are the 94 genes. Give counts and no list of genes: `long/shared.shared_genes.tsv` is in the folder. **"Shares with another gene" means that both genes lose the molecule at an intron that the first rule calls.** A gene can lose molecules and keep its last call: keep the genes that lose molecules and the genes that lose their last call apart. Then give, once, the lines that the second command prints for the genes that lose their last call from two rules to `gapless_5`: from both, and from one or the other.
- **The draw:** every line that was taken, in the order of taking, and every line that was passed over, with what for, how many lines share a molecule with it, and how many of its molecules. Say which of the 13 initial choices stand and which were replaced, and by which rank, and name every stratum that stayed short. Call what a line was passed over for its conflicts when its stratum closed. Give `long/shared.draw_pairs.tsv` whole, which is empty when no line shares a molecule with a line that it was set against. **For the overlap among the sites that are taken, use its lines with `both_taken` = `yes` alone,** and say how many they are. The other lines are of a line that was passed over, and are there so that the table can be checked.

### B. Part S: the same on the pairs of ISO1, rows of run 013

```sh
python $B/shared_loss.py --records $W15/short/records.tsv --rows $ROWS13 \
    --introns $REP13/genome/iso1/iso1.genome_intron_support.tsv \
    --gapless 1 3 5 --pairs $PAIRS --out short/shared.run013
python $S/shared_adds_up.py --now short/shared.run013 \
    --before $REP15/short/aligned.run013 \
    --lost $REP16/short/aligned.run013.lost.tsv --pairs $PAIRS
```

No groups and no draw: among the introns that lose the call on the pairs, run 016 has no two with one summary, and the draw is of the long reads. **Known beforehand from the tables of runs 015 and 016:**

| Pair of rules | Introns called under the first | Lose the call | Molecules at an intron lost | At introns that lose the call | At introns that keep it | Genes called under the first | Genes that lose their last call |
|---|---:|---:|---:|---:|---:|---:|---:|
| `as_now` to `gapless_5` | 184 | 22 | 13,749 | 13,295 | 454 | 134 | 10 |
| `gapless_1` to `gapless_3` | 173 | 5 | 8,616 | 469 | 8,147 | 130 | 3 |
| `gapless_1` to `gapless_5` | 173 | 11 | 9,477 | 9,225 | 252 | 130 | 6 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 173 | 11 | 9,208 | 8,983 | 225 | 131 | 7 |

Of the genes that lose their last call, 2, 0, 2, and 2 have an informative intron with a molecule left under the second rule.

Known beforehand, of the genes that lose their last call: 4 lose it from both `gapless_1` and the nominated condition, 9 from one or the other, and 1 of the 10 from the caller as it is is among neither.

Report from it everything that step A asks for but the groups and the draw, counted in the same way, and this intron by itself:

- **`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482,** which has 7,340 of the 9,477 molecules at an intron that are lost from `gapless_1` to `gapless_5`. Give its lines of `short/shared.run013.shared_introns.tsv` under the four pairs of rules, and every line of `short/shared.run013.shared_pairs.tsv` that it is on.

**A molecule is a pair here.** **The two samples are two technologies and are not compared with each other.**

### C. Resources

Report wall time and peak memory of each command.

## Known limits of this run

- No truth. That two introns lost the same molecules does not say why, and that they lost different ones does not make either right.
- A molecule is a read group and a read name within one sample, as the genome stage has it.
- A loss set is of an informative intron that the first rule calls. A loss at an uncalled intron contributes nothing at that intron. The same molecule can still enter a loss set at another called intron (wording of the review agent).
- `kept_elsewhere` counts a lost molecule that still counts under the second rule at any other intron, called or not.
- The groups are made from the counts of run 016 for one pair of rules. Under another pair they are the same introns, and can be other sets.
- The draw is of the long reads and was made for an exploratory look. Its strata and their sizes estimate no frequency.
- Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/017-the-lost-molecules-once-each` that adds `docs/dev/run-reports/017/` containing:

1. `017-report.md` with:
   - the commit, the tool versions, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - wall time and peak memory of each step
   - the results of steps A to C, with what is asked for above, and every line that `shared_adds_up.py` printed
   - anything surprising, first
2. The ten tables of `long/shared` and the six of `short/shared.run013`, with the exception for size above.
3. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of any table of point 2 that is not in the folder.

The pull request must not change any tracked file outside `docs/dev/run-reports/017/`.
