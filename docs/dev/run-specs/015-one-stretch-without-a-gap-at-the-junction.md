# Run specification 015: one stretch without a gap at the junction

For: the HPC implementation agent
Written by: Claude, 12 December 2026
Plan reference: `docs/dev/PLAN.md`, Section 3 (the junction check counts reference span) and Phase 6 (the freeze of the rule for Tan et al. is held for the condition at the junction), the review of pull requests 54 and 55 (12 December 2026), and `docs/dev/benchmarks/direct_support/README.md`

**Run this only from a commit of `dev` that contains this specification and `docs/dev/benchmarks/aligned_at_junction.py` as merged after review.** If the pull request that brings them is still in review, wait.

## Purpose

Run 012 counted what the support of an intron would be if a record had to hold the junction, under eleven conditions. The review agent and the implementation nominated one of them: five aligned bases on each side and a read base at each of the two bases that meet at the junction (`aligned_5_and_boundary_aligned`).

On simulated reads of known origin that condition still calls half of the annotated boundaries that no copy has, and leaving out inserted bases (`aligned_5_and_junction_held`) is not enough either (`docs/dev/benchmarks/direct_support/`). A narrower condition calls 1 of 160 there: **`gapless_K`, where the two bases at the junction lie in one stretch of the alignment without an insertion, a deletion, or a skip, with K transcript bases of that stretch on each side.** What it costs on real reads is not known. In the examples of run 014 a record can be direct with many small gaps around the junction.

This run measures it, on the two development samples of run 012 and on the same rows:

1. **The current rule, the two conditions of run 012, and `gapless_K` for K of 1, 3, 4, 5, 6, 8, and 10, side by side:** the molecules, the introns, and the genes that each leaves, the calls that are lost, and the genes that lose their last call.
2. **What the rows that fail do,** by class: crossed, a boundary base without a read base, read bases inserted at the boundary, too few aligned bases on a side, and a gap beside the junction.
3. **The fifteen introns of the review agent's draw** (run 014), each by class and by where the nearest gap lies. The two of the flank stratum, lines 648 and 693, are what the review asked this for.

**Part L** is the long reads of run 001 and **part S** the pairs of ISO1, as in run 012. Part S is counted twice: on the rows of run 010, which run 012 counted, and on the rows of run 013, which the genome stage of today gives. **Step E, on the rows of run 013, is the main result for the pairs.** Step D is there to reproduce run 012.

**The names of the rules, in full.** `gapless_1` is `junction_held` and asks for no aligned bases beside the two at the junction. The condition of run 012 to set beside `gapless_5` is `aligned_5_and_junction_held`, and the one that was nominated is `aligned_5_and_boundary_aligned`.

**This run measures no accuracy, changes no call, and chooses nothing.** It aligns nothing. Nobody knows where these reads came from. A junction that loses its call under a condition is not thereby shown to be wrong, and one that keeps it is not shown to be right. **The condition for Tan et al. is not chosen from this run alone:** it is one of the things that the review weighs, with the controls of known origin.

**How a pair counts** (review agent, 12 December 2026). One row is one alignment record of one mate at one junction of one transcript. A condition holds for a molecule at an intron when **one row** of it passes the whole condition and the genome stage does not leave that row out. The flanks of one mate and the boundary bases of the other do not add up, and neither do two records of one mate or two transcripts. The script counts that way, and `tests/test_aligned_at_junction.py` has the six cases of the review.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.** It reads no file of run 008 and nothing under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The rule for those lines stands: until its freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.
4. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. **Look no gene up:** not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web.
5. Read only from the checkout and from the work directories of runs 001, 006, 009, 010, 012, and 013. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run015/work`.
6. Choose no setting from what a table of this run shows. The conditions and the K are those written here.
7. Do not commit SAM or BAM files, or the records tables, which hold read names. They stay on cluster storage. No table that goes into the report has a read name.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification, in a clean clone. Record the exact commit.
- Python 3.10 or later, and samtools 1.16.1, as in run 012. The scripts need nothing beyond the standard library and read the package from the checkout.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `C` | The checkout of this run | yours | |
| `TX_BAM` | The reads of `A4xISO1_F1` aligned to the transcripts, run 001 | as in run specification 012 | `provenance/counts/merged_bams.sha256` of run report 001 |
| `E` | The evidence table of run 006, window of 10 | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | `left-on-cluster.tsv` of run report 006. 673,273 lines |
| `ROWS` | The rows of the genome stage that run 009 made from it, probe of 50 | `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 009. 673,273 lines |
| `W10` | The work directory of run 010 | `/scratch/rranallo-benavidez/retrodetector-work/run010/work` | `left-on-cluster.tsv` of run report 010, for `bam/transcripts.bam`, `evidence/iso1/iso1.junction_evidence.tsv`, and `genome/iso1/iso1.genome_evidence.tsv` (100,270 lines each for the two tables) |
| `ROWS13` | The rows of the genome stage of run 013, after the short-probe change | `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 013: SHA-256 `0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b`, 100,270 lines |

The support tables of runs 009, 010, and 013, the tables of run 012, the draw of run 014, and the sites of run report 014 are in the checkout. Verify the reports of runs 009, 010, 012, 013, and 014 against their own `files.sha256`, and the files on scratch against the manifests named above, before anything else. **If a checksum of part L differs, stop and report. If a file of part S is gone or differs, say so, leave that step out, and run the rest.**

**The files of runs 001, 006, and 009 on scratch are purged from January 2027** (run report 009: those of run 001 on or after 8 January, those of runs 006 and 009 on or after 15 January). If this run cannot start before then, say so now, so that they can be kept.

## Steps

Run each command under `/usr/bin/time -v`, and record wall time and maximum resident set size. One core is enough. Each step can be a job script of its own. Use Bash, and start every job script with:

```sh
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/015
REP9=$C/docs/dev/run-reports/009
REP10=$C/docs/dev/run-reports/010
REP12=$C/docs/dev/run-reports/012
REP13=$C/docs/dev/run-reports/013
DRAW=$C/docs/dev/run-specs/014/draw.tsv
K="1 3 4 5 6 8 10"
RECORDS_L_SUM=70224057baa8a1480151d89d7f5c279937a6ff76fcfa3d039e35b2b9dd46220c
RECORDS_S_SUM=c9482b37ac68079e5f4d8d4f7d47ed9580b1c95a1ed177a24698f42668125763
mkdir -p long short
```

The two checksums are those that `left-on-cluster.tsv` of run report 012 gives for its `long/records.tsv` and `short/records.tsv`. Run report 013 gives the second for its own as well.

### A. Part L: what every record does at its junction, with the runs

```sh
samtools view $TX_BAM | python $B/aligned_at_junction.py records \
    --evidence $E --out long/records.tsv
test "$(cut -f1-14 long/records.tsv | sha256sum | cut -c1-64)" = $RECORDS_L_SUM
```

The records step now writes six more columns: on each side of the junction, the transcript bases next to it that the record aligns in one stretch without a gap (`run_left`, `run_right`), and what ends that stretch with its length. It writes one line for each of the 673,272 rows. **The first fourteen columns are the table of run 012,** and the second command ends the job when their checksum is not that of run 012. Step B does not start then. Report it.

### B. Part L: the conditions, the breakdown, and the introns of the draw

```sh
python $B/aligned_at_junction.py compare --records long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --gapless $K --gap-introns $DRAW --out long/aligned
python $S/same_as_run_012.py --now long/aligned --before $REP12/long/aligned \
    --gapless $K --listed $DRAW
```

`--aligned` is left at its default, so the eleven conditions of run 012 are all there, with the seven of `--gapless` after them. The second command reads tables only. It stops at the first thing that does not hold, and prints a line for each that does. **Known beforehand, and checked by it:**

- Every line of `aligned.conditions.tsv` of run 012 is a line of the new table, in every column. So `as_now` calls 351 introns of 219 genes, `aligned_5_and_boundary_aligned` leaves 308 introns of 200 genes and 52,144 of 62,217 molecules at an intron, and `aligned_5_and_junction_held` leaves 299 of 194 and 50,633.
- The intron table of run 012 has the same values in the new one, and the two tables of kinds are the same, byte for byte.
- The line of `gapless_1` is that of `junction_held` (307 introns, 200 genes, and 52,783 molecules).
- A longer stretch leaves no more of anything, and `gapless_5` leaves no more than `aligned_5_and_junction_held`.
- The breakdown has all 673,272 rows, and its molecules that count are the 62,217 that count now.
- The table of genes adds up to the introns and the genes of every condition.
- At every intron a longer stretch leaves no more molecules.
- The table of gaps has the rows that count of its two classes, and **no run in it ends at clipped bases or at the end of an alignment.** A row of the evidence stage covers the whole window of ten bases on each side.
- **The tables are whole** (review agent, 12 December 2026). The conditions of `gapless_K` are the seven K of `--gapless`, each on one line. `aligned.breakdown.tsv` has each of the nine classes once. `aligned.intron_breakdown.tsv` has the fifteen introns of the draw and no other, each with the nine classes once, on 135 lines, and `aligned.intron_gaps.tsv` has the same fifteen.
- For each of the fifteen introns of the draw, the classes of `aligned.intron_breakdown.tsv` add up to its molecules, those without `left_out` to the molecules that count now, and `gapless` is what `gapless_5` leaves there.

If the check stops, report its message and stop. **For `gapless_K` above 1 I have no number to offer.**

Put `long/aligned.conditions.tsv`, `long/aligned.breakdown.tsv`, `long/aligned.gaps.tsv`, `long/aligned.intron_breakdown.tsv`, `long/aligned.intron_gaps.tsv`, `long/aligned.genes.tsv`, `long/aligned.introns.tsv`, `long/aligned.junctions.tsv`, `long/aligned.kinds.tsv`, and `long/aligned.summary.json` in the report, whole. State from them:

- **For each of ten rules** (`as_now`, `aligned_5_and_boundary_aligned`, `aligned_5_and_junction_held`, and `gapless_K` for the seven K): the rows left, those of them whose category counts, the pairs of a molecule and an intron left and lost, the introns called and lost, the genes called, and **the genes that lose their last call** (in `aligned.genes.tsv`: above 0 under `called` and 0 under the rule). Give the count of such genes for each rule. Do not look them up.
- **What `gapless_5` takes beyond `aligned_5_and_junction_held`:** the introns and the genes that the first loses and the second keeps, as counts, and for each such intron the molecules under both.
- **The breakdown** (`aligned.breakdown.tsv`, for K of 5): the rows, the rows that count, and the pairs of a molecule and an intron of each class. A molecule is `gapless` when one of its rows that count is, `mixed` when its rows that count are of more than one failing class, and `left_out` when none of its rows counts. **A molecule that is `left_out` did not lose support under a rule: it has none now.** Give those apart, and say which class holds most of the molecules that count now and are not `gapless`.
- **The gaps** (`aligned.gaps.tsv`): of the rows that count of the classes `inadequate_flank` and `gap_beside`, how many are ended by an insertion, a deletion, or a skip, of what length, and at what distance from the junction (`run`). A row whose two runs are the same is one line with `tie`, and gives what ends each. `short_side` is the side with fewer than five aligned bases in the window, which need not be the side with the shorter run. `left` and `right` are on the transcript.
- **The fifteen introns of the draw,** in the three groups of the draw, which stay apart. Lines 648 and 693 first. For each intron:
  - the molecules under `gapless_3`, `gapless_4`, and `gapless_5`, from `aligned.introns.tsv`
  - **the molecules by class, from `aligned.intron_breakdown.tsv`.** That table gives a molecule one class at an intron, as the breakdown does.
  - the rows by class and by gap, from `aligned.intron_gaps.tsv`: for the classes `inadequate_flank` and `gap_beside`, the side with the shorter run, what ends it, its length, the two runs, and the short side. **Its column `molecules_with_such_a_row` does not add up:** a molecule with rows on two lines is on both. Do not add those numbers, and do not read molecules by class from this table.
  - **A row whose category does not count (`counts` is `no`) supplies nothing:** report it apart, and do not add its molecules to those of a rule.
- **The sites of run report 014** (`docs/dev/run-reports/014/long/inspect.sites.tsv`: the drawn introns of CG2033 and CG3019, their candidates, and the context site): from `aligned.introns.tsv`, the molecules under each of the ten rules at each of those introns. Run 014 found the same molecules at the forms of CG2033. Which form keeps how many under each rule is what this adds. Name no form as the copied one.

### C. Part S: what every record does at its junction, with the runs

```sh
samtools view $W10/bam/transcripts.bam | python $B/aligned_at_junction.py records \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv --out short/records.tsv
test "$(cut -f1-14 short/records.tsv | sha256sum | cut -c1-64)" = $RECORDS_S_SUM
```

As in step A: the second command ends the job when the first fourteen columns are not the table of runs 012 and 013, and steps D and E do not start then.

### D. Part S on the rows of run 010, which run 012 counted

```sh
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows $W10/genome/iso1/iso1.genome_evidence.tsv \
    --introns $REP10/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP10/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $S/introns_of_part_s.tsv --out short/aligned
python $S/same_as_run_012.py --now short/aligned --before $REP12/short/aligned \
    --gapless $K --listed $S/introns_of_part_s.tsv
```

`introns_of_part_s.tsv` has the four lines of the draw that have rows on the pairs: the three of step C of run 014 and the joint intron of its step D. So the breakdown by intron of this step, and that of step E, has those four introns and no other, each with the nine classes once, on 36 lines. Known beforehand, and checked by the second command: `as_now` calls 184 introns of 134 genes, `aligned_5_and_boundary_aligned` leaves 173 of 131 and 49,856 of 54,425 molecules, `aligned_5_and_junction_held` leaves 168 of 128 and 49,001, and `gapless_1` is `junction_held` (173 of 130 and 50,127). The breakdown has all 100,269 rows.

**This step reproduces run 012.** Give its ten rules in one table, and the rest of what step B asks for from step E. **The two samples are two technologies and are not compared with each other,** and a molecule of one is never paired with a molecule of the other.

### E. Part S on the rows of run 013, as the genome stage decides today

```sh
python $B/aligned_at_junction.py compare --records short/records.tsv --rows $ROWS13 \
    --introns $REP13/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP13/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $S/introns_of_part_s.tsv --out short/aligned.run013
python $S/same_as_run_012.py --now short/aligned.run013 --before $REP13/short/aligned \
    --gapless $K --listed $S/introns_of_part_s.tsv
python $S/same_as_run_012.py --now short/aligned.run013 --gapless-as short/aligned --gapless $K
```

Run 013 made the rows of the genome stage again from the same alignments after the short-probe change, so the records are those of step C. It changed 37 rows from `parent_with_intron` to `unclear`, of 27 molecules, and no call. Its report has the eleven conditions on those rows, and the second command checks the new tables against them. The report of run 013 has no intron table of the comparison, and the script says that it did not compare one. Known beforehand: `as_now` calls 184 introns of 134 genes, with 54,447 molecules at an intron, which is 22 more than in step D. Under the two conditions of run 012 the molecules, introns, and genes are those of step D, since all 37 changed rows fail them: 49,856, 173, and 131 under `aligned_5_and_boundary_aligned`, and 49,001, 168, and 128 under `aligned_5_and_junction_held`.

**The third command checks a prediction, which is inferred and not known** (review agent, 12 December 2026). Runs 012 and 013 both have 83,798 rows that count and pass `junction_held`, so none of the 37 rows that run 013 newly counts passes it, and every `gapless_K` asks for it. Each `gapless_K` should then leave the same rows that count, molecules, introns, and genes in steps D and E, and lose 22 more molecules in step E, as many as count now more. The command also stops when the two steps do not have the same seven `gapless_K`.

**The third command stays a command that fails** (review agent, 12 December 2026). It is the last of the job, so the tables of step E and the lines of the second command are written when it runs. Put no `|| true` behind it, which would hide a missing file or an error of the script as well.

- **It needs `short/aligned.conditions.tsv` of step D.** Start step E after step D has ended without an error (with Slurm, `--dependency=afterok`), or run the third command as a job of its own after both.
- **If it stops:** keep the tables of step E and its message, and put both in the report. Report what the second command printed and the comparison that failed apart from each other. **Call the difference between steps D and E unresolved until it is explained,** and do not explain it by a guess. The tables of step E stand either way.
- **If step D was left out by the rule under Inputs** (the rows of run 010 are gone or differ, and the files of step C are there): run the first two commands of step E, leave the third out, and write `D/E comparison unavailable` in the report, with the reason. In any other case a missing table of step D is an error, and the job ends on it.

**This step is the main result for the pairs, and the one that goes with the package as it is.** Report from it everything that step B asks for, with the sites of `docs/dev/run-reports/014/short/inspect.sites.tsv` and the joint intron. Then set it beside step D: for each of the ten rules, step E less step D in what is left and in what is lost. **Say which numbers are counts that a rule leaves and which are losses from the `as_now` of the same step:** the two steps have two baselines.

### F. Resources

Report wall time and peak memory of each command, and the size and line count of the two records tables.

## Known limits of this run

- No truth. A rule that leaves fewer calls is not more right for that.
- A gap in an alignment can come from the molecule, from an error of the read, or from where the aligner placed it. The run counts gaps and does not say which.
- `gapless_K` allows substitutions. It asks nothing of the bases themselves.
- The K are seven values. Nothing between them and nothing above 10 is measured, and the window of the evidence stage stays at ten bases.
- The classes of the breakdown are for a K of 5 and are tested in one order: a row that is crossed is `crossed` whatever else it does. A row has one class.
- The tables of gaps give lengths above 10 as `11+` and no length of clipped bases. The exact values are in the records tables on scratch.
- A row of the evidence stage covers ten transcript bases on each side, so an alignment that ends within ten bases of a junction has no row and is in no table.
- Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did.
- The conditions are applied after the genome stage, to its rows. A rule in the package would be applied at one place, and that place is not chosen here.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/015-one-stretch-without-a-gap-at-the-junction` that adds `docs/dev/run-reports/015/` containing:

1. `015-report.md` with:
   - the commit, the tool versions, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - wall time and peak memory of each step
   - the results of steps A to F, with what is asked for above, and every line that `same_as_run_012.py` printed
   - anything surprising, first
2. Of each of `long/aligned`, `short/aligned`, and `short/aligned.run013`: the `.conditions.tsv`, `.breakdown.tsv`, `.gaps.tsv`, `.intron_breakdown.tsv`, `.intron_gaps.tsv`, `.genes.tsv`, `.kinds.tsv`, and `.summary.json`, and the `.introns.tsv` and `.junctions.tsv`, each if it is under 5 MB. Otherwise its size, line count, and checksum.
3. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of `long/records.tsv`, `short/records.tsv`, and any table of point 2 that is not in the folder.

The pull request must not change any tracked file outside `docs/dev/run-reports/015/`.
