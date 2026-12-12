# Run specification 016: the molecules that a flank takes away

For: the HPC implementation agent
Written by: Claude, 12 December 2026
Plan reference: `docs/dev/PLAN.md`, Section 3 (the junction check counts reference span), run report 015 (`docs/dev/run-reports/015/015-report.md`), and the review of pull request 58 (12 December 2026)

**Run this only from a commit of `dev` that contains this specification and `docs/dev/benchmarks/aligned_at_junction.py` with `--lost`, as merged after review.** If the pull request that brings them is still in review, wait.

## Purpose

Run 015 counted what the support of an intron would be if the two bases at a junction had to lie in one stretch of an alignment without a gap, with K bases of that stretch on each side (`gapless_K`). With a flank of five, 100 of the 307 introns that `gapless_1` calls on the long reads lose their call, and 11 of 173 on the pairs of ISO1. `gapless_1` is `junction_held`. Nearly all of those introns keep 5% or less of their molecules.

The tables of run 015 cannot say what the molecules that are lost have beside the junction. Its table of gaps by intron counts a molecule once on every line that one of its rows falls on, so a molecule with rows of two kinds can be on two lines, and its numbers do not add up to molecules (review agent: at line 661 of the long reads, 603 for 333 lost molecules).

**This run counts it exactly, a molecule once at an intron** (review agent, 12 December 2026). For a rule to start from and a `gapless_K`, a molecule is lost when it counts under the first and not under the second. Every row of it that counts and passes the first rule then has one or more **breaks**: a side of the junction where the stretch without a gap is shorter than K, with what ends it, its length in full, and how many bases lie before it, or read bases inserted between the two bases that meet at the junction. The breaks of a molecule are those of all such rows of it, each once. For every intron the run gives the break that the most lost molecules have, how many have it alone, how many have it beside another, and how many do not have it.

Three pairs of rules, on both samples:

| From | To | Why |
|---|---|---|
| `gapless_1` | `gapless_3` | what a flank of three takes, which stays in the comparison |
| `gapless_1` | `gapless_5` | what a flank of five takes from `junction_held` |
| `aligned_5_and_boundary_aligned` | `gapless_5` | what it takes from the nominated condition |

`gapless_3` is not set against the nominated condition: a row with four aligned bases on a side passes the first and not the second, so neither is the stricter one, and the script refuses such a pair by what the two rules ask for, before it reads a row. **The three pairs are counted apart and are never added:** the same molecule can be lost in more than one of them, and a molecule that `gapless_5` keeps is lost in none.

**Part L** is the long reads of run 001, and **part S** the pairs of ISO1 on the rows of run 013, which is the genome stage as it decides today and was the main result for the pairs in run 015.

**This run measures no accuracy, changes no call, and chooses nothing.** It aligns nothing and reads the records that run 015 wrote. Nobody knows where these reads came from.

**A break names no other boundary.** A gap of some length beside a junction does not show that a copy has another junction there, and this run proposes none. **A break that recurs at an intron has more than one possible cause** (review agent): the sequence of what the reads came from, a systematic error of the reads, a repeat, and where the aligner places a gap. The run tells none of them from another.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.** It reads no file of run 008 and nothing under `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/`. The rule for those lines stands: until its freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.
4. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. **Look no gene up:** not in a list of known retrogenes, not in FlyBase, not in the literature, and not on the web.
5. Read only from the checkout and from the work directories of runs 009, 013, and 015. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run016/work`.
6. Choose no setting from what a table of this run shows. The pairs of rules and the K are those written here.
7. Do not commit SAM or BAM files, or the records tables, which hold read names. No table that goes into the report has a read name.
8. **Name no boundary that a break would amount to,** and say of no intron that its annotation is wrong or that its copy differs.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification, in a clean clone. Record the exact commit.
- Python 3.10 or later. The scripts need nothing beyond the standard library and read the package from the checkout. samtools is not needed.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `C` | The checkout of this run | yours | |
| `W15` | The work directory of run 015, with the two records tables | `/scratch/rranallo-benavidez/retrodetector-work/run015/work` | `left-on-cluster.tsv` of run report 015. `long/records.tsv`: SHA-256 `d1d3973e332725a00687663a02f9799ba6d85d533f0ac1ff485e60f21289e5d6`, 673,273 lines. `short/records.tsv`: SHA-256 `acb0e767db54d69a2a4799e50a2cb0d23e07dbaf7967266a6db2e854b87df41e`, 100,270 lines |
| `ROWS` | The rows of the genome stage of run 009, probe of 50 | `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 009. 673,273 lines |
| `ROWS13` | The rows of the genome stage of run 013 | `/scratch/rranallo-benavidez/retrodetector-work/run013/work/genome/iso1/iso1.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 013: SHA-256 `0088b6160729092597c6b7b758f684a3b5d96bc320f2bc929db8e78ef4dc9f0b`, 100,270 lines |

The support tables of runs 009 and 013, the tables of run 015, and the draw of run 014 are in the checkout. Verify the reports of runs 009, 013, and 015 against their own `files.sha256`, and the four files on scratch against the manifests named above, before anything else. **If a file of part L is gone or differs, stop and report. If a file of part S is gone or differs, say so, leave step B out, and run step A.** Make no records table again: a table that differs is a finding.

**The rows of run 009 on scratch are purged on or after 15 January 2027** (run report 009). If this run cannot start before then, say so now.

## Steps

Run each command under `/usr/bin/time -v`, and record wall time and maximum resident set size. One core is enough. Each step can be a job script of its own. Use Bash, and start every job script with:

```sh
set -euo pipefail
B=$C/docs/dev/benchmarks
S=$C/docs/dev/run-specs/016
REP9=$C/docs/dev/run-reports/009
REP13=$C/docs/dev/run-reports/013
REP15=$C/docs/dev/run-reports/015
DRAW=$C/docs/dev/run-specs/014/draw.tsv
PART_S=$C/docs/dev/run-specs/015/introns_of_part_s.tsv
K="1 3 4 5 6 8 10"
PAIRS="gapless_1:gapless_3 gapless_1:gapless_5 aligned_5_and_boundary_aligned:gapless_5"
mkdir -p long short
```

### A. Part L: the molecules that a flank takes away, on the long reads

```sh
python $B/aligned_at_junction.py compare --records $W15/long/records.tsv --rows $ROWS \
    --introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv \
    --junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv \
    --gapless $K --gap-introns $DRAW --lost $PAIRS --out long/aligned
python $S/lost_adds_up.py --now long/aligned --before $REP15/long/aligned --lost $PAIRS
```

The first command is step B of run 015 with `--lost` added, on the records that run 015 wrote. It writes the tables of run 015 again and two more, `long/aligned.lost.tsv` and `long/aligned.lost_breaks.tsv`. The second command reads tables only. It stops at the first thing that does not hold, and prints a line for each that does. **Known beforehand, and checked by it:**

- **The nine tables of run 015 come out byte for byte:** conditions, kinds, genes, introns, junctions, the breakdown, the gaps, and the two tables of the listed introns. `--lost` changes none of them.
- For each pair of rules, `aligned.lost.tsv` has one line for every intron that is called under the rule to start from, with the support of `aligned.introns.tsv` under both rules, and the molecules lost are the first less the second.
- On every line the molecules with the top break alone, with it and another, and without it add up to the molecules lost.
- The lines of `aligned.lost_breaks.tsv` are those of the lines with lost molecules, the top break is the one with the most molecules, and **no run ends at clipped bases or at the end of an alignment.**

It then prints nine lines that begin with `counted:`, three for each pair of rules, and after them the lines that begin with `example:`. **Known beforehand from the intron table of run 015:**

| Pair of rules | Introns called under the first | Lose the call | Molecules lost | At introns that lose the call | At introns that keep it | Keep the call and lose no molecule |
|---|---:|---:|---:|---:|---:|---:|
| `gapless_1` to `gapless_3` | 307 | 78 | 9,301 | 8,002 | 1,299 | 103 |
| `gapless_1` to `gapless_5` | 307 | 100 | 14,695 | 11,162 | 3,533 | 49 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 308 | 101 | 14,028 | 11,281 | 2,747 | 45 |

The introns that lose the call at a flank of five under one or the other rule to start from are 109, and 92 of them under both. The introns that either rule calls are 316. **What the lost molecules have beside the junction is not known beforehand,** and is what this run is for.

If the check stops, report its message and stop.

Put `long/aligned.lost.tsv` and `long/aligned.summary.json` in the report, whole, and `long/aligned.lost_breaks.tsv` if it is under 5 MB. If it is over, put in its lines for the introns where `tied` is above 1, as a table of their own. The nine tables that are those of run 015 are not put in again.

**How to count, for every statement below** (review agent, 12 December 2026):

- **Each pair of rules apart, and each sample apart.** Never add the molecules or the introns of two pairs.
- **The share of an intron** is `with_top` over `lost`: the lost molecules that have the top break, alone or beside another, of all that are lost. The table has it as `share_with_top`, and `share_class` says where it lies by the counts themselves: `90_or_more`, `50_to_90` for 50% to under 90%, and `under_50`. Give the counts with every share. Count an intron once.
- **An intron that loses no molecule has no share** (`no_loss`, with `.`). Count those apart and put them in no class. On the pairs of ISO1 most introns that keep the call are of this kind: 158 of 168, 155 of 162, and 154 of 162 in the three pairs of rules. On the long reads they are 103 of 229, 49 of 207, and 45 of 207.
- **An intron that the rule to start from does not call has no line.** Say so where one is asked for, and do not write a zero for it.
- **A tie** (`tied` above 1): the share is that of every break that ties, and the one that the line names is only the first by side, kind, length, and run. Count the tied introns apart wherever top breaks are tallied by kind, and give every break that ties from `aligned.lost_breaks.tsv`, with its own molecules with it alone. A molecule with two breaks is on two lines of that table, so its lines for an intron do not add up to molecules. Do not add them.
- The cut-offs of 90% and 50% are a way to count and define no kind of intron.

**The document stays short, and the tables carry the rest** (review agent). State in it:

- **The nine lines that begin with `counted:`,** beside the table above.
- **The introns that lose the call at a flank of five,** which is the main comparison: the 100 of `gapless_1` and the 101 of the nominated condition, each pair apart. For each pair: how many are in each class of share, with the tied ones apart, and of those with 90% or more and no tie, the top breaks tallied by side, by what ends the run, by length, and by run. Every one of these introns is a line of `aligned.lost.tsv`, which is in the folder, so the document needs no line for each. **Give up to ten of them as examples for each pair of rules, as the check prints them** on its lines that begin with `example:`: the five with the most molecules lost, and then, of the others, up to five with the lowest share by the counts. Where two are equal, the one that comes first by gene, contig, first base, and last base is taken, so that the choice is no one's. A pair of rules with fewer introns that lose the call has fewer examples.
- **The introns that keep the call, as context,** each pair apart: those that lose no molecule, those in each class of share, and a line for every intron that loses half of its molecules or more and stays called.
- **A flank of three:** the 78 introns that lose the call from `gapless_1` to `gapless_3`, in the same way.
- **Three lines that the review named.** Line 648 and line 693 of the long reads, the two of the stratum `flank` of the draw: each has a line under `gapless_1` and none under the nominated condition, which does not call it. Line 661 (CG32580, the intron from 16,048,677 to 16,049,412): 351 molecules under `gapless_1`, 265 under the nominated condition, and 18 under `gapless_5`, so 333 are lost from the first and 247 from the second. Give their lines and their breaks.
- **The introns of the draw.** Of the fifteen, seven are called under `gapless_1` and three of those under the nominated condition. The other eight have no line under either rule, the drawn introns of CG2033 and of CG3019 among them: say that of each. For the forms of CG2033 and of CG3019 of run report 014 (`docs/dev/run-reports/014/long/inspect.sites.tsv`), give the lines that there are. Name no form as the copied one.

### B. Part S: the same on the pairs of ISO1, rows of run 013

```sh
python $B/aligned_at_junction.py compare --records $W15/short/records.tsv --rows $ROWS13 \
    --introns $REP13/genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support $REP13/genome/iso1/iso1.genome_support.tsv \
    --gapless $K --gap-introns $PART_S --lost $PAIRS --out short/aligned.run013
python $S/lost_adds_up.py --now short/aligned.run013 \
    --before $REP15/short/aligned.run013 --lost $PAIRS
```

This is step E of run 015 with `--lost` added. The second command checks what it checks in step A, and prints its nine lines. **Known beforehand from the intron table of step E of run 015:**

| Pair of rules | Introns called under the first | Lose the call | Molecules lost | At introns that lose the call | At introns that keep it | Keep the call and lose no molecule |
|---|---:|---:|---:|---:|---:|---:|
| `gapless_1` to `gapless_3` | 173 | 5 | 8,616 | 469 | 8,147 | 158 |
| `gapless_1` to `gapless_5` | 173 | 11 | 9,477 | 9,225 | 252 | 155 |
| `aligned_5_and_boundary_aligned` to `gapless_5` | 173 | 11 | 9,208 | 8,983 | 225 | 154 |

The introns that lose the call at a flank of five under one or the other rule are 16, and 6 of them under both. The introns that either rule calls are 178.

Report from it everything that step A asks for, counted in the same way, with the four lines of `introns_of_part_s.tsv` and the sites of `docs/dev/run-reports/014/short/inspect.sites.tsv` in place of the draw, and these two introns in place of the three lines:

- **`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482,** which has most of the molecules that are lost on the pairs: 7,340 under `gapless_1`, 7,348 under the nominated condition, and none under `gapless_5`, so 7,340 are lost from the first and 7,348 from the second. Give its lines and all of its breaks.
- **`Dmel_CR46483` on `NT_037436.4`, from 24,965,097 to 24,972,537:** 249 molecules under the nominated condition, and none under `gapless_1` or `gapless_5`. It has a line from the nominated condition and none from `gapless_1`, and the review named it for that.

**A molecule is a pair here,** and its breaks are those of the rows of both mates that pass the rule to start from. **The two samples are two technologies and are not compared with each other.**

### C. Resources

Report wall time and peak memory of each command.

## Known limits of this run

- No truth. A break that every lost molecule of an intron shares is not thereby explained.
- A break is read from an alignment. Where the aligner could have placed a gap at more than one place, the table has the place that it chose.
- The breaks of a molecule are those of its rows that count and pass the rule to start from. A row that the genome stage leaves out, or that fails the rule to start from, adds none.
- A row with a gap on each side within K bases has two breaks, and so does a molecule with one on each mate. The top break is one of them, and `tied` says when another has as many molecules.
- The K are those of run 015. The window of the evidence stage stays at ten bases, so an alignment that ends within ten bases of a junction has no row.
- Part L counts with a probe of 50 and part S with a probe of 10, as the runs that made their rows did.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/016-the-molecules-that-a-flank-takes-away` that adds `docs/dev/run-reports/016/` containing:

1. `016-report.md` with:
   - the commit, the tool versions, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - wall time and peak memory of each step
   - the results of steps A to C, with what is asked for above, and every line that `lost_adds_up.py` printed
   - anything surprising, first
2. Of each of `long/aligned` and `short/aligned.run013`: the `.lost.tsv` and the `.summary.json`, and the `.lost_breaks.tsv` if it is under 5 MB. Otherwise its size, line count, and checksum, and its lines for the introns where `tied` is above 1.
3. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of any table of point 2 that is not in the folder.

The pull request must not change any tracked file outside `docs/dev/run-reports/016/`.
