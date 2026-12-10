# Run specification 007: the fly places with the rule of 22 and 20, and the first comparison with the panel of Bai et al.

For: the HPC implementation agent
Written by: Claude, 10 December 2026. Revised the same day after the review of pull request 30, before any part of it ran.
Plan reference: `docs/dev/PLAN.md`, Phase 6 (truth sets and accuracy), `docs/dev/truth-sets/README.md`, and `docs/dev/truth-sets/bai-panel-matching.md`

**Run this only from a commit of `dev` that contains `docs/dev/truth-sets/bai-panel-matching.md` and `bai_panel_match.py` as the review agent approved them.** The comparison with the panel is made once with a rule that was fixed beforehand. If the rule is still under review, wait.

## Purpose

Two things changed since run 005, and one thing is done for the first time.

1. **The rule for short exons.** A junction is now set aside next to an exon with a junction on both sides of fewer than 22 bases, or next to a first or last exon of fewer than 20. Run 005 used 20 for every exon. This run makes the junction rows, the places, and the comparisons between assemblies again with the new rule, from the alignments that run 004 kept. It needs no long alignment.
2. **The panel of Bai et al.** is curated and frozen (`docs/dev/truth-sets/bai-panel-curation/`). This run sets three results beside it for the first time, with the fixed script `bai_panel_match.py`: the assembly truth method on Release 6, the support table of the detector on the reads of run 001, and the final table of the legacy workflow of run 001. The genome evidence stage is not part of this run. It is scored later, from the corrected run 006, as a result with its own version.

It answers four questions.

1. What does the rule of 22 and 20 set aside, and how many places and states are left, for both seed settings?
2. Of the junctions and retrogenes of the panel, how many does the assembly truth method find on Release 6, and what do the other assemblies hold at those places?
3. For how many entries of the panel did the detector, as it stood in run 003, call a junction of the parent?
4. For how many entries did the legacy workflow of run 001 report a copy at the retrogene?

**This is the first score, and it is kept as it is.** Nobody has set a result of this project beside the panel before this run. Whatever the numbers are, they are recorded with the commit and the settings, and nothing is tuned in this run. The numbers for the detector are development-panel recovery: the detector will be changed with the panel in view afterward, so they support no held-out claim.

This run chooses no setting, changes no label of the panel, and builds no truth set.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. Do not commit FASTA, BAM, or SAM files, or the junction row tables. They stay on cluster storage. List their paths, sizes, and checksums.
4. **Do not edit anything under `docs/dev/truth-sets/bai-panel-curation/`**, and do not copy it elsewhere and edit the copy. The script reads it from the checkout and checks it against its checksums.
5. **Do not change `bai_panel_match.py`, its tolerance, or any threshold of any script**, whatever the results look like. If a result looks wrong, report it with examples. A fix is a later pull request, and the first result stays in the report as it came out.
6. **Run each comparison of steps F, G, and H once.** If a command stops with an error, report the error and do not work around it. Do not run a comparison a second time with other inputs to see what changes.
7. Do not explain a miss away. Say what the tables show. Looking at single entries by hand is a later step with its own specification.
8. Write everything under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run007/work`. Read from the directories of runs 003, 004, and 005 only, and change nothing there.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification and the approved matching rule. Record the exact commit.
- A fresh environment with Python 3.10 or later, then `python -m pip install -e ".[dev]"` and `python -m pip install mappy==2.31`.
- minimap2 2.31 and samtools 1.16.1, as in runs 004 and 005. bwa 0.7.17 is needed by the test suite only.

Below, `C` is the checkout, `T` is `docs/dev/truth-sets` in it, `S4` is `docs/dev/run-specs/004`, and `B` is `docs/dev/benchmarks`, all as absolute paths. `R3`, `R4`, and `R5` are `/scratch/rranallo-benavidez/retrodetector-work/run003/work`, `run004/work`, and `run005/work`. `REP1`, `REP3`, `REP4`, and `REP5` are `$C/docs/dev/run-reports/001` to `005`. `L4` is `$REP4/left-on-cluster.tsv` and `L5` is `$REP5/left-on-cluster.tsv`. All other paths are relative to the run directory.

## Inputs

| Input | Where | Check |
|---|---|---|
| The four assemblies, `ref`, `iso1`, `a4`, and `a4old` | `$R4/fa/NAME.fa` | SHA-256 as in `$L4` (step A) |
| The alignments of the transcripts, for `k11_w3` and `k13_w5` | `$R4/aln/SETTING.NAME.bam` | SHA-256 as in `$L4` (step A) |
| The junction table of run 005, with the exon lengths | `$R5/ann/fly/fly.junctions.tsv` | SHA-256 `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1`, as in `$L5` (step A) |
| The panel | `$T/bai-panel-curation/` in the checkout | Checked by the script and by the test suite (step 0) |
| The support table of the detector on the reads of run 001, as run 003 made it | `$R3/replay/ont_run001/ont_run001.junction_support.tsv` | SHA-256 `0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd`, as in `$REP3/not-copied.tsv` (step A) |
| The junction table of run 003, with the place of each intron | `$R3/legacy.junctions.tsv` | SHA-256 `4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a`, as in `$REP3/not-copied.tsv` (step A) |
| The final table of the legacy workflow, run 001 | `$REP1/result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.retrogenes.final.results.tsv` | SHA-256 `39682980353f7f49a5622caa950221fed5b1726c57e5bb13855362c3ad98a04b`, as in `$REP1/result-files.sha256` (step A) |

## Steps

Use Bash, and start every job script with these lines:

```sh
set -euo pipefail
mkdir -p rows summary control places flanks alleles panel logs
ASSEMBLIES="ref iso1 a4 a4old"
SETTINGS="k11_w3 k13_w5"
J=$R5/ann/fly/fly.junctions.tsv
SUPPORT3=$R3/replay/ont_run001/ont_run001.junction_support.tsv
J3=$R3/legacy.junctions.tsv
FINAL1=$REP1/result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.retrogenes.final.results.tsv
```

`THREADS` is the number of cores of the job. Record it.

**A check that fails ends the script.** Do not take an `exit` line out, and do not go on past one. Report what was printed. **Steps 0 to D must all pass before step E.** The panel is not opened after a control that failed.

### 0. The code and the panel are as committed

```sh
cd $C
RETRODETECTOR_REQUIRE_ALIGNERS=1 python -m pytest -q
cd -
```

Report the last line. Every test must pass, with three expected failures. `tests/test_bai_panel_curation.py` checks every file of the panel against the list that the curator froze, and `tests/test_bai_panel_match.py` runs the matching script on the real panel with tables of results that are made up. **If a test fails, stop and report.**

### A. The inputs are the files that the earlier runs reported

```sh
for name in $ASSEMBLIES; do
    echo "$R4/fa/$name.fa"
    for setting in $SETTINGS; do
        echo "$R4/aln/$setting.$name.bam"
    done
done > logs/inputs.txt
while read -r path; do
    expected=$(awk -F '\t' -v path="$path" '$1 == path {print $4}' $L4)
    found=$(sha256sum "$path" | cut -d ' ' -f 1)
    if [ -n "$expected" ] && [ "$expected" = "$found" ]; then
        echo "$path same"
    else
        echo "$path DIFFERS"
    fi
done < logs/inputs.txt | tee logs/inputs.check.txt
if grep -q DIFFERS logs/inputs.check.txt; then
    echo "an input is not the file that run 004 reported" >&2
    exit 1
fi
sha256sum -c - <<EOF
cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  $J
0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd  $SUPPORT3
4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a  $J3
39682980353f7f49a5622caa950221fed5b1726c57e5bb13855362c3ad98a04b  $FINAL1
EOF
```

Expected: `same` for all twelve files, and `OK` four times. **The script stops otherwise. Report it.**

### B. Junction rows from the kept alignments, with the rule of 22 and 20

```sh
for setting in $SETTINGS; do
    for a in $ASSEMBLIES; do
        annotated=""
        if [ $a = ref ]; then annotated="--annotated-assembly"; fi
        samtools view -h $R4/aln/$setting.$a.bam \
            | /usr/bin/time -v -o logs/$setting.$a.junctions.time \
                python $T/assembly_junctions.py $J rows/$setting.$a $annotated
        python $S4/junction_table_summary.py $J rows/$setting.$a.junctions.tsv summary/$setting.$a
    done
done
python - <<EOF
import json, sys
wrong = 0
for setting in "$SETTINGS".split():
    for a in "$ASSEMBLIES".split():
        new = json.load(open(f"rows/{setting}.{a}.summary.json"))
        old = json.load(open(f"$REP5/rows/{setting}.{a}.summary.json"))
        same = all(new[key] == old[key] for key in ("records", "alignments", "rows", "rows_by_state"))
        rule = (new["short_exon"], new["short_terminal_exon"]) == (22, 20)
        aside = (new["junctions_set_aside"], new["junctions_set_aside_unknown"]) == (892, 0)
        wrong += not (same and rule and aside)
        print(setting, a, "same rows as run 005" if same else "ROWS DIFFER FROM RUN 005",
              "" if rule else "AND THE RULE IS NOT 22 AND 20",
              "" if aside else "AND THE JUNCTIONS SET ASIDE ARE NOT 892 WITH 0 UNKNOWN")
        print("   set aside:", new["junctions_set_aside"], "junctions,", new["rows_set_aside"], "rows,",
              "unknown:", new["junctions_set_aside_unknown"])
        print("   rows not set aside:", new["rows_by_state_not_set_aside"])
sys.exit(1 if wrong else 0)
EOF
```

No option for short exons is given, so the script uses its defaults. Expected: `same rows as run 005` eight times. The rule adds no row and takes none away, so the numbers of records, alignments, and rows, and the rows by state, must be those of run 005. The summary must name 22 and 20. The number of junctions set aside follows from the annotation alone: it must be **892** in each of the eight tables, with 0 unknown. I counted 892 for this rule from the tables of run 005 (`$B/short_exon_rules/k11_w3.ref.tsv`), against 664 in run 005. **The script checks all of this for every setting and assembly and stops when one differs. Report it, and do not go on.**

Report, per setting and assembly: rows by state, rows set aside, and rows not set aside by state.

### C. The control on Release 6, under the new rule

```sh
for setting in $SETTINGS; do
    python $B/short_exon_rules.py rows/$setting.ref.per_junction.tsv \
        summary/$setting.ref.control.tsv rows/$setting.ref.junctions.tsv \
        --rule 22:20 --out control/$setting.ref.tsv
    if ! cmp <(tail -n 1 control/$setting.ref.tsv) <(awk -F '\t' '$1 == 22 && $2 == 20' $B/short_exon_rules/$setting.ref.tsv); then
        echo "$setting: the line for 22 and 20 differs from the committed one" >&2
        exit 1
    fi
    echo "$setting: the line for 22 and 20 is the committed one"
done
python - <<EOF
import csv, sys
RIGHT = ("exact", "exact_after_shift", "uninformative")
wrong = 0
for setting in "$SETTINGS".split():
    with open(f"$B/short_exon_rules/{setting}.ref.tsv") as handle:
        lines = [line for line in handle if not line.startswith("#")]
    (rule,) = [row for row in csv.DictReader(lines, delimiter="\t")
               if (row["short_exon"], row["short_terminal_exon"]) == ("22", "20")]
    with open(f"rows/{setting}.ref.per_junction.tsv") as handle:
        junctions = list(csv.DictReader(handle, delimiter="\t"))
    flag = {(row["transcript_id"], row["junction_index"]): row["set_aside"] for row in junctions}
    last = {}
    for row in junctions:
        last[row["transcript_id"]] = max(last.get(row["transcript_id"], 0), int(row["junction_index"]))
    differing = []
    for row in junctions:
        index = int(row["junction_index"])
        short = (int(row["left_exon_length"]) < (20 if index == 1 else 22)
                 or int(row["right_exon_length"]) < (20 if index == last[row["transcript_id"]] else 22))
        if (row["set_aside"] == "short_adjacent_exon") != short:
            differing.append((row["transcript_id"], row["junction_index"]))
    with open(f"summary/{setting}.ref.control.tsv") as handle:
        not_right = [(row["transcript_id"], row["junction_index"])
                     for row in csv.DictReader(handle, delimiter="\t") if row["outcome"] not in RIGHT]
    found = {
        "set_aside_junctions": sum(value == "short_adjacent_exon" for value in flag.values()),
        "set_aside_unknown": sum(value == "unknown" for value in flag.values()),
        "set_aside_not_right": sum(flag[where] == "short_adjacent_exon" for where in not_right),
        "counted_not_right": sum(flag[where] == "." for where in not_right),
    }
    same = all(found[name] == int(rule[name]) for name in found) and not differing
    wrong += not same
    print(setting, found, "the flags that were written are the rule" if same
          else "THE FLAGS THAT WERE WRITTEN ARE NOT WHAT THE RULE COUNTS")
    print("   junctions whose flag is not the rule of 22 and 20 for their two exons:",
          len(differing), differing[:10])
sys.exit(1 if wrong else 0)
EOF
```

Two checks, and **the script stops when either fails. Report it, and do not go on to the panel.**

1. The committed tables were counted from the rows of run 005, where the rule was 20 for every exon, by asking each junction what the new rule would do. The benchmark script asks the rows of this run the same way. The two must give the same line: for `k11_w3`, 892 junctions set aside and 93 of the others not right, and for `k13_w5`, 892 and 81.
2. The benchmark script works the rule out again from the exon lengths. It does not read the flags that `assembly_junctions.py` wrote. The second command reads those flags from `rows/SETTING.ref.per_junction.tsv`. For every junction it asks whether the flag is what 22 and 20 give for its two exons, where the first exon of a transcript and its last are the terminal ones. No junction may differ. It then counts with the flags: the junctions set aside, those of unknown length, and the junctions that are not right among those set aside and among the others. All four must be the numbers of the committed line.

Report both lines whole, and the four counts for each setting.

### D. Places and what the other assemblies hold, for both seed settings

```sh
for setting in $SETTINGS; do
    mkdir -p flanks/$setting alleles/$setting
    for a in $ASSEMBLIES; do
        python $T/locus_alleles.py places rows/$setting.$a.junctions.tsv $R4/fa/$a.fa \
            places/$setting.$a --name $a 2> logs/$setting.$a.places.txt
        cat logs/$setting.$a.places.txt
    done
    for a in $ASSEMBLIES; do
        for b in $ASSEMBLIES; do
            minimap2 -a --eqx -x asm20 -s 100 -P -t $THREADS $R4/fa/$b.fa \
                places/$setting.$a.flanks.fa > flanks/$setting/$a.on_$b.sam
        done
    done
    for a in $ASSEMBLIES; do
        for b in $ASSEMBLIES; do
            if [ $a = $b ]; then continue; fi
            annotation=""
            if [ $b = ref ]; then annotation="--annotation $J"; fi
            python $T/locus_alleles.py compare places/$setting.$a.places.tsv \
                alleles/$setting/$a.at_$b \
                --own-sam flanks/$setting/$a.on_$a.sam --other-sam flanks/$setting/$a.on_$b.sam \
                --source-assembly $R4/fa/$a.fa --other-assembly $R4/fa/$b.fa \
                --other-junctions rows/$setting.$b.junctions.tsv \
                --other-places places/$setting.$b.places.tsv $annotation
        done
    done
done
for a in $ASSEMBLIES; do
    python $S4/compare_places.py places/k11_w3.$a.places.tsv places/k13_w5.$a.places.tsv \
        places/k11_w3_vs_k13_w5.$a.not_set_aside --not-set-aside
done
```

These are the commands of run 005, step E, on the new rows. Report, and set each number beside that of run 005 (`$REP5/005-report.md`, naming the table):

1. Per setting and assembly: places, places that are set aside, and flanks written.
2. Per setting, one table with a row per comparison, from `alleles/SETTING/A.at_B.summary.json`: places, places set aside, and the number in each state, for all places and for those that are not set aside.
3. Per setting, the reasons for `unresolved` and `unknown`, per comparison.
4. For the places of `a4` that are not set aside: the cross table of the state in `ref` against the state in `iso1`, for each setting.
5. The four `places/k11_w3_vs_k13_w5.*.not_set_aside.json` files as they are.

**I expect** fewer places that count than in run 005, since 228 more junctions are set aside, and I have no number to offer. Report what you find.

### E. Before the panel: the freeze record

Do this only when steps 0 to D have all passed.

```sh
git -C $C rev-parse HEAD | tee logs/commit.txt
sha256sum $T/bai_panel_match.py $T/bai-panel-matching.md $T/bai-panel-curation/SHA256SUMS | tee logs/rule.sha256
sha256sum rows/k11_w3.ref.junctions.tsv rows/k13_w5.ref.junctions.tsv \
    rows/k11_w3.ref.per_junction.tsv rows/k13_w5.ref.per_junction.tsv \
    places/k11_w3.ref.places.tsv places/k13_w5.ref.places.tsv \
    alleles/k11_w3/ref.at_iso1.alleles.tsv alleles/k11_w3/ref.at_a4.alleles.tsv \
    alleles/k11_w3/ref.at_a4old.alleles.tsv alleles/k13_w5/ref.at_iso1.alleles.tsv \
    alleles/k13_w5/ref.at_a4.alleles.tsv alleles/k13_w5/ref.at_a4old.alleles.tsv \
    $J $SUPPORT3 $J3 $FINAL1 \
    | tee logs/compared.sha256
```

Put this in the report as its own section, **written before steps F to H are run**, with:

- the commit, the two digests of the rule and the script, and the digest of the panel's `SHA256SUMS`, which must be `9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c`
- the version of the rule, which is 1
- for the truth method: the commit above, and the settings from `rows/k11_w3.ref.summary.json` (the two lengths for short exons, the flank, and the gap)
- for the detector: the commit and the settings of the support table as run report 003 records them (`$REP3/003-report.md`), quoted with the section they stand in
- for the legacy workflow: the commit and settings of run 001, from `$REP1/001-legacy-baseline-report.md`
- the endpoints and denominators, copied from the freeze record of `$T/bai-panel-matching.md`
- how the two seed settings are reported: both in full, `k11_w3` first and as the headline, and every entry for which they differ listed

### F. The assembly truth method beside the panel

```sh
for setting in $SETTINGS; do
    python $T/bai_panel_match.py rows rows/$setting.ref.junctions.tsv \
        rows/$setting.ref.per_junction.tsv $J panel/truth.$setting \
        --places places/$setting.ref.places.tsv \
        --alleles iso1=alleles/$setting/ref.at_iso1.alleles.tsv \
        --alleles a4=alleles/$setting/ref.at_a4.alleles.tsv \
        --alleles a4old=alleles/$setting/ref.at_a4old.alleles.tsv
done
```

The panel is on Release 6, so the rows and places are those of `ref`. Put both `panel/truth.SETTING.summary.json` in the report, whole, `k11_w3` first. State for each setting, **for the 65 verified entries, for the 13 ambiguous ones, and for the 62 verified entries of the strict reading, each apart**:

- `found_by_a_junction`: yes, no, and dot. **This is the primary endpoint, and the headline is its count for `k11_w3` among the 65.**
- `place_at_the_retrogene`: the four results. This is the secondary measure: a copy of the parent gene at the locus, which is less than the curated junction found.
- for the entries with a place of the parent, `state_in_iso1`, `state_in_a4`, and `state_in_a4old`, as counted

And for the 185 junctions that the panel shows as a retrocopy: how many are eligible, how many of those are `joined`, exactly, within 3 bases, and within 10, how many are `joined_on_the_other_strand`, how many are in each other result, how many are set aside, and how many are `intron_only_under_another_gene`. That last number should be 0, since the panel and this run use the same annotation. If it is not, list the junctions. Only transcripts of the curated parent gene can make a junction found. Report `introns_that_another_gene_has_as_well` and `joined_only_in_a_row_of_another_gene`, and list the junctions of the second. Report `other_junctions` as it is. It holds the results for the two junctions over a longer stretch, 36.2 and 86.2, which are never counted as found.

List every verified entry that is not found by a junction, and every verified entry without a place of the parent, with the columns of `panel/truth.SETTING.entries.tsv`. List every entry for which the two seed settings differ in `found_by_a_junction` or in `place_at_the_retrogene`. **Do not say why.** The 19 entries that are not assessable are reported as not assessable and are in no share.

**I have no expectation to offer, and I have not looked.** Release 6 is the assembly on which the curator found these junctions joined, with another method, so a junction that this method does not find there is worth a line in the report.

### G. The detector as it stood in run 003, beside the panel

```sh
python $T/bai_panel_match.py support $SUPPORT3 $J3 panel/detector.run003
```

This is the support of `retrodetector junction-evidence` on the reads of run 001, before the genome evidence stage. Put `panel/detector.run003.summary.json` in the report, whole. State, for the 65, the 13, and the 62, each apart: how many entries the junction table could assess, how many it could not (`intron_not_in_the_junction_table`), and how many have `parent_detected` `yes`. For the 185 junctions: how many are called, below the minimum, without support, and not in the junction table of run 003.

This table does not tell resolved support from the rest, so `parent_detected_on_resolved` is a dot for every entry and the summary has no such count. Say so, and do not report it as zero.

Say this with the numbers, in these words or better ones:

- **A positive means that a junction of the parent that the panel shows joined was called. It is an upper bound on the attribution of that signal to this retrogene, and it is not a localization.** The call can come from another copy of the parent or from reads of the parent itself, as run 003 showed for 867 junctions.
- **A negative means that no matching junction of the parent met the minimum of 10 molecules in these reads.** That is what was observed. Do not call it a false negative for a locus. The sample is an F1 of A4 and ISO1, and Release 6 does not establish its genotype: whether the sample carries a retrogene, and whether the locus could be called in it, needs evidence from the sample that this run does not have (`$T/DESIGN.md`).

Report the depth of the sample as run 001 gave it, beside the minimum of 10 molecules.

The support table of the genome evidence stage is not scored here. It comes later, from the corrected run 006, as a separately versioned result.

### H. The legacy workflow of run 001, beside the panel

```sh
python $T/bai_panel_match.py calls $FINAL1 panel/legacy.run001
```

Put `panel/legacy.run001.summary.json` in the report, whole, and state the four results of `call` for the 65, the 13, and the 62, each apart. Report `calls`, `calls_on_a_contig_that_the_panel_names`, and `calls_at_a_retrogene_of_the_panel`. The table of run 001 has 145 rows.

If the script stops because no call lies on a contig that the panel names, report the message and the first field of ten lines of the table, and stop this step.

### I. Resources

Wall time and peak memory of each step, from `/usr/bin/time -v` where it is used and from Slurm otherwise.

## Known limits of this run

- The panel lists retrogenes that Bai et al. published in 2007 and that the curation could judge. It says nothing about calls that are not in it, so no false-positive rate comes from this run.
- 65 verified entries are few. One entry is 1.5 percentage points.
- The truth method is scored on the assembly on which the curator verified the junctions. That tests whether the method finds known copies in an assembly that has them. It does not test the comparison between assemblies.
- `parent_detected` is an upper bound, and a negative is an observation about these reads, as said in step G.
- The genome evidence stage is not scored in this run.
- The detector's score is for one sample, one technology, the alignments of run 001, and the minimum of 10 molecules.
- Steps B to D repeat run 005 with another rule, on the same alignments. They test nothing that run 005 did not, apart from the rule.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/007-places-and-the-bai-panel` that adds `docs/dev/run-reports/007/` containing:

1. `007-report.md` with:
   - the commit, tool versions, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - the results of steps 0 to D, set beside run 005
   - the freeze record of step E, with `logs/commit.txt`, `logs/rule.sha256`, and `logs/compared.sha256`, and then the results of steps F, G, and H
   - anything surprising
2. `rows/SETTING.NAME.summary.json` (eight), `summary/` as in run 005, and `control/SETTING.ref.tsv` (two).
3. `places/` and `alleles/` as in run 005: the places tables, the alleles tables, and their summaries.
4. Everything in `panel/`: for each of the comparisons its `entries.tsv`, its `junctions.tsv` where there is one, and its `summary.json`. These are small.
5. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of each file that stays on the cluster: the junction rows, the tables per junction, the flank alignments, and the logs.

The pull request must not change any tracked file outside `docs/dev/run-reports/007/`.
