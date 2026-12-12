# Run specification 013: the genome stage after the short-probe change, on the real reads

For: the HPC implementation agent
Written by: Claude, 11 December 2026
Plan reference: `docs/dev/PLAN.md`, section 3 (reads from the parent gene), and `docs/dev/truth-sets/tan-2016/scoring-rule.md`, "Open before the freeze"

**Run this only from a commit of `dev` that contains this specification and `docs/dev/benchmarks/short_probe.py` as merged after review.** That commit holds the changed rule of the genome stage. If the pull request that brings them is still in review, wait.

## Purpose

`retrodetector genome-evidence` leaves out a read that holds the intron between two read bases, each `--probe` bases out from the junction. Until now it measured its slack against the whole intron, so at a probe of 10 one aligned base of the intron between the two read bases left a read out (dev code review of 11 December 2026, point 1). The rule now asks for the bases that the read can show, all but a fifth of them (8 of 10 at a distance of 10, and 40 of 50 at 50), takes a distance below five bases to show nothing, and asks one record to cover the read between the two bases.

On simulated reads of known origin no row changes at a probe of 5, 10, 20, or 50 (`docs/dev/benchmarks/short_probe/README.md`). Those simulations hold no read like the two cases of the review, so they do not say what the change moves on real reads. This run counts that, on the two real samples that have been through the stage:

- **Part S, the pairs of ISO1 at a probe of 10** (run 010). This is the path that the rule for Tan et al. names. The counts of run 010 were reported as conditional on the behavior that is now changed.
- **Part L, the long reads of `A4xISO1_F1` at a probe of 50** (runs 006 and 009).

Each part runs the stage twice on the same inputs, with the code before the change and with the code after it, and sets the two side by side row by row. Part S also makes the evidence of run 010 again with today's code, so that the new input checks of the genome stage can all be passed, and repeats the two descriptions that were made from the rows of run 010: the molecules between genes (run 010, step F) and the read bases at the junction (run 012, part S).

**This run measures no accuracy.** Nobody knows where these reads came from. A row that changes its category is not thereby right or wrong. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. No default is changed by it, and no setting is chosen from a table of it.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.** It reads no file of run 008. The rule for those lines stands: until its freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.
4. Do not commit FASTQ, BAM, or SAM files, or the evidence and row tables. They stay on cluster storage. List their paths, sizes, line counts, and checksums.
5. Read only from the two checkouts, from the work directories of runs 001, 003, 006, 009, and 010, and from the work directory of run 005 its junction table `J` and nothing else. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run013/work`.
6. Choose no setting from what a table of this run shows. The settings are those written here.

## Code revisions

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- `C` is a checkout of a commit of `dev` that contains this specification. Record the exact commit. It is the code **after** the change.
- `CB` is a second checkout, of commit `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`. It is the last commit of `dev` **before** the change. Make it with `git -C $C worktree add $CB c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`, outside `$C`.
- Python 3.10 or later, and samtools 1.16.1, as in run 010. The package and the scripts need nothing beyond the standard library.
- **The package is run from the two checkouts by `PYTHONPATH`, as written in the steps, and not as an installed command.** So it is always said which code runs. Both checkouts must be clean, and `RETRODETECTOR_REVISION` is taken out of the environment of every command, so that each summary names the commit of the checkout that wrote it and nothing that was set by hand. Steps A, B, C, and E check that, and the job ends when a check fails.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `W10` | The work directory of run 010 | `/scratch/rranallo-benavidez/retrodetector-work/run010/work` | see below |
| `J` | The junction table of the annotation of run 005 | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | SHA-256 `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` |
| `REP10` | The report of run 010 in the checkout | `$C/docs/dev/run-reports/010` | |
| `R6` | The work directory of run 006 | `/scratch/rranallo-benavidez/retrodetector-work/run006/work` | `left-on-cluster.tsv` of run report 006 |
| `JL` | The junction table of run 003, which runs 006 and 009 used | `/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv` | `not-copied.tsv` of run report 003 |
| `ROWS9` | The rows of the genome stage that run 009 made from the evidence of run 006, probe of 50 | `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | `left-on-cluster.tsv` of run report 009. 673,273 lines |

Of `W10`, this run reads the seven files below and `genome/read_names.txt`. Verify each against `left-on-cluster.tsv` of run report 010, which lists all eight. The two support tables of the genome stage of run 010 are read from `$REP10`. Verify them against `files.sha256` of that report.

| File under `$W10` | Lines | SHA-256 |
|---|---|---|
| `bam/transcripts.bam` | | `977144d303c5b86daa47c6ab138b50288242d2fbdaa682adfa74aca7b4b43907` |
| `bam/genome.bam` | | `a6fedf046a76b4969667d9e233497585dccd5cbdedbc98f73cdb0557c0fb9e34` |
| `evidence/iso1/iso1.junction_evidence.tsv` | 100,270 | `7d601f234a50624413426b57feb3e6a25d16df4cdaabe8d62ab67991e07bafb4` |
| `evidence/iso1/iso1.junction_support.tsv` | 2,403 | `08d502f17869a859ef442b6bd13ecbf10c8470c8860d1a470a50a02b60573bf6` |
| `genome/supporting.sam` | 107,090 | `c8cbfeefd0d77040014bc8e0411b03bba367a99164394975b0afd0ab2be5518f` |
| `genome/iso1/iso1.genome_evidence.tsv` | 100,270 | `4418876260605c17432bca850d2f798b01eb5f408728b05338883e0ebabba843` |
| `compare/distances.tsv` | 99,436 | `2916fa5cb1eed13e5113ed90b773bc941ae65db3b62497def96e45d49342f781` |

Of `R6`, part L reads `evidence/ont_run001/ont_run001.junction_evidence.tsv` (673,273 lines) and `genome/supporting.sam` (83,467 lines).

**The genome stage also reads the summary beside an evidence table,** without being told to: it takes the insertion allowance from it, and the digests when it has them. So the two summaries of the earlier runs are inputs, and each must be the file of its report:

| Summary on scratch | The same file in the checkout | SHA-256 |
|---|---|---|
| `$W10/evidence/iso1/iso1.junction_evidence.summary.json` | `$REP10/evidence/iso1/iso1.junction_evidence.summary.json` | `fcef652e2be0a999e911255802c5fb75f7d9c25e0573572186ca7bdeee039927` |
| `$R6/evidence/ont_run001/ont_run001.junction_evidence.summary.json` | `$C/docs/dev/run-reports/006/evidence/ont_run001.junction_evidence.summary.json` | `8def6e4d7cd0890cb14fcaf88a5531426450e5659b391c64a41d26d5f8898bec` |

Verify every input before anything else. If a checksum of part S differs, stop and report. **If a file of part L is gone or differs, say so, leave part L out, and run part S.** The summary of run 006 is a file of part L. Scratch is purged of files older than 30 days: those of runs 001 and 003 go on or after Friday 8 January 2027, and those of runs 006, 009, and 010 on or after 15 January. If this run cannot start before then, say so now, so that the files can be kept.

## Steps

Run every `samtools` and `python` command under `/usr/bin/time -v`, and record wall time and maximum resident set size. One core is enough. Use Bash, and start every job script with:

```sh
set -euo pipefail
S=$C/docs/dev/run-specs/013
B=$C/docs/dev/benchmarks
BEFORE="env -u RETRODETECTOR_REVISION PYTHONPATH=$CB/src python -m retrodetector"
AFTER="env -u RETRODETECTOR_REVISION PYTHONPATH=$C/src python -m retrodetector"
REVISION_BEFORE=c260bc5bf72b7ce9630b32dddfce1e7551d23cd8
REVISION_AFTER=$(git -C $C rev-parse HEAD)
revision_of() {  # the code revision, or the revision of the evidence stage, in a summary
    python -c 'import json, sys; print(json.load(open(sys.argv[1])).get(sys.argv[2]) or "none")' "$1" "$2"
}
must_be() {  # stop when a summary does not name the commit that wrote it
    if [ "$2" != "$3" ]; then
        echo "$1 names the revision $2, and it must be $3" >&2
        exit 1
    fi
}
mkdir -p control evidence genome compare short long
```

### A. The two revisions

```sh
must_be "the checkout before" "$(git -C $CB rev-parse HEAD)" $REVISION_BEFORE
echo "after: $REVISION_AFTER"
for checkout in $CB $C; do
    if [ -n "$(git -C $checkout status --porcelain --untracked-files=no)" ]; then
        echo "$checkout has tracked files that differ from its commit" >&2
        exit 1
    fi
done
must_be "the code before" "$(env -u RETRODETECTOR_REVISION PYTHONPATH=$CB/src python -c \
    "import os, retrodetector.genome_evidence as g; print(os.path.realpath(g.__file__), hasattr(g, 'LEAST_REACH'))")" \
    "$(cd $CB && pwd -P)/src/retrodetector/genome_evidence.py False"
must_be "the code after" "$(env -u RETRODETECTOR_REVISION PYTHONPATH=$C/src python -c \
    "import os, retrodetector.genome_evidence as g; print(os.path.realpath(g.__file__), hasattr(g, 'LEAST_REACH'))")" \
    "$(cd $C && pwd -P)/src/retrodetector/genome_evidence.py True"
```

The job ends here when the checkout before is not at `c260bc5bf72b7ce9630b32dddfce1e7551d23cd8`, when a tracked file of either checkout differs from its commit, or when one of the two commands does not run the code of its own checkout: the code before has no `LEAST_REACH`, and the code after has it. Report the commit after, and that the step passed.

### B. Part S, the control: the rule before the change, on the files of run 010

```sh
$BEFORE genome-evidence --junctions $J \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv \
    --sam $W10/genome/supporting.sam --outdir control --prefix iso1 --probe 10
cmp control/iso1/iso1.genome_evidence.tsv $W10/genome/iso1/iso1.genome_evidence.tsv
cmp control/iso1/iso1.genome_support.tsv $REP10/genome/iso1/iso1.genome_support.tsv
cmp control/iso1/iso1.genome_intron_support.tsv $REP10/genome/iso1/iso1.genome_intron_support.tsv
must_be "the summary of the control" \
    "$(revision_of control/iso1/iso1.genome_evidence.summary.json code_revision)" $REVISION_BEFORE
```

This is step E of run 010 again, with the code as it was just before the change. Run 010 ran at commit `b2bec05`, and pull requests 42 to 47 were merged between that commit and `c260bc5`. None of them changed what the stage writes into its three tables (ran, on one simulated sample: the tables of the two commits are the same byte for byte). **So I expect the three comparisons to pass,** with 85,668, 1,147, 353, 3,414, and 9,687 rows that are `elsewhere`, `parent_without_intron`, `unclear`, `not_aligned`, and `parent_with_intron`. If one fails, the script ends there: report the first twenty lines of `diff` of that pair of tables, and stop part S. A later step would then compare two things at once. The last line ends the job when the summary of the control does not name the commit before, without `+changes`.

The summary of this step will say `not_verified` for the junction table and for the evidence table, and `not_verified_no_header` for the reference. That is as it should be: the evidence of run 010 was made before the stage wrote the digests that those checks read, and `genome/supporting.sam` has no header. Step E passes all three.

### C. Part S: the evidence, made again with today's code

```sh
samtools view -h $W10/bam/transcripts.bam | $AFTER junction-evidence \
    --junctions $J --outdir evidence --prefix iso1 --sample iso1
cmp evidence/iso1/iso1.junction_evidence.tsv $W10/evidence/iso1/iso1.junction_evidence.tsv
cmp evidence/iso1/iso1.junction_support.tsv $W10/evidence/iso1/iso1.junction_support.tsv
must_be "the summary of the evidence" \
    "$(revision_of evidence/iso1/iso1.junction_evidence.summary.json code_revision)" $REVISION_AFTER
```

Step D of run 010 again, with `--sample iso1` added. The change of the genome stage does not touch this stage, and its two tables have not changed since run 010 (ran, on the same simulated sample). **Both tables must be those of run 010 byte for byte,** with 100,269 and 2,402 rows of data. If one differs, report the first twenty lines of the difference and stop part S.

What is new is the summary beside the tables: it now holds the digest of the junction table, the digests of the two tables, the sample, and the revision of the code. The genome stage reads them in step E. Put the summary in the report, whole.

### D. Part S: the genome records of the supporting reads, with their header

```sh
E=evidence/iso1/iso1.junction_evidence.tsv
cut -f3 $E | tail -n +2 | sort -u > genome/read_names.txt
cmp genome/read_names.txt $W10/genome/read_names.txt
samtools view -h -N genome/read_names.txt -o genome/supporting.sam $W10/bam/genome.bam
cmp <(grep -v '^@' genome/supporting.sam) $W10/genome/supporting.sam
grep -c '^@SQ' genome/supporting.sam
```

Step E of run 010 took the records without a header, and the stage then cannot check a record against the contigs of the reference. `-h` adds the header. **The records themselves must be those of run 010,** 107,090 of them. A read name does not begin with `@`, so `grep -v '^@'` takes the header off and nothing else. Report the three results. The last command prints the number of sequences in the header, and ends the job when there is none.

### E. Part S: the rule after the change

```sh
$AFTER genome-evidence --junctions $J --evidence $E \
    --sam genome/supporting.sam --outdir genome --prefix iso1 --probe 10 --sample iso1
SUMMARY=genome/iso1/iso1.genome_evidence.summary.json
must_be "the summary of the genome stage" "$(revision_of $SUMMARY code_revision)" $REVISION_AFTER
must_be "the evidence that the genome stage read" \
    "$(revision_of $SUMMARY evidence_code_revision)" $REVISION_AFTER
python - <<'PY'
import json
found = json.load(open("genome/iso1/iso1.genome_evidence.summary.json"))
wanted = {
    "junction_table_check": "same_as_the_evidence",
    "evidence_table_check": "same_as_its_summary",
    "reference_check": "contigs_and_lengths_in_the_header",
    "sample": "iso1",
    "evidence_sample": "iso1",
    "junction_overhang": 10,
    "probe": 10,
}
wrong = {name: found.get(name) for name, value in wanted.items() if found.get(name) != value}
if wrong:
    raise SystemExit(f"the summary of the genome stage is not as asked: {wrong}")
print("the three checks passed, with one sample and the commit after at both stages")
PY
```

Put the summary JSON in the report, whole, with the line that the command prints. The checks are what the scoring script for Tan et al. will ask of a summary (`docs/dev/truth-sets/tan-2016/score.py`), and one thing more: the three checks, one sample at both stages, and at both stages the exact commit of the checkout after, read from the checkout and not from the summary alone. **The job ends when one of them fails,** and no later step runs: a comparison of rows that were not shown to come from the two rules and from verified inputs is not the comparison that is asked for. The summary stays on scratch as it was written. Report the message and the summary, and stop part S.

State from the summary what step E of run 010 stated: the genome records read, used, secondary, of other reads, and of another length, the molecules, the rows and the molecule-junction pairs in each of the five categories, the junctions, introns, and genes that meet the minimum support before and after and on resolved molecules alone, and `reads_by_read_group`. Set each beside the number of run 010.

### F. Part S: before and after, row by row

```sh
python $S/before_and_after.py \
    --before-rows control/iso1/iso1.genome_evidence.tsv \
    --after-rows genome/iso1/iso1.genome_evidence.tsv \
    --before-introns control/iso1/iso1.genome_intron_support.tsv \
    --after-introns genome/iso1/iso1.genome_intron_support.tsv \
    --out compare/rule
```

The script stops when the two row tables do not have the same rows in the same order, or the two intron tables not the same introns. Put `compare/rule.summary.json`, `compare/rule.categories.tsv`, `compare/rule.columns.tsv`, and `compare/rule.introns.tsv` in the report, whole, and state:

- the rows whose category changed, by the category before and after
- the introns and the genes that are called before and after, gained, and lost, by `meets_min_support`, and the same by `resolved_meets_min_support`
- the genes gained and lost, by name
- the introns with another count and the same call
- of the changed rows, how many are explained by one record and how many by two (`records` in `compare/rule.changed_rows.tsv`), and the values of `intron_aligned` and `intron_skipped` that they have, as counts

**What I expect, and why.** The rule after the change asks for more before it says `parent_with_intron`, in every case, and it changes nothing else (read, in the code). So every changed row should go from `parent_with_intron` to `unclear`, no column but `category` should differ, and no intron should lose a call or a molecule. A row that changes in another way, or an intron that loses, is a surprise: say it at the top of the report. **I have no number to offer for how many rows change.** Run 010 has 9,687 rows that are `parent_with_intron`, so no more than that. Resolved support should be the same before and after, since a row can only go from left out to not known.

**Only if there is such a surprise, or a column other than `category` differs,** run the rule after the change on the files of step B as well, and compare that with the control. Before and after then read the very same files, and the header and the new evidence summary have no part:

```sh
$AFTER genome-evidence --junctions $J \
    --evidence $W10/evidence/iso1/iso1.junction_evidence.tsv \
    --sam $W10/genome/supporting.sam --outdir control_after --prefix iso1 --probe 10
python $S/before_and_after.py \
    --before-rows control/iso1/iso1.genome_evidence.tsv \
    --after-rows control_after/iso1/iso1.genome_evidence.tsv \
    --before-introns control/iso1/iso1.genome_intron_support.tsv \
    --after-introns control_after/iso1/iso1.genome_intron_support.tsv \
    --out compare/rule_on_the_same_files
```

Report its summary beside that of `compare/rule`. Without a surprise this step is left out: with the same records, annotation, tables, and settings, the header can stop the stage and cannot change the category of a record.

From `compare/rule.changed_rows.tsv`, show the first twenty rows, and for the first five of them the genome records of the read, from `genome/supporting.sam` by read name (flag, contig, position, and CIGAR are enough). They are there to be looked at, and are no sample.

### G. Part S: the molecules between genes, again

```sh
same=yes
for name in genome_evidence genome_support genome_intron_support; do
    cmp genome/iso1/iso1.$name.tsv control/iso1/iso1.$name.tsv || same=no
done
echo "the three tables of step E equal those of step B: $same"
L=$C/docs/dev/run-reports/001/result-files/Summary/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads
python $B/between_genes.py compare --evidence $E \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --distances $W10/compare/distances.tsv \
    --legacy all=$L.numspannedjunctions.tsv \
    --legacy no_alternate=$L.no_alternate.numspannedjunctions.tsv \
    --legacy no_non_overlapping=$L.no_non_overlapping.numspannedjunctions.tsv \
    --out compare/between_genes
```

Step F of run 010 with the rows after the change, as that step ran it, with the three lists of the legacy workflow from the checkout. The distances are those of run 010, since the evidence table is the same file. Put `compare/between_genes.summary.json` and `compare/between_genes.legacy.tsv` in the report, whole, beside those of run 010 (`$REP10/compare/`), and state what step F of run 010 stated, with each number of run 010 beside it.

**Steps G and H are left out only when the first lines print `yes`:** the row table and both support tables of step E are then those of step B byte for byte, the scripts of both steps are those of the commit after, and what runs 010 and 012 reported stands for the commit after as it is. Say so, with the three results of `cmp`. In every other case run both steps, also when the difference is one row.

### H. Part S: the read bases at the junction, again

```sh
samtools view $W10/bam/transcripts.bam | python $B/aligned_at_junction.py records \
    --evidence $E --out short/records.tsv
python $B/aligned_at_junction.py compare --records short/records.tsv \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --junction-support genome/iso1/iso1.genome_support.tsv \
    --out short/aligned
```

Part S of run specification 012 with the rows after the change. Put `short/aligned.conditions.tsv` and `short/aligned.summary.json` in the report, whole, and state what step D of that specification asks for, with the numbers of part S of run report 012 beside these (`docs/dev/run-reports/012/short/`, once pull request 49 is merged). It is left out under the condition of step G and no other.

### I. Part L: the long reads, before and after

```sh
EL=$R6/evidence/ont_run001/ont_run001.junction_evidence.tsv
for rule in before after; do
    if [ $rule = before ]; then run=$BEFORE; else run=$AFTER; fi
    $run genome-evidence --junctions $JL --evidence $EL \
        --sam $R6/genome/supporting.sam --outdir long --prefix $rule --probe 50
done
must_be "the long reads before" \
    "$(revision_of long/before/before.genome_evidence.summary.json code_revision)" $REVISION_BEFORE
must_be "the long reads after" \
    "$(revision_of long/after/after.genome_evidence.summary.json code_revision)" $REVISION_AFTER
if cmp long/before/before.genome_evidence.tsv $ROWS9; then
    echo "the rows before the change equal those of run 009"
else
    echo "the rows before the change differ from those of run 009" >&2
fi
python $S/before_and_after.py \
    --before-rows long/before/before.genome_evidence.tsv \
    --after-rows long/after/after.genome_evidence.tsv \
    --before-introns long/before/before.genome_intron_support.tsv \
    --after-introns long/after/after.genome_intron_support.tsv \
    --out long/rule
```

The evidence and the genome records are those of run 006 as they are, so the three checks of the summary say `not_verified` here, as in step B. That is accepted for this part: it compares two rules on one input, and both runs read the same files. Report whether the rows before the change equal those of run 009, and put `long/rule.summary.json`, `long/rule.categories.tsv`, `long/rule.columns.tsv`, and `long/rule.introns.tsv` in the report, whole. State what step F asks for, and from the two summaries the junctions, introns, and genes that meet the minimum support, beside those of run 009 (767 junctions kept of 1,501 at this window and probe).

**I have no number to offer.** At a probe of 50 the read bases are found at a distance of 50 to 53, and at each of those the two rules ask for the same number of aligned bases of the intron, whatever its length: 40 of an intron of 50 or more at a distance of 50, up to 43 at a distance of 53, and all but a fifth of a shorter intron (ran, for every intron of 11 to 2,000 bases, with the slack of 10). So they can differ in one case only: one record that leaves more than ten read bases between the two read bases unaligned, which the rule after no longer takes as showing a held intron. Every changed row should therefore be explained by one record (`records` of 1), and go from `parent_with_intron` to `unclear`. On the simulated long reads no row changed at this probe.

## Known limits of this run

- No truth. A row that goes from `parent_with_intron` to `unclear` counts as support afterwards because nothing is shown of it. It is not thereby a read of a copy.
- Part S is one sample of the strain of the reference with pairs of 150 bases, and part L one sample of long reads. Most runs of the lines of Tan et al. have mates of 45 to 75 bases.
- The two parts use two junction tables and two probes, as the runs before them did, and are not compared with each other.
- Steps G and H describe, as in the runs that they repeat. Neither is a rule.
- The control of step B shows that the code before the change gives the rows of run 010. It does not show that those rows were right.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/013-genome-stage-after-the-short-probe-change` that adds `docs/dev/run-reports/013/` containing:

1. `013-report.md` with:
   - the two commits, the tool versions, and the checksum checks of the inputs, the two evidence summaries among them
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - wall time and peak memory of each step
   - the results of steps A to I, with what is asked for above
   - anything surprising, first
2. The summary JSON of steps B, C, and E, and of the two runs of step I. If the control on the same files of step F ran: its summary JSON, and the tables of `compare/rule_on_the_same_files` as in point 4.
3. `genome/iso1/iso1.genome_support.tsv` and `genome/iso1/iso1.genome_intron_support.tsv`.
4. `compare/rule.summary.json`, `compare/rule.categories.tsv`, `compare/rule.columns.tsv`, `compare/rule.introns.tsv`, and `compare/rule.changed_rows.tsv` if it is under 5 MB. The same five of `long/rule`.
5. If steps G and H ran: `compare/between_genes.summary.json`, `compare/between_genes.introns.tsv`, `compare/between_genes.gene_pairs.tsv`, and `compare/between_genes.legacy.tsv`, and `short/aligned.conditions.tsv`, `short/aligned.kinds.tsv`, and `short/aligned.summary.json`.
6. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of each file that stays on the cluster: the two tables of step C, `genome/supporting.sam`, the row tables of steps B, E, and I, `short/records.tsv`, and any table of points 4 and 5 that is not in the folder.

The pull request must not change any tracked file outside `docs/dev/run-reports/013/`.
