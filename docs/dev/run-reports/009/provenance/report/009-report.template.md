# Run report 009: a wider window around the junction, on the reads of run 001

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/009-a-wider-window-around-the-junction.md`

Commit: `e5cf68599d2745fb683695e56e61a11bb2acdc85` on `dev`, the merge of pull request 40, in a new clone. It holds the specification and the folder `review/` of run report 006 (pull request 39, merged). **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

**No check ended the job script.** The checksum checks and steps A to F ran once each, in the order of the specification, in one job, and every control held: the two tables of the window of 10 are those of run 006 byte for byte (step A), what `window_records.py` works out is the package's table for each of the four windows (step C), the genome support table of the window of 10 is that of run 006 byte for byte (step D), `by_window.py` ended without an error (step E), and the result beside the panel is the one that run 007 published (step F). **[ran]**

**No new alignment was made,** and no default was changed. Every step read the alignments of run 001 and the files that runs 003 and 006 left on scratch. **The wider windows were not scored on the panel of Bai et al.,** and I looked into no entry of it. This run touched no read of Tan et al. **[ran]**

This run describes. Neither the majority of run 003 nor the stage of run 006 is truth, and a junction that loses its call with a wider window is not thereby shown to be wrong. **[read]** (the specification)

## 1. Answers to the four questions

<!--INCLUDE:answers-->

## 2. Code, tools, and environment

- Commit `e5cf68599d2745fb683695e56e61a11bb2acdc85` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run009/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, after the main job, and after the added job (`tracked changes: []` below, and the two `*checkout-status*` files of `provenance/run-logs/` are empty). **[ran]**
- A fresh environment as in run 006: `conda create --override-channels -c conda-forge python=3.12 pip`, then `python -m pip install -e ".[dev]"` in the checkout. Python 3.12.16, `retrodetector 0.2.0.dev0`. **[ran]**
- `samtools` 1.16.1 with htslib 1.21 in an environment of its own, as in run 006 (`conda create --override-channels -c conda-forge -c bioconda samtools=1.16.1`). **[ran]**
- GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package lists of the two environments are in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. Commands and jobs

The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run009/work`, which was new. The names are those of the specification's table of inputs; `provenance/scripts/common.sh` sets them. The job scripts are in `provenance/scripts/`, and their output in `provenance/slurm/`. **[ran]**

<!--INCLUDE:jobs-->

The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

Steps A and B, as they ran in job 41707324 (`provenance/scripts/main.sbatch`). Each side of the pipe is under `/usr/bin/time -v`: **[ran]**

```sh
/usr/bin/time -v -o logs/A.samtools_view.time samtools view -h $TX_BAM \
    | /usr/bin/time -v -o logs/A.junction_evidence.time retrodetector junction-evidence \
    --junctions $J --outdir evidence --prefix w10
cmp evidence/w10/w10.junction_evidence.tsv $BASE
cmp evidence/w10/w10.junction_support.tsv $BASE_SUPPORT
for W in 25 50 100; do
    /usr/bin/time -v -o logs/B.samtools_view.w$W.time samtools view -h $TX_BAM \
        | /usr/bin/time -v -o logs/B.junction_evidence.w$W.time retrodetector junction-evidence \
        --junctions $J --outdir evidence --prefix w$W --junction-overhang $W
done
```

Step C: **[ran]**

```sh
/usr/bin/time -v -o logs/C.samtools_view.time samtools view -h $TX_BAM \
    | /usr/bin/time -v -o logs/C.window_records.time python $S/window_records.py \
    --evidence evidence/w10/w10.junction_evidence.tsv --out windows/records \
    --package 25=evidence/w25/w25.junction_evidence.tsv \
    --package 50=evidence/w50/w50.junction_evidence.tsv \
    --package 100=evidence/w100/w100.junction_evidence.tsv \
    --draw $REP6/review/draw.tsv
```

Step D, each command under `/usr/bin/time -v`. The window of 10 came first, and the loop ran only after its `cmp` held: **[ran]**

```sh
retrodetector genome-evidence --junctions $J \
    --evidence evidence/w10/w10.junction_evidence.tsv \
    --sam $GENOME --outdir genome --prefix cli.w10 --probe 50
cmp genome/cli.w10/cli.w10.genome_support.tsv $REP6/genome/ont_run001.probe50.genome_support.tsv
for W in 25 50 100; do
    retrodetector genome-evidence --junctions $J \
        --evidence evidence/w$W/w$W.junction_evidence.tsv \
        --sam $GENOME --outdir genome --prefix cli.w$W --probe 50
    retrodetector genome-evidence --junctions $J \
        --evidence windows/records.span_only.w$W.junction_evidence.tsv \
        --sam $GENOME --outdir genome --prefix span_only.w$W --probe 50 --max-insertions 10
done
```

Steps E and F are the commands of the specification, word for word, each under `/usr/bin/time -v` (`provenance/scripts/main.sbatch`). **[ran]**

## 4. The checks, and what each gave

| Step | What the specification expects | What came out | Where |
|---|---|---|---|
| Before A | `TX_BAM` is the file of run report 001 | `OK` | `provenance/run-logs/check.tx_bam.txt` |
| Before A | `J` and `OLD_SUPPORT` are the files of `not-copied.tsv` of run report 003 | `OK` twice | `provenance/run-logs/check.run003_work.txt` |
| Before A | `BASE`, `BASE_SUPPORT`, and `GENOME` are the files of `left-on-cluster.tsv` of run report 006 | `OK` three times | `provenance/run-logs/check.run006_work.txt` |
| Before A | The files of the reports of runs 006 and 007 in the checkout are those of their `files.sha256` | 128 of 128 and 176 of 176 hold, and neither folder has a file that is not listed | `provenance/run-logs/check.reports.txt` |
| A | The evidence table and the support table of the window of 10 are those of run 006, byte for byte | Both `cmp` commands found no difference | `provenance/run-logs/A.comparison.txt` |
| C | For each window, what passes in the script is the package's table: no row twice, as many rows, the same rows, and the same inserted and aligned bases | `"same": true` for the windows of 10, 25, 50, and 100, with 0 rows only in the table, 0 only in the script, and 0 with other bases. The script ended with status 0 | `windows/records.summary.json` |
| D | The genome support table of the window of 10 is that of run 006, byte for byte | `cmp` found no difference, and `genome/cli.w10.differs.txt` was not written | `provenance/run-logs/D.comparison.txt` |
| E | None of the four errors of `by_window.py` | The script ended with status 0 and printed nothing | `provenance/time/E.by_window.time`, `provenance/slurm/` |
| F | Every field of the summary and both tables are those that run 007 published, and 16 of 65 and 41 of 146 | All 16 checks are `true`, `same` is `true`, and the counts are 16 of 65 and 41 of 146 | `panel/evidence.w10.check.json` |

Exit code of every job: 0. **[ran]** (`sacct`, section 3)

<!--INCLUDE:checks-->

## 5. Steps A and B: the evidence stage with each window

<!--INCLUDE:A-->

<!--INCLUDE:B-->

The four summaries and the four support tables are in `evidence/`, whole. **[ran]**

## 6. Step C: every supporting record, with each window

<!--INCLUDE:C-->

Two columns of `records.summary.tsv` count rows that the tabulations above do not. `without_span_over_the_allowance` is the rows that do not cover the window and whose partial window is over the allowance: they are among "do not cover it" above. `with_an_insertion_of_20_or_more` counts every row with such an insertion in the window, whether it covers the window or not, so it is a little higher than the count among the rows that cover the window and are over the allowance (19,063 against 19,049 at a window of 50). **[read]** (the head of `window_records.py`)

## 7. Step D: the genome stage on each table

<!--INCLUDE:D-->

The seven support tables, the seven tables of the introns of genes, and the seven summaries are in `genome/`, whole. The seven row tables stay on the cluster (section 14). **[ran]**

## 8. Step E: which junctions keep their call

<!--INCLUDE:E-->

## 9. Step F: the window of 10 beside the panel of Bai et al.

`bai_panel_match.py support` was run once in this run, on the support table of the window of 10. No table of a wider window was given to it, by a job or by me, and I opened neither table of entries to read it. The comparison is the script's. **[ran]**

<!--INCLUDE:F-->

The table of entries and the table of junctions that step F wrote are in `panel/` too. They are the files that run 007 published, byte for byte (the checks `the_entries_table_whole` and `the_junctions_table_whole`). **[ran]**

## 10. Step G: the twelve readings of the draw

<!--INCLUDE:G-->

**The prediction and what came out.** The specification gives the review agent's prediction for the window of 50 as counts: six of the twelve records over the allowance, and three more that do not cover the window. At a window of 50, six records cover the window and are over the allowance (readings 2, 4, 5, 6, 8, and 9), three do not cover it (readings 1, 3, and 10), and three pass (readings 7, 11, and 12). The counts are those of the prediction. The prediction is not in the repository record by record, so I cannot say for each record whether it is the one that was meant. **[ran]**

What the records show beyond the counts: **[ran]**

- **[ran]** Readings 2, 4, 5, 6, and 8 each have one insertion of 40 to 115 read bases, 10 to 20 transcript bases from the junction (51 at -14, 115 at 18, 48 at 18, 53 at -10, and 40 at 20). These are the five that the specification describes. Each is over the allowance from the window of 25 on.
- **[ran]** Reading 9 has no long insertion. Its insertions are of at most 9 bases and add up to 16 at a window of 25 and to 30 at 50, and at 100 its record no longer covers the window.
- **[ran]** Readings 1 and 10 fall out at 25, because the record ends 23 and 12 bases from the junction. Reading 3 falls out at 50, because the record covers 32 bases on the left.
- **[ran]** Reading 7 passes at every window, and its record has no aligned base within 50 bases of the junction on either side: a deletion or a skip of the record covers the whole window. Its category in the draw is `elsewhere` (section 13, point 3).
- **[ran]** Readings 11 and 12 are the two of `parent_without_intron`, and both pass at every window.

## 11. Resources

<!--INCLUDE:c_rss-->

<!--INCLUDE:times-->

Each evidence stage read the 16,783,462 records of `TX_BAM` in 5 minutes 42 to 46 seconds. The main job took 29 minutes 11 seconds as a whole. **[ran]**

## 12. Deviations from the specification, and additions

1. **[ran]** **One job script for all steps.** `main.sbatch` has the checksum checks and steps A to F as functions, run in the order of the specification. It starts with the three lines that the specification gives, after `common.sh`, which sets `C` and the names of the inputs, and it makes `logs/` too.
2. **[ran]** **Lines added to the steps, and nothing else:** `/usr/bin/time -v` around every command, also around `samtools view` on the left of each pipe; a line that says which step starts; in steps A and D, the lines that write what the `cmp` gave; after steps B and D, the line counts of the tables; and in the checks, the counts that make the script stop if fewer than six inputs or not every file of the two reports was checked.
3. **[ran]** **The tabulations of step C are by a script of mine,** `provenance/scripts/window_tabulate.py`, which reads `windows/records.rows.tsv` and stops if its counts are not those of `records.summary.tsv`. "Over the allowance" is counted among the rows that cover the window, as the specification words it.
4. **[ran]** **An addition to step C, after the main job:** `provenance/scripts/window_aligned.py` (job 41708067) counts the rows that pass by how many aligned bases the record has on the side with fewer. The specification asks how many have fewer than the window, and that count alone does not tell one missing base from a whole side (section 6).
5. **[ran]** **An addition to step E:** the junctions that meet the minimum before the genome stage, by the same classes. It is read from the four support tables of step B and from `compare/windows.junctions.tsv` by the script that makes the tables of this report (section 8).
6. **[ran]** **`logs/` is `provenance/run-logs/` and `provenance/time/` in this folder.** The `.gitignore` of the repository leaves out every folder named `logs`, and I do not force a file past it.
7. **[ran]** **Step G ran nothing.** It is read from `windows/records.draw.tsv` of step C, as the specification says.
8. **[read]** **The specification says "a fresh environment as in run 006" and `python -m pip install -e ".[dev]"`.** Run 006 installed without `[dev]`. This run installed with it, as this specification says.

No command failed, so there is no standard error of a failed command to report. **[ran]**

## 13. What I notice, beyond the four questions

1. **[ran]** **A window of 25 alone takes away nearly all of what the genome stage of run 006 took away.** Of the 734 junctions that run 006 dropped, the evidence stage alone still calls 30 with a window of 25, 3 with 50, and none with 100. The genome stage then drops exactly those: 30 of 651, 3 of 552, and 0 of 455 (section 8). The rows of these 734 junctions are 72,888 with the window of 10 and 3,249 with 25 (section 6, last table).
2. **[inferred]** **These are records that end shortly after the junction.** More rows fail to cover the window of 25 (80,971) than are over the allowance (22,943), and the supporting molecules fall from 60,986 to 24,783 while the rows fall by 15%. That fits reads of the parent gene with its intron, whose alignment to the transcript runs 10 to 24 bases past the junction and stops. I did not look at a record to see it.
3. **[ran]** **A third of the rows that pass have no aligned base on one side of the junction, also with the window of 10.** Of the 673,272 rows of the default, 235,448 have no aligned base on a side and 174,299 on neither side: a deletion or a skip of the record covers that side of the window, or all of it. The stage counts the record, since it asks for cover and not for aligned bases. A wider window lowers the rows with none on either side (to 86,265, 40,894, and 4,924). The rows with none on a side stay about a third of the rows that pass up to a window of 50 (35.0%, 35.7%, and 35.9%) and are 21.6% at 100. They are in every class, also in the 45 junctions whose reads lack the intron at the gene (4,757 of 9,795 rows), and none are among the junctions that run 006 dropped. Reading 7 of the draw is one. What these records are, I did not look.
4. **[proposed]** **A test of aligned bases on each side could be measured beside the width of the window.** The columns are there (`window_aligned_left`, `window_aligned_right`, and `aligned_left_N`, `aligned_right_N` in `windows/records.rows.tsv`, which stays on the cluster). I did not run it, and the simulation would have to say what it costs for diverged copies.
5. **[ran]** **The two tests take different junctions.** With a window of 50, 90 of the 767 junctions lose their call by covering the window alone, and 128 more by the inserted bases. Eight of the ten conflicting junctions lose their call at 25 by the inserted bases alone: span alone keeps all ten at every window.
6. **[ran]** **The package's rule never calls a junction that span alone does not,** at any window, and no junction has more molecules with a wider window. These are the checks of `by_window.py`, and they held.
7. **[ran]** **Step C needed 4.19 GB,** not the 24 GB that the specification says to ask for.
8. **[ran]** **Of the 45 junctions whose reads lack the intron at the gene,** all keep their call at 25, 43 at 50, and 35 at 100. With span alone they are 45, 45, and 37, so at 100 eight of the ten are lost by covering the window.

None of this says which junctions are copies. The classes are majorities of run 003 and what the stage of run 006 kept, and a reading of a neighboring gene is `elsewhere` to both. **[read]** (the specification, known limits)

## 14. Files

In `docs/dev/run-reports/009/`: **[ran]**

| Path | What it is |
|---|---|
| `009-report.md` | This report |
| `evidence/wN/` | Steps A and B: the summary and the support table of each window, without the evidence table |
| `windows/records.summary.tsv`, `records.summary.json`, `records.draw.tsv` | Step C: the three files of `window_records.py` that the specification asks for |
| `windows/records.tabulation.tsv`, `records.distance_of_the_largest_insertion.tsv` | Step C: the tabulations |
| `windows/records.aligned_bases.tsv` | Step C: the addition |
| `genome/NAME/` | Step D: the support table, the table of the introns of genes, and the summary of each of the seven tables, without the row table |
| `compare/windows.by_class.tsv`, `windows.junctions.tsv` | Step E |
| `panel/evidence.w10.*` | Step F: the summary, the two tables, and the check |
| `provenance/scripts/` | The job scripts, the two tabulation scripts, and the scripts that made this report |
| `provenance/slurm/` | Standard output and standard error of every job |
| `provenance/time/` | The records of `/usr/bin/time -v` |
| `provenance/run-logs/` | The other files of `logs/` of the run directory |
| `provenance/environment/` | Versions and the package lists of the two environments |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | The jobs |
| `provenance/report/` | The template of this report and the tables that were put into it |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of each file that stays on the cluster |
| `files.sha256` | SHA-256 of every file of the folder but itself |

The files that stay on the cluster, <!--LEFT_COUNT-->, under `/scratch/rranallo-benavidez/retrodetector-work/run009/work/` (`left-on-cluster.tsv`): the four evidence tables, `windows/records.rows.tsv`, the three `span_only` tables, and the seven row tables of the genome stage. **[ran]**

<!--LEFT_TABLE-->

Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these files go on or after Friday 15 January 2027. The inputs of this run are as old or older: the files of runs 001 and 003 go on or after Friday 8 January 2027, and those of run 006 on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
