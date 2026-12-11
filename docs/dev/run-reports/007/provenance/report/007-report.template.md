# Run report 007: the fly places with the rule of 22 and 20, and the first comparison with the panel of Bai et al.

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 10 December 2026
Specification: `docs/dev/run-specs/007-places-with-22-and-20-and-the-bai-panel.md`

Commit: `f0255b45516376c279d43e4085a55defdcf254f9` on `dev`, the merge of pull request 30, in a new clone. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

No check ended a job script. Steps 0 to D all passed, and step E wrote its three files. The freeze record of section 11 was then written, and only after that the three comparisons of steps F, G, and H were submitted. Each ran once and ended without an error. Nothing was run again, no file of the panel and no script was changed, and no threshold was touched. **[ran]**

This is the first time that a result of this project is set beside the panel. The numbers are kept as they came out. This report gives no reason for any entry that was not found, and I did not look into single entries. The numbers for the detector are development-panel recovery and support no held-out claim. **[read]** (the specification)

This report says nothing about the genome evidence stage. It is not scored in this run. **[read]** (the specification)

## 1. Short answers to the four questions

Each answer carries the label of the section that establishes it. `k11_w3` is the headline setting, as fixed beforehand, and `k13_w5` is given beside it. **[read]**

1. **What does the rule of 22 and 20 set aside, and how many places and states are left?** 892 junctions in each of the eight tables, none of unknown length, against 664 in run 005. The rows are those of run 005: the rule adds none and takes none away. The places are the same places as in run 005, by `place_id`, in every table. Of them, 77 to 79 per table are set aside, against 62 to 64, which is 14 to 16 more. Places that are not set aside, `k11_w3`: 874 in `ref`, 1,616 in `iso1`, 1,602 in `a4`, and 1,291 in `a4old` (890, 1,631, 1,616, and 1,305 in run 005). `k13_w5`: 714, 1,496, 1,493, and 1,173 (730, 1,511, 1,507, and 1,187). No place has another state or another reason than in run 005. In each of the 24 comparisons, the places that are not set aside and `occupied` are 8 fewer than in run 005 and those that are `unknown` 6 to 8 fewer, and the numbers for `empty`, `with_introns`, and `unresolved` are the same. **[ran]** (sections 8 and 10)
2. **What does the assembly truth method find on Release 6?** With `k11_w3`, **34 of the 65 verified entries are found by a junction, and 31 are not.** With `k13_w5`, 28 are and 37 are not. Of the 13 ambiguous entries, 5 and 2. Of the 62 verified entries of the strict reading, 33 and 27. Of the 185 junctions that the panel shows as a retrocopy, all eligible, 92 are `joined` with `k11_w3` (86 exactly, all 92 within 3 bases) and 93 have no row. With `k13_w5`, 69 are `joined` (65 exactly) and 116 have no row. No junction has any other result. The 34 verified entries that are found with `k11_w3` are the 34 that have a place of the parent at the retrogene. That place is `occupied` in `iso1` for 33 of them, in `a4` for 32, and in `a4old` for 31, and it is not `empty` or `with_introns` for any. **[ran]** (section 12)
3. **For how many entries did the detector of run 003 call a junction of the parent?** For 16 of the 65 verified entries, and not for 49. For 3 of the 13 ambiguous entries, and for 16 of the 62 of the strict reading. The junction table of run 003 could assess every entry. Of the 185 junctions, 52 are called, 2 have support below the minimum of 10 molecules, and 131 have no support. A positive is an upper bound and no localization, and a negative is an observation about these reads (section 13). **[ran]** (section 13)
4. **For how many entries did the legacy workflow of run 001 report a copy at the retrogene?** For 14 of the 65 verified entries it has a call at the retrogene of the parent. For 2 more it has a call at the retrogene of another gene, and for 49 no call. Of the 13 ambiguous entries, 1 has a call at the retrogene of the parent. Of the 62 of the strict reading, 14. Of its 145 calls, 144 lie on a contig that the panel names, and 21 at a retrogene of the panel. **[ran]** (section 14)

The 19 entries that are not assessable are in none of these counts. **[ran]**

## 2. The checks of steps 0 to D, which had to pass before the panel

| Step | What the specification expects | What was printed | Where |
|---|---|---|---|
| 0 | Every test passes, with three expected failures. The notes for this run give `590 passed, 3 xfailed` | `590 passed, 3 xfailed in 292.91s (0:04:52)` | `provenance/run-logs/step0.pytest.txt` |
| A | `same` for all twelve files | `same` twelve times, no `DIFFERS` | `provenance/run-logs/inputs.check.txt` |
| A | `OK` four times | `OK` four times | `provenance/run-logs/inputs.check2.txt` |
| B | `same rows as run 005` eight times, the rule is 22 and 20, and 892 junctions set aside with 0 unknown in each table | `same rows as run 005` eight times with no other words, and `set aside: 892 junctions` with `unknown: 0` eight times | `provenance/slurm/rd007_main-41689442.out` |
| C | The line for 22 and 20 is the committed one, for both settings | `k11_w3: the line for 22 and 20 is the committed one`, and the same for `k13_w5` | the same file |
| C | The flags that were written are the rule: no junction differs, and the four counts are those of the committed line | `the flags that were written are the rule` twice, with 0 junctions whose flag is not the rule | the same file |
| D | No check. The commands ran | All 8 `places`, 32 `minimap2`, 24 `compare`, and 4 `compare_places.py` commands ended with status 0 | the same file and `provenance/slurm/rd007_main-41689442.err` |
| E | The digest of the panel's `SHA256SUMS` is `9da285ca…eb0c` | `the digest of the panel's SHA256SUMS is the one that the specification names` | the same file |

Exit code of every job that ran: 0. The job of steps 0 to E ended with the line `MAIN_DONE steps: 0 A B C D E`. **[ran]** (`sacct`, section 5)

## 3. Code, tools, and environment

- Commit `f0255b45516376c279d43e4085a55defdcf254f9` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, at step E, after the job of steps 0 to E, and after the job of steps F to H (the four `*checkout-status*` files of `provenance/run-logs/` are empty). **[ran]**
- That commit holds the specification, `bai_panel_match.py`, `bai-panel-matching.md`, and the panel under `docs/dev/truth-sets/bai-panel-curation/`. **[read]**
- A fresh environment: `conda create --override-channels -c conda-forge -c bioconda python=3.12 pip minimap2=2.31`, then `python -m pip install -e ".[dev]"` in the checkout and `python -m pip install mappy==2.31`. Python 3.12.16, `retrodetector 0.2.0.dev0`, pytest 9.2.0, minimap2 2.31-r1302, mappy 2.31. **[ran]**
- samtools 1.16.1 with htslib 1.21 and bwa 0.7.17-r1188, in an environment of their own (`conda create --override-channels -c conda-forge -c bioconda samtools=1.16.1 bwa=0.7.17`). bwa was used by the test suite only. **[ran]**
- GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package lists are in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 4. Inputs and their checksum checks

Step A checked the twelve files of run 004 against `left-on-cluster.tsv` of run report 004, and the four other inputs against the digests that the specification gives. **[ran]**

`logs/inputs.check.txt`: **[ran]**

<!--FILE:work/logs/inputs.check.txt-->

`logs/inputs.check2.txt`: **[ran]**

<!--FILE:work/logs/inputs.check2.txt-->

The sixteen inputs, with their sizes. The digests were taken again by the checksum job after the run, and they are those of step A. **[ran]**

<!--INPUTS-->

The panel is read from the checkout. The test suite of step 0 checks each of its files against the list that the curator froze, and the matching script checks it again each time it runs. The digest of the panel's `SHA256SUMS` is in section 11. **[read]**

## 5. Commands, Slurm jobs, and deviations

### 5.1 Jobs

<!--INCLUDE:jobs-->

`MaxRSS` is what Slurm sampled for the batch step, and it counts file cache. **[read]**

### 5.2 Commands

The commands of steps 0 to E are in `provenance/scripts/main.sbatch`, and those of steps F to H in `provenance/scripts/panel.sbatch`, each step as a shell function that holds the commands of the specification as they stand there. Both scripts start with the lines that the specification asks for, and `provenance/scripts/common.sh` sets the paths `C`, `T`, `S4`, `B`, `REP1` to `REP5`, `L4`, and `L5`. `set -x` was on, so the standard error of each job has every command as it ran, with the time (`provenance/slurm/`). **[ran]**

`THREADS` was 4 in the job of steps 0 to E (`provenance/run-logs/main.threads.41689442.txt`). Only the `minimap2` commands of step D use it. **[ran]**

### 5.3 Deviations from the specification

1. **Two job scripts and not one.** Steps 0 to E are one script, and steps F, G, and H another, so that the freeze record could be written between them. The second script was submitted by hand, once, after the record was written. Before step F it stops unless the first job wrote `MAIN_DONE steps: 0 A B C D E`, the freeze record exists, the checkout is at the commit of `logs/commit.txt` with no tracked change, every file named in `logs/rule.sha256` and `logs/compared.sha256` still has its digest (`sha256sum -c`, 19 lines `OK`), and `panel/` is empty. It writes the SHA-256 of the freeze record into its log before the first comparison. **[ran]**
2. **The first job of steps 0 to E never started.** I submitted it as job 41688357 with 16 cores, 64 GB, and 8 hours, and it waited in the queue. Rhyker cancelled it before it started (`CANCELLED`, elapsed 00:00:00, no file written). I submitted the same script again with `--cpus-per-task=4 --mem=16G --time=02:00:00` on the command line, as job 41689442. The `#SBATCH` lines in `provenance/scripts/main.sbatch` still say 16, 64G, and 8 hours. The job ran with 4 cores and 16 GB. **[ran]**
3. **Checks that I added.** The specification and the notes state each of them in words. Step 0: the script stops unless the last line of pytest holds `590 passed, 3 xfailed`. Step A: it stops unless twelve lines end in `same`. Step E: it stops unless the digest of the panel's `SHA256SUMS` is the one that the specification names. None of them ended the script. **[ran]**
4. **Lines that I added and that change no result.** The lines that say which step starts, the lines that record seconds and threads, `tee` of the pytest output and of the second input check into files of `logs/`, the line of `$L5` for the junction table (`logs/inputs.junction_table_in_L5.txt`), `git status --porcelain` into a file at step E and at the end of each job, and the time at which step E ended. The inner heredocs are closed by `EOF2` and not `EOF`. **[ran]**
5. **The status line of the rule.** `bai-panel-matching.md` at this commit reads "Status: **version 1, proposed, to be approved and then frozen**". The specification says to run only from a commit that holds the rule as the review agent approved it. The notes for this run say that the rule is fixed and that everything they refer to is merged, and pull request 30 is merged as this commit. I went by the notes and ran. **[read]** **[proposed]** Change the status line in a later pull request, so that the file says what the notes say.
6. **The freeze record is a file of its own.** I wrote section 11 as `hpc/report/freeze-record.md` before the job of steps F to H was submitted, and it is in this report as it was, without a change. Its SHA-256 as the job of steps F to H found it is in `provenance/run-logs/panel.freeze-record.sha256`, and the assembly of this folder stops if the file no longer has that digest. The rest of this report was written after the comparisons. **[ran]**
7. **Time and memory.** `/usr/bin/time -v` is used where the specification uses it, on the `assembly_junctions.py` commands of step B. The other steps have the seconds that the scripts counted and the figures of Slurm for the whole job. **[ran]**
8. **A third job after the run** took the size, line count, and SHA-256 of the files that stay on the cluster and of the inputs (`provenance/scripts/checksums.sbatch`). It opens nothing of the panel and runs no comparison. **[ran]**
9. **Names in this folder.** The logs of the run are under `provenance/run-logs/` and not under a folder named `logs`, since the `.gitignore` of the repository leaves out folders of that name. **[read]**
10. **What I saw of the tables of `panel/`.** To write the script that makes the tables of this report, I printed the four summary files, and the header line and the first data line of five of the seven tables of entries and of junctions (entry 1 and junction 2.1). In the generated tables I read the counts, and the lines of the junctions 36.2 and 86.2, which the specification asks for. When I checked how the lists look in the built report, I also saw the lines of entries 6 and 14 in the first list. I read no other line of those tables, and I drew nothing from the lines that I saw. The lists of section 12.2 were written by `provenance/scripts/report_tables.py` from the tables, and I did not go through them entry by entry. **[ran]**

No command of the specification was changed, left out, or run twice. **[ran]**

## 6. Step 0: the code and the panel are as committed

The last line of `RETRODETECTOR_REQUIRE_ALIGNERS=1 python -m pytest -q`: **[ran]**

```
590 passed, 3 xfailed in 292.91s (0:04:52)
```

It is the line that the notes for this run give for `f0255b4`. The whole output is `provenance/run-logs/step0.pytest.txt`. **[ran]**

## 7. Step A: the inputs are the files that the earlier runs reported

`same` for all twelve files, and `OK` four times (section 4). The script did not stop. **[ran]**

## 8. Step B: junction rows with the rule of 22 and 20

The check printed `same rows as run 005` for each of the eight tables, with no other words: the numbers of records, alignments, and rows, and the rows by state, are those of run 005, the summary names 22 and 20, and 892 junctions are set aside with 0 unknown. What the check printed is in `provenance/slurm/rd007_main-41689442.out`. **[ran]**

<!--INCLUDE:B-->

The numbers of records, alignments, and rows, and the rows by state, carry no bracket in any line, since they are the numbers of run 005. 228 more junctions are set aside than in run 005, in each table. The rows that are set aside are 636 to 664 per table, against 364 to 393. **[ran]**

## 9. Step C: the control on Release 6, under the new rule

Both checks passed for both settings. **[ran]**

What the two checks printed: **[ran]**

```
k11_w3: the line for 22 and 20 is the committed one
k13_w5: the line for 22 and 20 is the committed one
k11_w3 {'set_aside_junctions': 892, 'set_aside_unknown': 0, 'set_aside_not_right': 558, 'counted_not_right': 93} the flags that were written are the rule
   junctions whose flag is not the rule of 22 and 20 for their two exons: 0 []
k13_w5 {'set_aside_junctions': 892, 'set_aside_unknown': 0, 'set_aside_not_right': 576, 'counted_not_right': 81} the flags that were written are the rule
   junctions whose flag is not the rule of 22 and 20 for their two exons: 0 []
```

The four counts, from the flags that `assembly_junctions.py` wrote: **[ran]**

| Setting | Junctions set aside | Of unknown length | Not right among those set aside | Not right among the others |
|---|---:|---:|---:|---:|
| `k11_w3` | 892 | 0 | 558 | 93 |
| `k13_w5` | 892 | 0 | 576 | 81 |

They are the numbers that the specification expects: 892 and 93 for `k11_w3`, and 892 and 81 for `k13_w5`. **[ran]**

Both lines whole, each beside the committed one. The last line of each file made in this run is byte for byte the committed line (`cmp`). **[ran]**

<!--INCLUDE:C-->

## 10. Step D: places and what the other assemblies hold

The commands are those of run 005, step E, on the new rows. Each number is set beside that of run 005. The tables of run report 005 are named in each heading. **[ran]**

What the tables show, in short: **[ran]**

- **[ran]** Every table of places has the same places as in run 005, by `place_id`. The number of flanks written is unchanged with them.
- **[ran]** 14 to 16 more places are set aside per table of places, and no place that was set aside in run 005 is counted now.
- **[ran]** Over the 24 comparisons, no place has another `state` and none another `reason` than in the archived tables of run 005. `set_aside` differs on 177 lines for each setting. The counts over all places are therefore those of run 005, and so are the reasons.
- **[ran]** Among the places that are not set aside, `occupied` is 8 fewer than in run 005 in each of the 24 comparisons, and `unknown` is 6 fewer in 12 of them, 7 fewer in 6, and 8 fewer in 6. `empty`, `with_introns`, and `unresolved` are the same numbers in all 24.
- **[ran]** The specification expected fewer places that count than in run 005 and offered no number. There are 14 to 16 fewer per table.

<!--INCLUDE:D-->

## 11. Step E: the freeze record, written before the comparison

What follows, to the next heading, is `hpc/report/freeze-record.md` as I wrote it before steps F to H were submitted, without a change. **[ran]**

The order of events, from the files: step E wrote its three files and ended at 2026-12-10T16:59:52-07:00 (`provenance/run-logs/stepE.written_at.txt`). The freeze record was last written at 17:01:15, and the job of steps F to H recorded that time and the SHA-256 `1f9c15d0c8b6b35e725548363ecdcc54e1f3efa7280795283590db17de769e6c` of the record when it started (`provenance/run-logs/panel.freeze-record.sha256`). Step F started at 17:01:54 (`provenance/slurm/rd007_panel-41690233.out`). **[ran]**

<!--FREEZE-->

## 12. Step F: the assembly truth method beside the panel

The two commands ran once each and ended with status 0. The numbers are as they came out. No reason is given for any entry, and none was looked for. **[ran]**

**The headline: with `k11_w3`, 34 of the 65 verified entries are found by a junction, and 31 are not.** That is 52.3%. With `k13_w5`, 28 of 65, which is 43.1%. One entry is 1.5 percentage points. **[ran]**

Release 6 is the assembly on which the curator found these junctions joined, with another method. This method, on that assembly, has no row at 93 of the 185 junctions with `k11_w3` and at 116 with `k13_w5`. Every junction that is not `joined` has the result `no_row`: none is joined on the other strand, in a row that is set aside, in a row in another state, or elsewhere in the retrogene, and none is set aside or uninformative. **[ran]**

### 12.1 The counts

<!--INCLUDE:F_counts-->

### 12.2 The lists

The tables below are lines of `panel/truth.SETTING.entries.tsv` as the script wrote them. **[ran]**

<!--INCLUDE:F_lists-->

### 12.3 The two summary files, whole

<!--INCLUDE:F_summaries-->

## 13. Step G: the detector as it stood in run 003, beside the panel

The command ran once and ended with status 0. This is the support of `retrodetector junction-evidence` on the reads of run 001, before any genome evidence. **[ran]**

**For 16 of the 65 verified entries, `parent_detected` is `yes`, and for 49 it is `no`.** That is 24.6%. For the 13 ambiguous entries: 3 `yes` and 10 `no`. For the 62 of the strict reading: 16 `yes` and 46 `no`. The junction table of run 003 could assess every one of these entries: `intron_not_in_the_junction_table` is 0. **[ran]**

- **A positive means that a junction of the parent that the panel shows joined was called. It is an upper bound on the attribution of that signal to this retrogene, and it is not a localization.** The call can come from another copy of the parent or from reads of the parent itself, as run 003 showed for 867 junctions. **[read]** (the specification)
- **A negative means that no matching junction of the parent met the minimum of 10 molecules in these reads.** That is what was observed. It is not a false negative for a locus. The sample is an F1 of A4 and ISO1, and Release 6 does not establish its genotype: whether the sample carries a retrogene, and whether the locus could be called in it, needs evidence from the sample that this run does not have (`docs/dev/truth-sets/DESIGN.md`). **[read]** (the specification)
- **These numbers are development-panel recovery.** The detector will be changed with the panel in view afterward, so they support no held-out claim. **[read]** (the specification)

**`parent_detected_on_resolved` is not reported.** The support table of run 003 does not tell resolved support from the rest. The column is a dot for all 97 entries, and the summary has `the_table_tells_resolved_support` false and no count. It is not zero: it was not measured. **[ran]**

**The depth of the sample.** Run report 001 gives no depth figure. It gives the HiFi file of the sample, `SRR10238607.fastq.gz`, as 1,057,390 reads and 25,844,041,905 bases (its sections 4 and 8). **[read]** Divided by the 143,726,002 bases of Release 6, which `minimap2` printed for `ref.fa` in this run, that is about 180 times the length of the assembly, for both parental genomes of the F1 together. **[inferred]** The minimum is 10 supporting molecules for a junction. **[read]**

<!--INCLUDE:G-->

## 14. Step H: the legacy workflow of run 001, beside the panel

The command ran once and ended with status 0. The script did not stop: 144 of the 145 calls lie on a contig that the panel names. **[ran]**

**For 14 of the 65 verified entries, the final table of run 001 has a call at the retrogene of the parent.** That is 21.5%. For 2 it has a call at the retrogene of another gene, for none the parent called elsewhere only, and for 49 no call. For the 13 ambiguous entries: 1, 0, 1, and 11. For the 62 of the strict reading: 14, 2, 0, and 46. **[ran]**

The table of run 001 has 145 rows, as the specification says. **[ran]**

<!--INCLUDE:H-->

## 15. Step I: resources

The job of steps 0 to E took 17 minutes 9 seconds on 4 cores, and the job of steps F to H took 9 seconds (section 5.1). **[ran]**

<!--INCLUDE:I-->

The flank alignments of step D took 143 and 142 seconds with 4 threads. Run 005 used 16 threads for the same commands. **[ran]**

## 16. Anything surprising

1. **Half of the curated junctions have no row on the assembly where the curator found them joined.** With `k11_w3`, 93 of 185, and with `k13_w5`, 116. The specification says that a junction that this method does not find on Release 6 is worth a line. The lists of section 12.2 name the 31 and 37 verified entries. I give no reason, and I did not look into them. **[ran]**
2. **Every miss of step F is of one kind.** All 93 and all 116 junctions that are not `joined` have `no_row`. Every other result of the script is 0 for the 185 junctions, in both settings. **[ran]**
3. **Found by a junction and a place of the parent go together.** With `k11_w3`, the 34 verified entries that are found by a junction are the 34 with `place_of_the_parent`, and the 31 that are not found have `no_place`. With `k13_w5`, 28 and 28, and of the 37 that are not found, 35 have `no_place` and 2 have `place_of_another_gene`. **[ran]**
4. **The two seed settings differ for 11 entries,** 7 of them verified, 3 ambiguous, and 1 not assessable. For 9 of the 11, `found_by_a_junction` is `yes` with `k11_w3` and `no` with `k13_w5`. For none is it the other way round. They are listed in section 12.2 (table F7). No setting is chosen from this. **[ran]**
5. **The rule of 22 and 20 changes which places count and nothing else.** No place of steps B to D has another state or reason than in run 005. **[ran]**
6. **The status line of the rule still says "proposed"** (section 5.3, deviation 5). **[read]**

## 17. Known limits of this run

These are the limits that the specification names. **[read]**

- **[read]** The panel lists retrogenes that Bai et al. published in 2007 and that the curation could judge. It says nothing about calls that are not in it, so no false-positive rate comes from this run.
- **[read]** 65 verified entries are few. One entry is 1.5 percentage points.
- **[read]** The truth method is scored on the assembly on which the curator verified the junctions. That tests whether the method finds known copies in an assembly that has them. It does not test the comparison between assemblies.
- **[read]** `parent_detected` is an upper bound, and a negative is an observation about these reads, as said in section 13.
- **[read]** The genome evidence stage is not scored in this run.
- **[read]** The detector's score is for one sample, one technology, the alignments of run 001, and the minimum of 10 molecules.
- **[read]** Steps B to D repeat run 005 with another rule, on the same alignments. They test nothing that run 005 did not, apart from the rule.

## 18. Files

| Path in this folder | What it is |
|---|---|
| `007-report.md` | This report |
| `rows/SETTING.NAME.summary.json` | The eight summaries of `assembly_junctions.py` (step B) |
| `summary/SETTING.NAME.summary.json`, `summary/SETTING.ref.control.tsv` | The output of `junction_table_summary.py`, as in run 005 (step B) |
| `control/SETTING.ref.tsv` | The two control tables of `short_exon_rules.py` (step C) |
| `places/SETTING.NAME.places.tsv` | The eight tables of places (step D) |
| `places/k11_w3_vs_k13_w5.NAME.not_set_aside.json` and the two `only_*.tsv` beside each | The output of `compare_places.py --not-set-aside` (step D) |
| `alleles/SETTING/A.at_B.alleles.tsv`, `alleles/SETTING/A.at_B.summary.json` | The 24 comparisons between assemblies (step D) |
| `panel/truth.SETTING.entries.tsv`, `.junctions.tsv`, `.summary.json` | Step F, both settings |
| `panel/detector.run003.entries.tsv`, `.junctions.tsv`, `.summary.json` | Step G |
| `panel/legacy.run001.entries.tsv`, `.summary.json` | Step H |
| `provenance/run-logs/commit.txt`, `rule.sha256`, `compared.sha256` | The three files of step E |
| `provenance/run-logs/` | The other files of `logs/` of the run, with the `/usr/bin/time -v` output of step B |
| `provenance/scripts/`, `provenance/slurm/` | The job scripts, the scripts that made this report, and the standard output and error of every job |
| `provenance/environment/` | Versions and package lists |
| `provenance/report/` | The template of this report, the freeze record as its own file, and the generated tables |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | What Slurm recorded |
| `left-on-cluster.tsv` | Path, size, line count, and SHA-256 of each file that stays on the cluster |
| `files.sha256` | SHA-256 of every file of this folder but itself |

No FASTA, BAM, or SAM file and no table of junction rows is in this folder. No file is over 5 MB. **[ran]**

The files that stay on cluster storage (<!--LEFT_COUNT-->), with path, size, line count, and SHA-256, as in `left-on-cluster.tsv`. They are the junction rows, the tables per junction, the flanks, the flank alignments, and the logs. **[ran]**

<!--LEFT_TABLE-->

The run directory is on `/scratch`, which is purged of files that are 30 days old. **[read]** **[proposed]** Say whether the junction rows and the flank alignments of this run are to be kept elsewhere. They can be made again from the alignments of run 004 in about 12 minutes.
