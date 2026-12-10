# Run report 005: the short-exon rule, both seed settings, and what run 004 left open

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 9 December 2026. Extended the same evening with the library of FlyBase for step I (section 16.1).
Specification: `docs/dev/run-specs/005-short-exons-strata-and-follow-ups.md`

Commit: `1c9721320b5155e1c7ab549049867d6f1c78c6d5` on `dev`, the merge of pull request 25, in a new clone. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what I ran or read. **[proposed]** a suggestion, not done. Every table in this report is **[ran]** unless the line above it says otherwise. All files named without a leading `/` are in this directory, `docs/dev/run-reports/005/`.

No check ended a job script. Step 0 and steps A to I ran once each, in the order of the specification, and every check that can end the script passed (section 3). After that, the two library commands of step I were run once more with the set that FlyBase distributes, which Rhyker downloaded by browser (section 16.1). **[ran]**

This run builds no truth set and measures no accuracy. This report does not say which cutoff for short exons is right, and it does not choose between the two seed settings. **[read]** (the specification)

## 1. The control by exon length (step D)

These are the four tables of step D, whole, as the script wrote them: first `k11_w3`, by cutoff and by length, then the same for `k13_w5`. The docstring of `docs/dev/run-specs/005/control_by_exon_length.py` defines the columns. A junction is filed under the shorter of its two exons, and `right` means `exact` or `exact_after_shift`. **[read]**

<!--INCLUDE:D_top-->

What the tables show, for `k11_w3` and all kinds together, with `k13_w5` in brackets where it differs. Of 154,743 junctions, 651 (657) are not right. Under 15 bases, 379 (397) of 411 junctions are not right, and all that are right have a shorter exon of 10 to 14 bases. From 15 to 19 bases, 151 of 253 are not right, and they are not spread evenly over the kinds: 149 of 227 internal ones and 2 of 26 terminal ones. From 20 to 24 bases, 30 of 582 are not right, all of them internal: a cutoff of 22 sets aside 318 junctions more than a cutoff of 20, 28 of them not right, and a cutoff of 24 sets aside 123 more than that, 2 of them not right. From 25 to 29 bases, none of 564 is not right, so the cutoffs of 24, 26, 28, and 30 leave the same 91 (79) junctions that count and are not right. From 30 to 39 bases, 22 of 2,201 are not right, 20 of them terminal, and 16 of those are tRNA genes without any row (section 11). From 40 bases on, 69 (57) of 150,732 are not right. The second count behaves the same way: at a cutoff of 20, 117 junctions with any row without the intron at their gene are set aside and 35 (27) still count, and at 22 it is 129 and 23 (15). The tables describe one annotation on one assembly with one aligner, and I draw no conclusion about the cutoff from them. **[ran]** for the numbers, which are all read off the four tables above

## 2. Short answers to the six questions

Each answer carries the label of the section that establishes it. **[read]**

1. **The control by exon length.** For `k11_w3`, 530 of the 664 junctions with a shorter exon under 20 bases are not right, and 121 of the other 154,079. For `k13_w5` it is 548 and 109. Between 20 and 24 bases 30 of 582 are not right, between 25 and 29 none of 564, and between 30 and 39, 22 of 2,201. The number of junctions that are `exact` and have another row without the intron at their gene is 13 for `k11_w3` and 6 for `k13_w5`, the same as `also_without_intron_at_gene` of the summary files. **[ran]** (sections 1 and 11)
2. **What the rule changes.** The rule sets aside 664 junctions in every table, and 364 to 393 rows. The places are the same places as in run 004 in all eight tables, with the same identifiers and the same values in every column that both tables have, and 62 to 64 places per table are set aside. No place that counts names a member that is set aside. The states and reasons of all places of `k11_w3` are those of run 004, place by place, in all twelve comparisons. Of the places of `a4` that are not set aside, `ref` holds 244 `occupied`, 8 `empty`, 31 `with_introns`, 31 `unresolved`, and 1,302 `unknown` with `k11_w3` (of 1,616), and 166, 7, 32, 20, and 1,282 with `k13_w5` (of 1,507). The two new reasons and `introns_in_other_and_size_fits_another_transcript` do not occur in any of the 24 comparisons. **[ran]** (sections 10 and 12). The specification expected the number of places to differ from run 004. It does not (section 18). **[ran]**
3. **Which kinds of place can be judged.** All four assembly files are soft-masked, with 22% to 30% of their bases in lowercase. Of the 1,616 places of `a4` that are not set aside (`k11_w3`), 1,226 belong to a gene with more than 20 places, and 1,212 of those are `unknown` in `ref`. Of the 203 places of a gene with one place, 21 are `unknown`. Of 1,037 places with half or more of their flanks in lowercase, 1,031 are `unknown`, and of 115 with under a tenth, 22 are. The places that are not set aside, `protein_coding`, and of a gene with at most 5 places number 327: 225 `occupied`, 0 `empty`, 29 `with_introns`, 27 `unresolved`, and 46 `unknown` in `ref`. With `k13_w5` they number 246: 161, 0, 30, 15, and 40. **[ran]** (section 13)
4. **Why flanks fail in their own assembly.** Of the 3,348 flanks of `k11_w3.a4`, 1,056 are `placed_once`, 1,860 lie in full at several places (926 of them at more than 100), 115 have a second copy of part of the flank, and 317 got no alignment at all. The four outcomes in which the alignment at the flank's own place fails do not occur in any of the eight tables. Of the 317 flanks without an alignment, 302 belong to places of the two 28S rRNA pseudogenes. **[ran]** (section 14)
5. **Places whose sequence is in the other assembly without a junction row.** Step H did not stop: no record gives a row between the flanks, in any of the eight comparisons. For the 25 places of `a4` in `ref` that are not set aside (`k11_w3`), with 49 junctions, the alignment to the whole assembly has no aligned base between the flanks for 23 junctions, holds the junction outside the flanks for 14, covers one side only for 6, has too few aligned bases in a flank for 3, a flank identity under the threshold for 2, and lies beside the place for 1. The close-up alignment shows the junction without its intron where the place would lie for 14 of the 49 junctions, in 5 of the 25 places, and none with its intron. Junction by junction, those 14 are 3 of the 3 `flank_not_aligned`, 8 of the 14 `junction_aligned_outside_the_flanks`, and 3 of the 23 `no_alignment_between_the_flanks`. For the table of `k13_w5`, the close-up with `-k 13 -w 5` shows 5 of 48 junctions without the intron there, and the second pass with `-k 11 -w 3` shows 29. **[ran]** (section 15)
6. **The introns that A4 lacks.** The list of run 004 is read as expected: 31 places, none with a note, 32 distinct introns, 46 links, 44 of them `annotated` and 2 `shifted`, which are the lines of `CG2637` and `CG1358`. The list of this run for `k11_w3` holds the same 31 places, and that of `k13_w5` holds them and one more. Two libraries were used. Against Dfam's curated *Drosophila* records, the library of the main job, 16 of the 32 introns have `yes` in `covered_90_by_one_target`. Against the set that FlyBase distributes, 31 have. 20 have `yes` against one other intron of the list. `spanned_90_by_one_target` gives the same numbers in all three cases. Every one of the 32 introns has `yes` against one record of at least one of the two libraries. The check of the aligner printed what the specification expects. **[ran]** (sections 16 and 16.1) Why the two libraries differ: Dfam holds the internal part and the terminal repeat of an LTR retrotransposon as two records, and the FlyBase set holds such an element as one. All 16 introns with `no` against Dfam have an LTR element as their best record there, and all 16 have `yes` against the FlyBase set, with 98.7% to 100% of their bases opposite one record. The one intron with `no` against the FlyBase set has `yes` against Dfam. **[ran]** (section 16.1)

## 3. The checks that can end a job script

| Step | What the specification expects | What was printed | Where |
|---|---|---|---|
| 0 | 412 passed and 3 xfailed, none skipped | `412 passed, 3 xfailed in 231.11s (0:03:51)` | `provenance/run-logs/step0.pytest.txt` |
| 0 | `same` for six tables | `same` six times | `step0/table_comparison.txt` |
| A | `same` for thirteen files | `same` thirteen times | `stepA/inputs.check.txt` |
| B | `OK` for the GTF, both `same` lines, a header that ends with the two exon lengths | all four | section 9 |
| B | 35,357 transcripts, 29,234 with more than one exon, 154,743 junctions, 60,237 distinct introns | the same four numbers | `provenance/ann/fly.summary.json` |
| C | `same rows as run 004` eight times, `unknown` 0, 664 junctions set aside in all eight | all of it | section 10 |
| D | `any_no_intron_at_gene_by_outcome` for `exact` equals `also_without_intron_at_gene` | 13 and 13, 6 and 6 | section 11 |
| G | no error of `flank_diagnosis.py` | none | `provenance/slurm/rd005_main-41648399.err` |
| H | no `row_between_the_flanks` | 0 in all eight `original.json` files | section 15 |
| I | 31 places of run 004, none with a note | `"places": 31`, `"places_by_note": {".": 31}` | section 16 |
| I | the aligner check: 0.8000, 1.0000, `no`, `yes` | the same | section 16 |

Exit code of the jobs of step 0 and of steps A to I: 0. One later job of mine, for the FlyBase library, ended with an error in a helper script that I wrote, before any alignment, and ran through after I corrected the helper (section 6.1). **[ran]** (`sacct`, section 6)

## 4. Code revision, tools, and environment

The clone is new, under `/scratch/rranallo-benavidez/retrodetector-work/run005/RetroDetector`, made with `git clone https://github.com/tbenavi1/RetroDetector` and `git checkout --detach 1c9721320b5155e1c7ab549049867d6f1c78c6d5`. `git status --porcelain` printed nothing after step 0 and after step I (`provenance/run-logs/step0.checkout-status.txt` and `provenance/run-logs/main.checkout-status.txt`, both empty), so no tracked file was changed. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

The environment is new for this run, under `/scratch/rranallo-benavidez/retrodetector-work/run005/env` (Python, the package with `pip install -e ".[dev]"`, `mappy==2.31`, and minimap2 2.31 from bioconda) and `/scratch/rranallo-benavidez/retrodetector-work/run005/tools` (samtools 1.16.1 and bwa 0.7.17). The full package lists are in `provenance/environment/`. **[ran]**

## 5. Inputs and their checksums

Thirteen files of run 004 that step A checks, the two annotation files of run 004 that step B compares with, and the GTF of run 002, as the checksum job read them after the run (`provenance/run-logs/inputs.sha256.tsv`): **[ran]**

<!--INPUTS-->

The thirteen checksums of step A are those of `docs/dev/run-reports/004/left-on-cluster.tsv`, whose paths are written as `$R4/...`, so the comparison of the specification worked as written. The checksum of the GTF is the one the specification gives. Nothing under the directories of run 004 and run 002 was written, moved, or deleted. **[ran]**

Two tables of run 004 are read from the checkout: `docs/dev/run-reports/004/alleles/a4.at_ref.alleles.tsv` and `docs/dev/run-reports/004/places/k11_w3.a4.places.tsv`. **[ran]**

The library of transposable elements of the main job, as `introns/library.txt` records it: **[ran]**

<!--FILE:work/introns/library.txt-->

The second library, as `introns/flybase/library.txt` records it: **[ran]**

<!--FILE:work/introns/flybase/library.txt-->

## 6. Commands, Slurm jobs, and deviations

### 6.1 Jobs

| Job | Id | Cores | Memory asked | Start (2026-12-09, local time) | Elapsed | State, exit code | Maximum resident set size | Script |
|---|---|---:|---|---|---|---|---:|---|
| `rd005_setup` | 41647575 | 4 | 16G | 16:40:05 | 00:18:10 | COMPLETED, 0:0 | not recorded here | `provenance/scripts/setup.sbatch` |
| `rd005_step0` | 41647576 | 4 | 16G | 16:58:38 | 00:26:50 | COMPLETED, 0:0 | 873,356 kB | `provenance/scripts/step0.sbatch` |
| `rd005_main` | 41648399 | 16 | 64G | 17:28:18 | 00:13:17 | COMPLETED, 0:0 | 3,709,840 kB | `provenance/scripts/main.sbatch` |
| `rd005_sha` | 41650039 | 4 | 8G | 17:46:29 | 00:00:07 | COMPLETED, 0:0 | not recorded here | `provenance/scripts/checksums.sbatch` |
| `rd005_stepI_fb` | 41653720 | 4 | 8G | 19:45:34 | 00:00:00 | FAILED, 1:0 | not recorded here | `provenance/scripts/stepI_flybase.sbatch` |
| `rd005_stepI_fb` | 41653727 | 4 | 8G | 19:46:02 | 00:00:02 | COMPLETED, 0:0 | not recorded here | `provenance/scripts/stepI_flybase.sbatch` |
| `rd005_sha` | 41653764 | 4 | 8G | 19:47:21 | 00:00:08 | COMPLETED, 0:0 | not recorded here | `provenance/scripts/checksums.sbatch` |

The main job was submitted with `sbatch --parsable --dependency=afterok:41647576 --kill-on-invalid-dep=yes --export=ALL,TE=/scratch/rranallo-benavidez/retrodetector-work/run005/work/introns/library.dfam_drosophila.fa hpc/scripts/main.sbatch`, so it could start only after step 0 had ended with exit code 0. `THREADS` was 16 in the main job and 4 in step 0. The standard output and standard error of each job are in `provenance/slurm/`. **[ran]**

Job 41653720 is the first submission for the FlyBase library. It stopped in `flybase_records.py`, a helper of mine that writes the table of record names: the helper took for granted that every record of the set has a line in the GFF file of the repository, and 8 have none. Its message was `FBte0000400 has no line in the GFF file`. No alignment had been run. I changed the helper to write a dot for such records and submitted the same job again as 41653727. The second `rd005_sha` job wrote the table of files left on the cluster again, with the new files in it. **[ran]**

### 6.2 The commands

The commands are those of the specification, copied into two job scripts. `provenance/scripts/step0.sbatch` holds step 0. `provenance/scripts/main.sbatch` holds steps A to I, each as a shell function with the commands of its step, and a loop at the end that calls the functions in the order A to I. Both scripts start with the seven lines the specification asks for and then read `provenance/scripts/common.sh`, which sets `C`, `T`, `S4`, `S`, `B`, `R4`, `REP4`, `L`, `GTF`, `PATH`, and `THREADS`. Each function is called as a plain command under `set -euo pipefail`, so a command that fails, and each `exit 1` of the specification, ends the script and no later step runs. No `exit` line was taken out and no command was wrapped. **[ran]**

### 6.3 Deviations from the specification

1. **Two conda environments in place of one.** samtools 1.16.1 and minimap2 2.31 cannot be solved into one bioconda environment, as in run 004, so samtools and bwa are in a second one. Both are on the `PATH`. **[ran]**
2. **Step 0 is its own job, and steps A to I are one job.** The specification leaves the split open. **[ran]**
3. **Lines added to the job scripts that measure and change nothing:** a line that says which step starts and ends with its seconds (`provenance/run-logs/steps.seconds.41648399.txt`), the number of threads, `/usr/bin/time -v` around `retrodetector prepare-annotation` in step B, the seconds of the 16 flank alignments per setting in step E, the seconds of the six tables of step 0, `tee` behind the test run and behind the comparison of the six tables so that what they print is kept, and `git status --porcelain` at the end of each job. A variable `STEPS` names the steps to run and held all nine. **[ran]**
4. **The main job used Dfam's library, and FlyBase's set was added afterwards.** The specification names FlyBase first. Its download server did not serve scripted requests from the cluster on the day of the run, and I did not try to get around that (the records in section 5). So the main job ran with the second choice of the specification. Dfam distributes EMBL and not FASTA, so I wrote `provenance/scripts/dfam_drosophila.py`, which takes every curated record that names the genus *Drosophila* in its taxon or lineage and writes it as FASTA. That is my reading of "the *Drosophila* part of Dfam's curated library". The download and the conversion ran in the login shell with the system Python 3.9.25 and `python -I`, before the main job. After the report was written, Rhyker downloaded the FlyBase file with a browser. Job 41653727 then ran the two library commands of step I again for the three lists, with that file as `TE` and the introns that the main job had written, into `introns/flybase/`. No file of the main job was written over, and both sets of tables are in this report. **[ran]**
5. **`TE` was passed to the job with `--export`,** and is the absolute path of the library. **[ran]**
6. **A fourth job, `rd005_sha`,** computed the sizes, line counts, and checksums of the files that stay on the cluster and of the inputs, after the run. **[ran]**
7. **Tables that the specification does not ask for** are marked "not asked for" where they stand: the places against run 004 place by place (section 12), the flanks by lowercase share and gene group (section 14), each junction in the two passes of `k13_w5` (section 15), and the best element of each intron with the count over the library's records taken together (section 16). The comparison of the library files record by record and the tables that set the two libraries side by side (section 16.1) are not asked for either. They describe files of the run and change none. **[ran]**

8. **Two folders have another name here than in the run directory.** The `.gitignore` of the repository leaves out every folder named `logs`. So `logs/inputs.check.txt` of step A is `stepA/inputs.check.txt` in this directory, and the other logs of the run are under `provenance/run-logs/`. The files themselves are unchanged. **[ran]**

Nothing in the specification could not be run as written. **[ran]**

## 7. Step 0: the code gives the published results on the cluster

The last line of the test run (`provenance/run-logs/step0.pytest.txt`): `412 passed, 3 xfailed in 231.11s (0:03:51)`. No test was skipped. **[ran]**

The lines of the comparison (`step0/table_comparison.txt`): **[ran]**

<!--FILE:work/step0/table_comparison.txt-->

The six tables took 1,376 seconds together in a job with 4 cores. The specification says about twelve minutes on two cores. I did not look for the reason. mappy is 2.31. **[ran]**

## 8. Step A: the inputs of run 004 are the files it reported

`stepA/inputs.check.txt`: **[ran]**

<!--FILE:work/logs/inputs.check.txt-->

## 9. Step B: the annotation, with the exon lengths

What the step printed to standard output: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run002/work/inputs/ncbi_fly/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz: OK
transcripts same
junction table same in its first nine columns
gene_id	transcript_id	junction_index	junction_position	contig	strand	intron_start	intron_end	intron_length	left_exon_length	right_exon_length
```

What `retrodetector prepare-annotation` printed to standard error: **[ran]**

```
Wrote 29234 multi-exon transcripts and 154743 junctions from 17561 genes to ann/fly. Single-exon transcripts (no junction signal): 6123.
Left out 9: exons are on both strands
Transcripts left out: 9 of 35366 (0.0%).
Distinct introns: 60237. With GT-AG, GC-AG, or AT-AC ends: 99.8%. Introns of 10 bp or shorter: 0.
```

`provenance/ann/fly.summary.json` has `"transcripts": 35357`, `"multi_exon_transcripts": 29234`, `"junctions": 154743`, and `"distinct_introns": 60237`, the four numbers the specification expects. **[ran]**

## 10. Step C: junction rows from the kept alignments, with the current script

What the check at the end of the step printed: **[ran]**

```
k11_w3 ref same rows as run 004
   set aside: 664 junctions, 384 rows, unknown: 0
   rows not set aside: {'intron_like': 161769, 'no_intron': 2430, 'other_gap': 1889}
k11_w3 iso1 same rows as run 004
   set aside: 664 junctions, 383 rows, unknown: 0
   rows not set aside: {'intron_like': 169391, 'no_intron': 4167, 'other_gap': 3226}
k11_w3 a4 same rows as run 004
   set aside: 664 junctions, 392 rows, unknown: 0
   rows not set aside: {'intron_like': 172464, 'no_intron': 4257, 'other_gap': 5536}
k11_w3 a4old same rows as run 004
   set aside: 664 junctions, 393 rows, unknown: 0
   rows not set aside: {'intron_like': 161908, 'no_intron': 3972, 'other_gap': 4127}
k13_w5 ref same rows as run 004
   set aside: 664 junctions, 366 rows, unknown: 0
   rows not set aside: {'intron_like': 160990, 'no_intron': 1900, 'other_gap': 1390}
k13_w5 iso1 same rows as run 004
   set aside: 664 junctions, 364 rows, unknown: 0
   rows not set aside: {'intron_like': 164658, 'no_intron': 3680, 'other_gap': 2340}
k13_w5 a4 same rows as run 004
   set aside: 664 junctions, 376 rows, unknown: 0
   rows not set aside: {'intron_like': 161552, 'no_intron': 3807, 'other_gap': 3890}
k13_w5 a4old same rows as run 004
   set aside: 664 junctions, 376 rows, unknown: 0
   rows not set aside: {'intron_like': 161520, 'no_intron': 3410, 'other_gap': 3704}
```

<!--INCLUDE:C-->

The control table and the candidates above come from `docs/dev/run-specs/004/junction_table_summary.py`, which is unchanged and knows nothing of the rule. They count every junction and every row, also those that are set aside. That is why they are the tables of run 004 again (its sections 1, 10.1, 10.3, and 15). **[read]** for what the script does, **[ran]** for the comparison with the archived files

## 11. Step D: the control by exon length, continued

The four tables are in section 1. **[ran]**

<!--INCLUDE:D_more-->

In the ranges from 15 to 24 bases the junctions that are not right come in pairs on the two sides of one short exon: the row at one junction has no intron, and the row at the next has a gap that spans both introns and the exon. The first 10 of each range show it (`cib`, `CG14445`, `AP-1gamma`, `rdgB`, `sw`, `CG9171`). I did not count how many of the 151 and of the 30 are such pairs. **[inferred]** from the examples above

In the range from 30 to 39 bases, 16 of the 22 are junctions of tRNA genes whose transcripts have two exons of 36 and 37 bases, and they have no row at all. **[ran]** for the count. A transcript of 73 bases may be too short for the aligner to place. **[inferred]**, not tested

## 12. Step E: places and what the other assemblies hold, for both seed settings

The counts of run 004 that these tables are set against: its table "Places, `k11_w3`" in section 11.1 and "Places, `k13_w5`" in section 15 for E1, its table G1 in section 12 for E2, G2 for E3, G4 in section 12.2 for E4, and "Places of two seed settings against each other" in section 15 for E6. Where the archived files of run 004 hold the same numbers, the tables below take them from those files, and say so. **[read]**

<!--INCLUDE:E-->

What the tables of this section show. **[ran]** for each point, from the table named

1. The lines that the `places` commands printed are in table E1. The places are those of run 004, one for one. The specification expected another number of places, since rows that are set aside no longer make a place together with rows that count. In these eight tables no row that is set aside overlaps a place of rows that count: every place that names a member that is set aside is itself set aside (the last two columns of the second table E1). **[ran]**
2. With the places unchanged, the states of every place of `k11_w3` are unchanged too (the third table of E1). What the rule changes in the counts is which places count: for `a4` in `ref`, the 64 places that are set aside were 49 `occupied`, 4 `unresolved`, and 11 `unknown`, and none of them `empty` or `with_introns` (E2, all places minus those not set aside). **[ran]**
3. E4, `k11_w3`: 243 places of `a4` are `occupied` in both ISO1 assemblies, 8 `empty` in both, and 28 `with_introns` in both. Three are `with_introns` in `ref` and `occupied` in `iso1`, and five `unresolved` in `ref` and `occupied` in `iso1`. The 8 places that are `empty` in `ref` are all places of `lncRNA:CR46482`, so the table again has 0 places that are `empty` in `ref` outside the five groups of genes, as in run 004. With `k13_w5` there are 7, all of the same gene. **[ran]**
4. E5: none of the three reasons occurs. **[ran]**
5. E6: for each assembly, the comparison of every place gives the numbers of run 004. The comparison of the places that are not set aside has 62 to 64 places fewer on each side and as many fewer shared, and the places that only one setting finds are the same places in both comparisons. So every place that is set aside was a shared place, and taking those places out left no place that counts without its partner in the other setting. **[ran]**

## 13. Step F: each place, by what makes it easy or hard to judge

All four assembly files have lowercase bases, so none of the lowercase tables says `assembly_not_soft_masked`. The lowercase is whatever NCBI or the submitter masked, and the four shares differ (table F1). Nothing was masked in this run. **[ran]** for the shares, **[read]** for what lowercase is

<!--INCLUDE:F-->

What the tables of this section show, for the places of `a4` with `k11_w3`. **[ran]** for each point, from the table named

1. By `places_of_gene`: 1,226 of the 1,616 places that are not set aside belong to a gene with more than 20 places, and 1,212 of them are `unknown` in `ref`. Of the 203 places of a gene with one place, 135 are `occupied`, 30 `with_introns`, 17 `unresolved`, and 21 `unknown`. **[ran]**
2. By `gene_types`: 589 places are `protein_coding` and 295 of them are `unknown` in `ref`. 683 are `lncRNA` and 665 of them are `unknown`. All 340 places of `rRNA_pseudogene` are `unknown`. **[ran]**
3. By `nearest_shared_junction`: 909 places have another place with a shared junction within 10,000 bases, and 895 of them are `unknown`. Of the 315 with none on the contig, 59 are. **[ran]**
4. By lowercase in the flanks, over all 1,680 places: 1,031 of the 1,037 places with half or more are `unknown`, 248 of the 516 between a tenth and a half, and 22 of the 115 under a tenth. **[ran]**
5. The columns made from every member differ from those made from the members that count only through the places that are set aside: no place that is not set aside has another `gene_types` than `gene_types_all_members`, in any of the eight tables. `places_of_gene` differs from `places_of_gene_all_members` for 3 to 6 places per table. **[ran]**

## 14. Step G: why flanks do not lie once in their own assembly

`flank_diagnosis.py` ended without an error in all eight runs, so its answer agrees with `locus_alleles.py` for every flank. **[ran]**

<!--INCLUDE:G-->

What the tables of this section show. **[ran]** for each point, from the table named

1. The four outcomes `own_place_not_among_the_alignments`, `own_alignment_too_short`, `own_alignment_identity_low`, and `own_alignment_clipped` do not occur in any of the eight tables (G1), so there are no examples of them to give. **[ran]**
2. `k11_w3.a4`: 1,860 of 3,348 flanks lie in full at several places. `flanks_by_full_placements` of the file says how many: 81 at two, 201 at three to ten, 652 at 11 to 100, and 926 at more than 100. **[ran]**
3. The flanks of places that are set aside are mostly usable: 116 of 128 are `placed_once`, against 940 of 3,220 for the places that are not set aside (G3). **[ran]**
4. 317 flanks have no alignment at all in the assembly they were cut from. 302 of them belong to places of the two 28S rRNA pseudogenes, and none to a place outside the three groups of non-coding genes (G5). 252 of the 317 have between a tenth and a half of their bases in lowercase, and 62 have nine tenths or more. **[ran]** I did not look for why the aligner writes nothing for them. **[proposed]**: look at what `minimap2` does with one of these flanks before a rule is built on `not_placed_in_source`

## 15. Step H: places whose sequence is in the other assembly without a junction row

The step ran to its end for all eight comparisons. No `original` command ended with an error, and every `original.json` has 0 in `row_between_the_flanks` and in `junctions_set_aside_with_a_row_between_the_flanks`, so there is no line of `original.records.tsv` with that answer to send. **[ran]**

`prepare` takes the places that are not set aside. In run 004, 28 places of `a4` had the reason in `ref`. They still do, 3 of them are set aside now, and 25 were looked at (the third table H1). **[ran]**

The two questions of this step are kept apart below: tables H1 and H2 are about what the alignment to the whole assembly held, and tables H3 and H4 are about another alignment, to the stretch alone. A place in these tables stays `unresolved` in the tables of step E, and nothing there was changed. **[read]** (the specification)

<!--INCLUDE:H-->

What the tables of this section show. **[ran]** for each point, from the table named

1. `original`, places of `a4` in `ref`, `k11_w3` (H1): of 49 junctions, 23 have no record with an aligned base between the flanks, and 14 have a record that holds the junction outside the flanks. For these 37 the records do not say which requirement of the junction script kept a row out, because no record held the junction where the place would lie. For 11 junctions a record on the strand asked for reached the place: for 6 it has aligned bases there and none on one side of the junction, for 3 a flank has fewer than 20 aligned bases, and for 2 the identity of a flank is under 0.6. One junction has a record beside the place. **[ran]**
2. Table H2 has every line of the records table for the five answers that occur: 2, 3, 6, 1, and 20 lines. The 20 lines of `junction_aligned_outside_the_flanks` are 13 records that failed `flank_not_aligned` there and 7 that gave an `intron_like` row there. `exon_not_aligned`, `alignment_on_the_other_strand_only`, and `row_between_the_flanks` have no line. **[ran]**
3. The close-up, places of `a4` in `ref`, `k11_w3` (H3): the close-up alignment shows the junction without its intron where the place would lie for 14 junctions in 5 places. It shows rows elsewhere on the stretch only for 5 junctions in 3 places, and no row for 30 junctions in 17 places. In none of the twelve close-up tables is there a junction with its intron where the place would lie, or a row in another state there. **[ran]**
4. The two answers junction by junction, same comparison (the second table H3): the 14 junctions that the close-up shows without the intron are 3 whose record had too few aligned bases in a flank, 8 whose record held the junction outside the flanks, and 3 with no alignment between the flanks. The 2 junctions with `flank_identity` and the 6 with `junction_not_covered` have no row in the close-up. So for this comparison there is no junction of which one can say "the identity of a flank kept the row out, and the close-up shows the junction". For the table of `k13_w5` there are 2 such junctions, in `a4` at `ref` and again in `a4` at `iso1`, in both passes. **[ran]**
5. `k13_w5`, the two passes (H4): with the seeds of the table, `-k 13 -w 5`, the close-up shows 5 of 48 junctions of `a4` in `ref` without the intron where the place would lie, in 4 of 16 places. With `-k 11 -w 3` it shows 29, in 7 places: the same 5 and 24 that had no row in the first pass. For `a4` in `iso1` it is 2 and 26 of 45. For `ref` in `a4`, one junction that the first pass shows without its intron where the place would lie has rows elsewhere only in the second pass. The two passes are two alignments and are not added up anywhere. **[ran]**

## 16. Step I: the introns that A4 lacks

The two libraries are described in section 5. This section holds the step as the main job ran it, with Dfam's curated *Drosophila* records as `TE`, so every "element" in its tables is a record of Dfam. Section 16.1 holds the tables of the elements again with the set that FlyBase distributes. `TE` was set, so every table of this step was made, for the three lists. The lists are kept apart below: first the 31 places as run 004 listed them (`run004`), then the places of this run for `k11_w3` and for `k13_w5`. **[ran]**

What the check of the aligner printed, with `minimap2` 2.31-r1302: **[ran]**

<!--FILE:work/introns/check.tsv-->

That is `best_target_covered` 0.8000 and `best_target_spanned` 1.0000, with `no` in `covered_90_by_one_target` and `yes` in `spanned_90_by_one_target`, as the specification expects: this `minimap2` writes the whole alignment across the gap with `--no-end-flt`. **[ran]**

<!--INCLUDE:I-->

<!--INCLUDE:I_crosswalk-->

What the tables of this section show. **[ran]** for each point, from the table named

1. The list of run 004 (I1): 31 places, none with a note, 29 of them `yes` in `at_annotated_gene`. The 46 links are 44 `annotated` and 2 `shifted`, none `elsewhere`. **[ran]**
2. The two places that were not at the annotated gene in run 004 are those of the two `shifted` lines. The line of `CG2637` (`NM_001259179.2`, junction 7) holds a row whose stretch is `NT_033779.5:20740301-20748119` on the strand of the gene, where the annotated intron of that junction is `20740299-20748119`: the start differs by 2 bases and the end is the same. The line of `CG1358` (`NM_136457.6`, junction 1) holds `NT_033778.4:7608458-7613608`, where the annotated intron is `7608459-7613608`: the start differs by 1 base. So in both places the row shows the annotated intron of its own junction with one end moved by one or two bases, and not an intron somewhere else. Their `ends` in `introns.tsv` are `GG..CT` and `GC..AG`. **[ran]**
3. The three lists against each other (the crosswalks): all 31 old places are `retained` in both new lists, none is `regrouped` or `lost`. The list of `k13_w5` has one place that is new in the state, `a4:CM090840.1:22381078-22383417`. With `k11_w3` it has seven junctions of two transcripts as members and is `unresolved`. With `k13_w5` it has one, `NM_136285.3:1`, and is `with_introns`. **[ran]**
4. The counts by the columns that say `yes` or `no` (I3), with the Dfam library, for the list of run 004 and the same for `k11_w3`: 16 of 32 introns have `yes` in `covered_90_by_one_target` against the elements, 20 against one other intron, 10 in both, and 6 in neither. `spanned_90_by_one_target` gives the same numbers, so for these introns the widest element spans 90% exactly where the best one covers 90%. For `k13_w5` it is 17, 21, and 6 of 33. **[ran]**
5. What was measured for the introns with `yes`: for example, 90% or more of the bases of 7 introns of the list of run 004 lie opposite bases of the record `Roo_I`, at identities with gaps from 0.9834 to 0.9876, and of 2 opposite `I_DM`, of 2 opposite `G2_DM`, and of one each opposite `DMRT1B`, `DOC`, `ProtoP_A`, `Rover_DM_I`, and `hobo`. The identities of each are in table I2. The intron opposite `hobo` has an identity of 1.0000 over aligned bases and 0.4752 over alignment columns: it is 1,414 bases long, the record is 2,959, and the alignment leaves a long stretch of the record out. **[ran]**
6. The 16 introns with `no` all have an LTR retrotransposon as their best element: the internal record covers 86% to 90% of the intron, and a record that ends in `_LTR` is among the other elements with 10% to 14%. Dfam holds such an element as two records (section 5), so a whole copy cannot have 90% of its bases opposite one record when its two terminal repeats make up more than 10% of it. For `Roo_I` the line falls inside one family: 7 introns are just over 90% and 2 are under. All 32 introns have 90% or more of their bases opposite bases of the library's records taken together. **[ran]** for the counts. That the `no` comes from how Dfam cuts these elements was my reading when I wrote this point, and section 16.1 has since measured it: all 16 have `yes` against a library that holds each element whole. **[ran]**
7. The introns as copies of each other: the 20 with `yes` against one other intron are the 9 whose best element is `Roo_I`, the 8 of `DM412_I`, the 2 of `I_DM`, and one of the 2 of `G2_DM`. The 6 with `no` in both columns each have a best element that no other intron of the list has (`Springer_I`, `Blastopia_I`, `Blood_I`, `Tirant_I`, `MDG1_I`, `Nomad_I`), and each is covered to 99% or more by the library's records together. **[ran]**
8. Whether any of these sequences was inserted in the reference strain, and when, is not shown by this step. **[read]** (the specification)

### 16.1 The elements again, with the set that FlyBase distributes

This part was added after the main job, and it is the proposal with which the first version of this section ended, carried out. Rhyker downloaded `transposon_sequence_set.fa.gz` from FlyBase with a browser. Job 41653727 ran the two commands of the specification that use the library, `minimap2 -c --eqx -x asm20 -P --no-end-flt` against it and `paf_coverage.py`, for the same three FASTA files of introns that the main job wrote. The tables of the introns against each other do not depend on the library and were not made again. **[ran]**

<!--INCLUDE:I_flybase-->

What the tables of this part show. **[ran]** for each point, from the table named

1. The file from FlyBase, uncompressed, is byte for byte `current/transposon_sequence_set.fa` of the public repository `bergmanlab/drosophila-transposons`, which its readme calls version 10.2 of August 2021. So there is one whole-element library to report, not two. The *D. melanogaster* file of the repository holds 127 of its 180 sequences under family names. Only 4 sequences of the set are also records of the Dfam library, letter for letter. **[ran]**
2. The list of run 004, and the same for `k11_w3`: 31 of 32 introns have `yes` in `covered_90_by_one_target` against the FlyBase set, and the same 31 in `spanned_90_by_one_target`. With Dfam it was 16. For `k13_w5` it is 32 of 33. **[ran]**
3. All 16 introns that have `no` against Dfam have `yes` against the FlyBase set. What was measured for them: 98.7% to 100% of their bases lie opposite bases of one record, which is `Dmel\412` for 8, `Dmel\roo` for 2, and `Dmel\springer`, `Dmel\flea`, `Dmel\blood`, `Dmel\Tirant`, `Dmel\mdg1`, and `Dmel\opus` for one each. Their identities are in the table per intron. **[ran]**
4. One intron has `no` against the FlyBase set: `NT_033778.4:14497445-14498557`, 1,113 bases, in `Cpsf160`. 980 of its bases (88.05%) lie opposite bases of `Dmel\1360`, at an identity of 0.9582 over aligned bases. Against Dfam, 99.19% of its bases lie opposite the record `ProtoP_A`. So each of the 32 introns has `yes` against one record of at least one of the two libraries, and none has `no` in all three columns. **[ran]**
5. The identity over alignment columns is well under the identity over aligned bases for a few introns, for example 0.8586 against 0.9966 for one intron opposite `Dmel\roo`, 0.9064 for one opposite `Dmel\412`, and 0.4752 against 1.0000 for the intron opposite `Dmel\hobo`. In those alignments one of the two sequences has a stretch that the other lacks. **[ran]** for the numbers, **[inferred]** for the last sentence
6. Whether any of these sequences was inserted in the reference strain, and when, is not shown by this part either. **[read]** (the specification)

## 17. Step J: resources

<!--INCLUDE:J-->

## 18. Anything surprising

1. **The places did not change.** The specification says of step E: "So the number of places differs from run 004, and that is expected." In all eight tables the number, the identifiers, and every shared column of the places are those of run 004 (section 12). **[ran]** The rule can only change a place when a row that is set aside overlaps a place of rows that count, and in this data that never happens. **[inferred]** from the columns `members_set_aside` and `set_aside`
2. **The junctions that are not right between 30 and 39 bases are mostly tRNA genes** with no row at all (section 11): they are not right for another reason than a short exon next to a longer one. **[ran]** for the count, **[inferred]** for the reading
3. **Flanks that do not align to their own assembly at all:** 317 of 3,348 for `k11_w3.a4`, and 66 to 476 in the other tables (section 14). A flank is a copy of 300 to 500 bases of the assembly, so I expected every flank to have at least one alignment. **[ran]** for the counts, **[inferred]** for the expectation
4. **The count of introns covered to 90% by one element depends on how the library cuts LTR elements:** 16 of 32 with Dfam's records, 31 of 32 with the FlyBase set, where each such element is one record (section 16.1). **[ran]**
5. **Step 0 took 23 minutes for the six tables on four cores,** about twice what the specification says for two cores (section 7). The tables are the same. **[ran]**
6. **Smaller seeds in the close-up find 24 more junctions without their intron** in the places of `a4` for the table of `k13_w5`, and lose one in the places of `ref` (section 15). **[ran]**
7. **The file from FlyBase is version 10.2 of the canonical set.** The readme of the repository it comes from still says that FlyBase stopped at version 9.42 of 2009. The file that Rhyker downloaded on the day of the run is the repository's current file, byte for byte (section 16.1). **[ran]** for the comparison. That it was taken from FlyBase is what Rhyker told me, and I did not see the address. **[read]**

What I did not do: I opened no output of RetroDetector on any sample, compared nothing with run 001 or run 003, changed no threshold or setting, and added no filter. I opened nothing that belongs to the curation of the Bai et al. panel and did not look for it. From the directory of run 004 I read the input files of section 5 and, as models, my own scripts of that run, and I changed nothing there. **[ran]**

## 19. Files

### 19.1 In this directory

| Path | What |
|---|---|
| `005-report.md` | this report |
| `step0/table_comparison.txt` | step 0: the six comparison lines |
| `stepA/inputs.check.txt` | step A |
| `rows/*.summary.json`, `summary/*.summary.json`, `summary/*.ref.control.tsv` | step C |
| `control/` | step D: the six files |
| `places/*.places.tsv`, `places/k11_w3_vs_k13_w5.*`, `alleles/SETTING/*.alleles.tsv` and `*.summary.json` | step E |
| `strata/*.strata.json`, `strata/*.strata.tsv` | step F |
| `diagnosis/*.flanks.json`, `diagnosis/k11_w3.a4.flanks.tsv` | step G |
| `recheck/*.targets.tsv`, `*.original.tsv`, `*.original.records.tsv`, `*.original.json`, `*.recheck.tsv`, `*.recheck.junctions.tsv`, `*.recheck.json` | step H |
| `introns/*.introns.tsv`, `*.links.tsv`, `*.places.tsv`, `*.introns.json`, `*.each_other.tsv`, `*.elements.tsv`, `*.crosswalk.tsv`, `*.crosswalk.json`, `library.txt`, `check.tsv` | step I |
| `introns/library.records.tsv` | not asked for: the 387 records of the Dfam library, with name, accession, length, and taxon |
| `introns/flybase/*.elements.tsv`, `introns/flybase/library.txt`, `introns/flybase/library.records.tsv` | step I again with the set that FlyBase distributes (section 16.1): the three tables of the elements, the record of the library, and its 180 records with their names |
| `left-on-cluster.tsv` | path, bytes, lines, and SHA-256 of every file left on cluster storage |
| `files.sha256` | SHA-256 of every other file in this directory |
| `provenance/scripts/` | the job scripts, the conversion script of the library, and the scripts that made this report and this directory |
| `provenance/slurm/` | standard output and standard error of the four jobs |
| `provenance/run-logs/` | the logs of the run: test output, seconds, `/usr/bin/time` files, what the `places` commands printed, input checksums |
| `provenance/environment/` | versions and package lists |
| `provenance/ann/` | `fly.summary.json` and `fly.skipped.tsv` of step B |
| `provenance/recheck/` | what each `prepare` command of step H printed |
| `provenance/report/` | the template of this report and the generated tables |

No file of the list of deliverables is over 5 MB, so none was skipped. No FASTA, BAM, SAM, or PAF file and no table of junction rows is in this directory. **[ran]** (the script that assembled the directory checks both)

### 19.2 Left on cluster storage

<!--LEFT_COUNT--> stay under `/scratch/rranallo-benavidez/retrodetector-work/run005/work`: the annotation files of step B, the junction rows and the tables per junction of step C, the FASTA files of the flanks and the SAM files of step E, the FASTA files and the close-up junction rows of step H, the FASTA and PAF files of step I, the two libraries of elements with the files they were made from, the files fetched from the repository `bergmanlab/drosophila-transposons`, and the six tables of step 0. The same table is `left-on-cluster.tsv`. Scratch on this cluster is purged of files that have not been read for 30 days. **[ran]** for the table, **[read]** for the purge

<!--LEFT_TABLE-->
