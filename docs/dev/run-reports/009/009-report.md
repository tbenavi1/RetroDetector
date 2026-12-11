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

**1. How many supporting records still pass, and what stops the others.** Of the 673,272 rows of the window of 10, 569,358 pass with a window of 25 (84.6%), 547,337 with 50 (81.3%), and 521,123 with 100 (77.4%). As records, 438,797, 423,699, and 410,692 of 532,079. **Too little of the record on one side stops more rows than inserted bases do, at every window:** 80,971 rows do not cover the window of 25 and 22,943 cover it and are over the allowance; at 50 they are 92,174 and 33,761; at 100, 108,056 and 44,093. Of the rows over the allowance, 14,238, 19,049, and 24,268 have a single insertion of 20 bases or more, and at a window of 50 15,795 of those 19,049 lie 10 to 29 bases from the junction (section 6). **[ran]**

The molecules fall much more than the rows: 60,986 supporting molecules with the window of 10, 24,783 with 25, 20,317 with 50, and 17,471 with 100. Before the genome stage, 1,501 junctions meet the minimum with the window of 10, and 651, 552, and 455 with the wider windows (section 5). **[ran]**

**2. Which of the 1,501 junctions keep their call.** After the genome stage with a probe of 50, the window of 10 calls 767 junctions, as run 006 did, and the package's rule calls 621 with a window of 25, 549 with 50, and 455 with 100. "Span alone" calls 711, 677, and 622. By class, for the windows of 10, 25, 50, and 100 with the package's rule: **[ran]**

- Reads align elsewhere (574 junctions): 574, 494, 440, 365. With span alone at 25, 50, and 100: 540, 508, 465. **[ran]**
- Reads mostly hold the intron, kept by run 006 (133 junctions): 133, 75, 61, 50. With span alone at 25, 50, and 100: 111, 109, 107. **[ran]**
- Reads mostly hold the intron, dropped by run 006 (734 junctions): 0, 0, 0, 0. With span alone at 25, 50, and 100: 0, 0, 0. **[ran]**
- Reads lack the intron at the gene (45 junctions): 45, 45, 43, 35. With span alone at 25, 50, and 100: 45, 45, 37. **[ran]**
- Conflicting (10 junctions): 10, 2, 2, 2. With span alone at 25, 50, and 100: 10, 10, 10. **[ran]**
- No majority (4 junctions): 4, 4, 2, 2. With span alone at 25, 50, and 100: 4, 4, 2. **[ran]**
- Unclear (1 junction): 1, 1, 1, 1. With span alone at 25, 50, and 100: 1, 1, 1. **[ran]**

So the junctions whose reads lack the intron at the gene keep their call up to a window of 50 but for two (45, 45, 43, then 35 at 100), the 734 that run 006 dropped stay dropped, and the largest losses are among the junctions whose reads align elsewhere and those whose reads mostly hold the intron and which run 006 kept. Neither class is truth, and a junction that loses its call is not thereby shown to be wrong (section 8). **[ran]**

**3. The window of 10 beside the panel of Bai et al.: the published result, exactly.** All 16 checks of `same_panel_result.py` hold. 16 of 65 verified entries have the parent detected, and 41 of 146 of their junctions are called, as expected. The summary has 52 called junctions of 185, as published. **No wider window was scored on the panel, and I looked into no entry of it** (section 9). **[ran]**

**4. The twelve readings of the draw.** All twelve pass with the window of 10. 4 pass with 25, 3 with 50, and 3 with 100. **The prediction for the window of 50 holds in its counts:** 6 records cover the window and are over the allowance (readings 2, 4, 5, 6, 8, 9), 3 do not cover it (readings 1, 3, 10), and 3 pass (readings 7, 11, 12). I do not have the prediction record by record, so I can only set the counts beside it (section 10). **[ran]**


## 2. Code, tools, and environment

- Commit `e5cf68599d2745fb683695e56e61a11bb2acdc85` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run009/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, after the main job, and after the added job (`tracked changes: []` below, and the two `*checkout-status*` files of `provenance/run-logs/` are empty). **[ran]**
- A fresh environment as in run 006: `conda create --override-channels -c conda-forge python=3.12 pip`, then `python -m pip install -e ".[dev]"` in the checkout. Python 3.12.16, `retrodetector 0.2.0.dev0`. **[ran]**
- `samtools` 1.16.1 with htslib 1.21 in an environment of its own, as in run 006 (`conda create --override-channels -c conda-forge -c bioconda samtools=1.16.1`). **[ran]**
- GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package lists of the two environments are in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

```
commit: e5cf68599d2745fb683695e56e61a11bb2acdc85
tracked changes: []
python: Python 3.12.16
pip: pip 26.3.1 from /scratch/rranallo-benavidez/retrodetector-work/run009/env/lib/python3.12/site-packages/pip (python 3.12)
retrodetector: retrodetector 0.2.0.dev0
samtools: samtools 1.16.1 Using htslib 1.21 
time: time (GNU Time) 1.9
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 3. Commands and jobs

The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run009/work`, which was new. The names are those of the specification's table of inputs; `provenance/scripts/common.sh` sets them. The job scripts are in `provenance/scripts/`, and their output in `provenance/slurm/`. **[ran]**

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`). The memory of each command by `/usr/bin/time` is in section 11: **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41707323 | `rd009_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 4 | 16G | 2026-12-11T10:44:59 | 00:04:11 | COMPLETED, 0:0 | 2618232K | `g-c-1-4-35` |
| 41707324 | `rd009_main` | `provenance/scripts/main.sbatch`: the checksum checks, steps A to F, and the files that stay | 4 | 64G | 2026-12-11T10:50:00 | 00:29:11 | COMPLETED, 0:0 | 8840M | `g-c-1-6-24` |
| 41708067 | `rd009_aligned` | `provenance/scripts/aligned.sbatch`: the addition to step C | 1 | 4G | 2026-12-11T11:20:30 | 00:00:09 | COMPLETED, 0:0 | 132532K | `g-c-1-4-20` |


The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

```
setup=41707323
main=41707324 (checks, steps A to F, and the files that stay)
aligned=41708067 (an addition to step C: the aligned bases of the rows that pass, in bins)
```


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

The inputs on scratch, each against the manifest that lists it (`provenance/run-logs/check.tx_bam.txt`, `check.run003_work.txt`, `check.run006_work.txt`; the digests asked for are in `not-copied.expected.sha256` and `left-on-cluster.expected.sha256`): **[ran]**

| Name | File | Bytes | SHA-256 asked for | Manifest | `sha256sum -c` |
|---|---|---:|---|---|---|
| `TX_BAM` | `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam` | 645,151,447 | `f7393ad535a7488c7ea5c1953cd96d22656c4605135c374cb97d17c2c022bc04` | `provenance/counts/merged_bams.sha256` of run report 001 | OK |
| `J` | `/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv` | 13,391,317 | `4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a` | `not-copied.tsv` of run report 003 | OK |
| `OLD_SUPPORT` | `/scratch/rranallo-benavidez/retrodetector-work/run003/work/replay/ont_run001/ont_run001.junction_support.tsv` | 220,337 | `0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd` | `not-copied.tsv` of run report 003 | OK |
| `BASE` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv` | 110,496,888 | `3f36a76f3e7f015497bc0a12198e1e9566d7aaeed0dec8a480c63b707acd5eaa` | `left-on-cluster.tsv` of run report 006 | OK |
| `BASE_SUPPORT` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_support.tsv` | 226,764 | `8afe5694b367c24fd3a98543a71bc51a9ec6ab2c0e86b87f615eb183b75075a5` | `left-on-cluster.tsv` of run report 006 | OK |
| `GENOME` | `/scratch/rranallo-benavidez/retrodetector-work/run006/work/genome/supporting.sam` | 3,147,288,483 | `d60c3f20da9d762a556f764c2354ec6e4f8c75a4b045e73a2f4a41e2b642fe92` | `left-on-cluster.tsv` of run report 006 | OK |

The two reports in the checkout against their own `files.sha256` (`provenance/run-logs/check.reports.txt`; every line of `check.report006.txt` and `check.report007.txt` ends with `OK`): **[ran]**

```
report 006: 128 files listed, 128 hold, 128 files in the folder but files.sha256
report 007: 176 files listed, 176 hold, 176 files in the folder but files.sha256
```


## 5. Steps A and B: the evidence stage with each window

`provenance/run-logs/A.comparison.txt`, what the two `cmp` commands of step A gave: **[ran]**

```
evidence/w10/w10.junction_evidence.tsv is /scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv, byte for byte
evidence/w10/w10.junction_support.tsv is /scratch/rranallo-benavidez/retrodetector-work/run006/work/evidence/ont_run001/ont_run001.junction_support.tsv, byte for byte
```


From the four summaries (`evidence/wN/wN.junction_evidence.summary.json`): **[ran]**

|  | Window of 10 | Window of 25 | Window of 50 | Window of 100 |
|---|---:|---:|---:|---:|
| `junction_overhang` | 10 | 25 | 50 | 100 |
| `max_insertions` | 10 | 10 | 10 | 10 |
| Alignment records read | 16,783,462 | 16,783,462 | 16,783,462 | 16,783,462 |
| Supporting records | 532,079 | 438,797 | 423,699 | 410,692 |
| Rows of the evidence table | 673,272 | 569,358 | 547,337 | 521,123 |
| Supporting molecules | 60,986 | 24,783 | 20,317 | 17,471 |
| Junctions with support | 3,196 | 843 | 694 | 565 |
| **Junctions that meet the minimum of 10** | 1,501 | 651 | 552 | 455 |
| Transcripts with such a junction | 1,158 | 374 | 300 | 259 |
| Genes with such a junction | 462 | 165 | 134 | 114 |

The same as a share of the window of 10: **[ran]**

|  | Window of 25 | Window of 50 | Window of 100 |
|---|---:|---:|---:|
| Supporting records | 82.5% | 79.6% | 77.2% |
| Rows of the evidence table | 84.6% | 81.3% | 77.4% |
| Supporting molecules | 40.6% | 33.3% | 28.6% |
| Junctions with support | 26.4% | 21.7% | 17.7% |
| **Junctions that meet the minimum of 10** | 43.4% | 36.8% | 30.3% |
| Transcripts with such a junction | 32.3% | 25.9% | 22.4% |
| Genes with such a junction | 35.7% | 29.0% | 24.7% |

The four support tables (`evidence/wN/wN.junction_support.tsv`) have one line for each junction with support: 3,196 lines for the window of 10, 843 lines for the window of 25, 694 lines for the window of 50, 565 lines for the window of 100. **[ran]**

The supporting records by the kind of record (`supporting_records_by_origin`): window of 10: 531,461 secondary, 618 supplementary; window of 25: 438,200 secondary, 597 supplementary; window of 50: 423,113 secondary, 586 supplementary; window of 100: 410,117 secondary, 575 supplementary. **[ran]**


The four summaries and the four support tables are in `evidence/`, whole. **[ran]**

## 6. Step C: every supporting record, with each window

`windows/records.summary.json`, whole. It holds the check of the script against the package, for each window: **[ran]**

```
{
  "evidence": "evidence/w10/w10.junction_evidence.tsv",
  "overhangs": [
    10,
    25,
    50,
    100
  ],
  "max_insertions": 10,
  "alignment_records": 16783462,
  "rows": 673272,
  "records_with_a_row": 532079,
  "same_rows_as_the_package": {
    "10": {
      "table": "evidence/w10/w10.junction_evidence.tsv",
      "rows_of_the_table": 673272,
      "rows_twice_in_the_table": 0,
      "rows_that_pass_here": 673272,
      "only_in_the_table": 0,
      "only_here": 0,
      "rows_with_other_inserted_or_aligned_bases": 0,
      "same": true
    },
    "25": {
      "table": "evidence/w25/w25.junction_evidence.tsv",
      "rows_of_the_table": 569358,
      "rows_twice_in_the_table": 0,
      "rows_that_pass_here": 569358,
      "only_in_the_table": 0,
      "only_here": 0,
      "rows_with_other_inserted_or_aligned_bases": 0,
      "same": true
    },
    "50": {
      "table": "evidence/w50/w50.junction_evidence.tsv",
      "rows_of_the_table": 547337,
      "rows_twice_in_the_table": 0,
      "rows_that_pass_here": 547337,
      "only_in_the_table": 0,
      "only_here": 0,
      "rows_with_other_inserted_or_aligned_bases": 0,
      "same": true
    },
    "100": {
      "table": "evidence/w100/w100.junction_evidence.tsv",
      "rows_of_the_table": 521123,
      "rows_twice_in_the_table": 0,
      "rows_that_pass_here": 521123,
      "only_in_the_table": 0,
      "only_here": 0,
      "rows_with_other_inserted_or_aligned_bases": 0,
      "same": true
    }
  },
  "readings_of_the_draw": 12
}
```

`windows/records.summary.tsv`, whole: **[ran]**

| `overhang` | `rows` | `with_span` | `with_span_over_the_allowance` | `pass` | `without_span_over_the_allowance` | `with_an_insertion_of_20_or_more` |
|---|---:|---:|---:|---:|---:|---:|
| `10` | 673,272 | 673,272 | 0 | 673,272 | 0 | 0 |
| `25` | 673,272 | 592,301 | 22,943 | 569,358 | 1 | 14,238 |
| `50` | 673,272 | 581,098 | 33,761 | 547,337 | 199 | 19,063 |
| `100` | 673,272 | 565,216 | 44,093 | 521,123 | 2,236 | 25,544 |

The tabulations that the specification asks for (`windows/records.tabulation.tsv`, made by `provenance/scripts/window_tabulate.py` from `windows/records.rows.tsv`). The script stops if its counts of the rows that cover, are over the allowance, and pass are not those of `records.summary.tsv`, and it did not stop. **[ran]**

What stops a row, for each window: **[ran]**

| Window | Rows of the window of 10 | Cover the window | Share | Do not cover it | Cover it and are over the allowance | Share of those that cover | Cover it and pass | Share of all rows |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 25 | 673,272 | 592,301 | 88.0% | 80,971 | 22,943 | 3.9% | 569,358 | 84.6% |
| 50 | 673,272 | 581,098 | 86.3% | 92,174 | 33,761 | 5.8% | 547,337 | 81.3% |
| 100 | 673,272 | 565,216 | 84.0% | 108,056 | 44,093 | 7.8% | 521,123 | 77.4% |

Of the rows that cover the window and are over the allowance, those with a single insertion of 20 bases or more in the window: **[ran]**

| Window | Cover it and are over the allowance | With a single insertion of 20 bases or more | Share | Without one: smaller insertions add up to more than 10 |
|---|---:|---:|---:|---:|
| 25 | 22,943 | 14,238 | 62.1% | 8,705 |
| 50 | 33,761 | 19,049 | 56.4% | 14,712 |
| 100 | 44,093 | 24,268 | 55.0% | 19,825 |

The distance of that insertion from the junction, as the absolute value of `largest_insertion_offset`, in steps of 10 bases (`windows/records.distance_of_the_largest_insertion.tsv`). The largest insertion is the longest in the window, and the first of them when two are as long: **[ran]**

| Bases from the junction | Window of 25 | Window of 50 | Window of 100 |
|---|---:|---:|---:|
| 0 to 9 | 0 | 0 | 0 |
| 10 to 19 | 9,445 | 9,441 | 8,878 |
| 20 to 29 | 4,793 | 6,354 | 6,319 |
| 30 to 39 | . | 2,259 | 2,238 |
| 40 to 49 | . | 995 | 870 |
| 50 to 59 | . | . | 621 |
| 60 to 69 | . | . | 455 |
| 70 to 79 | . | . | 1,892 |
| 80 to 89 | . | . | 1,267 |
| 90 to 99 | . | . | 1,728 |
| all | 14,238 | 19,049 | 24,268 |

No row has such an insertion nearer than 10 bases, which follows from the window of 10: a row of that window has at most 10 inserted bases within 10 bases of the junction. At a window of 25, 14,238 of 14,238 lie 10 to 29 bases from the junction; at a window of 50, 15,795 of 19,049 lie 10 to 29 bases from the junction; at a window of 100, 15,197 of 24,268 lie 10 to 29 bases from the junction. **[ran]**

Of the rows that cover the window and pass, those with fewer aligned bases than the window on a side (`aligned_left`, `aligned_right`): **[ran]**

| Window | Cover it and pass | Fewer aligned bases than the window on a side | Share | On the left only | On the right only | On both sides |
|---|---:|---:|---:|---:|---:|---:|
| 25 | 569,358 | 464,141 | 81.5% | 162,575 | 21,211 | 280,355 |
| 50 | 547,337 | 467,785 | 85.5% | 156,461 | 23,105 | 288,219 |
| 100 | 521,123 | 467,903 | 89.8% | 145,790 | 22,441 | 299,672 |

**An addition, which the specification does not ask for.** "Fewer than the window" is one missing base for some rows and the whole side for others, so I counted the rows that pass by the side with fewer aligned bases (`windows/records.aligned_bases.tsv`, made by `provenance/scripts/window_aligned.py` in job 41708067, from `windows/records.rows.tsv`). The window of 10 is in it too, since the same holds for the default. All rows that pass: **[ran]**

| Window | Rows that pass | The whole window aligned on both sides | Fewer on a side, and half of the window or more | Fewer than half, and at least one | No aligned base on a side | Share | No aligned base on either side | Share |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| 10 | 673,272 | 176,868 | 109,098 | 151,858 | 235,448 | 35.0% | 174,299 | 25.9% |
| 25 | 569,358 | 105,217 | 104,267 | 156,473 | 203,401 | 35.7% | 86,265 | 15.2% |
| 50 | 547,337 | 79,552 | 197,498 | 73,931 | 196,356 | 35.9% | 40,894 | 7.5% |
| 100 | 521,123 | 53,220 | 211,024 | 144,320 | 112,559 | 21.6% | 4,924 | 0.9% |

The rows without an aligned base on a side, by what runs 003 and 006 said of the junction of the row (the same file, whole in the folder). The last group is the rows of junctions that run 003 did not call: **[ran]**

| Junctions | Window of 10: rows without an aligned base on a side, of the rows that pass | Window of 25: rows without an aligned base on a side, of the rows that pass | Window of 50: rows without an aligned base on a side, of the rows that pass | Window of 100: rows without an aligned base on a side, of the rows that pass |
|---|---:|---:|---:|---:|
| Reads align elsewhere | 214,463 of 480,100 | 187,674 of 457,448 | 184,944 of 443,122 | 102,346 of 423,932 |
| Reads mostly hold the intron, kept by run 006 | 12,099 of 39,131 | 7,122 of 31,749 | 5,063 of 29,385 | 4,616 of 27,724 |
| Reads mostly hold the intron, dropped by run 006 | 0 of 72,888 | 0 of 3,249 | 0 of 175 | 0 of 9 |
| Reads lack the intron at the gene | 4,757 of 9,795 | 4,594 of 9,785 | 4,594 of 9,570 | 4,588 of 8,655 |
| Conflicting | 180 of 856 | 180 of 524 | 180 of 508 | 160 of 398 |
| No majority | 3,866 of 66,804 | 3,755 of 66,243 | 1,511 of 64,317 | 801 of 60,205 |
| Unclear | 3 of 79 | 3 of 79 | 3 of 79 | 3 of 79 |
| Junction not called by run 003 | 80 of 3,619 | 73 of 281 | 61 of 181 | 45 of 121 |


Two columns of `records.summary.tsv` count rows that the tabulations above do not. `without_span_over_the_allowance` is the rows that do not cover the window and whose partial window is over the allowance: they are among "do not cover it" above. `with_an_insertion_of_20_or_more` counts every row with such an insertion in the window, whether it covers the window or not, so it is a little higher than the count among the rows that cover the window and are over the allowance (19,063 against 19,049 at a window of 50). **[read]** (the head of `window_records.py`)

## 7. Step D: the genome stage on each table

`provenance/run-logs/D.comparison.txt`, what the `cmp` of the window of 10 gave. `genome/cli.w10.differs.txt` does not exist: **[ran]**

```
genome/cli.w10/cli.w10.genome_support.tsv is /scratch/rranallo-benavidez/retrodetector-work/run009/RetroDetector/docs/dev/run-reports/006/genome/ont_run001.probe50.genome_support.tsv, byte for byte
```

From the seven summaries (`genome/NAME/NAME.genome_evidence.summary.json`). Every one has `probe` 50, `slack` 10, `min_support` 10, and `max_insertions` 10: that is so. **[ran]**

|  | `cli.w10` | `cli.w25` | `cli.w50` | `cli.w100` | `span_only.w25` | `span_only.w50` | `span_only.w100` |
|---|---:|---:|---:|---:|---:|---:|---:|
| Rows of the evidence table | 673,272 | 569,358 | 547,337 | 521,123 | 592,301 | 581,098 | 565,216 |
| Molecules | 60,986 | 24,783 | 20,317 | 17,471 | 29,861 | 27,185 | 24,734 |
| Genome records used | 69,643 | 29,194 | 24,295 | 20,712 | 35,875 | 32,920 | 29,730 |
| Junctions that meet the minimum before the stage | 1,501 | 651 | 552 | 455 | 764 | 705 | 647 |
| **Junctions that meet the minimum after it** | 767 | 621 | 549 | 455 | 711 | 677 | 622 |
| Junctions that no longer meet it | 734 | 30 | 3 | 0 | 53 | 28 | 25 |
| Junctions that meet it on resolved molecules | 739 | 603 | 535 | 442 | 691 | 659 | 604 |
| Genes with such a junction before the stage | 462 | 165 | 134 | 114 | 227 | 207 | 190 |
| **Genes with such a junction after it** | 219 | 148 | 132 | 114 | 199 | 192 | 177 |
| Introns of genes with support before the stage | 1,413 | 384 | 296 | 240 | 581 | 527 | 490 |
| Introns of genes that meet the minimum before the stage | 627 | 276 | 230 | 188 | 347 | 318 | 291 |
| **Introns of genes that meet the minimum after it** | 351 | 258 | 227 | 188 | 317 | 301 | 277 |
| Introns that meet it on resolved molecules | 330 | 244 | 216 | 178 | 301 | 286 | 262 |
| Introns that meet it with no junction that does | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| Introns that do not meet it with a junction that does | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| **Genes that meet the minimum by an intron** | 219 | 148 | 132 | 114 | 199 | 192 | 177 |

Where `max_insertions` came from (`max_insertions_from`): `cli.w10`: evidence summary; `cli.w25`: evidence summary; `cli.w50`: evidence summary; `cli.w100`: evidence summary; `span_only.w25`: given; `span_only.w50`: given; `span_only.w100`: given. **[ran]**

The pairs of a molecule and a junction by category (`molecule_junctions_by_category`). A pair of `parent_with_intron` does not count as support: **[ran]**

| Category | `cli.w10` | `cli.w25` | `cli.w50` | `cli.w100` | `span_only.w25` | `span_only.w50` | `span_only.w100` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `elsewhere` | 120,153 | 103,733 | 90,169 | 74,922 | 112,250 | 105,808 | 96,333 |
| `parent_without_intron` | 3,316 | 3,316 | 3,118 | 2,255 | 3,316 | 3,316 | 2,455 |
| `unclear` | 1,835 | 1,190 | 866 | 851 | 1,597 | 1,455 | 1,447 |
| `not_aligned` | 2,480 | 1,578 | 1,304 | 1,244 | 1,686 | 1,415 | 1,359 |
| `parent_with_intron` | 77,621 | 4,441 | 1,154 | 978 | 7,178 | 4,029 | 3,846 |

The rows by category (`rows_by_category`): **[ran]**

| Category | `cli.w10` | `cli.w25` | `cli.w50` | `cli.w100` | `span_only.w25` | `span_only.w50` | `span_only.w100` |
|---|---:|---:|---:|---:|---:|---:|---:|
| `elsewhere` | 511,789 | 485,926 | 468,629 | 445,155 | 503,359 | 496,124 | 482,295 |
| `parent_without_intron` | 4,335 | 4,335 | 4,137 | 3,274 | 4,335 | 4,335 | 3,474 |
| `unclear` | 43,966 | 41,529 | 40,883 | 39,920 | 43,613 | 43,214 | 42,630 |
| `not_aligned` | 26,589 | 25,335 | 24,786 | 24,138 | 25,705 | 25,308 | 24,949 |
| `parent_with_intron` | 86,593 | 12,233 | 8,902 | 8,636 | 15,289 | 12,117 | 11,868 |


The seven support tables, the seven tables of the introns of genes, and the seven summaries are in `genome/`, whole. The seven row tables stay on the cluster (section 14). **[ran]**

## 8. Step E: which junctions keep their call

`compare/windows.by_class.tsv`, set out with the classes of run 003 and what run 006 kept in columns of their own. Each cell is the junctions that are called, which is to say that meet the minimum of 10 after the genome stage. The first line is how many junctions the column has: **[ran]**

| Table | Reads align elsewhere | Reads mostly hold the intron, kept by run 006 | Reads mostly hold the intron, dropped by run 006 | Reads lack the intron at the gene | Conflicting | No majority | Unclear | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Junctions that run 003 called | 574 | 133 | 734 | 45 | 10 | 4 | 1 | 1,501 |
| `cli:10`, the package's rule, window of 10 | 574 | 133 | 0 | 45 | 10 | 4 | 1 | 767 |
| `cli:25`, the package's rule, window of 25 | 494 | 75 | 0 | 45 | 2 | 4 | 1 | 621 |
| `cli:50`, the package's rule, window of 50 | 440 | 61 | 0 | 43 | 2 | 2 | 1 | 549 |
| `cli:100`, the package's rule, window of 100 | 365 | 50 | 0 | 35 | 2 | 2 | 1 | 455 |
| `span_only:25`, span alone, window of 25 | 540 | 111 | 0 | 45 | 10 | 4 | 1 | 711 |
| `span_only:50`, span alone, window of 50 | 508 | 109 | 0 | 45 | 10 | 4 | 1 | 677 |
| `span_only:100`, span alone, window of 100 | 465 | 107 | 0 | 37 | 10 | 2 | 1 | 622 |

The seven columns of classes are 1,501 junctions together, and the column `All` has 1,501. **[ran]**

The same as the genes with a called junction. A gene with junctions of two classes is in two columns, so the columns do not add up to the last: **[ran]**

| Table | Reads align elsewhere | Reads mostly hold the intron, kept by run 006 | Reads mostly hold the intron, dropped by run 006 | Reads lack the intron at the gene | Conflicting | No majority | Unclear | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Genes of the junctions that run 003 called | 130 | 69 | 254 | 21 | 6 | 2 | 1 | 462 |
| `cli:10` | 130 | 69 | 0 | 21 | 6 | 2 | 1 | 219 |
| `cli:25` | 103 | 27 | 0 | 21 | 2 | 2 | 1 | 148 |
| `cli:50` | 96 | 19 | 0 | 20 | 2 | 1 | 1 | 132 |
| `cli:100` | 84 | 15 | 0 | 17 | 2 | 1 | 1 | 114 |
| `span_only:25` | 124 | 54 | 0 | 21 | 6 | 2 | 1 | 199 |
| `span_only:50` | 118 | 53 | 0 | 21 | 6 | 2 | 1 | 192 |
| `span_only:100` | 109 | 51 | 0 | 18 | 6 | 1 | 1 | 177 |

The junctions that keep their call as a share of those that the window of 10 calls after the genome stage, which is what run 006 kept: **[ran]**

| Table | Reads align elsewhere | Reads mostly hold the intron, kept by run 006 | Reads mostly hold the intron, dropped by run 006 | Reads lack the intron at the gene | Conflicting | No majority | Unclear | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `cli:25` | 494 of 574 (86.1%) | 75 of 133 (56.4%) | 0 of 0 | 45 of 45 (100.0%) | 2 of 10 (20.0%) | 4 of 4 (100.0%) | 1 of 1 (100.0%) | 621 of 767 (81.0%) |
| `cli:50` | 440 of 574 (76.7%) | 61 of 133 (45.9%) | 0 of 0 | 43 of 45 (95.6%) | 2 of 10 (20.0%) | 2 of 4 (50.0%) | 1 of 1 (100.0%) | 549 of 767 (71.6%) |
| `cli:100` | 365 of 574 (63.6%) | 50 of 133 (37.6%) | 0 of 0 | 35 of 45 (77.8%) | 2 of 10 (20.0%) | 2 of 4 (50.0%) | 1 of 1 (100.0%) | 455 of 767 (59.3%) |
| `span_only:25` | 540 of 574 (94.1%) | 111 of 133 (83.5%) | 0 of 0 | 45 of 45 (100.0%) | 10 of 10 (100.0%) | 4 of 4 (100.0%) | 1 of 1 (100.0%) | 711 of 767 (92.7%) |
| `span_only:50` | 508 of 574 (88.5%) | 109 of 133 (82.0%) | 0 of 0 | 45 of 45 (100.0%) | 10 of 10 (100.0%) | 4 of 4 (100.0%) | 1 of 1 (100.0%) | 677 of 767 (88.3%) |
| `span_only:100` | 465 of 574 (81.0%) | 107 of 133 (80.5%) | 0 of 0 | 37 of 45 (82.2%) | 10 of 10 (100.0%) | 2 of 4 (50.0%) | 1 of 1 (100.0%) | 622 of 767 (81.1%) |

**An addition: the same before the genome stage.** The junctions that meet the minimum in the support table of the evidence stage alone (`evidence/wN/wN.junction_support.tsv`), by the same classes. It shows what the wider window takes away on its own, before the genome stage is asked. Every junction that a wider window calls is one of the 1,501: **[ran]**

| Table | Reads align elsewhere | Reads mostly hold the intron, kept by run 006 | Reads mostly hold the intron, dropped by run 006 | Reads lack the intron at the gene | Conflicting | No majority | Unclear | All |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Evidence stage alone, window of 10 | 574 | 133 | 734 | 45 | 10 | 4 | 1 | 1,501 |
| Evidence stage alone, window of 25 | 494 | 75 | 30 | 45 | 2 | 4 | 1 | 651 |
| Evidence stage alone, window of 50 | 440 | 61 | 3 | 43 | 2 | 2 | 1 | 552 |
| Evidence stage alone, window of 100 | 365 | 50 | 0 | 35 | 2 | 2 | 1 | 455 |

And what the genome stage then takes from each (`junctions_no_longer_meeting_min_support` of the summaries of step D): window of 10: 734 of 1,501; window of 25: 30 of 651; window of 50: 3 of 552; window of 100: 0 of 455. **[ran]**

What each of the two tests takes, for each window: the junctions that the window of 10 calls and "span alone" does not, and those that "span alone" calls and the package's rule does not: **[ran]**

| Window | Called with the window of 10 | Called with span alone | Lost by covering the window | Called with the package's rule | Lost by the inserted bases as well | Called by the package's rule and not by span alone |
|---|---:|---:|---:|---:|---:|---:|
| 25 | 767 | 711 | 56 | 621 | 90 | 0 |
| 50 | 767 | 677 | 90 | 549 | 128 | 0 |
| 100 | 767 | 622 | 145 | 455 | 167 | 0 |

The supporting molecules of the 1,501 junctions, added up (`compare/windows.junctions.tsv`, the columns `supporting_molecules_NAME`). A molecule that supports two junctions is counted twice: **[ran]**

| Table | Supporting molecules, added up over the junctions | Junctions with none | Junctions called |
|---|---:|---:|---:|
| `cli:10` | 126,901 | 580 | 767 |
| `cli:25` | 109,618 | 837 | 621 |
| `cli:50` | 95,296 | 908 | 549 |
| `cli:100` | 79,159 | 1,011 | 455 |
| `span_only:25` | 118,378 | 772 | 711 |
| `span_only:50` | 111,527 | 811 | 677 |
| `span_only:100` | 101,172 | 860 | 622 |

`compare/windows.by_class.tsv`, whole: **[ran]**

| `majority_in_run_003` | `kept_by_run_006` | `junctions` | `genes` | `called_cli:10` | `genes_called_cli:10` | `called_cli:25` | `genes_called_cli:25` | `called_cli:50` | `genes_called_cli:50` | `called_cli:100` | `genes_called_cli:100` | `called_span_only:25` | `genes_called_span_only:25` | `called_span_only:50` | `genes_called_span_only:50` | `called_span_only:100` | `genes_called_span_only:100` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `conflicting` | `yes` | 10 | 6 | 10 | 6 | 2 | 2 | 2 | 2 | 2 | 2 | 10 | 6 | 10 | 6 | 10 | 6 |
| `conflicting` | `all` | 10 | 6 | 10 | 6 | 2 | 2 | 2 | 2 | 2 | 2 | 10 | 6 | 10 | 6 | 10 | 6 |
| `intron_deleted` | `yes` | 45 | 21 | 45 | 21 | 45 | 21 | 43 | 20 | 35 | 17 | 45 | 21 | 45 | 21 | 37 | 18 |
| `intron_deleted` | `all` | 45 | 21 | 45 | 21 | 45 | 21 | 43 | 20 | 35 | 17 | 45 | 21 | 45 | 21 | 37 | 18 |
| `intron_present` | `no` | 734 | 254 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `intron_present` | `yes` | 133 | 69 | 133 | 69 | 75 | 27 | 61 | 19 | 50 | 15 | 111 | 54 | 109 | 53 | 107 | 51 |
| `intron_present` | `all` | 867 | 315 | 133 | 69 | 75 | 27 | 61 | 19 | 50 | 15 | 111 | 54 | 109 | 53 | 107 | 51 |
| `mapped_elsewhere` | `yes` | 574 | 130 | 574 | 130 | 494 | 103 | 440 | 96 | 365 | 84 | 540 | 124 | 508 | 118 | 465 | 109 |
| `mapped_elsewhere` | `all` | 574 | 130 | 574 | 130 | 494 | 103 | 440 | 96 | 365 | 84 | 540 | 124 | 508 | 118 | 465 | 109 |
| `none` | `yes` | 4 | 2 | 4 | 2 | 4 | 2 | 2 | 1 | 2 | 1 | 4 | 2 | 4 | 2 | 2 | 1 |
| `none` | `all` | 4 | 2 | 4 | 2 | 4 | 2 | 2 | 1 | 2 | 1 | 4 | 2 | 4 | 2 | 2 | 1 |
| `unclear` | `yes` | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `unclear` | `all` | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| `all` | `all` | 1,501 | 462 | 767 | 219 | 621 | 148 | 549 | 132 | 455 | 114 | 711 | 199 | 677 | 192 | 622 | 177 |

`compare/windows.junctions.tsv` has 1,501 lines, one for each junction, and is in the folder whole. **[ran]**

The introns of genes and the genes that meet the minimum with each table, from the summaries of step D: **[ran]**

| Table | Junctions that meet the minimum | Introns of genes that meet it (`introns_meeting_min_support`) | Genes with a junction that meets it (`genes_meeting_min_support`) | Genes that meet it by an intron (`genes_meeting_min_support_by_an_intron`) |
|---|---:|---:|---:|---:|
| `cli:10`, the package's rule, window of 10 | 767 | 351 | 219 | 219 |
| `cli:25`, the package's rule, window of 25 | 621 | 258 | 148 | 148 |
| `cli:50`, the package's rule, window of 50 | 549 | 227 | 132 | 132 |
| `cli:100`, the package's rule, window of 100 | 455 | 188 | 114 | 114 |
| `span_only:25`, span alone, window of 25 | 711 | 317 | 199 | 199 |
| `span_only:50`, span alone, window of 50 | 677 | 301 | 192 | 192 |
| `span_only:100`, span alone, window of 100 | 622 | 277 | 177 | 177 |


## 9. Step F: the window of 10 beside the panel of Bai et al.

`bai_panel_match.py support` was run once in this run, on the support table of the window of 10. No table of a wider window was given to it, by a job or by me, and I opened neither table of entries to read it. The comparison is the script's. **[ran]**

`panel/evidence.w10.check.json`, whole: **[ran]**

```
{
  "published": "/scratch/rranallo-benavidez/retrodetector-work/run009/RetroDetector/docs/dev/run-reports/007/panel/detector.run003.summary.json",
  "made": "panel/evidence.w10.summary.json",
  "checks": {
    "rule": true,
    "rule_version": true,
    "mode": true,
    "tolerance": true,
    "panel_digest": true,
    "entries": true,
    "entries_by_outcome": true,
    "retrocopy_junctions": true,
    "parent_detected": true,
    "junction_table_sha256": true,
    "support_sha256_is_the_one_given": true,
    "every_other_field_of_the_summary": true,
    "the_entries_table_whole": true,
    "the_junctions_table_whole": true,
    "every_entry": true,
    "every_junction": true
  },
  "verified_entries": 65,
  "verified_entries_with_parent_detected": 16,
  "verified_junctions_that_show_the_copy": 146,
  "of_those_called": 41,
  "same": true
}
```

16 of 16 checks hold, and `same` is `true`. **[ran]**

The result, from the check and from `panel/evidence.w10.summary.json`, beside what run 007 published (`docs/dev/run-reports/007/panel/detector.run003.summary.json`): **[ran]**

|  | This run, window of 10 | Run 007, as published |
|---|---:|---:|
| Verified entries | 65 | 65 |
| Verified entries with the parent detected | 16 | 16 |
| Junctions of verified entries that show the copy | 146 | (by grouping the table) |
| Of those, called | 41 | (by grouping the table) |
| Retrocopy junctions of all entries | 185 | 185 |
| Of those, called | 52 | 52 |
| Ambiguous entries with the parent detected | 3 | 3 |
| SHA-256 of the support table that was scored | `8afe5694b367c24f…` | `0edcd690d6a08259…` |

`panel/evidence.w10.summary.json`, whole: **[ran]**

```
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "support",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "support": "8afe5694b367c24fd3a98543a71bc51a9ec6ab2c0e86b87f615eb183b75075a5",
    "junction_table": "4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a"
  },
  "entries": 97,
  "entries_by_outcome": {
    "verified": 65,
    "ambiguous": 13,
    "intron_present": 0,
    "not_assessable": 19
  },
  "entries_with_mixed_junction_evidence": [
    "36"
  ],
  "the_table_tells_resolved_support": false,
  "the_table_tells_support_before_the_genome_evidence": false,
  "retrocopy_junctions": {
    "all": 185,
    "called": 52,
    "support_below_the_minimum": 2,
    "no_support": 131,
    "intron_not_in_the_junction_table": 0
  },
  "parent_detected": {
    "verified": {
      "no": 49,
      "yes": 16
    },
    "ambiguous": {
      "no": 10,
      "yes": 3
    },
    "intron_present": {},
    "not_assessable": {
      ".": 19
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no": 46,
      "yes": 16
    }
  }
}
```


The table of entries and the table of junctions that step F wrote are in `panel/` too. They are the files that run 007 published, byte for byte (the checks `the_entries_table_whole` and `the_junctions_table_whole`). **[ran]**

## 10. Step G: the twelve readings of the draw

The twelve readings in the order of the draw (`windows/records.draw.tsv`, whole in the folder). "Covers" is `span`. The longest insertion is given as its length and its place: after the transcript base that many bases behind the junction, negative before it. The category is that of the draw, from run 006: **[ran]**

| Reading | Gene, junction | Record | Category in the draw | 10: covers | inserted | longest | passes | 25: covers | inserted | longest | passes | 50: covers | inserted | longest | passes | 100: covers | inserted | longest | passes |
|---:|---|---:|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | `CG12047`, 6 | 2,871,904 | `elsewhere` | yes | 0 | . | **yes** | no | 0 | . | no | no | 0 | . | no | no | 0 | . | no |
| 2 | `CG14205`, 7 | 4,608,370 | `elsewhere` | yes | 5 | 4 at 6 | **yes** | yes | 59 | 51 at -14 | no | yes | 59 | 51 at -14 | no | yes | 61 | 51 at -14 | no |
| 3 | `CG7333`, 2 | 14,920,919 | `elsewhere` | yes | 0 | . | **yes** | yes | 0 | . | **yes** | no | 0 | . | no | no | 0 | . | no |
| 4 | `CG5887`, 3 | 14,265,484 | `elsewhere` | yes | 5 | 2 at -6 | **yes** | yes | 120 | 115 at 18 | no | yes | 120 | 115 at 18 | no | yes | 127 | 115 at 18 | no |
| 5 | `CG10842`, 6 | 8,820,521 | `elsewhere` | yes | 0 | . | **yes** | yes | 57 | 48 at 18 | no | yes | 57 | 48 at 18 | no | yes | 57 | 48 at 18 | no |
| 6 | `CG2060`, 5 | 8,623,951 | `elsewhere` | yes | 1 | 1 at -6 | **yes** | yes | 54 | 53 at -10 | no | yes | 54 | 53 at -10 | no | yes | 54 | 53 at -10 | no |
| 7 | `CG33196`, 15 | 5,499,056 | `elsewhere` | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 0 | . | **yes** |
| 8 | `CG13794`, 5 | 5,918,342 | `elsewhere` | yes | 4 | 2 at 0 | **yes** | yes | 54 | 40 at 20 | no | yes | 58 | 40 at 20 | no | yes | 58 | 40 at 20 | no |
| 9 | `CG12519`, 1 | 12,697,189 | `elsewhere` | yes | 7 | 4 at 7 | **yes** | yes | 16 | 4 at 7 | no | yes | 30 | 9 at 25 | no | no | 31 | 9 at 25 | no |
| 10 | `CG13063`, 1 | 12,315,407 | `elsewhere` | yes | 0 | . | **yes** | no | 0 | . | no | no | 0 | . | no | no | 2 | 1 at 58 | no |
| 11 | `CG40196`, 2 | 7,861,881 | `parent_without_intron` | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 0 | . | **yes** |
| 12 | `CG40196`, 1 | 7,855,182 | `parent_without_intron` | yes | 0 | . | **yes** | yes | 0 | . | **yes** | yes | 1 | 1 at -28 | **yes** | yes | 1 | 1 at -28 | **yes** |

The transcript bases that the record covers and the read bases that are aligned to them, on the left and on the right of the junction (`covered_left`/`covered_right` and `aligned_left`/`aligned_right`): **[ran]**

| Reading | Gene, junction | Window of 10 | Window of 25 | Window of 50 | Window of 100 |
|---:|---|---|---|---|---|
| 1 | `CG12047`, 6 | 10/10 covered, 10/10 aligned | 25/23 covered, 25/23 aligned | 50/23 covered, 50/23 aligned | 100/23 covered, 100/23 aligned |
| 2 | `CG14205`, 7 | 10/10 covered, 10/8 aligned | 25/25 covered, 25/23 aligned | 50/50 covered, 50/48 aligned | 100/100 covered, 98/98 aligned |
| 3 | `CG7333`, 2 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 32/50 covered, 32/50 aligned | 32/100 covered, 32/100 aligned |
| 4 | `CG5887`, 3 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/50 aligned | 100/100 covered, 100/93 aligned |
| 5 | `CG10842`, 6 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/49 aligned | 100/100 covered, 100/98 aligned |
| 6 | `CG2060`, 5 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/50 aligned | 100/100 covered, 100/100 aligned |
| 7 | `CG33196`, 15 | 10/10 covered, 0/0 aligned | 25/25 covered, 0/0 aligned | 50/50 covered, 0/0 aligned | 100/100 covered, 0/36 aligned |
| 8 | `CG13794`, 5 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/49 aligned | 100/100 covered, 100/99 aligned |
| 9 | `CG12519`, 1 | 10/10 covered, 10/10 aligned | 25/25 covered, 25/25 aligned | 50/50 covered, 50/48 aligned | 64/100 covered, 60/96 aligned |
| 10 | `CG13063`, 1 | 10/10 covered, 10/10 aligned | 12/25 covered, 12/25 aligned | 12/50 covered, 12/50 aligned | 12/100 covered, 12/100 aligned |
| 11 | `CG40196`, 2 | 10/10 covered, 5/10 aligned | 25/25 covered, 20/25 aligned | 50/50 covered, 45/50 aligned | 100/100 covered, 95/100 aligned |
| 12 | `CG40196`, 1 | 10/10 covered, 9/5 aligned | 25/25 covered, 23/20 aligned | 50/50 covered, 48/45 aligned | 100/100 covered, 98/95 aligned |

The same by window, with the numbers of the readings: **[ran]**

| Window | Pass | Cover the window and are over the allowance | Do not cover the window |
|---|---|---|---|
| 10 | 12: 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12 | 0: none | 0: none |
| 25 | 4: 3, 7, 11, 12 | 6: 2, 4, 5, 6, 8, 9 | 2: 1, 10 |
| 50 | 3: 7, 11, 12 | 6: 2, 4, 5, 6, 8, 9 | 3: 1, 3, 10 |
| 100 | 3: 7, 11, 12 | 5: 2, 4, 5, 6, 8 | 4: 1, 3, 9, 10 |


**The prediction and what came out.** The specification gives the review agent's prediction for the window of 50 as counts: six of the twelve records over the allowance, and three more that do not cover the window. At a window of 50, six records cover the window and are over the allowance (readings 2, 4, 5, 6, 8, and 9), three do not cover it (readings 1, 3, and 10), and three pass (readings 7, 11, and 12). The counts are those of the prediction. The prediction is not in the repository record by record, so I cannot say for each record whether it is the one that was meant. **[ran]**

What the records show beyond the counts: **[ran]**

- **[ran]** Readings 2, 4, 5, 6, and 8 each have one insertion of 40 to 115 read bases, 10 to 20 transcript bases from the junction (51 at -14, 115 at 18, 48 at 18, 53 at -10, and 40 at 20). These are the five that the specification describes. Each is over the allowance from the window of 25 on.
- **[ran]** Reading 9 has no long insertion. Its insertions are of at most 9 bases and add up to 16 at a window of 25 and to 30 at 50, and at 100 its record no longer covers the window.
- **[ran]** Readings 1 and 10 fall out at 25, because the record ends 23 and 12 bases from the junction. Reading 3 falls out at 50, because the record covers 32 bases on the left.
- **[ran]** Reading 7 passes at every window, and its record has no aligned base within 50 bases of the junction on either side: a deletion or a skip of the record covers the whole window. Its category in the draw is `elsewhere` (section 13, point 3).
- **[ran]** Readings 11 and 12 are the two of `parent_without_intron`, and both pass at every window.

## 11. Resources

**The maximum resident set size of step C** (`window_records.py`) was 4,394,916 kB, which is 4.19 GB, in 1:44.04 of wall time (`provenance/time/C.window_records.time`). The specification says to ask for 24 GB; the job had 64 GB. **[ran]**


Every `retrodetector`, `samtools`, and `python` command, from the records of `/usr/bin/time -v` (`provenance/time/`): **[ran]**

| Step | Command | Record | Wall time (h:mm:ss or m:ss) | Maximum resident set size, kB | GB | Exit status |
|---|---|---|---:|---:|---:|---:|
| A | `samtools view -h $TX_BAM`, step A | `A.samtools_view.time` | 5:41.97 | 12,772 | 0.01 | 0 |
| A | `retrodetector junction-evidence`, window of 10 | `A.junction_evidence.time` | 5:42.04 | 83,264 | 0.08 | 0 |
| B | `samtools view -h $TX_BAM`, step B, window of 25 | `B.samtools_view.w25.time` | 5:46.08 | 12,672 | 0.01 | 0 |
| B | `retrodetector junction-evidence --junction-overhang 25` | `B.junction_evidence.w25.time` | 5:46.13 | 67,132 | 0.06 | 0 |
| B | `samtools view -h $TX_BAM`, step B, window of 50 | `B.samtools_view.w50.time` | 5:42.08 | 12,824 | 0.01 | 0 |
| B | `retrodetector junction-evidence --junction-overhang 50` | `B.junction_evidence.w50.time` | 5:42.15 | 68,828 | 0.07 | 0 |
| B | `samtools view -h $TX_BAM`, step B, window of 100 | `B.samtools_view.w100.time` | 5:43.05 | 12,672 | 0.01 | 0 |
| B | `retrodetector junction-evidence --junction-overhang 100` | `B.junction_evidence.w100.time` | 5:43.10 | 62,208 | 0.06 | 0 |
| C | `samtools view -h $TX_BAM`, step C | `C.samtools_view.time` | 1:12.96 | 12,672 | 0.01 | 0 |
| C | **`python $S/window_records.py`** | `C.window_records.time` | 1:44.04 | 4,394,916 | 4.19 | 0 |
| C | `python window_tabulate.py` (the tabulations) | `C.window_tabulate.time` | 0:06.34 | 10,368 | 0.01 | 0 |
| C | `python window_aligned.py` (the addition, job 41708067) | `C.window_aligned.time` | 0:08.41 | 10,752 | 0.01 | 0 |
| D | `retrodetector genome-evidence`, `cli.w10` | `D.genome_evidence.cli.w10.time` | 0:47.15 | 3,225,752 | 3.08 | 0 |
| D | `retrodetector genome-evidence`, `cli.w25` | `D.genome_evidence.cli.w25.time` | 0:34.42 | 2,479,432 | 2.36 | 0 |
| D | `retrodetector genome-evidence`, `span_only.w25` | `D.genome_evidence.span_only.w25.time` | 0:36.13 | 2,606,828 | 2.49 | 0 |
| D | `retrodetector genome-evidence`, `cli.w50` | `D.genome_evidence.cli.w50.time` | 0:31.04 | 2,350,160 | 2.24 | 0 |
| D | `retrodetector genome-evidence`, `span_only.w50` | `D.genome_evidence.span_only.w50.time` | 0:34.63 | 2,537,852 | 2.42 | 0 |
| D | `retrodetector genome-evidence`, `cli.w100` | `D.genome_evidence.cli.w100.time` | 0:30.55 | 2,212,264 | 2.11 | 0 |
| D | `retrodetector genome-evidence`, `span_only.w100` | `D.genome_evidence.span_only.w100.time` | 0:33.42 | 2,451,168 | 2.34 | 0 |
| E | `python $S/by_window.py` | `E.by_window.time` | 0:00.11 | 24,576 | 0.02 | 0 |
| F | `python $T/bai_panel_match.py support` | `F.bai_panel_match.time` | 0:00.74 | 155,428 | 0.15 | 0 |
| F | `python $S/same_panel_result.py` | `F.same_panel_result.time` | 0:00.07 | 13,824 | 0.01 | 0 |

The seconds of each step of the main job (`provenance/run-logs/main.seconds.41707324.txt`): **[ran]**

```
step checks: 12 seconds
step A: 342 seconds
step B: 1032 seconds
step C: 111 seconds
step D: 249 seconds
step E: 0 seconds
step F: 1 seconds
step left: 2 seconds
```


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

The files that stay on the cluster, 15 files, 1,638,080,277 bytes, under `/scratch/rranallo-benavidez/retrodetector-work/run009/work/` (`left-on-cluster.tsv`): the four evidence tables, `windows/records.rows.tsv`, the three `span_only` tables, and the seven row tables of the genome stage. **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/evidence/w10/w10.junction_evidence.tsv` | 110,496,888 | 673,273 | `3f36a76f3e7f015497bc0a12198e1e9566d7aaeed0dec8a480c63b707acd5eaa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/evidence/w25/w25.junction_evidence.tsv` | 93,694,300 | 569,359 | `d1c11b45a7f2053f0e30e1ef25e7f00dde925b2638cb9d9a397e8d2f62f1ed53` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/evidence/w50/w50.junction_evidence.tsv` | 90,197,199 | 547,338 | `69abaf20743bd661176e46dab21a2d95306bc97226111bf862cbe28d14b9fd42` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/evidence/w100/w100.junction_evidence.tsv` | 86,303,401 | 521,124 | `6d0b9a5699a91392c5c8169e85c3c36b549ee5ea6faa8083f67c8f7d0e019ea3` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/windows/records.rows.tsv` | 121,231,222 | 673,273 | `6d87c682b9bbbaf2098f1ef77ada401292446477e69b4705f8c58c581bb6df2f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/windows/records.span_only.w25.junction_evidence.tsv` | 97,171,012 | 592,302 | `02210048995378314367c92d1c262a5076965a8224464a5f71f3a8bd9aaaa405` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/windows/records.span_only.w50.junction_evidence.tsv` | 95,337,755 | 581,099 | `21ee031c54f7bfeb34ae0abaf74eee56f5f439798708a4866ba07c3a0636f8ec` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/windows/records.span_only.w100.junction_evidence.tsv` | 92,742,388 | 565,217 | `8b0bf995cd700e1ae2f7df20942ca831bf61ebd4b32b2a2fe6b643d1ebd718ab` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv` | 142,109,840 | 673,273 | `1411a6b6f5599948fa864ed52dc792cad58ce14cc1149275836a0f43e3a4abb0` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w25/cli.w25.genome_evidence.tsv` | 119,532,956 | 569,359 | `2bb52a974b761a96ac6b4ec4c50b5f7be924de533e268e1d99eb5cee6681f423` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w50/cli.w50.genome_evidence.tsv` | 114,871,400 | 547,338 | `53728c853364d2fedb75cb9db8035e7893217b693981ca1cfcab40b514469d7d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/cli.w100/cli.w100.genome_evidence.tsv` | 109,345,452 | 521,124 | `57f2caa5e6ac463ec9991952a9626c32cf72a8575fe6c5bcd5d20981484430df` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/span_only.w25/span_only.w25.genome_evidence.tsv` | 124,378,793 | 592,302 | `fc26115ef0f56c764d0a7a40f86328d4be70946e026020e1be3ef02d98bd3d2d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/span_only.w50/span_only.w50.genome_evidence.tsv` | 122,010,292 | 581,099 | `7a5e40450706530a0f58fd99dab934c19d080e840562efb683f074e1c63c8114` |
| `/scratch/rranallo-benavidez/retrodetector-work/run009/work/genome/span_only.w100/span_only.w100.genome_evidence.tsv` | 118,657,379 | 565,217 | `05d59c64f8398f439600af70fefc63e1d7e8e109aebc056ef960b7f03e07c74f` |


Scratch is purged of files that are older than 30 days, on Fridays. If nothing is done, these files go on or after Friday 15 January 2027. The inputs of this run are as old or older: the files of runs 001 and 003 go on or after Friday 8 January 2027, and those of run 006 on or after Friday 15 January 2027. **[read]** (the cluster's policy, as I know it from earlier runs)
