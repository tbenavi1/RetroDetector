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

```
commit: f0255b45516376c279d43e4085a55defdcf254f9
tracked changes: []
python: Python 3.12.16
pip: pip 26.3.1 from /scratch/rranallo-benavidez/retrodetector-work/run007/env/lib/python3.12/site-packages/pip (python 3.12)
retrodetector: retrodetector 0.2.0.dev0
mappy: 2.31
minimap2: 2.31-r1302
samtools: samtools 1.16.1 Using htslib 1.21 
bwa: Version: 0.7.17-r1188
pytest: pytest 9.2.0
time: time (GNU Time) 1.9
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```


## 4. Inputs and their checksum checks

Step A checked the twelve files of run 004 against `left-on-cluster.tsv` of run report 004, and the four other inputs against the digests that the specification gives. **[ran]**

`logs/inputs.check.txt`: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.ref.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.ref.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/iso1.fa same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.iso1.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.iso1.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/a4.fa same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.a4.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.a4.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/a4old.fa same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.a4old.bam same
/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.a4old.bam same
```


`logs/inputs.check2.txt`: **[ran]**

```
/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run003/work/replay/ont_run001/ont_run001.junction_support.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv: OK
/scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/run-reports/001/result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.retrogenes.final.results.tsv: OK
```


The sixteen inputs, with their sizes. The digests were taken again by the checksum job after the run, and they are those of step A. **[ran]**

| Input | Bytes | SHA-256 | Checked against |
|---|---:|---|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa` | 145,657,746 | `4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.ref.bam` | 13,786,528 | `7d4f852ca201b51a97e677b11f6d46bb97a9c94a8b03dbfda57c6a5dfedcb3a6` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.ref.bam` | 6,765,444 | `d6a1def9a2606411937decb1df7d44d4f82847b663b179e8838bd72cd532cf20` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/iso1.fa` | 170,685,809 | `082d0fd6b2b8304c38a1e9d13b0edde2b637a4c97c2baf78d1da95252fc0e8c1` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.iso1.bam` | 16,771,278 | `501c69bdbf91016a8f06259502cd2ca8330c06a6bbc95856f48aac5784a6bf07` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.iso1.bam` | 9,822,278 | `426ec502ff650cdae6273c54122b5d66f611972b7e160ef514855367a5d73af3` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/a4.fa` | 172,393,178 | `e2eda9c91c02b765190d066ba24fd68e761003df2991324cff6e936f97c27a38` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.a4.bam` | 17,797,298 | `eb06c42c2297ed8d03a882a421ff66d528ffc8f4cde41c2172dd65d68f622298` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.a4.bam` | 10,806,383 | `9db96c913398a3b20381d068b7cb0684fc2ec367d68f2c2ad5a2175b6c362c75` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/a4old.fa` | 145,940,863 | `34e801a5d6e7eb8f111f38d755350f832fed56fbe4d0275d3615e53c564d417a` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k11_w3.a4old.bam` | 14,621,394 | `2682144fcc9b1d28c62c992240675d0c942b626d2922da100a6790f87cbf1601` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run004/work/aln/k13_w5.a4old.bam` | 9,736,109 | `f6149017defba02bb4b21defe4e8d056f78ac62c4fb603615761ec81b9e3c69c` | left-on-cluster.tsv of run report 004 |
| `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | 11,729,494 | `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` | the specification, and left-on-cluster.tsv of run report 005 |
| `/scratch/rranallo-benavidez/retrodetector-work/run003/work/replay/ont_run001/ont_run001.junction_support.tsv` | 220,337 | `0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd` | the specification (not-copied.tsv of run report 003) |
| `/scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv` | 13,391,317 | `4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a` | the specification (not-copied.tsv of run report 003) |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/run-reports/001/result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.retrogenes.final.results.tsv` | 17,657 | `39682980353f7f49a5622caa950221fed5b1726c57e5bb13855362c3ad98a04b` | the specification (result-files.sha256 of run report 001) |


The panel is read from the checkout. The test suite of step 0 checks each of its files against the list that the curator froze, and the matching script checks it again each time it runs. The digest of the panel's `SHA256SUMS` is in section 11. **[read]**

## 5. Commands, Slurm jobs, and deviations

### 5.1 Jobs

From `sacct` (`provenance/sacct.tsv` and `provenance/sacct.maxrss.tsv`): **[ran]**

| Job | Name | Script | Cores | Memory asked | Start | Wall time | State, exit code | `MaxRSS` of the batch step | Node |
|---|---|---|---:|---:|---|---:|---|---:|---|
| 41688247 | `rd007_setup` | `provenance/scripts/setup.sbatch`: the two environments and the versions | 4 | 16G | 2026-12-10T16:03:24 | 00:05:43 | COMPLETED, 0:0 | 3201760K | `g-c-1-4-10` |
| 41688357 | `rd007_main` | `provenance/scripts/main.sbatch`: never started (section 5.3, deviation 2) | 0 | 64G | None | 00:00:00 | CANCELLED by the user, 0:0 | . | `None assigned` |
| 41689442 | `rd007_main` | `provenance/scripts/main.sbatch`: steps 0 to E | 4 | 16G | 2026-12-10T16:42:43 | 00:17:09 | COMPLETED, 0:0 | 3721372K | `g-h-1-9-07` |
| 41690233 | `rd007_panel` | `provenance/scripts/panel.sbatch`: steps F, G, and H | 4 | 16G | 2026-12-10T17:01:52 | 00:00:09 | COMPLETED, 0:0 | 867596K | `g-c-1-7-30` |
| 41690282 | `rd007_sha` | `provenance/scripts/checksums.sbatch`: the files that stay on the cluster | 4 | 8G | 2026-12-10T17:05:54 | 00:00:07 | COMPLETED, 0:0 | 1976348K | `g-c-1-4-32` |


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

Rows per setting and assembly, from `rows/SETTING.NAME.summary.json`. Where a number differs from run 005, that of run 005 follows in brackets (the archived `rows/SETTING.NAME.summary.json` of run report 005, its table "Rows per setting and assembly" in section 10).

| Setting | Assembly | Records | Alignments | Rows | `intron_like` | `no_intron` | `other_gap` | Junctions set aside | Set aside `unknown` | Rows set aside | Not set aside: `intron_like` | Not set aside: `no_intron` | Not set aside: `other_gap` | `short_exon` and `short_terminal_exon` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|
| `k11_w3` | `ref` | 122,155 | 122,139 | 166,472 | 161,915 | 2,558 | 1,999 | 892 (664) | 0 | 664 (384) | 161,568 (161,769) | 2,390 (2,430) | 1,850 (1,889) | 22 and 20 (20 and 20) |
| `k11_w3` | `iso1` | 161,276 | 161,259 | 177,167 | 169,538 | 4,294 | 3,335 | 892 (664) | 0 | 655 (383) | 169,190 (169,391) | 4,131 (4,167) | 3,191 (3,226) | 22 and 20 (20 and 20) |
| `k11_w3` | `a4` | 160,612 | 160,598 | 182,649 | 172,609 | 4,388 | 5,652 | 892 (664) | 0 | 656 (392) | 172,264 (172,464) | 4,225 (4,257) | 5,504 (5,536) | 22 and 20 (20 and 20) |
| `k11_w3` | `a4old` | 122,207 | 122,177 | 170,400 | 162,052 | 4,104 | 4,244 | 892 (664) | 0 | 657 (393) | 161,708 (161,908) | 3,940 (3,972) | 4,095 (4,127) | 22 and 20 (20 and 20) |
| `k13_w5` | `ref` | 73,958 | 73,942 | 164,646 | 161,118 | 2,028 | 1,500 | 892 (664) | 0 | 646 (366) | 160,789 (160,990) | 1,860 (1,900) | 1,351 (1,390) | 22 and 20 (20 and 20) |
| `k13_w5` | `iso1` | 105,847 | 105,830 | 171,042 | 164,786 | 3,807 | 2,449 | 892 (664) | 0 | 636 (364) | 164,457 (164,658) | 3,644 (3,680) | 2,305 (2,340) | 22 and 20 (20 and 20) |
| `k13_w5` | `a4` | 109,000 | 108,986 | 169,625 | 161,679 | 3,939 | 4,007 | 892 (664) | 0 | 640 (376) | 161,352 (161,552) | 3,775 (3,807) | 3,858 (3,890) | 22 and 20 (20 and 20) |
| `k13_w5` | `a4old` | 97,331 | 97,301 | 169,010 | 161,647 | 3,542 | 3,821 | 892 (664) | 0 | 640 (376) | 161,320 (161,520) | 3,378 (3,410) | 3,672 (3,704) | 22 and 20 (20 and 20) |

Rows that are set aside, by state: `rows_by_state` minus `rows_by_state_not_set_aside`, with run 005 in brackets where it differs.

| Setting | Assembly | Rows set aside | `intron_like` | `no_intron` | `other_gap` | Junctions with a `no_intron` row, not set aside |
|---|---|---:|---:|---:|---:|---:|
| `k11_w3` | `ref` | 664 (384) | 347 (146) | 168 (128) | 149 (110) | 1,133 (1,148) |
| `k11_w3` | `iso1` | 655 (383) | 348 (147) | 163 (127) | 144 (109) | 1,150 (1,165) |
| `k11_w3` | `a4` | 656 (392) | 345 (145) | 163 (131) | 148 (116) | 1,211 (1,226) |
| `k11_w3` | `a4old` | 657 (393) | 344 (144) | 164 (132) | 149 (117) | 1,198 (1,213) |
| `k13_w5` | `ref` | 646 (366) | 329 (128) | 168 (128) | 149 (110) | 744 (759) |
| `k13_w5` | `iso1` | 636 (364) | 329 (128) | 163 (127) | 144 (109) | 772 (787) |
| `k13_w5` | `a4` | 640 (376) | 327 (127) | 164 (132) | 149 (117) | 846 (861) |
| `k13_w5` | `a4old` | 640 (376) | 327 (127) | 164 (132) | 149 (117) | 833 (848) |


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

`control/k11_w3.ref.tsv`, whole:

```
# made by docs/dev/benchmarks/short_exon_rules.py
# k11_w3.ref.per_junction.tsv	sha256 0b88984e17d74b1bcc4b03bba20c47e2cac847e194e0f8b3ee40f783c0ebbdca
# k11_w3.ref.control.tsv	sha256 8e2e5ce8bc58838325fd9df5880ecb88b9e085e101553af818894692088eb835
# k11_w3.ref.junctions.tsv	sha256 75b8d2d30ba0b82b285011dbe2cbb375655c00f11c26d0c9ff8b1dc0dcc4e508
short_exon	short_terminal_exon	junctions	uninformative	set_aside_unknown	set_aside_junctions	set_aside_not_right	set_aside_no_intron_at_gene	set_aside_any_no_intron_at_gene	counted_junctions	counted_not_right	counted_no_intron_at_gene	counted_any_no_intron_at_gene
22	20	154743	0	0	892	558	129	129	153851	93	10	23
```

The line for 22 and 20 of the committed `docs/dev/benchmarks/short_exon_rules/k11_w3.ref.tsv`:

```
22	20	154743	0	0	892	558	129	129	153851	93	10	23
```

`control/k13_w5.ref.tsv`, whole:

```
# made by docs/dev/benchmarks/short_exon_rules.py
# k13_w5.ref.per_junction.tsv	sha256 da0d4fb7ced504f29836a9473e3a779966d7479814e6c0c3400f7aacb98cc925
# k13_w5.ref.control.tsv	sha256 659eea8af094f1275baef76f213546a76216cf40c143817fc04277a175d3be97
# k13_w5.ref.junctions.tsv	sha256 2f77a939bf063681fcd201debde8607f4d04d26054d179363476068518e96929
short_exon	short_terminal_exon	junctions	uninformative	set_aside_unknown	set_aside_junctions	set_aside_not_right	set_aside_no_intron_at_gene	set_aside_any_no_intron_at_gene	counted_junctions	counted_not_right	counted_no_intron_at_gene	counted_any_no_intron_at_gene
22	20	154743	0	0	892	576	129	129	153851	81	9	15
```

The line for 22 and 20 of the committed `docs/dev/benchmarks/short_exon_rules/k13_w5.ref.tsv`:

```
22	20	154743	0	0	892	576	129	129	153851	81	9	15
```


## 10. Step D: places and what the other assemblies hold

The commands are those of run 005, step E, on the new rows. Each number is set beside that of run 005. The tables of run report 005 are named in each heading. **[ran]**

What the tables show, in short: **[ran]**

- **[ran]** Every table of places has the same places as in run 005, by `place_id`. The number of flanks written is unchanged with them.
- **[ran]** 14 to 16 more places are set aside per table of places, and no place that was set aside in run 005 is counted now.
- **[ran]** Over the 24 comparisons, no place has another `state` and none another `reason` than in the archived tables of run 005. `set_aside` differs on 177 lines for each setting. The counts over all places are therefore those of run 005, and so are the reasons.
- **[ran]** Among the places that are not set aside, `occupied` is 8 fewer than in run 005 in each of the 24 comparisons, and `unknown` is 6 fewer in 12 of them, 7 fewer in 6, and 8 fewer in 6. `empty`, `with_introns`, and `unresolved` are the same numbers in all 24.
- **[ran]** The specification expected fewer places that count than in run 005 and offered no number. There are 14 to 16 fewer per table.

#### D1. Places, places set aside, and flanks written (`logs/SETTING.NAME.places.txt`), beside run 005 (its table E1, from the archived `places/SETTING.NAME.places.tsv`)

| Setting | Assembly | Places | Run 005: places | Same `place_id` in both | In one only | Set aside | Run 005: set aside | Set aside now and not in run 005 | Set aside in run 005 and not now | Not set aside | Run 005: not set aside | Flanks written |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `ref` | 953 | 953 | 953 | 0 | 79 | 63 | 16 | 0 | 874 | 890 | 1,854 |
| `k11_w3` | `iso1` | 1,693 | 1,693 | 1,693 | 0 | 77 | 62 | 15 | 0 | 1,616 | 1,631 | 3,375 |
| `k11_w3` | `a4` | 1,680 | 1,680 | 1,680 | 0 | 78 | 64 | 14 | 0 | 1,602 | 1,616 | 3,348 |
| `k11_w3` | `a4old` | 1,369 | 1,369 | 1,369 | 0 | 78 | 64 | 14 | 0 | 1,291 | 1,305 | 2,716 |
| `k13_w5` | `ref` | 793 | 793 | 793 | 0 | 79 | 63 | 16 | 0 | 714 | 730 | 1,537 |
| `k13_w5` | `iso1` | 1,573 | 1,573 | 1,573 | 0 | 77 | 62 | 15 | 0 | 1,496 | 1,511 | 3,135 |
| `k13_w5` | `a4` | 1,571 | 1,571 | 1,571 | 0 | 78 | 64 | 14 | 0 | 1,493 | 1,507 | 3,130 |
| `k13_w5` | `a4old` | 1,251 | 1,251 | 1,251 | 0 | 78 | 64 | 14 | 0 | 1,173 | 1,187 | 2,481 |

#### D2. States, one row per comparison, `k11_w3` (`alleles/k11_w3/A.at_B.summary.json`), beside run 005 (its table E2 for `k11_w3`). Where a number differs, that of run 005 follows in brackets

| Places of | In | Places | Set aside | all: `occupied` | all: `empty` | all: `with_introns` | all: `unresolved` | all: `unknown` | not set aside: `occupied` | not set aside: `empty` | not set aside: `with_introns` | not set aside: `unresolved` | not set aside: `unknown` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ref` | `iso1` | 953 | 79 (63) | 336 | 0 | 0 | 13 | 604 | 274 (282) | 0 | 0 | 13 | 587 (595) |
| `ref` | `a4` | 953 | 79 (63) | 296 | 10 | 0 | 24 | 623 | 238 (246) | 10 | 0 | 23 | 603 (611) |
| `ref` | `a4old` | 953 | 79 (63) | 299 | 10 | 0 | 17 | 627 | 242 (250) | 10 | 0 | 16 | 606 (614) |
| `iso1` | `ref` | 1,693 | 77 (62) | 336 | 2 | 3 | 19 | 1,333 | 274 (282) | 2 | 3 | 19 | 1,318 (1,325) |
| `iso1` | `a4` | 1,693 | 77 (62) | 306 | 12 | 0 | 25 | 1,350 | 248 (256) | 12 | 0 | 24 | 1,332 (1,339) |
| `iso1` | `a4old` | 1,693 | 77 (62) | 300 | 12 | 0 | 27 | 1,354 | 243 (251) | 12 | 0 | 26 | 1,335 (1,342) |
| `a4` | `ref` | 1,680 | 78 (64) | 293 | 8 | 31 | 35 | 1,313 | 236 (244) | 8 | 31 | 31 | 1,296 (1,302) |
| `a4` | `iso1` | 1,680 | 78 (64) | 302 | 8 | 28 | 31 | 1,311 | 245 (253) | 8 | 28 | 27 | 1,294 (1,300) |
| `a4` | `a4old` | 1,680 | 78 (64) | 373 | 0 | 0 | 9 | 1,298 | 309 (317) | 0 | 0 | 9 | 1,284 (1,290) |
| `a4old` | `ref` | 1,369 | 78 (64) | 295 | 7 | 31 | 32 | 1,004 | 239 (247) | 7 | 31 | 28 | 986 (992) |
| `a4old` | `iso1` | 1,369 | 78 (64) | 295 | 7 | 28 | 36 | 1,003 | 239 (247) | 7 | 28 | 32 | 985 (991) |
| `a4old` | `a4` | 1,369 | 78 (64) | 373 | 0 | 0 | 10 | 986 | 309 (317) | 0 | 0 | 10 | 972 (978) |

#### D2. States, one row per comparison, `k13_w5` (`alleles/k13_w5/A.at_B.summary.json`), beside run 005 (its table E2 for `k13_w5`). Where a number differs, that of run 005 follows in brackets

| Places of | In | Places | Set aside | all: `occupied` | all: `empty` | all: `with_introns` | all: `unresolved` | all: `unknown` | not set aside: `occupied` | not set aside: `empty` | not set aside: `with_introns` | not set aside: `unresolved` | not set aside: `unknown` |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `ref` | `iso1` | 793 | 79 (63) | 239 | 0 | 0 | 4 | 550 | 177 (185) | 0 | 0 | 4 | 533 (541) |
| `ref` | `a4` | 793 | 79 (63) | 217 | 0 | 0 | 11 | 565 | 159 (167) | 0 | 0 | 10 | 545 (553) |
| `ref` | `a4old` | 793 | 79 (63) | 217 | 0 | 0 | 10 | 566 | 160 (168) | 0 | 0 | 9 | 545 (553) |
| `iso1` | `ref` | 1,573 | 77 (62) | 239 | 2 | 3 | 19 | 1,310 | 177 (185) | 2 | 3 | 19 | 1,295 (1,302) |
| `iso1` | `a4` | 1,573 | 77 (62) | 224 | 12 | 0 | 12 | 1,325 | 166 (174) | 12 | 0 | 11 | 1,307 (1,314) |
| `iso1` | `a4old` | 1,573 | 77 (62) | 223 | 12 | 0 | 11 | 1,327 | 166 (174) | 12 | 0 | 10 | 1,308 (1,315) |
| `a4` | `ref` | 1,571 | 78 (64) | 215 | 7 | 32 | 24 | 1,293 | 158 (166) | 7 | 32 | 20 | 1,276 (1,282) |
| `a4` | `iso1` | 1,571 | 78 (64) | 222 | 7 | 29 | 22 | 1,291 | 165 (173) | 7 | 29 | 18 | 1,274 (1,280) |
| `a4` | `a4old` | 1,571 | 78 (64) | 289 | 0 | 0 | 3 | 1,279 | 225 (233) | 0 | 0 | 3 | 1,265 (1,271) |
| `a4old` | `ref` | 1,251 | 78 (64) | 215 | 6 | 32 | 24 | 974 | 159 (167) | 6 | 32 | 20 | 956 (962) |
| `a4old` | `iso1` | 1,251 | 78 (64) | 221 | 6 | 29 | 22 | 973 | 165 (173) | 6 | 29 | 18 | 955 (961) |
| `a4old` | `a4` | 1,251 | 78 (64) | 289 | 0 | 0 | 4 | 958 | 225 (233) | 0 | 0 | 4 | 944 (950) |

#### D3. Reasons for `unresolved` and `unknown`, per comparison, `k11_w3`, beside run 005 (its table E3 for `k11_w3`). Where a number differs, that of run 005 follows in brackets

| Reason | `ref` in `iso1` | `ref` in `a4` | `ref` in `a4old` | `iso1` in `ref` | `iso1` in `a4` | `iso1` in `a4old` | `a4` in `ref` | `a4` in `iso1` | `a4` in `a4old` | `a4old` in `ref` | `a4old` in `iso1` | `a4old` in `a4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `unknown:gap_between_flanks` | 0 | 0 | 0 | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| `unknown:left_flank_at_contig_end` | 28 | 28 | 28 | 6 | 6 | 6 | 5 | 5 | 5 | 8 | 8 | 8 |
| `unknown:left_flank_not_placed` | 2 | 10 | 15 | 2 | 22 | 26 | 21 | 30 | 9 | 24 | 40 | 14 |
| `unknown:left_flank_not_placed_in_source` | 34 | 34 | 34 | 212 | 212 | 212 | 178 | 178 | 178 | 77 | 77 | 77 |
| `unknown:left_flank_not_unique` | 8 | 10 | 12 | 9 | 4 | 5 | 13 | 3 | 6 | 22 | 3 | 6 |
| `unknown:left_flank_not_unique_in_source` | 406 | 406 | 406 | 971 | 971 | 971 | 979 | 979 | 979 | 761 | 761 | 761 |
| `unknown:left_flank_with_gap` | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 3 | 3 |
| `unknown:right_flank_at_contig_end` | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unknown:right_flank_not_placed` | 0 | 8 | 8 | 0 | 8 | 8 | 9 | 9 | 0 | 9 | 10 | 0 |
| `unknown:right_flank_not_placed_in_source` | 24 | 24 | 24 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 1 |
| `unknown:right_flank_not_unique` | 9 | 11 | 12 | 0 | 2 | 3 | 1 | 1 | 1 | 1 | 1 | 0 |
| `unknown:right_flank_not_unique_in_source` | 87 | 86 | 84 | 132 | 125 | 123 | 106 | 106 | 118 | 99 | 100 | 116 |
| `unknown:right_flank_with_gap` | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:junctions_in_other_and_size_differs` | 0 | 4 | 4 | 0 | 4 | 4 | 3 | 4 | 0 | 3 | 4 | 1 |
| `unresolved:junctions_with_and_without_introns_in_other` | 2 | 1 | 1 | 2 | 0 | 0 | 4 | 4 | 1 | 4 | 4 | 1 |
| `unresolved:not_the_source_with_one_stretch_left_out` | 0 | 1 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:place_in_other_at_empty_site` | 0 | 1 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:sequence_in_other_without_junction_rows` | 11 | 17 | 10 | 17 | 18 | 20 | 28 | 23 | 8 | 25 | 28 | 8 |
| `unresolved:size_differs` | 0 | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |

#### D3. Reasons for `unresolved` and `unknown`, per comparison, `k13_w5`, beside run 005 (its table E3 for `k13_w5`). Where a number differs, that of run 005 follows in brackets

| Reason | `ref` in `iso1` | `ref` in `a4` | `ref` in `a4old` | `iso1` in `ref` | `iso1` in `a4` | `iso1` in `a4old` | `a4` in `ref` | `a4` in `iso1` | `a4` in `a4old` | `a4old` in `ref` | `a4old` in `iso1` | `a4old` in `a4` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `unknown:gap_between_flanks` | 0 | 0 | 0 | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| `unknown:left_flank_at_contig_end` | 27 | 27 | 27 | 6 | 6 | 6 | 5 | 5 | 5 | 8 | 8 | 8 |
| `unknown:left_flank_not_placed` | 1 | 9 | 11 | 2 | 22 | 26 | 17 | 26 | 10 | 19 | 35 | 14 |
| `unknown:left_flank_not_placed_in_source` | 32 | 32 | 32 | 213 | 213 | 213 | 178 | 178 | 178 | 76 | 76 | 76 |
| `unknown:left_flank_not_unique` | 10 | 11 | 12 | 11 | 5 | 5 | 12 | 2 | 5 | 23 | 4 | 5 |
| `unknown:left_flank_not_unique_in_source` | 355 | 355 | 355 | 935 | 935 | 935 | 956 | 956 | 956 | 729 | 729 | 729 |
| `unknown:left_flank_with_gap` | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 3 | 3 |
| `unknown:right_flank_at_contig_end` | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unknown:right_flank_not_placed` | 0 | 7 | 7 | 0 | 7 | 7 | 8 | 8 | 0 | 7 | 8 | 0 |
| `unknown:right_flank_not_placed_in_source` | 30 | 30 | 30 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 1 |
| `unknown:right_flank_not_unique` | 8 | 9 | 10 | 0 | 2 | 3 | 1 | 1 | 1 | 1 | 1 | 0 |
| `unknown:right_flank_not_unique_in_source` | 81 | 79 | 78 | 142 | 135 | 132 | 115 | 115 | 122 | 108 | 109 | 122 |
| `unknown:right_flank_with_gap` | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:junctions_in_other_and_size_differs` | 0 | 3 | 3 | 0 | 4 | 4 | 2 | 3 | 0 | 2 | 3 | 1 |
| `unresolved:junctions_with_and_without_introns_in_other` | 2 | 1 | 1 | 2 | 1 | 1 | 3 | 3 | 1 | 3 | 3 | 1 |
| `unresolved:place_in_other_at_empty_site` | 0 | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| `unresolved:sequence_in_other_without_junction_rows` | 2 | 7 | 6 | 17 | 6 | 5 | 19 | 16 | 2 | 19 | 16 | 2 |

The reasons count every place, set aside or not, as the `reasons` of the summary files do. **[ran]**

#### D4. Places of `a4` that are not set aside: state in `ref` (rows) against state in `iso1` (columns), `k11_w3`, beside run 005 (its table E4 for `k11_w3`, counted again from the archived tables). Where a number differs, that of run 005 follows in brackets

| In `ref` / in `iso1` | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` | total |
|---|---:|---:|---:|---:|---:|---:|
| `occupied` | 235 (243) | 0 | 0 | 1 | 0 | 236 (244) |
| `empty` | 0 | 8 | 0 | 0 | 0 | 8 |
| `with_introns` | 3 | 0 | 28 | 0 | 0 | 31 |
| `unresolved` | 5 | 0 | 0 | 26 | 0 | 31 |
| `unknown` | 2 | 0 | 0 | 0 | 1,294 (1,300) | 1,296 (1,302) |
| total | 245 (253) | 8 | 28 | 27 | 1,294 (1,300) | 1,602 (1,616) |

Not asked for, `k11_w3`: over the twelve comparisons, the tables of this run and the archived ones of run 005 hold the same places (17,085 lines). `state` differs on 0 lines, `reason` on 0, and `set_aside` on 177. **[ran]**

#### D4. Places of `a4` that are not set aside: state in `ref` (rows) against state in `iso1` (columns), `k13_w5`, beside run 005 (its table E4 for `k13_w5`, counted again from the archived tables). Where a number differs, that of run 005 follows in brackets

| In `ref` / in `iso1` | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` | total |
|---|---:|---:|---:|---:|---:|---:|
| `occupied` | 158 (166) | 0 | 0 | 0 | 0 | 158 (166) |
| `empty` | 0 | 7 | 0 | 0 | 0 | 7 |
| `with_introns` | 3 | 0 | 29 | 0 | 0 | 32 |
| `unresolved` | 2 | 0 | 0 | 18 | 0 | 20 |
| `unknown` | 2 | 0 | 0 | 0 | 1,274 (1,280) | 1,276 (1,282) |
| total | 165 (173) | 7 | 29 | 18 | 1,274 (1,280) | 1,493 (1,507) |

Not asked for, `k13_w5`: over the twelve comparisons, the tables of this run and the archived ones of run 005 hold the same places (15,564 lines). `state` differs on 0 lines, `reason` on 0, and `set_aside` on 177. **[ran]**

#### D5. Places of the two seed settings against each other, places that are not set aside (`compare_places.py --not-set-aside`), beside run 005 (its table E6)

| Assembly | Run | Places set aside and left out, `k11_w3` and `k13_w5` | Places `k11_w3` | Shared | Only `k11_w3` | Junctions in them | Places `k13_w5` | Shared | Only `k13_w5` | Junctions in them |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `ref` | this run | 79 and 79 | 874 | 667 | 207 | 242 | 714 | 666 | 48 | 51 |
| `ref` | run 005 | 63 and 63 | 890 | 683 | 207 | 242 | 730 | 682 | 48 | 51 |
| `iso1` | this run | 77 and 77 | 1,616 | 1,438 | 178 | 207 | 1,496 | 1,440 | 56 | 59 |
| `iso1` | run 005 | 62 and 62 | 1,631 | 1,453 | 178 | 207 | 1,511 | 1,455 | 56 | 59 |
| `a4` | this run | 78 and 78 | 1,602 | 1,440 | 162 | 191 | 1,493 | 1,440 | 53 | 57 |
| `a4` | run 005 | 64 and 64 | 1,616 | 1,454 | 162 | 191 | 1,507 | 1,454 | 53 | 57 |
| `a4old` | this run | 78 and 78 | 1,291 | 1,123 | 168 | 201 | 1,173 | 1,123 | 50 | 54 |
| `a4old` | run 005 | 64 and 64 | 1,305 | 1,137 | 168 | 201 | 1,187 | 1,137 | 50 | 54 |

The four files as they are:

`places/k11_w3_vs_k13_w5.ref.not_set_aside.json`

```json
{
  "first": "places/k11_w3.ref.places.tsv",
  "second": "places/k13_w5.ref.places.tsv",
  "places_set_aside_left_out": {
    "first": 79,
    "second": 79
  },
  "places_first": 874,
  "shared_first": 667,
  "only_first": 207,
  "junctions_in_places_only_first": 242,
  "places_second": 714,
  "shared_second": 666,
  "only_second": 48,
  "junctions_in_places_only_second": 51
}
```

`places/k11_w3_vs_k13_w5.iso1.not_set_aside.json`

```json
{
  "first": "places/k11_w3.iso1.places.tsv",
  "second": "places/k13_w5.iso1.places.tsv",
  "places_set_aside_left_out": {
    "first": 77,
    "second": 77
  },
  "places_first": 1616,
  "shared_first": 1438,
  "only_first": 178,
  "junctions_in_places_only_first": 207,
  "places_second": 1496,
  "shared_second": 1440,
  "only_second": 56,
  "junctions_in_places_only_second": 59
}
```

`places/k11_w3_vs_k13_w5.a4.not_set_aside.json`

```json
{
  "first": "places/k11_w3.a4.places.tsv",
  "second": "places/k13_w5.a4.places.tsv",
  "places_set_aside_left_out": {
    "first": 78,
    "second": 78
  },
  "places_first": 1602,
  "shared_first": 1440,
  "only_first": 162,
  "junctions_in_places_only_first": 191,
  "places_second": 1493,
  "shared_second": 1440,
  "only_second": 53,
  "junctions_in_places_only_second": 57
}
```

`places/k11_w3_vs_k13_w5.a4old.not_set_aside.json`

```json
{
  "first": "places/k11_w3.a4old.places.tsv",
  "second": "places/k13_w5.a4old.places.tsv",
  "places_set_aside_left_out": {
    "first": 78,
    "second": 78
  },
  "places_first": 1291,
  "shared_first": 1123,
  "only_first": 168,
  "junctions_in_places_only_first": 201,
  "places_second": 1173,
  "shared_second": 1123,
  "only_second": 50,
  "junctions_in_places_only_second": 54
}
```


## 11. Step E: the freeze record, written before the comparison

What follows, to the next heading, is `hpc/report/freeze-record.md` as I wrote it before steps F to H were submitted, without a change. **[ran]**

The order of events, from the files: step E wrote its three files and ended at 2026-12-10T16:59:52-07:00 (`provenance/run-logs/stepE.written_at.txt`). The freeze record was last written at 17:01:15, and the job of steps F to H recorded that time and the SHA-256 `1f9c15d0c8b6b35e725548363ecdcc54e1f3efa7280795283590db17de769e6c` of the record when it started (`provenance/run-logs/panel.freeze-record.sha256`). Step F started at 17:01:54 (`provenance/slurm/rd007_panel-41690233.out`). **[ran]**

This section was written on 10 December 2026 after job 41689442 had ended and before steps F, G, and H were submitted. At that time `panel/` in the run directory was empty, and I had seen no result of this project beside the panel. The job script of steps F to H writes the SHA-256 of this text, as it stood, into its log before the first comparison (`provenance/run-logs/panel.freeze-record.sha256`). **[ran]**

Steps 0 to D had all passed (section 3). **[ran]**

**The commit** (`logs/commit.txt`, as written by step E at 2026-12-10T16:59:52-07:00): **[ran]**

```
f0255b45516376c279d43e4085a55defdcf254f9
```

**The rule, the script, and the panel** (`logs/rule.sha256`): **[ran]**

```
92520782a03357ada52b97a3fc8234c3d3ba26ac6203c15de32654418601c128  /scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/truth-sets/bai_panel_match.py
938bffbdfc1e3aadfbe9b59aefd202197b6bd70a7435d061c575bac126a31d89  /scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/truth-sets/bai-panel-matching.md
9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c  /scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/truth-sets/bai-panel-curation/SHA256SUMS
```

- The script `bai_panel_match.py`: `92520782a03357ada52b97a3fc8234c3d3ba26ac6203c15de32654418601c128`. **[ran]**
- The rule `bai-panel-matching.md`: `938bffbdfc1e3aadfbe9b59aefd202197b6bd70a7435d061c575bac126a31d89`. **[ran]**
- The panel's `SHA256SUMS`: `9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c`, which is the digest that the specification names. The job checked it and printed `the digest of the panel's SHA256SUMS is the one that the specification names`. **[ran]**
- **The version of the rule is 1** (`RULE_VERSION = 1` in the script, and "version 1" in the rule). The tolerance is 10 bases (`TOLERANCE = 10`). **[read]**
- The first paragraph of `bai-panel-matching.md` at this commit still gives its status as "version 1, proposed, to be approved and then frozen". The notes for this run, of 10 December 2026, say that the rule is fixed as version 1 and that everything they refer to is merged into `dev`, and pull request 30, which holds the rule, is merged as this commit. I went by the notes. **[read]**

**The tables that are set beside the panel, and the inputs of the three comparisons** (`logs/compared.sha256`): **[ran]**

```
75b8d2d30ba0b82b285011dbe2cbb375655c00f11c26d0c9ff8b1dc0dcc4e508  rows/k11_w3.ref.junctions.tsv
2f77a939bf063681fcd201debde8607f4d04d26054d179363476068518e96929  rows/k13_w5.ref.junctions.tsv
0b88984e17d74b1bcc4b03bba20c47e2cac847e194e0f8b3ee40f783c0ebbdca  rows/k11_w3.ref.per_junction.tsv
da0d4fb7ced504f29836a9473e3a779966d7479814e6c0c3400f7aacb98cc925  rows/k13_w5.ref.per_junction.tsv
8a0bf6e0c0ce4ed945c68f258008108bc46d378c41982c6bb931edcf3b32d45e  places/k11_w3.ref.places.tsv
efc0f49d372752e0e6ea49ceb9107bea0798b5ad25fdabd26b8894315de9b8a9  places/k13_w5.ref.places.tsv
04fb83fb1bc4ee18932aadf491adadb3804526f30e798827b0a2955d0385a2a6  alleles/k11_w3/ref.at_iso1.alleles.tsv
369dcc4fa42aaf944b882cec35951eafb6205960e7a6bbdd60c6a6d19c4a9985  alleles/k11_w3/ref.at_a4.alleles.tsv
7ebd14cae1bd855eab23d2786b9c3b27b30afdfac1ae89f1f0d9f2974fa02cf5  alleles/k11_w3/ref.at_a4old.alleles.tsv
aa16733c2303298acc5fed2fbd77faaa482f9f255e1e1e27046644f047ad77f2  alleles/k13_w5/ref.at_iso1.alleles.tsv
266ea2f2ab87a7496b0032942666b3b2720d1fbce7b6b5fad4f7a113366cb6a0  alleles/k13_w5/ref.at_a4.alleles.tsv
e2f84b21145166cec6a95f76d5b396ae987017fc0913c89375c50a1bd9ad98b4  alleles/k13_w5/ref.at_a4old.alleles.tsv
cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  /scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv
0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd  /scratch/rranallo-benavidez/retrodetector-work/run003/work/replay/ont_run001/ont_run001.junction_support.tsv
4cd03d5ebe08e2aa2dac8d51bc597617fb5c84e74a54aef55d2e3ab42f79982a  /scratch/rranallo-benavidez/retrodetector-work/run003/work/legacy.junctions.tsv
39682980353f7f49a5622caa950221fed5b1726c57e5bb13855362c3ad98a04b  /scratch/rranallo-benavidez/retrodetector-work/run007/RetroDetector/docs/dev/run-reports/001/result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.retrogenes.final.results.tsv
```

**What is scored, with its revision and settings.**

1. **The assembly truth method.** `assembly_junctions.py` and `locus_alleles.py` at commit `f0255b45516376c279d43e4085a55defdcf254f9`, with their defaults, on the alignments of the transcripts to Release 6 that run 004 kept (`run004/work/aln/k11_w3.ref.bam` and `k13_w5.ref.bam`, verified in step A). From `rows/k11_w3.ref.summary.json`: `short_exon` 22, `short_terminal_exon` 20, `flank` 30, `max_gap` 10, `min_aligned` 20, `max_shift` 10, `min_flank_identity` 0.6. The summary of `k13_w5` has the same seven values. The places tables were made with `flank=500 margin=150 min_flank=300`, as their first line says. **[ran]**
2. **The detector.** The support table that run 003 made from the alignments of run 001 with `retrodetector junction-evidence`. Run report 003, section 2 ("Code, environment, and inputs"): "Commit: `e1df1d6d6d3020bc7096a7832330765f943e1287` of `dev`", and "Python 3.12.16, `retrodetector 0.2.0.dev0`". Section 6 ("Step B: replay on the run 001 alignments"): "`junction-evidence` printed: `Read 16783462 alignment records. 532079 records from 60986 molecules cross a junction. Junctions with at least 10 supporting molecules: 1501, in 462 genes.`" The settings are in `summaries/ont_run001.junction_evidence.summary.json` of that report: `"junction_overhang": 10`, `"max_insertions": 10`, `"min_support": 10`, `"count_uninformative_junctions": false`. The alignments are those of run 001: minimap2 2.24 with `-x map-ont --sam-hit-only -P` for the transcripts (run report 001, section 11). **[read]**
3. **The legacy workflow.** The final table of run 001. Run report 001, section 2 ("Code, environment, and commands"): "Checkout: `https://github.com/tbenavi1/RetroDetector` at commit `4785bbe0e83d36586e4322ad0135c8acb5015ddf`, detached." Section 1 ("Summary"): "The legacy workflow completed: 62 of 62 jobs, Snakemake exit status 0, no failed or retried job. No tracked file was modified, and `config/config.yaml` was used as shipped." Section 8: "1,501 of those pairs have at least 10 distinct supporting reads, the `read_support` value." `config/config.yaml` at that commit has `read_support: 10`, `junction_overhang: 10`, and `max_insertions: 10`, and the name of the table carries them as `junctover10.insertthresh10.totalsupport10`. **[read]**

**The endpoints and denominators,** copied from the freeze record of `docs/dev/truth-sets/bai-panel-matching.md` at this commit: **[read]**

| What | Fixed as |
|---|---|
| Rule and script | Version 1. Their SHA-256 digests are taken from the approved commit and written into the report of run 007 before the first comparison, with the digest of the panel's `SHA256SUMS`. |
| Truth method, what is scored | `assembly_junctions.py` and `locus_alleles.py` at the commit of run 007, with their defaults (short exons 22 and 20), on the alignments of run 004 to Release 6. |
| Truth method, endpoint | **Primary:** `found_by_a_junction` among the 65 verified entries. **Secondary:** `place_of_the_parent` among the same 65. |
| The two seed settings | Both are reported in full, side by side, `k11_w3` first. **The headline is `k11_w3`**, the only setting that got a full run under the rules of run 004. No setting is chosen from this comparison. Every entry for which the two settings differ is listed. |
| Detector, what is scored | The support table that run 003 made from the alignments of run 001 with `retrodetector junction-evidence`, at the commit and settings that run report 003 records (minimum of 10 molecules). The report of run 007 quotes them. |
| Detector, endpoint | `parent_detected` among the 65 verified entries, with the number that the junction table could not assess. An upper bound, labeled so. |
| Legacy workflow, what is scored | The final table of run 001, at the commit and settings of run report 001. |
| Legacy workflow, endpoint | `call_at_the_retrogene_of_the_parent` among the 65 verified entries. |
| Denominators | The 65 verified entries for every headline. Beside each: the 62 of the strict reading, and the 13 ambiguous entries apart. The 19 entries that are not assessable are in no denominator. |
| Later results | The genome evidence stage (run 006) is scored later, as a separately versioned result with its own revision. It is not part of the first comparison. |

**How the two seed settings are reported.** Both in full, `k11_w3` first and as the headline, and `k13_w5` beside it. Every entry for which the two differ in `found_by_a_junction` or in `place_at_the_retrogene` is listed. No setting is chosen from the comparison. **[read]** (the specification and the rule)

**What this run will not do after the comparison.** Each of the comparisons of steps F, G, and H is run once. Whatever the numbers are, they are reported as they come out, with this record. No comparison is run again with other inputs, no file of the panel and no line of `bai_panel_match.py` is changed, and no single entry is looked at by hand. The numbers for the detector are development-panel recovery and support no held-out claim. **[read]** (the specification)


## 12. Step F: the assembly truth method beside the panel

The two commands ran once each and ended with status 0. The numbers are as they came out. No reason is given for any entry, and none was looked for. **[ran]**

**The headline: with `k11_w3`, 34 of the 65 verified entries are found by a junction, and 31 are not.** That is 52.3%. With `k13_w5`, 28 of 65, which is 43.1%. One entry is 1.5 percentage points. **[ran]**

Release 6 is the assembly on which the curator found these junctions joined, with another method. This method, on that assembly, has no row at 93 of the 185 junctions with `k11_w3` and at 116 with `k13_w5`. Every junction that is not `joined` has the result `no_row`: none is joined on the other strand, in a row that is set aside, in a row in another state, or elsewhere in the retrogene, and none is set aside or uninformative. **[ran]**

### 12.1 The counts

#### F1. `found_by_a_junction`, the primary endpoint (`panel/truth.SETTING.summary.json`)

| Entries | Setting | Entries | `yes` | `no` | dot |
|---|---|---:|---:|---:|---:|
| the 65 verified entries | `k11_w3` | 65 | 34 | 31 | 0 |
| the 65 verified entries | `k13_w5` | 65 | 28 | 37 | 0 |
| the 13 ambiguous entries | `k11_w3` | 13 | 5 | 8 | 0 |
| the 13 ambiguous entries | `k13_w5` | 13 | 2 | 11 | 0 |
| the 62 verified entries of the strict reading | `k11_w3` | 62 | 33 | 29 | 0 |
| the 62 verified entries of the strict reading | `k13_w5` | 62 | 27 | 35 | 0 |

#### F2. `place_at_the_retrogene`, the secondary measure

| Entries | Setting | Entries | `place_of_the_parent` | `place_of_another_gene` | `place_that_is_set_aside` | `no_place` |
|---|---|---:|---:|---:|---:|---:|
| the 65 verified entries | `k11_w3` | 65 | 34 | 0 | 0 | 31 |
| the 65 verified entries | `k13_w5` | 65 | 28 | 2 | 0 | 35 |
| the 13 ambiguous entries | `k11_w3` | 13 | 5 | 0 | 0 | 8 |
| the 13 ambiguous entries | `k13_w5` | 13 | 2 | 0 | 0 | 11 |
| the 62 verified entries of the strict reading | `k11_w3` | 62 | 33 | 0 | 0 | 29 |
| the 62 verified entries of the strict reading | `k13_w5` | 62 | 27 | 2 | 0 | 33 |

#### F3. For the entries with a place of the parent: the state of that place in the other assemblies, as counted

| Entries | Setting | Column | Entries with a place of the parent | States | Entries with a dot |
|---|---|---|---:|---|---:|
| the 65 verified entries | `k11_w3` | `state_in_iso1` | 34 | `occupied` 33, `unknown` 1 | 31 |
| the 65 verified entries | `k11_w3` | `state_in_a4` | 34 | `occupied` 32, `unknown` 1, `unresolved` 1 | 31 |
| the 65 verified entries | `k11_w3` | `state_in_a4old` | 34 | `occupied` 31, `unknown` 2, `unresolved` 1 | 31 |
| the 65 verified entries | `k13_w5` | `state_in_iso1` | 28 | `occupied` 28 | 37 |
| the 65 verified entries | `k13_w5` | `state_in_a4` | 28 | `occupied` 27, `unresolved` 1 | 37 |
| the 65 verified entries | `k13_w5` | `state_in_a4old` | 28 | `occupied` 27, `unresolved` 1 | 37 |
| the 13 ambiguous entries | `k11_w3` | `state_in_iso1` | 5 | `occupied` 5 | 8 |
| the 13 ambiguous entries | `k11_w3` | `state_in_a4` | 5 | `occupied` 4, `unknown` 1 | 8 |
| the 13 ambiguous entries | `k11_w3` | `state_in_a4old` | 5 | `occupied` 4, `unknown` 1 | 8 |
| the 13 ambiguous entries | `k13_w5` | `state_in_iso1` | 2 | `occupied` 2 | 11 |
| the 13 ambiguous entries | `k13_w5` | `state_in_a4` | 2 | `occupied` 2 | 11 |
| the 13 ambiguous entries | `k13_w5` | `state_in_a4old` | 2 | `occupied` 2 | 11 |
| the 62 verified entries of the strict reading | `k11_w3` | `state_in_iso1` | 33 | `occupied` 32, `unknown` 1 | 29 |
| the 62 verified entries of the strict reading | `k11_w3` | `state_in_a4` | 33 | `occupied` 31, `unknown` 1, `unresolved` 1 | 29 |
| the 62 verified entries of the strict reading | `k11_w3` | `state_in_a4old` | 33 | `occupied` 30, `unknown` 2, `unresolved` 1 | 29 |
| the 62 verified entries of the strict reading | `k13_w5` | `state_in_iso1` | 27 | `occupied` 27 | 35 |
| the 62 verified entries of the strict reading | `k13_w5` | `state_in_a4` | 27 | `occupied` 27 | 35 |
| the 62 verified entries of the strict reading | `k13_w5` | `state_in_a4old` | 27 | `occupied` 27 | 35 |

#### F4. The 185 junctions that the panel shows as a retrocopy (`retrocopy_junctions` of the summary)

| Count | `k11_w3` | `k13_w5` |
|---|---:|---:|
| `all` | 185 | 185 |
| `eligible` | 185 | 185 |
| `joined` | 92 | 69 |
| `joined_exactly` | 86 | 65 |
| `joined_within_3` | 92 | 69 |
| `joined`, within 10 bases (`distance` of `panel/truth.SETTING.junctions.tsv`) | 92 | 69 |
| `joined_on_the_other_strand` | 0 | 0 |
| `joined_in_a_row_that_is_set_aside` | 0 | 0 |
| `row_in_another_state` | 0 | 0 |
| `row_elsewhere_in_the_retrogene` | 0 | 0 |
| `no_row` | 93 | 116 |
| `intron_not_in_the_junction_table` | 0 | 0 |
| `intron_only_under_another_gene` | 0 | 0 |
| `set_aside` | 0 | 0 |
| `uninformative` | 0 | 0 |
| `joined_only_in_a_row_of_another_gene` | 0 | 0 |
| `introns_that_another_gene_has_as_well` | 0 | 0 |

The `distance` of the joined junctions: `k11_w3`: 0 bases 86, 1 bases 2, 2 bases 2, 3 bases 2; `k13_w5`: 0 bases 65, 1 bases 2, 2 bases 1, 3 bases 1. **[ran]**

The 185 junctions by the outcome of their entry and their result, from `panel/truth.SETTING.junctions.tsv`:

| Setting | Outcome of the entry | `result` | Junctions |
|---|---|---|---:|
| `k11_w3` | `ambiguous` | `joined` | 14 |
| `k11_w3` | `ambiguous` | `no_row` | 25 |
| `k11_w3` | `verified` | `joined` | 78 |
| `k11_w3` | `verified` | `no_row` | 68 |
| `k13_w5` | `ambiguous` | `joined` | 9 |
| `k13_w5` | `ambiguous` | `no_row` | 30 |
| `k13_w5` | `verified` | `joined` | 60 |
| `k13_w5` | `verified` | `no_row` | 86 |

`joined_only_in_a_row_of_another_gene`, `k11_w3`: 0. Junctions that are not `joined` and have a joined row of another gene, listed from the table of junctions: none. **[ran]**

`intron_only_under_another_gene`, `k11_w3`: 0 junctions. **[ran]**

`joined_only_in_a_row_of_another_gene`, `k13_w5`: 0. Junctions that are not `joined` and have a joined row of another gene, listed from the table of junctions: none. **[ran]**

`intron_only_under_another_gene`, `k13_w5`: 0 junctions. **[ran]**

`other_junctions` as it is:

| Setting | `other_junctions` |
|---|---|
| `k11_w3` | `{"joined_at_an_end_of_the_stretch": 1, "no_row": 13, "nothing_at_the_stretch": 1}` |
| `k13_w5` | `{"no_row": 13, "nothing_at_the_stretch": 2}` |

In both settings, the junctions that do not show a retrocopy and have another result than `no_row` are 36.2 and 86.2 and no other. **[ran]**

The two junctions over a longer stretch, 36.2 and 86.2, with every column of `panel/truth.SETTING.junctions.tsv`:

| Setting | `entry` | `junction` | `outcome` | `junction_shows` | `control` | `intron` | `junction_interval` | `retrogene_strand` | `annotation_junctions` | `junctions_of_other_genes` | `other_genes` | `set_aside` | `informative` | `result` | `distance` | `rows_at_the_junction` | `states_at_the_junction` | `joined_rows_on_the_other_strand` | `joined_rows_of_other_genes` | `rows_elsewhere_in_the_retrogene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| `k11_w3` | 36 | 36.2 | verified | intron | exact | NT_037436.4:13841316-13841389 | 6067809-6067865 | - | NM_140407.2:2 | . | . | no | yes | nothing_at_the_stretch | . | 0 | . | 0 | 0 | 0 |
| `k11_w3` | 86 | 86.2 | verified | nothing | exact | NT_033778.4:24048451-24048638 | 10121267-10121287 | - | NM_058121.4:2 | . | . | no | yes | joined_at_an_end_of_the_stretch | . | 0 | . | 0 | 0 | 0 |
| `k13_w5` | 36 | 36.2 | verified | intron | exact | NT_037436.4:13841316-13841389 | 6067809-6067865 | - | NM_140407.2:2 | . | . | no | yes | nothing_at_the_stretch | . | 0 | . | 0 | 0 | 0 |
| `k13_w5` | 86 | 86.2 | verified | nothing | exact | NT_033778.4:24048451-24048638 | 10121267-10121287 | - | NM_058121.4:2 | . | . | no | yes | nothing_at_the_stretch | . | 0 | . | 0 | 0 | 0 |


### 12.2 The lists

The tables below are lines of `panel/truth.SETTING.entries.tsv` as the script wrote them. **[ran]**

#### F5. Verified entries that are not found by a junction, `k11_w3`: 31 (`panel/truth.k11_w3.entries.tsv`, every column)

| `entry` | `retrogene_gene_id` | `parent_gene_id` | `outcome` | `reason` | `parent` | `placement` | `parent_resolved` | `junctions_spanned` | `junctions_show_retrocopy` | `mixed_junction_evidence` | `retrocopy_junctions_joined` | `retrocopy_junctions_joined_exactly` | `retrocopy_junctions_joined_within_3` | `retrocopy_junctions_joined_on_the_other_strand` | `retrocopy_junctions_joined_in_a_row_that_is_set_aside` | `retrocopy_junctions_in_another_state` | `retrocopy_junctions_elsewhere` | `retrocopy_junctions_without_a_row` | `retrocopy_junctions_not_in_the_table` | `retrocopy_junctions_only_under_another_gene` | `retrocopy_junctions_set_aside` | `retrocopy_junctions_uninformative` | `retrocopy_junctions_eligible` | `other_junctions_joined` | `junctions_at_a_stretch` | `found_by_a_junction` | `place_at_the_retrogene` | `places` | `genes_of_the_places` | `state_in_iso1` | `state_in_a4` | `state_in_a4old` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | Dmel_CG5755 | Dmel_CG8931 | verified | . | clear | unique | current | 2 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 14 | Dmel_CG5648 | Dmel_CG4904 | verified | . | clear | unique | earlier_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 15 | Dmel_CG16988 | Dmel_CG16982 | verified | . | clear | unique | current_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 16 | Dmel_CG4408 | Dmel_CG2915 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 17 | Dmel_CG9873 | Dmel_CG9091 | verified | . | clear | unique | not_found(judgment) | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 20 | Dmel_CG10931 | Dmel_CG17437 | verified | . | clear | unique | earlier_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 21 | Dmel_CG7975 | Dmel_CG6852 | verified | . | clear | unique | current | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 25 | Dmel_CG9564 | Dmel_CG31954 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 28 | Dmel_CG5150 | Dmel_CG10827 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 30 | Dmel_CG8986 | Dmel_CG14534 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 32 | Dmel_CG1950 | Dmel_CG3431 | verified | . | clear | unique | earlier_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 34 | Dmel_CG7815 | Dmel_CG1404 | verified | . | clear | unique | current_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 35 | Dmel_CG6036 | Dmel_CG1906 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 36 | Dmel_CG9150 | Dmel_CG8757 | verified | . | clear | unique | current | 2 | 1 | yes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | nothing_at_the_stretch | no | no_place | . | . | . | . | . |
| 38 | Dmel_CG3162 | Dmel_CG9998 | verified | . | clear | unique | current_symbol | 3 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | . | no | no_place | . | . | . | . | . |
| 39 | Dmel_CG32238 | Dmel_CG8918 | verified | . | clear | unique | current | 3 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | . | no | no_place | . | . | . | . | . |
| 46 | Dmel_CG31202 | Dmel_CG42275 | verified | . | clear | unique | earlier_symbol | 4 | 4 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 0 | 0 | 0 | 0 | 4 | 0 | . | no | no_place | . | . | . | . | . |
| 52 | Dmel_CG7542 | Dmel_CG10472 | verified | . | clear | unique | current | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 63 | Dmel_CG7094 | Dmel_CG2028 | verified | . | clear | unique | current_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 64 | Dmel_CG10104 | Dmel_CG1548 | verified | . | clear | unique | earlier_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 65 | Dmel_CG7768 | Dmel_CG9916 | verified | . | clear | unique | current_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 67 | Dmel_CG7197 | Dmel_CG8385 | verified | . | clear | unique | earlier_symbol | 3 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | . | no | no_place | . | . | . | . | . |
| 68 | Dmel_CG9722 | Dmel_CG3798 | verified | . | clear | unique | current_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 69 | Dmel_CG9013 | Dmel_CG3161 | verified | . | clear | unique | earlier_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 70 | Dmel_CG2830 | Dmel_CG12101 | verified | . | clear | unique | ambiguous_symbol(judgment) | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 76 | Dmel_CG2577 | Dmel_CG2028 | verified | . | clear | unique | current_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 78 | Dmel_CG9920 | Dmel_CG11267 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 82 | Dmel_CG9602 | Dmel_CG4443 | verified | . | clear | unique | not_found(judgment) | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 83 | Dmel_CG9518 | Dmel_CG9503 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 85 | Dmel_CG6050 | Dmel_CG12736 | verified | . | clear | unique | current | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 89 | Dmel_CG11913 | Dmel_CG1970 | verified | . | clear | unique | current | 4 | 4 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 0 | 0 | 0 | 0 | 4 | 0 | . | no | no_place | . | . | . | . | . |

#### F5. Verified entries that are not found by a junction, `k13_w5`: 37 (`panel/truth.k13_w5.entries.tsv`, every column)

| `entry` | `retrogene_gene_id` | `parent_gene_id` | `outcome` | `reason` | `parent` | `placement` | `parent_resolved` | `junctions_spanned` | `junctions_show_retrocopy` | `mixed_junction_evidence` | `retrocopy_junctions_joined` | `retrocopy_junctions_joined_exactly` | `retrocopy_junctions_joined_within_3` | `retrocopy_junctions_joined_on_the_other_strand` | `retrocopy_junctions_joined_in_a_row_that_is_set_aside` | `retrocopy_junctions_in_another_state` | `retrocopy_junctions_elsewhere` | `retrocopy_junctions_without_a_row` | `retrocopy_junctions_not_in_the_table` | `retrocopy_junctions_only_under_another_gene` | `retrocopy_junctions_set_aside` | `retrocopy_junctions_uninformative` | `retrocopy_junctions_eligible` | `other_junctions_joined` | `junctions_at_a_stretch` | `found_by_a_junction` | `place_at_the_retrogene` | `places` | `genes_of_the_places` | `state_in_iso1` | `state_in_a4` | `state_in_a4old` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | Dmel_CG5755 | Dmel_CG8931 | verified | . | clear | unique | current | 2 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 13 | Dmel_CG1736 | Dmel_CG9327 | verified | . | clear | unique | earlier_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 14 | Dmel_CG5648 | Dmel_CG4904 | verified | . | clear | unique | earlier_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 15 | Dmel_CG16988 | Dmel_CG16982 | verified | . | clear | unique | current_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 16 | Dmel_CG4408 | Dmel_CG2915 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 17 | Dmel_CG9873 | Dmel_CG9091 | verified | . | clear | unique | not_found(judgment) | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 18 | Dmel_CG2528 | Dmel_CG5355 | verified | . | clear | unique | current | 7 | 7 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 7 | 0 | 0 | 0 | 0 | 7 | 0 | . | no | place_of_another_gene | ref:NT_033779.5:21981738-21984517;ref:NT_033779.5:21990161-21990862 | Dmel_CR46482 | . | . | . |
| 20 | Dmel_CG10931 | Dmel_CG17437 | verified | . | clear | unique | earlier_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 21 | Dmel_CG7975 | Dmel_CG6852 | verified | . | clear | unique | current | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 25 | Dmel_CG9564 | Dmel_CG31954 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 28 | Dmel_CG5150 | Dmel_CG10827 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 30 | Dmel_CG8986 | Dmel_CG14534 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 32 | Dmel_CG1950 | Dmel_CG3431 | verified | . | clear | unique | earlier_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 33 | Dmel_CG1287 | Dmel_CG2076 | verified | . | clear | unique | current | 5 | 5 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 5 | 0 | 0 | 0 | 0 | 5 | 0 | . | no | no_place | . | . | . | . | . |
| 34 | Dmel_CG7815 | Dmel_CG1404 | verified | . | clear | unique | current_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 35 | Dmel_CG6036 | Dmel_CG1906 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 36 | Dmel_CG9150 | Dmel_CG8757 | verified | . | clear | unique | current | 2 | 1 | yes | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | nothing_at_the_stretch | no | no_place | . | . | . | . | . |
| 38 | Dmel_CG3162 | Dmel_CG9998 | verified | . | clear | unique | current_symbol | 3 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | . | no | no_place | . | . | . | . | . |
| 39 | Dmel_CG32238 | Dmel_CG8918 | verified | . | clear | unique | current | 3 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | . | no | no_place | . | . | . | . | . |
| 44 | Dmel_CG8330 | Dmel_CG12157 | verified | . | clear | unique | current_symbol | 3 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | . | no | no_place | . | . | . | . | . |
| 46 | Dmel_CG31202 | Dmel_CG42275 | verified | . | clear | unique | earlier_symbol | 4 | 4 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 0 | 0 | 0 | 0 | 4 | 0 | . | no | no_place | . | . | . | . | . |
| 52 | Dmel_CG7542 | Dmel_CG10472 | verified | . | clear | unique | current | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 63 | Dmel_CG7094 | Dmel_CG2028 | verified | . | clear | unique | current_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 64 | Dmel_CG10104 | Dmel_CG1548 | verified | . | clear | unique | earlier_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 65 | Dmel_CG7768 | Dmel_CG9916 | verified | . | clear | unique | current_symbol | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 67 | Dmel_CG7197 | Dmel_CG8385 | verified | . | clear | unique | earlier_symbol | 3 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | . | no | no_place | . | . | . | . | . |
| 68 | Dmel_CG9722 | Dmel_CG3798 | verified | . | clear | unique | current_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 69 | Dmel_CG9013 | Dmel_CG3161 | verified | . | clear | unique | earlier_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 70 | Dmel_CG2830 | Dmel_CG12101 | verified | . | clear | unique | ambiguous_symbol(judgment) | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 76 | Dmel_CG2577 | Dmel_CG2028 | verified | . | clear | unique | current_symbol | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 78 | Dmel_CG9920 | Dmel_CG11267 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | no_place | . | . | . | . | . |
| 82 | Dmel_CG9602 | Dmel_CG4443 | verified | . | clear | unique | not_found(judgment) | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 83 | Dmel_CG9518 | Dmel_CG9503 | verified | . | clear | unique | current | 1 | 1 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 1 | 0 | . | no | place_of_another_gene | ref:NC_004354.4:14864919-14865891 | Dmel_CG45064;Dmel_CG45065 | . | . | . |
| 85 | Dmel_CG6050 | Dmel_CG12736 | verified | . | clear | unique | current | 2 | 2 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 0 | 0 | 2 | 0 | . | no | no_place | . | . | . | . | . |
| 86 | Dmel_CG6208 | Dmel_CG3988 | verified | . | clear | unique | earlier_symbol | 4 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | nothing_at_the_stretch | no | no_place | . | . | . | . | . |
| 87 | Dmel_CG14508 | Dmel_CG4769 | verified | . | clear | unique | current | 3 | 3 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 0 | 0 | 0 | 0 | 3 | 0 | . | no | no_place | . | . | . | . | . |
| 89 | Dmel_CG11913 | Dmel_CG1970 | verified | . | clear | unique | current | 4 | 4 | no | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 4 | 0 | 0 | 0 | 0 | 4 | 0 | . | no | no_place | . | . | . | . | . |

#### F6. Verified entries without a place of the parent, `k11_w3`: 31

They are the same 31 entries as in the table F5 for `k11_w3`, so the table is not repeated: 6, 14, 15, 16, 17, 20, 21, 25, 28, 30, 32, 34, 35, 36, 38, 39, 46, 52, 63, 64, 65, 67, 68, 69, 70, 76, 78, 82, 83, 85, 89. **[ran]**

The 65 verified entries by the two measures, `k11_w3`: `no` and `no_place` 31, `yes` and `place_of_the_parent` 34. **[ran]**

#### F6. Verified entries without a place of the parent, `k13_w5`: 37

They are the same 37 entries as in the table F5 for `k13_w5`, so the table is not repeated: 6, 13, 14, 15, 16, 17, 18, 20, 21, 25, 28, 30, 32, 33, 34, 35, 36, 38, 39, 44, 46, 52, 63, 64, 65, 67, 68, 69, 70, 76, 78, 82, 83, 85, 86, 87, 89. **[ran]**

The 65 verified entries by the two measures, `k13_w5`: `no` and `no_place` 35, `no` and `place_of_another_gene` 2, `yes` and `place_of_the_parent` 28. **[ran]**

#### F7. Entries for which the two seed settings differ in `found_by_a_junction` or in `place_at_the_retrogene`: 11

| `entry` | `retrogene_gene_id` | `parent_gene_id` | `outcome` | `junctions_show_retrocopy` | `k11_w3`: `retrocopy_junctions_joined` | `k11_w3`: `retrocopy_junctions_without_a_row` | `k11_w3`: `found_by_a_junction` | `k11_w3`: `place_at_the_retrogene` | `k11_w3`: `genes_of_the_places` | `k13_w5`: `retrocopy_junctions_joined` | `k13_w5`: `retrocopy_junctions_without_a_row` | `k13_w5`: `found_by_a_junction` | `k13_w5`: `place_at_the_retrogene` | `k13_w5`: `genes_of_the_places` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 13 | Dmel_CG1736 | Dmel_CG9327 | verified | 1 | 1 | 0 | yes | place_of_the_parent | Dmel_CG9327 | 0 | 1 | no | no_place | . |
| 18 | Dmel_CG2528 | Dmel_CG5355 | verified | 7 | 6 | 1 | yes | place_of_the_parent | Dmel_CG5355;Dmel_CR46482 | 0 | 7 | no | place_of_another_gene | Dmel_CR46482 |
| 33 | Dmel_CG1287 | Dmel_CG2076 | verified | 5 | 3 | 2 | yes | place_of_the_parent | Dmel_CG2076 | 0 | 5 | no | no_place | . |
| 44 | Dmel_CG8330 | Dmel_CG12157 | verified | 3 | 2 | 1 | yes | place_of_the_parent | Dmel_CG12157 | 0 | 3 | no | no_place | . |
| 54 | Dmel_CG12362 | Dmel_CG5659 | ambiguous | 6 | 2 | 4 | yes | place_of_the_parent | Dmel_CG5659 | 0 | 6 | no | no_place | . |
| 83 | Dmel_CG9518 | Dmel_CG9503 | verified | 1 | 0 | 1 | no | no_place | . | 0 | 1 | no | place_of_another_gene | Dmel_CG45064;Dmel_CG45065 |
| 86 | Dmel_CG6208 | Dmel_CG3988 | verified | 3 | 3 | 0 | yes | place_of_the_parent | Dmel_CG3988 | 0 | 3 | no | no_place | . |
| 87 | Dmel_CG14508 | Dmel_CG4769 | verified | 3 | 1 | 2 | yes | place_of_the_parent | Dmel_CG4769 | 0 | 3 | no | no_place | . |
| 88 | Dmel_CG31003 | Dmel_CG2621 | not_assessable | 0 | 0 | 0 | . | place_of_the_parent | Dmel_CG2621 | 0 | 0 | . | no_place | . |
| 90 | Dmel_CG5078 | Dmel_CG11537 | ambiguous | 5 | 2 | 3 | yes | place_of_the_parent | Dmel_CG11537 | 0 | 5 | no | no_place | . |
| 93 | Dmel_CG32090 | Dmel_CG3161 | ambiguous | 2 | 1 | 1 | yes | place_of_the_parent | Dmel_CG3161 | 0 | 2 | no | no_place | . |

By outcome: `ambiguous` 3, `not_assessable` 1, `verified` 7. By `found_by_a_junction` in `k11_w3` and in `k13_w5`: `.` and `.` 1, `no` and `no` 1, `yes` and `no` 9. **[ran]**

The 19 entries that are not assessable are in no share. As counted: `k11_w3`: `found_by_a_junction` `.` with `no_place` 14, `found_by_a_junction` `.` with `place_of_another_gene` 1, `found_by_a_junction` `.` with `place_of_the_parent` 4; `k13_w5`: `found_by_a_junction` `.` with `no_place` 15, `found_by_a_junction` `.` with `place_of_another_gene` 1, `found_by_a_junction` `.` with `place_of_the_parent` 3. **[ran]**


### 12.3 The two summary files, whole

`panel/truth.k11_w3.summary.json`, whole:

```json
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "rows",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "rows": "75b8d2d30ba0b82b285011dbe2cbb375655c00f11c26d0c9ff8b1dc0dcc4e508",
    "per_junction": "0b88984e17d74b1bcc4b03bba20c47e2cac847e194e0f8b3ee40f783c0ebbdca",
    "junction_table": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
    "places": "8a0bf6e0c0ce4ed945c68f258008108bc46d378c41982c6bb931edcf3b32d45e",
    "alleles:iso1": "04fb83fb1bc4ee18932aadf491adadb3804526f30e798827b0a2955d0385a2a6",
    "alleles:a4": "369dcc4fa42aaf944b882cec35951eafb6205960e7a6bbdd60c6a6d19c4a9985",
    "alleles:a4old": "7ebd14cae1bd855eab23d2786b9c3b27b30afdfac1ae89f1f0d9f2974fa02cf5"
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
  "retrocopy_junctions": {
    "all": 185,
    "eligible": 185,
    "joined": 92,
    "joined_exactly": 86,
    "joined_within_3": 92,
    "joined_on_the_other_strand": 0,
    "joined_in_a_row_that_is_set_aside": 0,
    "row_in_another_state": 0,
    "row_elsewhere_in_the_retrogene": 0,
    "no_row": 93,
    "intron_not_in_the_junction_table": 0,
    "intron_only_under_another_gene": 0,
    "set_aside": 0,
    "uninformative": 0,
    "joined_only_in_a_row_of_another_gene": 0
  },
  "other_junctions": {
    "joined_at_an_end_of_the_stretch": 1,
    "no_row": 13,
    "nothing_at_the_stretch": 1
  },
  "introns_that_another_gene_has_as_well": 0,
  "found_by_a_junction": {
    "verified": {
      "no": 31,
      "yes": 34
    },
    "ambiguous": {
      "no": 8,
      "yes": 5
    },
    "intron_present": {},
    "not_assessable": {
      ".": 19
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no": 29,
      "yes": 33
    }
  },
  "place_at_the_retrogene": {
    "verified": {
      "no_place": 31,
      "place_of_the_parent": 34
    },
    "ambiguous": {
      "no_place": 8,
      "place_of_the_parent": 5
    },
    "intron_present": {},
    "not_assessable": {
      "no_place": 14,
      "place_of_another_gene": 1,
      "place_of_the_parent": 4
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no_place": 29,
      "place_of_the_parent": 33
    }
  },
  "state_in_iso1": {
    "verified": {
      ".": 31,
      "occupied": 33,
      "unknown": 1
    },
    "ambiguous": {
      ".": 8,
      "occupied": 5
    },
    "intron_present": {},
    "not_assessable": {
      ".": 15,
      "occupied": 4
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 29,
      "occupied": 32,
      "unknown": 1
    }
  },
  "state_in_a4": {
    "verified": {
      ".": 31,
      "occupied": 32,
      "unknown": 1,
      "unresolved": 1
    },
    "ambiguous": {
      ".": 8,
      "occupied": 4,
      "unknown": 1
    },
    "intron_present": {},
    "not_assessable": {
      ".": 15,
      "occupied": 3,
      "unknown": 1
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 29,
      "occupied": 31,
      "unknown": 1,
      "unresolved": 1
    }
  },
  "state_in_a4old": {
    "verified": {
      ".": 31,
      "occupied": 31,
      "unknown": 2,
      "unresolved": 1
    },
    "ambiguous": {
      ".": 8,
      "occupied": 4,
      "unknown": 1
    },
    "intron_present": {},
    "not_assessable": {
      ".": 15,
      "occupied": 3,
      "unknown": 1
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 29,
      "occupied": 30,
      "unknown": 2,
      "unresolved": 1
    }
  }
}
```

`panel/truth.k13_w5.summary.json`, whole:

```json
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "rows",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "rows": "2f77a939bf063681fcd201debde8607f4d04d26054d179363476068518e96929",
    "per_junction": "da0d4fb7ced504f29836a9473e3a779966d7479814e6c0c3400f7aacb98cc925",
    "junction_table": "cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1",
    "places": "efc0f49d372752e0e6ea49ceb9107bea0798b5ad25fdabd26b8894315de9b8a9",
    "alleles:iso1": "aa16733c2303298acc5fed2fbd77faaa482f9f255e1e1e27046644f047ad77f2",
    "alleles:a4": "266ea2f2ab87a7496b0032942666b3b2720d1fbce7b6b5fad4f7a113366cb6a0",
    "alleles:a4old": "e2f84b21145166cec6a95f76d5b396ae987017fc0913c89375c50a1bd9ad98b4"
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
  "retrocopy_junctions": {
    "all": 185,
    "eligible": 185,
    "joined": 69,
    "joined_exactly": 65,
    "joined_within_3": 69,
    "joined_on_the_other_strand": 0,
    "joined_in_a_row_that_is_set_aside": 0,
    "row_in_another_state": 0,
    "row_elsewhere_in_the_retrogene": 0,
    "no_row": 116,
    "intron_not_in_the_junction_table": 0,
    "intron_only_under_another_gene": 0,
    "set_aside": 0,
    "uninformative": 0,
    "joined_only_in_a_row_of_another_gene": 0
  },
  "other_junctions": {
    "no_row": 13,
    "nothing_at_the_stretch": 2
  },
  "introns_that_another_gene_has_as_well": 0,
  "found_by_a_junction": {
    "verified": {
      "no": 37,
      "yes": 28
    },
    "ambiguous": {
      "no": 11,
      "yes": 2
    },
    "intron_present": {},
    "not_assessable": {
      ".": 19
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no": 35,
      "yes": 27
    }
  },
  "place_at_the_retrogene": {
    "verified": {
      "no_place": 35,
      "place_of_another_gene": 2,
      "place_of_the_parent": 28
    },
    "ambiguous": {
      "no_place": 11,
      "place_of_the_parent": 2
    },
    "intron_present": {},
    "not_assessable": {
      "no_place": 15,
      "place_of_another_gene": 1,
      "place_of_the_parent": 3
    },
    "verified_without_the_parents_that_no_list_holds": {
      "no_place": 33,
      "place_of_another_gene": 2,
      "place_of_the_parent": 27
    }
  },
  "state_in_iso1": {
    "verified": {
      ".": 37,
      "occupied": 28
    },
    "ambiguous": {
      ".": 11,
      "occupied": 2
    },
    "intron_present": {},
    "not_assessable": {
      ".": 16,
      "occupied": 3
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 35,
      "occupied": 27
    }
  },
  "state_in_a4": {
    "verified": {
      ".": 37,
      "occupied": 27,
      "unresolved": 1
    },
    "ambiguous": {
      ".": 11,
      "occupied": 2
    },
    "intron_present": {},
    "not_assessable": {
      ".": 16,
      "occupied": 2,
      "unknown": 1
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 35,
      "occupied": 27
    }
  },
  "state_in_a4old": {
    "verified": {
      ".": 37,
      "occupied": 27,
      "unresolved": 1
    },
    "ambiguous": {
      ".": 11,
      "occupied": 2
    },
    "intron_present": {},
    "not_assessable": {
      ".": 16,
      "occupied": 2,
      "unknown": 1
    },
    "verified_without_the_parents_that_no_list_holds": {
      ".": 35,
      "occupied": 27
    }
  }
}
```


## 13. Step G: the detector as it stood in run 003, beside the panel

The command ran once and ended with status 0. This is the support of `retrodetector junction-evidence` on the reads of run 001, before any genome evidence. **[ran]**

**For 16 of the 65 verified entries, `parent_detected` is `yes`, and for 49 it is `no`.** That is 24.6%. For the 13 ambiguous entries: 3 `yes` and 10 `no`. For the 62 of the strict reading: 16 `yes` and 46 `no`. The junction table of run 003 could assess every one of these entries: `intron_not_in_the_junction_table` is 0. **[ran]**

- **A positive means that a junction of the parent that the panel shows joined was called. It is an upper bound on the attribution of that signal to this retrogene, and it is not a localization.** The call can come from another copy of the parent or from reads of the parent itself, as run 003 showed for 867 junctions. **[read]** (the specification)
- **A negative means that no matching junction of the parent met the minimum of 10 molecules in these reads.** That is what was observed. It is not a false negative for a locus. The sample is an F1 of A4 and ISO1, and Release 6 does not establish its genotype: whether the sample carries a retrogene, and whether the locus could be called in it, needs evidence from the sample that this run does not have (`docs/dev/truth-sets/DESIGN.md`). **[read]** (the specification)
- **These numbers are development-panel recovery.** The detector will be changed with the panel in view afterward, so they support no held-out claim. **[read]** (the specification)

**`parent_detected_on_resolved` is not reported.** The support table of run 003 does not tell resolved support from the rest. The column is a dot for all 97 entries, and the summary has `the_table_tells_resolved_support` false and no count. It is not zero: it was not measured. **[ran]**

**The depth of the sample.** Run report 001 gives no depth figure. It gives the HiFi file of the sample, `SRR10238607.fastq.gz`, as 1,057,390 reads and 25,844,041,905 bases (its sections 4 and 8). **[read]** Divided by the 143,726,002 bases of Release 6, which `minimap2` printed for `ref.fa` in this run, that is about 180 times the length of the assembly, for both parental genomes of the F1 together. **[inferred]** The minimum is 10 supporting molecules for a junction. **[read]**

`panel/detector.run003.summary.json`, whole:

```json
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "support",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "support": "0edcd690d6a08259f162f2102668e0e525e650b7964f72b2c80ffaf58dc5aabd",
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

#### G1. `parent_detected` (`panel/detector.run003.summary.json`)

| Entries | Entries | The junction table could assess | `intron_not_in_the_junction_table` | `parent_detected` `yes` | `no` | dot |
|---|---:|---:|---:|---:|---:|---:|
| the 65 verified entries | 65 | 65 | 0 | 16 | 49 | 0 |
| the 13 ambiguous entries | 13 | 13 | 0 | 3 | 10 | 0 |
| the 62 verified entries of the strict reading | 62 | 62 | 0 | 16 | 46 | 0 |

#### G2. The 185 junctions that the panel shows as a retrocopy

| Count | Junctions |
|---|---:|
| all | 185 |
| `called` | 52 |
| `support_below_the_minimum` | 2 |
| `no_support` | 131 |
| `intron_not_in_the_junction_table` | 0 |

By the outcome of the entry, from `panel/detector.run003.junctions.tsv`:

| Outcome of the entry | `result` | Junctions |
|---|---|---:|
| `ambiguous` | `called` | 11 |
| `ambiguous` | `no_support` | 28 |
| `verified` | `called` | 41 |
| `verified` | `no_support` | 103 |
| `verified` | `support_below_the_minimum` | 2 |

`parent_detected_on_resolved` in `panel/detector.run003.entries.tsv`: a dot for 97 entries. The summary has `the_table_tells_resolved_support` false and no count of it. **[ran]**

`other_junctions_called` in the table of entries: 0 for 97 entries. **[ran]**


## 14. Step H: the legacy workflow of run 001, beside the panel

The command ran once and ended with status 0. The script did not stop: 144 of the 145 calls lie on a contig that the panel names. **[ran]**

**For 14 of the 65 verified entries, the final table of run 001 has a call at the retrogene of the parent.** That is 21.5%. For 2 it has a call at the retrogene of another gene, for none the parent called elsewhere only, and for 49 no call. For the 13 ambiguous entries: 1, 0, 1, and 11. For the 62 of the strict reading: 14, 2, 0, and 46. **[ran]**

The table of run 001 has 145 rows, as the specification says. **[ran]**

`panel/legacy.run001.summary.json`, whole:

```json
{
  "rule": "docs/dev/truth-sets/bai-panel-matching.md",
  "rule_version": 1,
  "mode": "calls",
  "panel_digest": "9da285ca0ae37e9c032ad00f9fc47a1b8716ef71e20c281299f04ebeb692eb0c",
  "tolerance": 10,
  "inputs_sha256": {
    "calls": "39682980353f7f49a5622caa950221fed5b1726c57e5bb13855362c3ad98a04b"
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
  "calls": 145,
  "calls_on_a_contig_that_the_panel_names": 144,
  "calls_at_a_retrogene_of_the_panel": 21,
  "call": {
    "verified": {
      "call_at_the_retrogene_of_another_gene": 2,
      "call_at_the_retrogene_of_the_parent": 14,
      "no_call": 49
    },
    "ambiguous": {
      "call_at_the_retrogene_of_the_parent": 1,
      "no_call": 11,
      "parent_called_elsewhere_only": 1
    },
    "intron_present": {},
    "not_assessable": {
      "call_at_the_retrogene_of_the_parent": 4,
      "no_call": 15
    },
    "verified_without_the_parents_that_no_list_holds": {
      "call_at_the_retrogene_of_another_gene": 2,
      "call_at_the_retrogene_of_the_parent": 14,
      "no_call": 46
    }
  }
}
```

#### H1. `call` (`panel/legacy.run001.summary.json`)

| Entries | Entries | `call_at_the_retrogene_of_the_parent` | `call_at_the_retrogene_of_another_gene` | `parent_called_elsewhere_only` | `no_call` |
|---|---:|---:|---:|---:|---:|
| the 65 verified entries | 65 | 14 | 2 | 0 | 49 |
| the 13 ambiguous entries | 13 | 1 | 0 | 1 | 11 |
| the 62 verified entries of the strict reading | 62 | 14 | 2 | 0 | 46 |

| Count | Value |
|---|---:|
| `calls` | 145 |
| `calls_on_a_contig_that_the_panel_names` | 144 |
| `calls_at_a_retrogene_of_the_panel` | 21 |


## 15. Step I: resources

The job of steps 0 to E took 17 minutes 9 seconds on 4 cores, and the job of steps F to H took 9 seconds (section 5.1). **[ran]**

#### Resources of the `assembly_junctions.py` commands of step B (`provenance/run-logs/SETTING.NAME.junctions.time`, from `/usr/bin/time -v`)

| Setting | Assembly | Wall time, seconds | User and system time, seconds | Maximum resident set size, kB | The same in GiB |
|---|---|---:|---:|---:|---:|
| `k11_w3` | `ref` | 29.95 | 29.29 | 333,292 | 0.32 |
| `k11_w3` | `iso1` | 37.02 | 36.77 | 345,460 | 0.33 |
| `k11_w3` | `a4` | 39.57 | 39.29 | 348,668 | 0.33 |
| `k11_w3` | `a4old` | 32.99 | 31.88 | 335,124 | 0.32 |
| `k13_w5` | `ref` | 19.67 | 19.53 | 332,612 | 0.32 |
| `k13_w5` | `iso1` | 25.70 | 25.45 | 336,096 | 0.32 |
| `k13_w5` | `a4` | 26.87 | 26.68 | 335,376 | 0.32 |
| `k13_w5` | `a4old` | 25.37 | 25.11 | 334,160 | 0.32 |

#### Wall time of the flank alignments of step D, per setting (16 `minimap2` commands each)

| Setting | What the job printed |
|---|---|
| `k11_w3` | k11_w3 flank alignments: 143 seconds, 4 threads |
| `k13_w5` | k13_w5 flank alignments: 142 seconds, 4 threads |

#### Wall time of each step, as the two job scripts counted it

| Step | Seconds | File |
|---|---:|---|
| 0 | 296 | `provenance/run-logs/main.seconds.41689442.txt` |
| A | 3 | `provenance/run-logs/main.seconds.41689442.txt` |
| B | 255 | `provenance/run-logs/main.seconds.41689442.txt` |
| C | 6 | `provenance/run-logs/main.seconds.41689442.txt` |
| D | 466 | `provenance/run-logs/main.seconds.41689442.txt` |
| E | 2 | `provenance/run-logs/main.seconds.41689442.txt` |
| F | 6 | `provenance/run-logs/panel.seconds.41690233.txt` |
| G | 0 | `provenance/run-logs/panel.seconds.41690233.txt` |
| H | 0 | `provenance/run-logs/panel.seconds.41690233.txt` |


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

The files that stay on cluster storage (97 files, 1,255,927,573 bytes), with path, size, line count, and SHA-256, as in `left-on-cluster.tsv`. They are the junction rows, the tables per junction, the flanks, the flank alignments, and the logs. **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k11_w3.a4.junctions.tsv` | 38,382,127 | 182,650 | `b1af38fcca5fc470f94506a5471368afe631c26926f1655b117224d7d1bf5a2c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k11_w3.a4old.junctions.tsv` | 35,755,292 | 170,401 | `2139634947a8dd5ba0f1c460534834a999eb6db3612b3630cc8873ae8f6a9f4d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k11_w3.iso1.junctions.tsv` | 37,331,107 | 177,168 | `2d24c4c07aa723efdfd7ee43e03694e768f632ee13c72dd6e7a89bf20956c094` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k11_w3.ref.junctions.tsv` | 35,500,579 | 166,473 | `75b8d2d30ba0b82b285011dbe2cbb375655c00f11c26d0c9ff8b1dc0dcc4e508` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k13_w5.a4.junctions.tsv` | 35,673,694 | 169,626 | `7fdf38aaedfe9f120e0589baffe85ef9f33b11e84967b2c8da258cc2776762c7` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k13_w5.a4old.junctions.tsv` | 35,418,163 | 169,011 | `8750a1dacf3492d42d98dcb9311e1699f0552b372927a507c260ad049590757a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k13_w5.iso1.junctions.tsv` | 35,975,876 | 171,043 | `aae7a84d9be353550ab6c95f4e0ee7f14de5e084d1c91228784801a23f1aaf4b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k13_w5.ref.junctions.tsv` | 35,070,650 | 164,647 | `2f77a939bf063681fcd201debde8607f4d04d26054d179363476068518e96929` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k11_w3.a4.per_junction.tsv` | 9,322,743 | 154,744 | `828f38caa0b78e70c5ff24ee073a2e7587a2dc98c0f4db8e7ddfa036746f76b5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k11_w3.a4old.per_junction.tsv` | 9,322,702 | 154,744 | `5cd1e4ae5ce4fa9237368c595ffd56a635a07cfa26f19bbaabc8b9b7f25187ce` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k11_w3.iso1.per_junction.tsv` | 9,322,750 | 154,744 | `3b1794350b066d06da564243da86adc2b93f851391a1ff58486ebb027dc628ea` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k11_w3.ref.per_junction.tsv` | 9,322,683 | 154,744 | `0b88984e17d74b1bcc4b03bba20c47e2cac847e194e0f8b3ee40f783c0ebbdca` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k13_w5.a4.per_junction.tsv` | 9,322,710 | 154,744 | `18f822cb0ab2d5b8ad96e67c8c2aa34a8a536452eca590a72a13dfcb2dc687b7` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k13_w5.a4old.per_junction.tsv` | 9,322,694 | 154,744 | `73bcbf875be6d74929ff9faa292b88924f2804e52aa904edb82b4f558613b7c8` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k13_w5.iso1.per_junction.tsv` | 9,322,741 | 154,744 | `6ce90742484fa25e944ad4a7b591fda632858fc23c52eead6058f496d8038937` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/rows/k13_w5.ref.per_junction.tsv` | 9,322,673 | 154,744 | `da0d4fb7ced504f29836a9473e3a779966d7479814e6c0c3400f7aacb98cc925` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/places/k11_w3.a4.flanks.fa` | 1,806,627 | 6,696 | `d91c82ba094eda21fa0a562bb9ac43c7669aa92786f484986853f34d1f336886` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/places/k11_w3.a4old.flanks.fa` | 1,469,364 | 5,432 | `d11d30c1a44617553f40de8201e3de06aa0be6c7bd56f1ba9828b5738e18fe6d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/places/k11_w3.iso1.flanks.fa` | 1,828,327 | 6,750 | `5af44a912f52cd491cfa589332d5ed3f28c170ff51278e46157c2948a6fdd37a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/places/k11_w3.ref.flanks.fa` | 999,955 | 3,708 | `ce59b1aba2558a29aac63c81c3992f80ed789079c6df1670dfc73bd368b2143f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/places/k13_w5.a4.flanks.fa` | 1,689,082 | 6,260 | `fdff6bfa67e99c13ec5072ede3335c51ceb34b66e62280915e2cfc69e0456a46` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/places/k13_w5.a4old.flanks.fa` | 1,342,021 | 4,962 | `9fa1abea9017eaa966aa337f5e939474c04c923fb067b4a02db76277b764e3dd` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/places/k13_w5.iso1.flanks.fa` | 1,698,505 | 6,270 | `bebfe8b6d9db37792a51ee3a9d569c045c6f7dfdd08ded9030bb353ac363e179` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/places/k13_w5.ref.flanks.fa` | 828,843 | 3,074 | `7ee23cff7f20366f7915c2264c8adf980f479159922cf15de0a2cca234f520c9` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/a4.on_a4.sam` | 43,145,618 | 231,243 | `ea6b1c2902214a80fc5057246fa17ff76b73e892392245df0b5ba5834c2b689d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/a4.on_a4old.sam` | 30,840,597 | 168,373 | `ff43cb50144664a01fe775f8f22678cd4f454e59b69f43f20d419ba1528ac62b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/a4.on_iso1.sam` | 41,544,662 | 219,744 | `ee1de8ba8bcf82495c0548b39cedbda8447e7411786be92322d02630ce2d3553` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/a4.on_ref.sam` | 21,462,133 | 108,436 | `9b7befde60edbe93c3f495af8e2a1d0847c73d3cd3cceb327e841488b0852444` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/a4old.on_a4.sam` | 34,213,480 | 185,419 | `ab66791c571008824a5e6b0dbf3a24449a8175a3d24f64e88db0c93df626860d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/a4old.on_a4old.sam` | 26,095,657 | 143,810 | `d603e794a894a6a1f27187facd26e126c976c42e3a3a90776c5af4b5d0c04e60` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/a4old.on_iso1.sam` | 33,007,697 | 176,244 | `8d28d59741ec3d70949df3644d94272227009f77029b468bc1714cbfcbd869aa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/a4old.on_ref.sam` | 14,113,215 | 71,656 | `c2dd74951dab9b8c03d192e350ae51817234916c5a971672116d90b947fba7ab` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/iso1.on_a4.sam` | 40,856,126 | 214,256 | `25192f24e1d38729a47b4ade20f44c85cc8254521cd504f12db83f67858db47e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/iso1.on_a4old.sam` | 31,888,816 | 171,646 | `98f073d18441e2bee0b20643a4be59a2f6e3fa931dadbeefc634067a9fb9600d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/iso1.on_iso1.sam` | 42,511,565 | 224,241 | `82b7e2bb829ce4ed4bd60dd851d7e044346708ec8d3d8fc14d603d8fd77a5597` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/iso1.on_ref.sam` | 22,668,058 | 112,898 | `8f1a85fbadceef08bb818f2732beb744398ababe51e685045f6e73291affda6b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/ref.on_a4.sam` | 20,358,982 | 103,333 | `7ff9cb5e8ba433cf9379f85000b18ea5db2235c17ea927ef8336cbf229f4e1f3` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/ref.on_a4old.sam` | 14,820,556 | 77,964 | `bc6e0586ccac9765ad6a9307493ad4bc546c9a323d4d69aac9caf4510db7a8dc` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/ref.on_iso1.sam` | 20,563,387 | 104,381 | `00aa2b7c2c539b41103258c726999e0af06e3f2839f19caa3972cd86cdcce6b8` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k11_w3/ref.on_ref.sam` | 7,691,626 | 38,674 | `7f2a5f84bf102b4db366efdeec1bf8bc136a8317d06b835f960f2ecf29467e1e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/a4.on_a4.sam` | 42,636,268 | 228,832 | `a44a3b9d739b742beba468f4931c66d4f3fe7584f3682a8472751ff39e223f4d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/a4.on_a4old.sam` | 30,496,116 | 166,615 | `98c6ac91502c737d88f0c1f2ae0f75e301f4e1bab999477ddcb61f38b9ec917a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/a4.on_iso1.sam` | 41,026,197 | 217,191 | `1b6863eef503903816991735aa28beda981e94b110ccbfc779ff346d4212dc38` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/a4.on_ref.sam` | 21,310,093 | 107,547 | `9c603bcee9fe0c6ff2eb0b2fcf86b57d9d8cc101cc23278cf74c32b58a5f4275` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/a4old.on_a4.sam` | 33,255,320 | 180,494 | `c44f542518b4ccdff320ca062f273586ef5e69c6de1ce026787bf7db3bd6599a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/a4old.on_a4old.sam` | 25,316,519 | 139,744 | `5135160d5344abff7851cd98fa0e2ae8e800c0c91b965040d8a33e88904b5338` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/a4old.on_iso1.sam` | 32,047,687 | 171,302 | `672f56a8714ddbc4270cd39ed9ee55b67dde4d4d44c6c606801cfcd63a4bfa60` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/a4old.on_ref.sam` | 13,771,158 | 69,965 | `89593e9c393ca5a78ef1147d6235e56d1b48c6eadc1653c4a76419494892ee96` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/iso1.on_a4.sam` | 40,564,045 | 212,760 | `5ff1299b748fd947cd88d9f5e204cd39ff6271ff41fcb7ea63c2ef148aed7ef1` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/iso1.on_a4old.sam` | 31,644,030 | 170,149 | `8729bda3efb2c1b5517c10b538773767ce52d40f03c24a66ae2867269a792944` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/iso1.on_iso1.sam` | 42,368,902 | 223,464 | `bbbf8bd7e099885d4243e1497a6928953af7bf523b1fdfd6e0b6d63b2cfbd920` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/iso1.on_ref.sam` | 22,540,090 | 111,913 | `c520eeb282ae8173adb44612b502e955ddbe1fc7e5c748988e02b470e955da2c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/ref.on_a4.sam` | 18,693,401 | 95,734 | `577abf6448efe3f6580f3e0f1820d5065e6032a1530fa3317aa17934e089c3b3` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/ref.on_a4old.sam` | 13,479,366 | 71,801 | `006d72915fec72a5ea104719d1573c8ac5c5ee675f6972dba0db5a8b2cf4fc36` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/ref.on_iso1.sam` | 18,858,771 | 96,743 | `12450b37c8976881311f9d1e62b178dd116ba0d90238e6faeac39e9a0a6ad74e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/flanks/k13_w5/ref.on_ref.sam` | 6,650,891 | 33,658 | `633b18455f041e4a388a773a8095b2814bf973c1ed396edd58ff343e903e7156` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/commit.txt` | 41 | 1 | `9f69bafeddeca73a1cc149b2a9c49b5fa09e7b8a796f7b33f239733c85e6ba19` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/compared.sha256` | 1,981 | 16 | `4634ca77dfbcf5a2c57f31da7c0fe34f0c8fea14aee891541cb18d64a8d3685a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/inputs.check.txt` | 966 | 12 | `830d5a0e491bad6a60b12d27a6db1884bd6e96b52c0fe925b35cc163f1f3f12a` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/inputs.check2.txt` | 525 | 4 | `e9d4cee81e28858fb5ab3ab7c01abeaf08dc495370c3602a0e86a3aea0c53663` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/inputs.junction_table_in_L5.txt` | 166 | 1 | `d9e2b466290b22ef6045ec96d0e7207127d13da91ef34ba07fb9137ec887325f` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/inputs.txt` | 906 | 12 | `4f6daa50fa2c74dbc0563fd912205efe16f208694b746357ef5614c37d357c97` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.a4.junctions.time` | 942 | 23 | `61fccd0fbc29656996eaa69ae7b6fb48cfcb08fcb0f96033ff585ea4de8d350c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.a4.places.txt` | 55 | 1 | `694f00fc608523c6bff8697409069d85c39dacd16a83903b0bb1fb6d31eb9454` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.a4old.junctions.time` | 944 | 23 | `75bd73ec365bf699eaff115d6206981e06a216897a7978e474cdaeb008041678` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.a4old.places.txt` | 55 | 1 | `538c1447743b9e35924ee34544990003a87ddf1d01b996ada4778f0f0a989c90` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.flanks.seconds.txt` | 48 | 1 | `1cdb05d758cd2ec25772d52971a87565d988e6505457eb5493f592da45f0a42d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.iso1.junctions.time` | 944 | 23 | `c10f70805770f2c65e3d2aa824bce1402c6020fc5f11eda9da3a2982eb0d69ce` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.iso1.places.txt` | 55 | 1 | `50c2bb49ae80dafdb9e7df0dae6313d44031cedcd84af8b67727bd9fb3578488` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.ref.junctions.time` | 964 | 23 | `a85a344b7b1119de372c9bd40720d2b21a2889a7de921952d2664ff1d673bd1d` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k11_w3.ref.places.txt` | 54 | 1 | `989a97d4b9463af6b78c5437edb5f496e9802ca750a61928332e37e9be285187` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.a4.junctions.time` | 942 | 23 | `8cb8cdf9dbdcb5612b130eeaf0eefdf89a2c9779071f645cc28ca6fc4db4152c` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.a4.places.txt` | 55 | 1 | `91b6b5aaedeac5b5877536e5806861ffb9c9096f9dfaadf4f93d1d402ce525c2` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.a4old.junctions.time` | 945 | 23 | `f54bae66e5d7543fcd768064821c36cb95f5c1587d632b25863241621f840026` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.a4old.places.txt` | 55 | 1 | `486274bebf25eb8f6d931635478fcbae05c7048899e7c75875e45c9da1b0ac10` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.flanks.seconds.txt` | 48 | 1 | `71cc5be3c570cfdec5433c6aa4fad2d1f7a48a62a3cfc0e695cc3393f52f4055` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.iso1.junctions.time` | 944 | 23 | `1e6df4f4d55f2ab3cf04c0b9e124bf84b0b5513c225af92d0ae8df4468e03104` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.iso1.places.txt` | 55 | 1 | `494bd001fdb401d4a4fecdeceaee63bcd0dfb790a39fd0962bbe1edc3bf96154` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.ref.junctions.time` | 964 | 23 | `f4c9834d3fff22bb23627f07e7f3fed4e965a19cc7c48f940bbc962483b18349` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/k13_w5.ref.places.txt` | 54 | 1 | `730614ee5db388d70bad1f629610db319b7486eb273e1a131af7fdd06a7067b4` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/main.checkout-status.41689442.txt` | 0 | 0 | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/main.done.41689442.txt` | 29 | 1 | `7ab7774dfa449365b734caaa72dc49a4d1bc988499704e2aa3f4f89d3b851399` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/main.seconds.41689442.txt` | 114 | 6 | `d9c92829161aabbd17f8808987dc3aded8d1002500bc57da4ed009c84f19749e` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/main.threads.41689442.txt` | 10 | 1 | `1870d937c9693b90820800aa90711770a6f87332d37124d739da5cbf731121a5` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/panel.checkout-status.41690233.txt` | 0 | 0 | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/panel.freeze-record.sha256` | 316 | 2 | `b58f06bfb001a2677b78a126ceb70fe2c897abab50062707a360b0bb1f47da33` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/panel.seconds.41690233.txt` | 54 | 3 | `aad0d3c1b3e49e285a6644269553d6a7388de97a5595681c1ff4b5c5d00547ff` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/rule.sha256` | 533 | 3 | `754b7f2d89ab47dbc4fcf7f652c6400846e647af2a92c205f11ae6fcd75777aa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/step0.pytest.txt` | 763 | 10 | `8e68f9c6b989dbba2c95d71ab6e94867ee8c15c34c5774ea52a2207d8c13c5ca` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/stepE.checkout-status.txt` | 0 | 0 | `e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/work/logs/stepE.written_at.txt` | 26 | 1 | `4ba2e36838c97380696595dfc246249910e7e97e436aaa4293f5a5455c50ea29` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/rd007_setup-41688247.err` | 8,963 | 121 | `db97e7ee48105b1d6a1f6c6cf1e7f2c674153a9474bed0e51c86accc3e5b9b23` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/rd007_setup-41688247.out` | 14,977 | 249 | `1ad82bee94ebcd4ad5b01b2fd6fcc1e62c643c76361382d8395f10c840ac97fa` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/rd007_main-41689442.err` | 81,685 | 899 | `a143edffac826fd9682a369371aa39b69517667293089b6e2acbdb519fb453d8` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/rd007_main-41689442.out` | 8,460 | 113 | `6fbbe681b954d78f15761073cb30c82f7f9d063bae5d6d39673f520898e8736b` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/rd007_panel-41690233.err` | 4,072 | 43 | `d1a0b085bca3286c165b8e520e94926d8221e0c3d69a4ad5ba1603f270bb0827` |
| `/scratch/rranallo-benavidez/retrodetector-work/run007/hpc/slurm/rd007_panel-41690233.out` | 1,926 | 30 | `2e3c7dd2e08df4743b452e9be6a97708b92c53e284d5ef2831546fa9a7e580c5` |


The run directory is on `/scratch`, which is purged of files that are 30 days old. **[read]** **[proposed]** Say whether the junction rows and the flank alignments of this run are to be kept elsewhere. They can be made again from the alignments of run 004 in about 12 minutes.
