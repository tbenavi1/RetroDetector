# Run report 010: the short-read stages on the pairs of ISO1

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 11 December 2026
Specification: `docs/dev/run-specs/010-the-short-read-stages-on-the-pairs-of-iso1.md`

Commit: `b2bec05b04dfe370d02c9a5d2019e6040c513e29` on `dev`, the merge of pull request 41, in a new clone. It holds the specification, `docs/dev/benchmarks/tag_places.py`, and `docs/dev/benchmarks/between_genes.py`. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

**No command failed, and no check ended a job script.** The checksum checks and steps A to F ran once each, in the order of the specification, in one job with 32 threads. Step H ran beside it in three tasks of one core each. **[ran]**

**`XA_places_added` of `tags/new.summary.json` is 0, so step G was not run,** and nothing has to be said about it at the top. No genome record is of another length. The three tables of step H equal the committed ones from the third line on. **[ran]**

**This run measures no accuracy.** There is no truth for these reads here. Nothing was compared with the panel of Bai et al., nothing of `docs/dev/truth-sets/bai-panel-curation/` was opened, no default is changed, and no setting was chosen from a table of this run. It used the pairs of ISO1 (SRR10728584) only: it touched no read of Tan et al. and read no file of run 008. **[ran]**

A call here is an intron with ten molecules that are not shown to hold the intron at the gene. `elsewhere` says where a read aligned, away from the intron, and does not establish a copy. This report says of no gene that it has or lacks one. **[read]** (the specification)

## 1. What the run found, in short

<!--INCLUDE:answers-->

## 2. Code, tools, and environment

- Commit `b2bec05b04dfe370d02c9a5d2019e6040c513e29` of `dev`, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run010/RetroDetector`, detached. `git status --porcelain` printed nothing after the setup job, after the main job, and after each task of step H (`tracked changes: []` below, and the four `*checkout-status*` files of `provenance/run-logs/` are empty). **[ran]**
- A fresh environment: `conda create --override-channels -c conda-forge python=3.12 pip`, then `python -m pip install -e .` in the checkout. Python 3.12.16, `retrodetector 0.2.0.dev0`. **[ran]**
- `bwa` 0.7.17-r1188 and `samtools` 1.16.1 in an environment of their own, as the specification names them. This `samtools` uses htslib 1.21, as in runs 006 and 009. **[ran]**
- **Threads: 32** for the main job (`provenance/run-logs/main.threads.41708237.txt`), which is `-t` of the two `bwa mem` commands. Every other command ran on one thread. Step H ran on one core for each table. **[ran]**
- GNU time 1.9, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, conda 26.1.0. The package lists of the two environments are in `provenance/environment/`. **[ran]**
- `PYTHONNOUSERSITE=1` was set in every job, so no Python package of the home directory was used. **[ran]**

What the setup job recorded (`provenance/environment/versions.txt`): **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

## 3. Commands and jobs

The run directory is `/scratch/rranallo-benavidez/retrodetector-work/run010/work`, which was new. The names are those of the specification's table of inputs, and `provenance/scripts/common.sh` sets them. The job scripts are in `provenance/scripts/`, and their output in `provenance/slurm/`. **[ran]**

<!--INCLUDE:jobs-->

The job ids, with what each was for (`provenance/jobids.txt`): **[ran]**

<!--FILE:hpc/run/jobids.txt-->

The names of the inputs (`provenance/scripts/common.sh`), whole: **[ran]**

<!--FILE:hpc/scripts/common.sh-->

The job script of the checks and of steps A to G (`provenance/scripts/main.sbatch`), whole. Each step is a function with the commands of the specification, and each `bwa`, `samtools`, `retrodetector`, and `python` command is under `/usr/bin/time -v -o`: **[ran]**

<!--FILE:hpc/scripts/main.sbatch-->

The job script of step H (`provenance/scripts/paralog.sbatch`), whole: **[ran]**

<!--FILE:hpc/scripts/paralog.sbatch-->

## 4. The checksum checks of the inputs

The main job made these checks before step A, and would have ended if one had failed. **[ran]**

<!--INCLUDE:checks-->

## 5. Deviations from the specification

1. **Step H ran as three tasks of an array job, beside the main job,** each task with the loop of the specification for one read length. The specification says that the three can run side by side. **[ran]**
2. **The standard error of the two `bwa mem` commands is in two files of their own** (`provenance/run-logs/B.bwa_mem.transcripts.stderr.txt` and `B.bwa_mem.genome.stderr.txt`) and not in the standard error of the job. Nothing of it is lost. **[ran]**
3. **`/usr/bin/time -v` is around each side of a pipe,** with `-o` to a file for each command, so that every `bwa`, `samtools`, `retrodetector`, and `python` command has a record of its own. `cut`, `tail`, `sort`, and `cmp` are not under it, and the specification does not ask for that. **[ran]**
4. **Step C writes two things more:** the four direct counts to `C.direct_counts.tsv`, and `XA_places_added` of the new summary to a file, from which the job script decides about step G. **[ran]**
5. **The two indexes were not deleted.** They hold 407 MB under `work/index/`. **[ran]**
6. **The memory asked for was more than was used:** 96 GB for the main job. `sacct` gives 55.5 GB as `MaxRSS` of its batch step, and the largest single command was `samtools collate` with 20.0 GB (section 14). **[ran]**
7. Nothing else differs: the commands, their options, and their order are those of the specification, no command was run twice, no file was changed to make a command pass, and no file of the checkout was changed. **[ran]**

## 6. Step A: the two indexes

`bwa index -p index/transcripts $TX` and `bwa index -p index/genome $GENOME` ended with status 0, in 1 minute 14 seconds and 1 minute 31 seconds (section 14). The standard error of both is in `provenance/slurm/rd010_main-41708237.err`. **[ran]**

## 7. Step B: the pairs, mapped as the rule says

<!--INCLUDE:B-->

## 8. Step C: the tags, in the archived alignment and in the new one

<!--INCLUDE:C-->

## 9. Step D: the evidence at the junctions

<!--INCLUDE:D-->

## 10. Step E: the genome records of the supporting reads, and the genome stage

<!--INCLUDE:E-->

The specification offers no number for these counts and says that on simulated pairs few molecules are resolved. **[read]** Here most supporting molecules are resolved: of the 184 introns that meet the minimum, 179 meet it on resolved molecules alone, and of the 370 junctions, 363. **[ran]** Most of them are resolved as `elsewhere`, which says where a read aligned and establishes no copy. **[read]** (the specification)

## 11. Step F: molecules that count for two genes

**This step describes, and it is no rule.** A molecule that fits another gene better is not thereby shown to come from it, and an intron that would lose its call is not thereby shown to be wrong. The comparison is among the rows of the evidence table, which are the records that cross a junction. **[read]** (the specification)

Neither command stopped with a message. **[ran]**

<!--INCLUDE:F-->

The legacy lists are of another program, with other rules, on the transcripts of another file of the same annotation. A gene in one list and not in the other says nothing by itself. **[read]** (the specification)

## 12. Step G: with the places of tags added

**Skipped, for the reason that the specification gives:** `XA_places_added` of `tags/new.summary.json` is 0, so counting with the places of tags and counting records are the same thing for the new alignment. No file of step G exists. **[ran]**

<!--FILE:work/logs/G.skipped.txt-->

## 13. Step H: the paralog benchmark, made again

<!--INCLUDE:H-->

## 14. Wall time and peak memory

<!--INCLUDE:times-->

## 15. Anything surprising

1. **`samtools collate` used 20 GB of memory,** far more than any other command. The specification warns of some gigabytes for `tag_places.py`, which used 1.4 GB and 1.5 GB. **[ran]**
2. **Step C took 75 of the 116 minutes of the main job:** 39 minutes for the archived alignment and 31 for the new one, for an audit that found what was expected. The genome stage of step E took 8 seconds. **[ran]**
3. **The archived alignment is smaller than the new one** by 6,839,658 records and 1,294,009 reads with a mapped record (section 8). I did not look for the cause. **[ran]**
4. **One pair of genes has 4,065 molecules at both,** and the 38 pairs together have 4,659 (a molecule at two pairs is counted at both). So the counts of molecules at two or more genes in step F are mostly the counts of that one pair. Both of its genes have one called intron. I did not look at what the genes are. **[ran]**
5. **Six of the ten pairs are the pairs among four genes,** each pair with 19 molecules, all of which fit both genes alike by both measures. **[ran]**
6. **Every intron with support is `junction_informative` `yes`,** so the split by `yes`, `no`, and `unknown` that the specification asks for has one line. **[ran]**
7. **Most supporting molecules are resolved,** where the specification expects few for simulated pairs (section 10). **[ran]**
8. The second line of the three tables of step H names htslib 1.21, and the committed tables name htslib 1.16. The tables are the same from the third line on. **[ran]**

## 16. Known limits

These are the limits that the specification states. **[read]**

- One sample of the strain of the reference, with pairs of 150 bases. Most runs of the lines of Tan et al. have mates of 45 to 75 bases. **[read]**
- No truth. **[read]**
- The legacy lists are of another program, with other rules for a pair and for other places of a read. **[read]**
- The edit distance of a record says how well the aligned part fits. The second measure adds the clipped bases. Neither is the score of the aligner, and neither was chosen from data. **[read]**
- `genome/supporting.sam` holds mapped records only, so a read without a genome record is `not_aligned` and counts. **[read]** Here 10 molecules have no genome record that could be used. **[ran]**

## 17. The files of this folder, and what stays on the cluster

| Path | What |
|---|---|
| `010-report.md` | this report |
| `bam/transcripts.flagstat.txt`, `bam/genome.flagstat.txt` | step B |
| `tags/audit.tsv`, `tags/archive.summary.json`, `tags/new.summary.json` | step C |
| `evidence/iso1/iso1.junction_evidence.summary.json` | step D: the summary |
| `genome/iso1/iso1.genome_evidence.summary.json` | step E: the summary |
| `genome/iso1/iso1.genome_support.tsv`, `genome/iso1/iso1.genome_intron_support.tsv` | step E: the support of each junction and of each intron (165,819 and 122,936 bytes) |
| `compare/between_genes.summary.json`, `compare/between_genes.legacy.tsv` | step F |
| `compare/between_genes.introns.tsv`, `compare/between_genes.gene_pairs.tsv` | step F: one line for each intron and for each pair of genes (93,537 and 2,336 bytes) |
| `benchmark/calls_150.tsv`, `benchmark/calls_76.tsv`, `benchmark/calls_45.tsv` | step H: the three tables. There is no difference file |
| `left-on-cluster.tsv` | path, size, line count, and SHA-256 of each file that stays on the cluster |
| `files.sha256` | SHA-256 of every file of this folder but itself |
| `provenance/scripts/` | the job scripts and the scripts that made this report |
| `provenance/slurm/` | standard output and standard error of every job |
| `provenance/run-logs/`, `provenance/time/` | the checks, the logs, and the records of `/usr/bin/time -v` |
| `provenance/environment/` | versions and the package lists |
| `provenance/report/` | the template of this report and the generated tables |
| `provenance/jobids.txt`, `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv` | the jobs |

Every table of points 4 and 5 of the deliverables is under 5 MB and is in the folder. Step G did not run, so point 6 has no file. **[ran]**

No FASTQ, BAM, or SAM file and no evidence table is in the folder. The repository's `.gitignore` leaves out folders named `logs`, so the logs of the run are under `provenance/run-logs/` and `provenance/time/`. **[ran]**

What stays on the cluster (<!--LEFT_COUNT-->), from `left-on-cluster.tsv`. A BAM file has no line count: **[ran]**

<!--LEFT_TABLE-->

**The two indexes were not deleted** (`work/index/`, 407 MB), and they are not in the table. The run directory with the environments and the clone holds 16 GB on scratch (`du -sh`). **[ran]** Scratch is purged on Fridays of files older than 30 days, so the first purge that can take these files is that of Friday 15 January 2027. **[inferred]** (from the cluster's policy as I have it noted)
