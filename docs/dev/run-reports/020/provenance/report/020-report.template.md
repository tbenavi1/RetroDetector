# Run report 020: the mapped reads of line 335 at the junction of T09

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 14 December 2026
Specification: `docs/dev/run-specs/020-the-mapped-reads-of-line-335-at-the-junction-of-t09.md`

<!--INCLUDE:flag-->

**All of it ran, in one Slurm job, once:** the start block and steps A to E, in the order of the specification. No command failed, and nothing was started again. **[ran]**

**This is an exploratory analysis of one gene in one line, after the test on Tan et al. 2016. It is not a second scoring.** The result of run 019 for T09 is zero and stays zero, whatever this run shows. **[read]** (the specification)

**This report does not interpret beyond the table of outcomes of the specification.** It does not say that the line has or lacks a copy, and it does not say where reads were lost. No outcome of this run says either. **[read]** (the specification)

**No gene was looked up.** Nothing in this report comes from FlyBase, from a list of known retrogenes, from the paper of Tan et al., or from the web. The gene of this run is the one that the specification names, `Dmel_CG3631`. **[ran]**

`RUN_COMMIT`: `58da2bb9fc9361034bc12d4e85f3a9e4039329e5`, typed into the job script from the message that started the run, in a new clone. The job tested that its checkout was at that commit and clean. **[ran]**

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what precedes. **[proposed]** a suggestion, not carried out.

## 1. The outcome

<!--INCLUDE:outcome-->

## 2. Whether a record passes the screen of run 019 at the junction of the assay

<!--INCLUDE:agrees-->

## 3. The reading at the intron of the assay and at the comparator

<!--INCLUDE:reading-->

## 4. The molecules that read as spliced, set against the screen of run 019

<!--INCLUDE:screen-->

## 5. This run beside run 019, intron by intron

<!--INCLUDE:beside-->

## 6. The points table

<!--INCLUDE:points-->

## 7. The other four introns

<!--INCLUDE:others-->

## 8. The share of mapped reads of each run

<!--INCLUDE:share-->

## 9. Wall time, peak memory, and anything surprising

<!--INCLUDE:job-->

<!--INCLUDE:records-->

**Anything surprising.** I have none to report beyond what the sections above say, and I add no explanation to them. The specification wrote that it had no expectation of which outcome the real reads give. **[ran]**

What the specification expected before the run, as mean mates from the preflight and the reference alone (**[read]**, its section "What I expect"), is 14.0 mates that read `spliced` at the intron of the assay if a copy with this junction is on both chromosomes, or 10.4 with the share of mapped reads of the line applied, and about 30 that read `with_intron` there. The specification says that these are mates, that the rule counts distinct molecules, and that the numbers calibrate nothing. The counts of this run are in section 1. **[read]**

## 10. Code, tools, and the job

- **Commit.** `58da2bb9fc9361034bc12d4e85f3a9e4039329e5` of `dev`, the merge of pull request 73, in a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run020/RetroDetector`. It was the head of `dev` when it was cloned. **[ran]**
- **The checkout stayed clean.** The start block tested it, and the last line of the job printed that `git status --porcelain --ignored` has no line. It has none now either. `PYTHONDONTWRITEBYTECODE=1` was set in the job. **[ran]**
- **The inputs.** Step A printed `OK` for each of the six files of `provenance/inputs.sha256`, before anything else was read: the three reference files on scratch, and the three files of run 019 on project storage. **[ran]**
- **The tools.** `samtools` 1.16.1 with htslib 1.21, Python 3.12.16, and git 2.47.3 (`provenance/versions.txt`, whole). They are the two environments that run 019 used, as they stand on scratch (section 11, point 1). **[ran]**
- **The job.** One job, 4 cores and 32G asked, on one node. Every command ran on one thread. `LC_ALL=C`, `PYTHONNOUSERSITE=1`, and `TMPDIR` on scratch were set, as in run 019. **[ran]**
- **The commands of the steps are the text of the specification, byte for byte.** `provenance/scripts/make_job_script.py` copied the six shell blocks out of the markdown file of the checkout into the job script, and I compared each block with the script, and their order, before the job was submitted. **[ran]**

The job script (`provenance/scripts/run020.sbatch`), whole: **[ran]**

<!--FILE:hpc/scripts/run020.sbatch-->

What the job printed (`provenance/slurm/rd020-<job>.out`), whole: **[ran]**

<!--FILE:SLURM_OUT-->

## 11. Deviations from the specification, and what I added to it

1. **Where the tools come from.** The specification says "`samtools` 1.16.1, as in run 019" and gives no path. I put the two environments of run 019 on the `PATH` of the job (`run019/env` for Python and `run019/tools` for `samtools`), unchanged since run 019. Rule 7 lists what the run reads, and those two folders are not in the list. I made no new environment, so that the run stayed one job and nothing of it ran on a login node. **[ran]**
2. **Lines around the blocks of the specification.** The job script sets the names that the specification leaves to the cluster (`C`, `RUN_COMMIT`, `J`, `TX`, `GENOME`, and `R19`), the `PATH`, and the settings of section 10, and changes into `work/`. It prints one line about the job, prints where the three tools are (`which`), turns on `set -x` with the time of day after the start block, and at the end prints the number of lines of `git status`. None of this changes an option of a command. **[ran]**
3. **The logs of Slurm are beside `work/`,** in my job folder, since the start block makes the four folders of `work/` itself. They are in this folder under `provenance/slurm/`. **[ran]**
4. **What ran on a login node, and what did not.** No step ran on a login node. Before the job I made the clone, read the specification and the source of its script, looked at the names and the sizes of the six input files (`stat`, no content), read the three lines of `left-on-cluster.tsv` of run report 019 in the checkout that name the three files of run 019, and wrote the job script with the Python of the system, which read the markdown file alone. After the job I made the tables of this report from the files of `out/` with the Python of run 019, and took the sizes, the line counts, and the checksums of the two tables of records. **[ran]**
5. **What I opened.** The files of `out/`, the two summaries of `records/`, `provenance/`, and the logs of the job. **I did not open the two tables of records, which have read names, and I did not open the table of introns of run 019.** `wc -l` and `sha256sum` read the two tables of records as bytes, and their checksums are those that step D wrote into `out/t09.summary.json`. I opened no other table of run 019, no record of another gene, and no raw read. **[ran]**
6. **A check for read names that does not read them.** The script that put this folder together does not open the two tables of records, so it cannot compare the folder with their names. It refuses instead any word of the folder that has the form of a name of a read of an archive run (three capital letters ending in `RR`, digits, a point or a slash, and digits), any table with a column `read_name`, and any stretch of twenty or more letters of `ACGTN` outside `locus/t09.locus.json`, which holds reference sequence. It found none. **[ran]**

No setting was chosen from a table, and no step was repeated with another setting. **[ran]**

## 12. What stays on the cluster

The two tables of the records step have read names. They stay under `/scratch/rranallo-benavidez/retrodetector-work/run020/work/records/` and are in no commit (`left-on-cluster.tsv`): **[ran]**

<!--LEFT_TABLE-->

Scratch is purged after 30 days, and the specification asks for no copy of them, so I made none. **[ran]** Steps B and C would write both again from the two files of records of run 019 on project storage and the three reference files, which are on scratch too. **[inferred]**

## 13. The files of this folder

- `020-report.md`, this report. **[ran]**
- `provenance/`: `inputs.sha256` and `versions.txt` as the job wrote them, `scripts/` (the job script and every script of mine), `sacct.tsv` and `sacct.maxrss.tsv`, `jobid.txt`, `slurm/`, and `report/` with the template of this report. **[ran]**
- `locus/t09.locus.json`, which holds reference sequence and no read. **[ran]**
- `out/`: `t09.reading.tsv`, `t09.points.tsv`, `t09.screen.tsv`, `t09.summary.json`, `t09.run019_introns.tsv`, and `t09.run019_introns.tsv.summary.json`, as the job wrote them. They are the only tables of counts in the folder. **[ran]**
- `records/transcripts.records.tsv.summary.json` and `records/genome.records.tsv.summary.json`, which count the records that were read and name none. **[ran]**
- `left-on-cluster.tsv`, and `files.sha256` over everything in the folder but itself. **[ran]**
