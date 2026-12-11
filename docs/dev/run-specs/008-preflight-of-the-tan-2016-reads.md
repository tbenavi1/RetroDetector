# Run specification 008: a preflight of the reads of Tan et al. 2016

For: the HPC implementation agent
Written by: Claude, 10 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 6 (fly, parent detection), and `docs/dev/truth-sets/tan-2016/`

**Run this only from a commit of `dev` that contains this specification and `docs/dev/truth-sets/tan-2016/runs.tsv` as merged after review.** If either pull request is still in review, wait.

## Purpose

Ten retrocopies that Tan et al. 2016 confirmed by PCR, in nine lines of the DGRP, are the held-out test of RetroDetector for short reads (Rhyker, 10 December 2026). They are scored once, by a rule that is frozen before anyone looks at a result.

This run comes before the freeze. It fetches the twelve paired runs of the nine lines and measures them, so that the rule can name its reads exactly. It answers four questions.

1. Are the files those that the archive lists, by its checksums?
2. Are the mates of each run in step, and how long are they?
3. What is the depth of each line in paired reads?
4. Is run SRR018591 of line 380 usable? Table S1 of the paper gives it as single reads of 148 bases. The archives give it as paired, with 148 bases a spot, and NCBI's record is reported to give mates of 75 and 73 bases.

## What this run must not do

**It maps nothing and runs no step of RetroDetector on these reads.** No `bwa`, no `minimap2`, no alignment to the transcripts or to the genome, no `retrodetector` command on a read of these lines, and no search of the reads for a sequence of a gene, a junction, or a primer. That holds for a single line and for a few reads as well.

The reason is the held-out claim. A result that is seen before the rule is frozen cannot be unseen, and the lines it touched would have to leave the test. If something in this specification seems to need an alignment, stop and report.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. Do not commit FASTQ files. They stay on cluster storage. List their paths, sizes, and checksums.
4. Do not open the supplemental tables of the paper to choose anything. The runs are those of `runs.tsv`, all twelve.
5. Write everything under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run008/work`.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification. Record the exact commit.
- Python 3.10 or later. The script needs nothing beyond the standard library, and the package need not be installed.

Below, `C` is the checkout, `T` is `$C/docs/dev/truth-sets/tan-2016`, and `S` is `$C/docs/dev/run-specs/008`, as absolute paths. All other paths are relative to the run directory.

## Steps

Use Bash, and start every job script with:

```sh
set -euo pipefail
mkdir -p archive fastq status mates logs
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
```

`RUNS` must be twelve accessions. If not, stop and report.

**Every loop below goes on when one run fails.** A run that cannot be fetched, whose checksum differs, or whose files cannot be read gets a status that says so, and the summary of step D sets it beside the others. Do not take a run out of `RUNS`, and do not write a status or a measurement by hand.

### A. What the archive lists

For each run, fetch the archive's own record of its files. The European Nucleotide Archive gives it as a table:

```sh
for run in $RUNS; do
    curl -sS --fail -o archive/$run.tsv \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=run_accession,sample_accession,experiment_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes" \
        || { rm -f archive/$run.tsv; echo "$run" >> logs/table_not_fetched.txt; }
done
```

Put the tables in the report, whole, and name the runs of `logs/table_not_fetched.txt` if there are any. The script reads the columns by their names, so their order does not matter.

Two comparisons are kept apart in this run, and the report says which is which:

- **The archive of today beside the list.** `$T/runs.tsv` is the list of the runs as it was reviewed, with the reads and bases that the archive gave on 10 December 2026. If the archive's table of today gives other counts for a run, that is reported, in the column `archive_now_as_in_the_list` of step D. It does not stop the run.
- **The files beside the list.** What is in the two files of mates, counted in step C, beside the same list.

Another source for a run, such as the SRA with `fasterq-dump`, is a deviation and no substitute: no checksum of the archive can then be compared, the run stays without a verified status, and the report says which tool and version were tried.

### B. The files and their checksums

Fetch every file that `fastq_ftp` names, into `fastq/`, under the name it has in the archive. The column gives a host and a path without a scheme. Use FTP or HTTPS, whichever the cluster reaches, and record which. A run that the archive gives as paired has two files, `RUN_1.fastq.gz` and `RUN_2.fastq.gz`, and sometimes a third without a number, which holds reads without a mate.

Then, for every run:

```sh
for run in $RUNS; do
    python $S/fastq_mates.py archive --run $run \
        --table archive/$run.tsv --fastq fastq --out status/$run.json
done 2> logs/archive.txt
```

The command computes the MD5 of each file that the archive lists and compares it with the archive's. It writes a status for every run and ends without an error, also when the table or a file is missing, a line of the table is short, or a file cannot be read. The cause is in the `note` of the status. A third file, of reads without a mate, is read once, and its records are counted from the bytes whose checksum is compared. Put `logs/archive.txt` in the report, and the status of every run.

**A file whose checksum differs, that is missing, or that cannot be read is fetched once more, and the command is run again for that run. Once, and no more.** If the status is then still not `verified`:

- for a run that `runs.tsv` marks `yes`, the run is a technical failure. Go on with the other runs. The report is then partial: it says so in its first lines, names the run and what was tried, and the preflight is not complete until the failure is corrected and the steps are run again for that run.
- for SRR018591, which is marked `if_the_preflight_passes`, the answer of step E is no. It is used only with verified checksums.

### C. The mates

```sh
for run in $RUNS; do
    python $S/fastq_mates.py measure \
        --status status/$run.json --out mates/$run.json
done 2> logs/measure.txt
```

The command measures a run only when its status is `verified`, and says so otherwise. It reads both files of mates record by record and writes the number of records of each, whether the names agree in order, and how many mates have each length. It aligns nothing. A file that cannot be read as FASTQ, or whose gzip stream is damaged or cut off, gives a measurement that holds the error, and the run is then not usable. **The measurement takes the MD5 again, of the compressed bytes it reads, and compares it with the status.** If a file was changed after step B, the measurement holds that as its error: run step B and step C again for that run, in that order, and say so in the report. Do not fetch, move, or rewrite a FASTQ file between step B and step C. The largest run has about 162 million pairs, so the loop can be split into one job for each run, with the same command.

### D. The summary

```sh
python $S/fastq_mates.py summarize --runs $T/runs.tsv \
    --status status --mates mates --out preflight
```

It ends with an error when a run has no status, when a verified run has no measurement, when a status or a measurement belongs to another run or to other files, or when a measurement is not of the bytes that the status verified. Report such an error and do not work around it.

Put `preflight.runs.tsv` and `preflight.lines.tsv` in the report, whole, and the status and measurement of every run in the folder. The columns are explained at the top of the script. State for each run:

- its status, and whether its mates are in step. If not, the first names that differ
- the lengths of the mates of each file
- whether the two files hold the records and bases of the list, with or without the reads of a third file, and whether the archive of today gives the counts of the list
- whether it is usable, whether it is used, and its state

**A run that was planned and is not usable counts for nothing.** Its line says `a_planned_run_failed`, and neither its pairs nor its bases are in the depth of the line. That is a finding of the preflight and no reason to change a file.

### E. Run SRR018591

`preflight.runs.tsv` says in the column `used` whether SRR018591 is used. The criterion is that of the scoring rule: the archive's checksums hold, there are two files with the same number of records, the names agree in order, every mate of the first file has 75 bases, and every mate of the second has 73. The two lengths are in `expected_mate_lengths` of `$T/runs.tsv`. Report what was measured for each of these, and the answer. If the mates are in step and have other lengths, the answer is no, and the lengths that were measured go to the review before the rule is frozen. Do not use any other criterion, and do not decide it by looking at reads.

### F. The depth of each line

From `preflight.lines.tsv`: for each of the nine lines the runs that are used and those that are not, the pairs, the bases, the depth at 168 Mb, the lengths of the mates, and the state. The depth is of pairs only. Reads without a mate are counted in `preflight.runs.tsv` and are in no depth. Set the bases beside the table in `$T/README.md`.

### G. Resources

Wall time and peak memory of the measurement of each run, from `/usr/bin/time -v`, and the bytes on scratch.

## Known limits of this run

- It says what the files are. It says nothing about what is in the reads.
- The depth is bases over a genome size, as Table S1 of the paper has it. It is not a measured depth of coverage, which would need an alignment.
- A run that passes here can still be unusable for a reason that only an alignment shows. That would be found in the one scored run, and reported there.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/008-preflight-of-the-tan-2016-reads` that adds `docs/dev/run-reports/008/` containing:

1. `008-report.md` with:
   - the commit, the tool versions, and the date of the fetch
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - in its first lines, whether the preflight is complete or partial, and for a partial one the runs that failed
   - the results of steps A to G, with the tables asked for above
   - a statement, in your own words, that nothing was aligned and no step of RetroDetector was run on these reads, or what was done instead
   - anything surprising
2. `archive/` (the tables), `status/` (one file for each of the twelve runs), and `logs/`.
3. `mates/` (one file for each verified run), `preflight.runs.tsv`, and `preflight.lines.tsv`.
4. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, and checksum of each FASTQ file that stays on the cluster.

The pull request must not change any tracked file outside `docs/dev/run-reports/008/`.
