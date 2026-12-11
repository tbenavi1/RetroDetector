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
mkdir -p archive fastq mates logs
RUNS=$(tail -n +2 $T/runs.tsv | cut -f2)
```

`RUNS` must be twelve accessions. If not, stop and report.

### A. What the archive lists

For each run, fetch the archive's own record of its files. The European Nucleotide Archive gives it as a table:

```sh
for run in $RUNS; do
    curl -sS --fail -o archive/$run.tsv \
        "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=$run&result=read_run&fields=run_accession,sample_accession,experiment_accession,library_layout,read_count,base_count,fastq_ftp,fastq_md5,fastq_bytes"
done
```

The first line of each table must name `fastq_ftp` as its column 7 and `fastq_md5` as its column 8 (`head -1 archive/$run.tsv | cut -f7,8`), since step B cuts those two columns. If the archive orders its columns otherwise, take the two columns by their names and say so.

Put the twelve tables in the report, whole. For each run, state the `sample_accession`, the layout, the number of FASTQ files, and whether `read_count` and `base_count` equal those of `$T/runs.tsv`. A difference is reported and does not stop the run.

If the archive cannot be reached from the cluster, or lists no FASTQ file for a run, report that for the run and go on with the others. Another source for the same run, such as the SRA with `fasterq-dump`, is a deviation: say which tool and version, and that no checksum of the archive could then be compared.

### B. The files

Fetch every file that `fastq_ftp` names, into `fastq/`, under the name it has in the archive. The column gives a host and a path without a scheme. Use FTP or HTTPS, whichever the cluster reaches, and record which. A run that the archive gives as paired has two files, `RUN_1.fastq.gz` and `RUN_2.fastq.gz`, and sometimes a third without a number, which holds reads without a mate.

Compare the MD5 of every file with `fastq_md5`:

```sh
for run in $RUNS; do
    paste -d ' ' <(tail -n +2 archive/$run.tsv | cut -f8 | tr ';' '\n') \
                 <(tail -n +2 archive/$run.tsv | cut -f7 | tr ';' '\n' | sed 's#.*/#fastq/#')
done | sed 's/ /  /' > logs/archive.md5
md5sum -c logs/archive.md5 | tee logs/md5.check.txt
```

Every file must say `OK`. A file that does not is fetched once more. If it differs again, report it, leave that run out of step C, and go on. Report the size of every file, and of a third file its number of records (`zcat FILE | awk 'NR % 4 == 1' | wc -l`).

### C. The mates

```sh
for run in $RUNS; do
    python $S/fastq_mates.py measure --run $run \
        --mate-1 fastq/${run}_1.fastq.gz --mate-2 fastq/${run}_2.fastq.gz \
        --out mates/$run.json
done
python $S/fastq_mates.py summarize --runs $T/runs.tsv --mates mates --out preflight
```

The first command reads both files of a run record by record and writes the number of records of each, whether the names agree in order, and how many mates have each length. It aligns nothing. The largest run has about 162 million pairs, so give it a job of its own.

If a run has only one file, do not run the command for it. Report the run as single, with the lengths of its reads (`zcat FILE | awk 'NR % 4 == 2 {n[length($0)]++} END {for (l in n) print l, n[l]}'`), and stop before `summarize`, which needs all twelve.

Put `preflight.runs.tsv` and `preflight.lines.tsv` in the report, whole, and the twelve JSON files in the folder. State for each run:

- whether the mates are in step, and if not the first names that differ
- the lengths of the mates, and whether the two files have the same lengths
- whether the records and the bases are those of the archive's table

### D. Run SRR018591

`preflight.runs.tsv` says in its last column whether SRR018591 is used. The criterion is that of the scoring rule: the archive's checksums hold (step B), there are two files with the same number of records, the names agree in order, every mate of the first file has 75 bases, and every mate of the second has 73. The two lengths are in `expected_mate_lengths` of `$T/runs.tsv`. Report what was measured for each of these, and the answer. If the mates are in step and have other lengths, the answer is no, and the lengths that were measured go to the review before the rule is frozen. Do not use any other criterion, and do not decide it by looking at reads.

### E. The depth of each line

From `preflight.lines.tsv`: for each of the nine lines the runs that are used, the pairs, the bases, the depth at 168 Mb, and the lengths of the mates. Set the bases beside the table in `$T/README.md`.

### F. Resources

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
   - the results of steps A to F, with the tables asked for above
   - a statement, in your own words, that nothing was aligned and no step of RetroDetector was run on these reads, or what was done instead
   - anything surprising
2. `archive/` (the twelve tables), `logs/archive.md5`, and `logs/md5.check.txt`.
3. `mates/` (the twelve JSON files), `preflight.runs.tsv`, and `preflight.lines.tsv`.
4. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, and checksum of each FASTQ file that stays on the cluster.

The pull request must not change any tracked file outside `docs/dev/run-reports/008/`.
