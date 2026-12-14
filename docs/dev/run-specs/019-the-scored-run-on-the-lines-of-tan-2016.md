# Run specification 019: the scored run on the nine lines of Tan et al. 2016

For: the HPC implementation agent
Written by: Claude, 13 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 6 (fly, parent detection), `docs/dev/truth-sets/tan-2016/scoring-rule.md`, and `docs/dev/truth-sets/tan-2016/freeze-record.md`

The number 018 stays with the sequence review of the frozen draw of run 017, which the reviews call run 018 and whose inputs are on project storage under that name. That run comes after this one.

**This is the one run on the held-out data. It is made once.** Run it only from the commit of `dev` that the message that starts the run names (`RUN_COMMIT` below), in which `docs/dev/truth-sets/tan-2016/freeze-record.md` says `Status: frozen`, with its date and the commit of the code that was reviewed. That line is written by a pull request of its own, which Rhyker merges after the review agent has reviewed this specification and the scoring script. Until then the record is a draft, and nothing of this run starts: no index, no mapping, and no sequence of a held-out read parsed. Step A ends the job on a draft, and on a record that is signed for another commit than the one whose files the checkout has.

## Purpose

Ten retrocopies that Tan et al. confirmed by PCR, each in one of nine lines of the DGRP, are the held-out test for short reads (Rhyker, 10 December 2026). Everything until now was simulated data or development data. This run takes the public paired reads of the nine lines through the path that the rule names, and scores the ten events once, with a script and a rule that were fixed beforehand.

It answers one question: **of the ten events, how many have ten distinct molecules at an eligible intron of the parent gene that was named beforehand?** The freeze record names the count that decides (the primary condition), and two other counts of the same reads that are reported beside it and never added to it.

**The run chooses nothing.** Every setting is written here and in the freeze record. No setting, cutoff, condition, read, or event is changed after a table of this run exists.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **One run, one scoring.** Step J runs once, after all nine lines have ended without an error. No line is scored alone, and nothing is scored with a part of the lines.
4. **What may be started again, and what may not.**
   - **A retry is the same run only when all of this holds:** the cluster ended the job for a cause outside the job that is known and written down (a node that failed, a time limit, a full disk, a preemption), the job is started again with the identical script, commit, inputs, and settings, nobody has opened a table of the line, and the whole failed attempt is kept: its logs, and every folder and every file of that line moved aside together, with the summaries beside the tables (`bam/<line>`, `evidence/<line>`, `genome/<line>` with the two files of the line beside it, `junction/<line>`, and `compare/<line>`). The jobs that waited for the failed job are made to wait for its replacement. The report names the job numbers and the cause.
   - **Everything else stops the run for review, with every output unopened:** a command of this specification that ends with an error of its own, a failure that looks like one of the data, and a job that was cancelled or ended for a reason that nobody can name. "Cancelled" alone is no cause. Stop every job, score nothing, and report the message. What happens then is decided by Rhyker with the review agent, since a change after a failure would be a change after the freeze.
   - **Step J is never started a second time by the cluster agent.** If the job of step J is interrupted, for whatever reason, the run stops for review. The scoring script puts no part of a score at the final path: `score/` is there with all five files, or it is not there. A job that is killed outright can leave a private folder beside it, named `.score.not-published-` and some letters, or can end just after the whole score appeared. **Leave whatever is there as it is, unopened, and report it.** A score that is there is never made again.
   - The rehearsal (steps C and I) is there so that the second case does not arise on a held-out read: it runs on development data before any sequence of the nine lines is parsed.
5. **Nobody acts on a table of a line before step J has run.** Do not look into the evidence or the support tables to judge a setting, and report no count of a line by itself beforehand. The checks of the steps are what the job scripts read.
6. Choose no setting from what a table of this run shows.
7. **Look no gene up.** The ten events and their genes are in `assay_events.tsv`, and they are the only genes of which this run says anything by name. For every other gene the report gives counts and no name in its text: not from a list of known retrogenes, not from FlyBase, not from the paper of Tan et al., and not from the web. Do not say of any gene that it has or lacks a copy.
8. Do not commit FASTQ, BAM, or SAM files, the evidence tables, the records tables, or the lists of read names. They hold read names and stay on cluster storage. No table that goes into the report has a read name. **Do not commit a table that has a row for a gene or an intron either, but for the five files of the score** ("Deliverables"). List the paths, sizes, line counts, and checksums of what stays.
9. Read only from the checkout, from the folder of the verified reads, from the work directories of runs 004 and 005 for the three reference files, and from the downloads of run 001 for the two files of ISO1 that the rehearsal reads. Write everything under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run019/work`.
10. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- `C` is a clean clone at `RUN_COMMIT`: the commit of `dev` that the pull request which signs the freeze record made. **`RUN_COMMIT` is given in the message that starts the run, as 40 hex digits, and is typed into the job scripts from that message. It is not read from the checkout.** Every job ends unless its checkout is at that commit and clean.
- Step A checks that the freeze record is signed for a reviewed commit, that this commit is an ancestor of the checkout, that every file that the freeze binds has the content that it had at the reviewed commit, with the status line of the record as the one exception, and that the files are those of the manifest (`docs/dev/truth-sets/tan-2016/freeze_files.py --signed`). The job ends when one of these does not hold.
- Python 3.10 or later. The package and the scripts need nothing beyond the standard library.
- **The package is run from the checkout by `PYTHONPATH`, as written in the steps, and not as an installed command,** and `RETRODETECTOR_REVISION` is taken out of the environment at the start of every job, for the package and for the scripts beside it. So each summary names the commit of the checkout that wrote it, with `+changes` when a tracked file differs, and nothing that was set by hand. The scoring script is given `RUN_COMMIT` and refuses a run of another revision. `git` must be on the path of every job.
- `bwa` 0.7.17-r1188 and `samtools` 1.16.1 with htslib 1.21, as run 010 recorded them. Every job writes what its tools say of themselves into `provenance/versions/` and ends on another version.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `C` | The checkout of this run | yours | step A |
| `READS` | The 24 files of the twelve runs, which run 008 verified and which were copied to project storage | `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/fastq` | SHA-256 of every file, from `left-on-cluster.tsv` of run report 008, by the name of the file |
| `TX` | The spliced transcripts of the annotation of run 005 | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa` | SHA-256 `a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c` |
| `J` | The junction table of the same annotation | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | SHA-256 `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` |
| `GENOME` | Release 6, as run 004 holds it | `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa` | SHA-256 `4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415` |
| `ISO1` | The folder with the public pairs of ISO1, SRR10728584, which are development data. For the rehearsal only | `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads` | `provenance/inputs/downloads.sha256` of run report 001, for the two files |

The lines and their runs are those of `preflight.lines.tsv` of run report 008, column `runs_used`: twelve runs, with all three of line 380. The events are those of `assay_events.tsv`. The freeze record gives the checksums of both tables, and the first block below has them.

**If a file of `TX`, `J`, or `GENOME` is gone from scratch or has another checksum, stop and report.** Nothing is made again from another source without a decision.

`THREADS` is the number of cores of the job. Record it. The alignments do not depend on it (`-K 100000000`).

## Steps

Four kinds of job, each of which starts only when the one before it has ended without an error (with Slurm, `--dependency=afterok`):

1. one job for steps A and B,
2. **the rehearsal:** one job with step C, then steps D to H as written, and then step I,
3. one job for each of the nine lines, with `LINE` set and steps D to H (an array of nine, which can run side by side),
4. one job for step J, after all nine.

Use Bash, with the work directory as the current directory, and start every job script with:

```sh
set -euo pipefail
unset RETRODETECTOR_REVISION
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
mkdir -p provenance/versions
{ samtools --version; bwa 2>&1 || true; python --version; git --version; } \
    > provenance/versions/$JOB.txt
test "$(sed -n 1p provenance/versions/$JOB.txt)" = "samtools 1.16.1"
test "$(sed -n 2p provenance/versions/$JOB.txt)" = "Using htslib 1.21"
grep -q '^Version: 0.7.17-r1188$' provenance/versions/$JOB.txt
S=$C/docs/dev/run-specs/019
B=$C/docs/dev/benchmarks
T=$C/docs/dev/truth-sets/tan-2016
REP8=$C/docs/dev/run-reports/008
RD="env PYTHONPATH=$C/src python -m retrodetector"
EVENTS_SUM=6a3382061c24720815281f75c805eb6539f18c445fc0b947a91cbae0d29c5a59
LINES_SUM=9cff1abac9506ac1d3115505e8948bbaf78d8e01022229d926494ce3fb13a1b3
J_SUM=cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1
TX_SUM=a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c
GENOME_SUM=4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415
```

`JOB` is a name of the job that no other job of the run has: `setup`, `rehearsal`, `line303` to `line859`, and `score`. The first lines end the job unless the checkout is clean and at `RUN_COMMIT` and the tools are those of run 010, and they keep the whole of what the tools say. Record the wall time and the peak memory of every job from `sacct`.

### A. The freeze, the tools, and the inputs

```sh
mkdir -p index
echo $RUN_COMMIT > provenance/revision.txt
python $T/freeze_files.py --signed 2> provenance/freeze-files.check.txt
printf '%s  %s\n' $EVENTS_SUM $T/assay_events.tsv $LINES_SUM $REP8/preflight.lines.tsv \
    $J_SUM $J $TX_SUM $TX $GENOME_SUM $GENOME > provenance/inputs.sha256
sha256sum -c provenance/inputs.sha256 > provenance/inputs.check.txt
tail -n +2 $REP8/left-on-cluster.tsv \
    | awk -F'\t' -v reads=$READS '{n = split($1, part, "/"); print $4 "  " reads "/" part[n]}' \
    > provenance/reads.sha256
test "$(wc -l < provenance/reads.sha256)" -eq 24
sha256sum -c provenance/reads.sha256 > provenance/reads.check.txt
```

The job ends at the first line that does not hold: a freeze record that is a draft or is signed for a commit whose files are not those of the checkout, a file of the freeze with another checksum, or an input that is not the file of the freeze record. **Nothing below starts unless this block has ended without an error.** Put the files of `provenance/` in the report.

**This step reads the 24 files as bytes, to take their checksums, and parses no sequence.** No held-out read is parsed or mapped before the rehearsal has passed.

### B. The two indexes

```sh
bwa index -p index/transcripts $TX
bwa index -p index/genome $GENOME
```

Made new, from the two files that step A has just verified. No index of an earlier run is used.

### C. The rehearsal: reads of development data, as a line

```sh
sed -n '/SRR10728584_[12]\.fastq\.gz$/p' $C/docs/dev/run-reports/001/provenance/inputs/downloads.sha256 \
    | sed "s#  #  $ISO1/#" > provenance/rehearsal-reads.sha256
test "$(wc -l < provenance/rehearsal-reads.sha256)" -eq 2
sha256sum -c provenance/rehearsal-reads.sha256 > provenance/rehearsal-reads.check.txt
python $S/rehearsal_reads.py --r1 $ISO1/SRR10728584_1.fastq.gz \
    --r2 $ISO1/SRR10728584_2.fastq.gz --pairs 2000000 --out rehearsal
LINE=rehearsal
READS=rehearsal/fastq
REP8=rehearsal/tables
```

**The scored run is made once, so its steps run first on reads that are not of the nine lines,** in the same environment, with the same tools, the same indexes, and the same job script. The first two million pairs of the public sample of ISO1, which is development data, are cut into two runs of a line that is called `rehearsal`, with the two tables that the steps read for a line. The last three lines of the block point the steps at them. Steps D to H then run as written, and step I asks the scoring script whether it reads what they wrote.

**If the rehearsal ends with an error, no sequence of the nine lines has been parsed or mapped.** Report the message and stop. A repair is then an ordinary pull request with its review, and a new freeze record, and it costs nothing of the held-out data. If the two files of ISO1 are gone from scratch, say so and stop: the lines are not started without a rehearsal.

### D. A line: every run mapped, counted, and put into one file

`LINE` is the line of the job: one of 303, 306, 335, 380, 399, 427, 437, 714, and 859, or `rehearsal` in the job of the rehearsal.

```sh
RUNS=$(awk -F'\t' -v line=$LINE '$1 == line {print $2}' $REP8/preflight.lines.tsv | tr ';' ' ')
test -n "$RUNS"
mkdir -p bam
mkdir bam/$LINE
for RUN in $RUNS; do
    RG="@RG\tID:$RUN\tSM:$LINE\tPL:ILLUMINA"
    R1=$READS/${RUN}_1.fastq.gz
    R2=$READS/${RUN}_2.fastq.gz
    mkfifo bam/$LINE/$RUN.fifo
    samtools flagstat -O json bam/$LINE/$RUN.fifo \
        > bam/$LINE/$RUN.transcripts.all.flagstat.json &
    bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t $THREADS -R "$RG" \
        index/transcripts $R1 $R2 | tee bam/$LINE/$RUN.fifo \
        | samtools view -F 4 -b -o bam/$LINE/$RUN.transcripts.bam -
    wait $!
    samtools flagstat -O json bam/$LINE/$RUN.fifo \
        > bam/$LINE/$RUN.genome.all.flagstat.json &
    bwa mem -K 100000000 -t $THREADS -R "$RG" \
        index/genome $R1 $R2 | tee bam/$LINE/$RUN.fifo \
        | samtools view -F 4 -b -o bam/$LINE/$RUN.genome.bam -
    wait $!
    unlink bam/$LINE/$RUN.fifo
done
for TARGET in transcripts genome; do
    PARTS=""
    for RUN in $RUNS; do
        PARTS="$PARTS bam/$LINE/$RUN.$TARGET.bam"
    done
    set -- $PARTS
    samtools view -H $1 | grep -v -e '^@RG' -e '^@PG' > bam/$LINE/$TARGET.header.sam
    for PART in $PARTS; do
        samtools view -H $PART | grep '^@RG' >> bam/$LINE/$TARGET.header.sam
    done
    samtools cat -h bam/$LINE/$TARGET.header.sam -o bam/$LINE/$TARGET.bam $PARTS
    samtools flagstat -O json bam/$LINE/$TARGET.bam > bam/$LINE/$TARGET.flagstat.json
    for RUN in $RUNS; do
        samtools view -@ $THREADS -u -d "RG:$RUN" bam/$LINE/$TARGET.bam \
            | samtools flagstat -O json - > bam/$LINE/$TARGET.$RUN.flagstat.json
    done
done
python $S/reads_in.py --lines $REP8/preflight.lines.tsv --runs $REP8/preflight.runs.tsv \
    --line $LINE --bam bam/$LINE --out bam/$LINE/reads_in.tsv
```

- **The two mappings are those of the rule,** and of run 010 on development data: `bwa mem` to the spliced transcripts with the workflow's options and to the genome with its defaults, each with the read group of its run (`-R`) and batches of a fixed size (`-K 100000000`), and `samtools view -F 4`, which keeps the mapped records. A molecule is a line, a read group, and a read name.
- **Every run is counted while it is mapped, also a run that will have no read in the evidence.** `tee` passes everything that `bwa mem` writes, with the reads that it did not map, to `samtools flagstat` through a named pipe, and `wait $!` ends the job when that count fails. `reads_in.py` then ends the job unless `bwa mem` wrote exactly the first and the second mates that the preflight counted in the two files of the run, for both mappings.
- **The runs of a line go into one file,** in the order of `runs_used`, with the header of the first run and the read group of every run. `samtools cat` joins the files as they are, so the records of a read stay together and nothing is sorted. For seven of the nine lines that is one run. **The file of the line is then counted run by run, by read group.** `reads_in.py` ends the job unless the records of each run in the file are the mapped records of that run (as many, all mapped, as many primary, secondary, and supplementary ones, and no more first or second mates than the run has), and unless the file as a whole has what its runs have in it together, count for count. A run that was left out, and a run that was put in twice in the place of another with as many mapped records, are both found so. **The records of a run are selected by the tag itself (`-d "RG:$RUN"`).** `samtools view -r` would also pass a record without a tag, and on the seven lines with one run a record that lost its tag would then go unseen. With `-d` it is in no group, and the whole file has one record more than its runs. A run without any mapped record, or without a read in the evidence, is no error.

**I expect** no secondary record in any file, as in run 010. Report the table of every line (`bam/<line>/reads_in.tsv`).

### E. A line: the evidence at the junctions

```sh
samtools view -h bam/$LINE/transcripts.bam | $RD junction-evidence \
    --junctions $J --outdir evidence --prefix $LINE --sample $LINE
```

The defaults: 10 transcript bases on each side of a junction, at most 10 read bases inserted there, and a minimum of 10 molecules.

### F. A line: the genome records of the supporting reads, and the genome stage

```sh
E=evidence/$LINE/$LINE.junction_evidence.tsv
mkdir -p genome
cut -f3 $E | tail -n +2 | sort -u > genome/$LINE.read_names.txt
samtools view -h -N genome/$LINE.read_names.txt -o genome/$LINE.supporting.sam \
    bam/$LINE/genome.bam
$RD genome-evidence --junctions $J --evidence $E --sam genome/$LINE.supporting.sam \
    --outdir genome --prefix $LINE --sample $LINE --probe 10
```

`--probe 10` is the probe of the rule, and everything else is a default. The genome records are given with their header (`-h`), which the stage checks against the junction table and which the scoring script asks for.

### G. A line: the conditions at the junction

```sh
mkdir -p junction/$LINE
samtools view bam/$LINE/transcripts.bam | python $B/aligned_at_junction.py records \
    --evidence $E --out junction/$LINE/$LINE.records.tsv
python $B/aligned_at_junction.py compare --records junction/$LINE/$LINE.records.tsv \
    --rows genome/$LINE/$LINE.genome_evidence.tsv \
    --introns genome/$LINE/$LINE.genome_intron_support.tsv \
    --gapless 1 3 5 --out junction/$LINE/$LINE.aligned
```

The first command reads the file that step E read, in the same order, and stops when a record is not the one that the evidence table names. The second applies each condition to the rows of the genome stage and counts the molecules of every intron again. It stops when its count without a condition (`as_now`) is not the count of the package for an intron, and the scoring script checks that once more. **No condition can add a molecule.** The scoring script reads three of the counts: `as_now`, `aligned_5_and_boundary_aligned`, and `gapless_5`.

### H. A line: molecules that count for two genes

```sh
mkdir -p compare/$LINE
samtools view bam/$LINE/transcripts.bam | python $B/between_genes.py distances \
    --evidence $E --out compare/$LINE/$LINE.distances.tsv
python $B/between_genes.py compare --evidence $E \
    --rows genome/$LINE/$LINE.genome_evidence.tsv \
    --introns genome/$LINE/$LINE.genome_intron_support.tsv \
    --distances compare/$LINE/$LINE.distances.tsv \
    --out compare/$LINE/$LINE.between_genes
```

Shared support, which the rule reports beside the result and which decides nothing.

### I. The rehearsal: does the scoring script read the line?

```sh
python $S/rehearsal_check.py --lines $REP8/preflight.lines.tsv --support genome \
    --conditions junction --shared compare --junctions-sha256 $J_SUM \
    --revision $RUN_COMMIT --out rehearsal/check.json
```

The scoring script scores the ten events and nothing else, so it cannot run on the rehearsal. This calls the part of it that reads one line, with every check that step J will meet for each of the nine: the settings of the rule, the table of introns by the digest in its summary, both stages for the sample of the line, read groups that are runs of the line, a table of conditions and a table of shared support with the rows and the counts of the package's table, the chain of digests from the evidence table to both, the junction table of the freeze record, and the revision of the run. It also asks that both runs of the rehearsal have reads in the evidence, which shows that the second run of a line arrives there. **The jobs of the nine lines start only when this has ended without an error.**

Put `rehearsal/check.json` and `bam/rehearsal/reads_in.tsv` in the report. The counts in them are a sign that the path ran, and no result: 3.6x of a sample of development data.

### J. Once, after all nine lines: the score

```sh
test "$RUN_COMMIT" = "$(cat provenance/revision.txt)"
python $T/score.py --events $T/assay_events.tsv --lines $REP8/preflight.lines.tsv \
    --support genome --conditions junction --shared compare --out score \
    --events-sha256 $EVENTS_SUM --lines-sha256 $LINES_SUM \
    --junctions-sha256 $J_SUM --revision $RUN_COMMIT
```

**One job, of one owner, and once.** The scoring script reads and checks all nine lines before it scores one event: the ten events and the nine lines by their checksums, every line run alike and as the rule says, with one junction table and one revision, with `--sample` and the name of the line in both stages, with read groups that are runs of the line, with a table of conditions and a table of shared support that each have the rows and the counts of the package's table, and with the digests of every table as the step before it wrote them. The four pins are not optional.

**No part of a score is ever at the final path.** The five files are written into a folder beside `score` that only the owner of the job can read, and that folder becomes `score` in one step when all five are whole. It stays private through that step and is opened to readers after it. An error or an interruption that the script sees takes the private folder away. A job that is killed outright can leave it behind under its own name, `.score.not-published-` and some letters: keep it unopened for the review (rule 4). **A folder `score` that is there is never written into,** so the step cannot run a second time over a first result. If the script ends with an error, report the message and stop. Do not change a file to make it pass, and do not start the job again (rule 4).

An event is `found` when **one** eligible intron has the cutoff or more under a condition. Molecules of two introns are never added: six at one intron of T02 and four at the other are not ten.

## What the report says, and in what order

1. **The primary result,** from `score/tan-2016.summary.json` and `score/tan-2016.events.tsv`: the events that are `found` under `primary_condition` at ten molecules, out of ten and out of those that are assessable, with the result of each of the ten events (`primary_result`).
2. **Beside it, and never added to it:** the same under the two other conditions, and all three at the cutoffs of 5 and 2, as one table of the ten events with `most_<condition>` and the nine results of each.
3. **Every candidate intron** (`score/tan-2016.introns.tsv`, whole): `before`, `supporting`, `resolved`, and the two other counts, with the depth and the lengths of the mates of its line, which are joined from `score/tan-2016.events.tsv` by the event. **`before` and `resolved` are counts of the package** (all molecules that cover the window, and the supporting ones that are shown to lack the intron). `resolved` can be more than the molecules under the primary condition and is no part of them. Say so beside the table.
4. **Shared support of the candidate introns** (`score/tan-2016.shared.tsv`, whole). Its counts are of the package's supporting molecules as well (`counts_are_of`), and it decides nothing. It gives the number of other genes (`other_genes_counted`, all of them, also where the table of the line lists five) and not their names, which stay in the tables of the lines on project storage.
5. **The weaker table, apart** (`score/tan-2016.genes.tsv`, whole). It is never added to the results above.
6. **For every line, as counts without a gene's name:** the reads and the mapped records of each run, the rows and the molecules of the two stages by category, and the introns and genes that reach ten molecules under each of the three conditions (`junction/<line>/<line>.aligned.conditions.tsv`). Nothing in the report lists the genes of a line.
7. That the rehearsal passed, with `rehearsal/check.json`.
8. Wall time, peak memory, and anything surprising.

**Do not interpret the result.** Say what the tables say. Whether an event that is not found is a miss of the detector, a matter of depth, or a copy that differs from the annotated transcript is not decided by this run, and the report does not guess.

## What I expect, written before the run

**Inferred, from the preflight alone, and no result:** if a copy is present once on both chromosomes of an inbred line, holds the junction exactly as the annotated transcript has it, and is covered like the rest of the genome, then the mean number of mates that cover the ten bases on each side of one junction is the sum over the mates of the line of (length - 19) / 168,000,000.

| Event | Line | Eligible | Mean mates over one junction | Chance of ten or more, if the number is Poisson |
|---|---|---|---:|---:|
| T01 | 303 | no | 139.0 | |
| T02 | 399 | yes, two introns | 11.2 | 0.68 for one intron |
| T03 | 303 | yes | 139.0 | 1.00 |
| T04 | 714 | yes | 14.0 | 0.89 |
| T05 | 380 | yes | 20.2 | 1.00 |
| T06 | 859 | yes | 12.3 | 0.78 |
| T07 | 306 | yes | 56.0 | 1.00 |
| T08 | 437 | yes | 38.6 | 1.00 |
| T09 | 335 | yes | 9.4 | 0.46 |
| T10 | 427 | no | 9.9 | |

So with everything in its favor the cutoff of ten would be reached by about 6.8 of the eight eligible events if each had one intron, and by about 7.0 with the two introns of T02 taken as independent. **Four of the eight sit near the cutoff by depth alone** (T02, T04, T06, and T09). That is why the counts at 5 and at 2 are fixed beforehand, and why a result at ten measures the depth as much as the detector. A copy on one chromosome only, a copy that differs from the annotated transcript near the junction, and mates that both cover the junction (one molecule) lower these numbers. Uneven coverage can move the chance of reaching ten either way. I have no number for how the three conditions will differ on these lines. On the pairs of ISO1, which are development data, they called 184, 173, and 162 introns (run report 015).

## Known limits of this run

- Ten published positives, of which eight can be assessed. They were found in sequencing data of the same lines, so they are not a sample of all retrocopies.
- No negative is scored. A gene and line outside the list is not known to lack a copy, and this run gives no specificity and no false discovery rate.
- The result says nothing of where a copy lies, and does not show that the parent is the only gene that its molecules fit.
- The two conditions beside the package's count are counted by a script after the genome stage, from the same rows. They are not rules of the package.
- `genome/<line>.supporting.sam` holds mapped records only, so a read without a genome record is `not_aligned` and counts.
- Pairs that span a junction by no mate are not counted.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/019-the-scored-run-on-the-lines-of-tan-2016` that adds `docs/dev/run-reports/019/` containing:

1. `019-report.md`, as "What the report says" asks, with the commit, the tool versions, the number of threads, the exact job scripts, the job numbers with their state, and every deviation from this specification. A job that was started again is named with the reason.
2. `provenance/`: the files of steps A and C, `provenance/versions/`, the job scripts, and the records of `sacct`. `rehearsal/check.json`, the two tables of `rehearsal/tables/`, and `bam/rehearsal/reads_in.tsv`.
3. `score/`: the five files of `score.py`, as it wrote them.
4. **For every line, the tables that count and name no gene:** `bam/<line>/reads_in.tsv` and the flagstat files of step D, the summary JSON of step E and of step F, `junction/<line>/<line>.aligned.conditions.tsv`, `<line>.aligned.kinds.tsv`, `<line>.aligned.summary.json`, and `<line>.records.summary.json`, and `compare/<line>/<line>.between_genes.summary.json` and `<line>.distances.summary.json`.
5. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and SHA-256 of every file of the run that is not in the folder.

**The tables that have a row for a gene or an intron are not committed, whatever their size** (review agent, 13 December 2026): `<line>.genome_support.tsv` and `<line>.genome_intron_support.tsv`, the tables of `junction/<line>/<line>.aligned` for introns, genes, and junctions, and `<line>.between_genes.introns.tsv` and `<line>.between_genes.gene_pairs.tsv`. They hold the counts of every gene of nine held-out lines, and a later analysis of other genes should be able to start blind. They stay on project storage with everything else, under the access that the folder has, and `left-on-cluster.tsv` lists them. **Before the pull request is opened, search the report folder for `Dmel_`:** it may occur in the five files of `score/` and where the report names a gene of the ten events, and nowhere else. Report the command and what it found.

**Keep everything of this run but the two indexes and the folders of the rehearsal.** Scratch is purged, and this run is not made twice. Copy the work directory without `index/`, `rehearsal/`, and the folders named `rehearsal` to `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019/`, with the folders of any attempt that was moved aside, verify every file there by its checksum, and give the manifest of the copy in the report. If the space is not there, say so before deleting anything, and delete nothing.

The pull request must not change any tracked file outside `docs/dev/run-reports/019/`.
