# Freeze record: the test on the retrocopies of Tan et al. 2016

**Status: frozen on 13 December 2026, with the code of commit f4b58f25437ba21c6d4700536dd184456fcca8b5.**

This record becomes the freeze when the line above is replaced, in a pull request of its own, by the one line `**Status: frozen on <date>, with the code of commit <commit>.**`. The commit is the one of `dev` that the review agent reviewed (R), with all 40 digits. That pull request changes the status line of this file and the line of this file in `freeze-files.sha256`, and nothing else, and Rhyker merges it. `freeze_files.py --signed` checks all of that against R: one status line, R an ancestor, every bound file as at R, this record as its draft at R but for the status line, and the manifest as at R but for the line of this record. The commit that the merge makes (S) is the commit of the run. It is given to the cluster agent in the message that starts the run, and every job ends unless its checkout is clean and at S. Run specification 019 ends its first job on a draft.

**Until the freeze, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.** After it, the one run is made from a commit of `dev` that contains this record, and nothing that this record binds changes before the report of that run.

## What is tested

The ten retrocopies that Tan et al. 2016 confirmed by PCR, each in one line of the DGRP, in the public paired reads of those nine lines. The rule is `scoring-rule.md`, version 1, and the scoring script is `score.py`, which names the same version.

- **Primary result:** the events with at least ten distinct molecules at one eligible intron under the condition `aligned_5_and_boundary_aligned` (boundary-aligned support). The number that are `found`, out of ten, and out of the eight that can be assessed.
- **Beside it, fixed beforehand, and never added:** the same condition at five and at two molecules, and the two other conditions, `as_now` (the count of the package, reference-span support) and `gapless_5`, each at ten, five, and two.
- **Denominators:** ten events. Eight are assessable, with nine eligible introns (`assay_events.tsv`). T01 and T10 are `not_assessable` in this analysis. A search for the sequence of the copy of T01 is a separate analysis and does not change this result. Low depth never changes which events are assessable.
- **Apart, and never added:** the weaker table for each parent gene, and the shared support of the candidate introns.

**Who decided what.** Rhyker decided on 10 December 2026 that these data are the held-out test for short reads, scored in one run with a rule frozen beforehand, with ten molecules as the primary cutoff and five and two as a fixed secondary table. The primary condition was proposed by Claude and supported by the review agent on 13 December 2026. It is Rhyker's decision, which he makes by merging the pull request that signs this record.

## The reads

Twelve runs of nine lines, 24 files, as run 008 downloaded and verified them. The lines and their runs are `preflight.lines.tsv` of run report 008, column `runs_used`, and all nine lines are `ok`.

| Line | Runs |
|---|---|
| 303 | SRR835228 |
| 306 | SRR835242 |
| 335 | SRR018521, SRR018522 |
| 380 | SRR018592, SRR018593, SRR018591 |
| 399 | SRR933575 |
| 427 | SRR933577 |
| 437 | SRR835333 |
| 714 | SRR933588 |
| 859 | SRR933600 |

- **SRR018591 of line 380 is used.** The rule accepts it if the preflight confirms two files of mates with the same number of records, with one length in each: 75 and 73. The preflight counted 10,046,350 records in each file, with names that agree in order, every first mate with 75 bases and every second with 73, and no read without a mate, and gave the run the state `passed` (`preflight.runs.tsv` and section 1 of run report 008).
- The 24 files are in `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/tan-2016-reads/fastq`, where the cluster agent copied them from the scratch folder of run 008. The run verifies each against the SHA-256 of `left-on-cluster.tsv` of run report 008 before it maps anything.
- Every run is its own read group. A molecule is a line, a read group, and a read name.

## Checksums

| What | SHA-256 |
|---|---|
| `assay_events.tsv`, the ten events with their candidate and eligible introns | `6a3382061c24720815281f75c805eb6539f18c445fc0b947a91cbae0d29c5a59` |
| `preflight.lines.tsv` of run report 008, the nine lines with their runs | `9cff1abac9506ac1d3115505e8948bbaf78d8e01022229d926494ce3fb13a1b3` |
| The junction table of the annotation of run 005, `fly.junctions.tsv` | `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` |
| The spliced transcripts of the same annotation, `fly.multiexon.fa` | `a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c` |
| Release 6, as run 004 holds it, `ref.fa` | `4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415` |

The first three are given to the scoring script, with the revision of the code as its fourth pin. All five are checked by the first job of the run. The two indexes are made new in the run from the two FASTA files, after that check.

## The code

**`freeze-files.sha256` lists every file that this record binds, with its SHA-256:** the package (`src/retrodetector/`) and `pyproject.toml`, the two scripts beside it that the run counts with (`docs/dev/benchmarks/aligned_at_junction.py` and `between_genes.py`), everything in this folder, the three tables of run report 008 that the run reads, the checksums of the downloads of run 001 that name the two files of ISO1 of the rehearsal, and run specification 019 with its scripts. `freeze_files.py --check` compares, the first job of the run ends when a file differs, and a test of the repository fails when one is changed.

The signing line gives the commit of `dev` at which those files were reviewed. Between that commit and the commit of the run, no file of the manifest but this record differs, and this record differs in its status line only. `freeze_files.py --signed` checks that, and the first job of the run runs it.

- `bwa` 0.7.17-r1188 and `samtools` 1.16.1 with htslib 1.21, as run 010 recorded them. Every job of the run keeps what its tools say of themselves and ends on another version.
- The package is run from the checkout of the run, which must be clean, and every summary names its commit. The scoring script refuses a run of another revision, and a run whose stages or whose two steps at the junction are of two revisions.

## The path, with every setting

As in run specification 019, which holds the exact commands.

1. `bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -R <read group>` to the spliced transcripts, and `bwa mem -K 100000000 -R <read group>` to the genome, for every run. `samtools view -F 4`. The runs of a line are joined as they are, in the order of the lines table.
2. **Places of a read:** the records that `bwa` writes. A place that is only in an `XA` tag is not counted. On the real pairs of ISO1 with these options, run 010 found no record with an `XA` tag and no place that was only in a tag.
3. `retrodetector junction-evidence` with its defaults: ten transcript bases on each side of a junction, at most ten read bases inserted there, a minimum of ten molecules. `--sample` is the line.
4. `retrodetector genome-evidence --probe 10`, with its other defaults, on the genome records of the supporting reads with their header. `--sample` is the line.
5. `aligned_at_junction.py records` and `compare --gapless 1 3 5` on the same alignments and the rows of step 4, for the three conditions.
6. `between_genes.py distances` and `compare`, for the shared support.
7. `score.py`, once, after all nine lines, with the four pins of this record. It writes its five files together or not at all, into a folder that is not there yet.

**What is published and what is kept.** The five files of the score, the counts of each line that name no gene, the provenance, and an inventory of every file with its SHA-256 go into the report. The tables with a row for a gene or an intron of a line stay on project storage, whatever their size, with the names of the other genes of the shared support.

Nothing is tuned on the nine lines, and no setting is chosen from a table of the run.

## Failures and retries, fixed beforehand

- The steps of a line are rehearsed first, in the same jobs, on two million pairs of ISO1, which is development data. The first job reads the 24 files as bytes, for their checksums. No held-out sequence is parsed or mapped before the rehearsal has passed. If it fails, a repair is an ordinary pull request with a new freeze record.
- **A retry is the same run only when** the cluster ended the job for a known cause outside the job, the script, the commit, the inputs, and the settings are identical, nobody has opened a table of the line, and the whole failed attempt is kept with its logs. The jobs that waited are made to wait for the replacement, and the report names it.
- **Everything else stops the run for review, with every output unopened:** a command that ends with an error of its own, a failure of the data, and a job that was cancelled or ended for a reason that nobody can name. Rhyker decides with the review agent what happens then.
- **The scoring is never started a second time.** An interruption of that job stops the run for review. The script leaves no file unless all five are whole, and a score that is there is never made again.
- The scoring script reads and checks all nine lines before it scores one event. No line is scored alone.

## What the result will and will not say

It is the recovery of support at introns that were listed beforehand, for ten published positives that PCR supports. It does not establish the exact sequence of a copy, that the parent is the only gene its molecules fit, or where a copy lies. No negative is scored, so it gives no specificity, and ten positives that were found in sequencing data of the same lines give no sensitivity for a population. Five of the nine lines have 16x to 19x, and line 380 has 27.1x with its three runs, so a result at ten molecules measures the depth as much as the detector, which is why the counts at five and at two are fixed here (`scoring-rule.md`).
