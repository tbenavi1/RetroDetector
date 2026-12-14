# Run specification 020: the mapped reads of line 335 at the junction of T09

For: the HPC implementation agent
Written by: Claude, 14 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 6 (fly, parent detection), and `docs/dev/truth-sets/tan-2016-result.md`

**This is an exploratory analysis after the test, with its protocol fixed before any more data are opened.** It is not a second scoring. The result of run 019 for T09 is zero and stays zero, whatever this run shows. Run it only from the commit of `dev` that the message that starts the run names (`RUN_COMMIT` below), after the review agent has reviewed this specification and its script, and after Rhyker has merged them.

## Purpose

Run 019 found no molecule at the junction that the PCR assay of T09 names, in line 335 and its gene `Dmel_CG3631`. The count was zero before the genome stage too (`before` 0, and the intron is not in the table of the line), so neither the genome stage nor the two stricter conditions took anything away. The simple model of the preflight expected about nine mates there. The same gene has eleven molecules at another intron, which is outside the assay.

This run asks one question: **where were the expected reads lost?** It reads the mapped records of line 335 at this one gene, upstream of the stage that screens junctions, and counts what they say at the junction of the assay and, for comparison, at the other introns of the gene.

**The run chooses nothing and rescues nothing.** Every definition, window, bin, and cutoff is written here and in the script. The eleven molecules at the other intron cannot stand in for the junction of the assay, and no count of this run is added to a result of run 019. "Unresolved" is an outcome.

## What is fixed beforehand

| | |
|---|---|
| Line, and its runs | 335, with SRR018521 and SRR018522, which are reported apart and together |
| Gene | `Dmel_CG3631`, on the forward strand of `NT_033777.3` |
| The intron of the assay (`target`) | `NT_033777.3:14880795-14880957`, 163 bases (one-based, inclusive) |
| Its junction in the three transcripts | `NM_142141.3` after base 1152, `NM_169605.3` after base 1147, and `NM_206490.3` after base 1218 |
| The intron set beside it (`comparator`) | `NT_033777.3:14881797-14881852`, 56 bases, after bases 1931, 1926, and 1997 of the same transcripts |
| The other introns of the gene (`other`) | the four further introns of the three transcripts, counted the same way. They decide nothing |
| The place that is read | `NT_033777.3:14878957-14883131`: the gene with 500 bases on each side |
| Window | 45 bases, one read length, on each side of an intron |
| Places for comparison | inside the exons on both sides of each intron, 90 and 135 bases from it |
| A molecule | a read group and a read name, counted once for an intron across both mates, all records, and the three transcripts |
| What counts as a placement | a SAM record. A place that the aligner gives only in a tag (`XA`, `SA`) is not read |
| Supplementary records | read like any record, and every count is also given for primary records alone |
| Mapping quality | bins 0, 1 to 19, 20 to 59, and 60 or more |

**Ran, on the reference files alone, with no read of any line (14 December 2026):** the junction table and the transcripts of run 005 and the genome of run 004, by their checksums below. Each of the three transcripts is, base for base, the sequence of its exons in the genome. The six introns of the gene all begin with GT and end with AG. **So the zero of run 019 is not an error of coordinates.** Step B repeats this check on the cluster and ends the job if it does not hold.

### The reading of a record

The aligner decides whether it extends a read past the end of an exon or clips it there, and a pileup of ends alone is ambiguous. So the main count does not go by the ends. It sets every base of a record, with the bases that were clipped softly, against two sequences, without a gap, from the longest aligned stretch of the record outward:

- **with the intron:** the genome as it is,
- **spliced:** the genome with the intron taken out, where the side that holds the longest stretch stays in its place.

A record on a transcript is first brought to the coordinates of the genome, cut at the ends of the exons. The gene is on the forward strand, so the bases of a record are those of the genome in both mappings.

| Reading | When |
|---|---|
| `spliced` | at most 2 bases differ from the spliced sequence, and at least 3 more from the genome |
| `with_intron` | at most 2 bases differ from the genome, and at least 3 more from the spliced sequence |
| `cannot_tell` | one of the two fits, and the other is not worse by 3: the record reaches too few bases past the end of the exon |
| `neither` | both differ at more than 2 bases |
| `does_not_reach` | no base of the record lies past an end of the intron |
| `no_sequence` | the record gives no bases |

**A molecule has the first of these readings that one of its records has,** in the order of the table. A molecule with a record that reads `spliced` and a record that reads `with_intron` is counted apart, as `spliced_and_with_intron`. The readings are counted for the records on the transcripts, for the records on the genome, and for both together (`either`).

At the junction of the assay a read can be told apart from three bases past the left exon and from four before the right one (ran, on the reference). The script writes this for every intron.

### What is counted beside the reading, as the records lie

For each intron, each mapping, and each run (`t09.points.tsv`), as molecules and as records:

- records with an aligned base within 45 bases of the intron, in all and by mapping quality,
- records aligned over the junction in one stretch, by the bases on the shorter side (1 to 4, 5 to 9, and 10 or more), and those with read bases inserted at the junction,
- records aligned over an end of the intron, from the exon into the intron, by the shorter side,
- records whose last aligned base is the last base of the exon before the intron, and records whose first aligned base is the first base of the exon after it, by the bases clipped there (none, 1 to 4, 5 to 9, and 10 or more),
- **the same three counts at the four places for comparison,** where a read of the gene and a read of a copy look alike. They give the ordinary number of read ends and of reads that pass over a place of this gene in this line.

## How the outcome is read

From the molecules of both runs together, in either mapping. `S` is the number that read `spliced` at the intron of the assay, `W` the number that read `with_intron` there, and `C` the number that read `spliced` at the comparator. Molecules that read both ways count in each. The first line that holds is the outcome, and the script writes it.

| Outcome | When | What it allows one to say |
|---|---|---|
| `unresolved_the_comparator_does_not_read_as_spliced` | `C` is less than 5 | The reading does not find the molecules that run 019 counted at the other intron. Nothing is said of the junction of the assay |
| `unresolved_the_ends_of_the_exons_are_thinly_covered` | `W` is less than 5 | Too few reads of the gene itself reach the ends of the intron in this line to expect reads of a copy |
| `spliced_reads_are_among_the_mapped_reads` | `S` is 5 or more | Reads of the spliced junction were mapped, and the screen of run 019 did not count them. The report says by which side they fall short |
| `unresolved_a_few_spliced_reads` | `S` is 1 to 4 | Stated as counted, with no conclusion |
| `no_spliced_read_among_the_mapped_reads` | `S` is 0 | The mapped reads of this line hold no read of the junction of the assay, while they hold reads of the ends of the intron and spliced reads at the comparator. The loss is then before the detector: in what was sequenced or in what was mapped |

**The cutoff of 5 was chosen before the run, from the model below,** as about half of what a copy on both chromosomes would give after the share of mapped reads is applied. It is a reading aid and no test.

**No outcome says that the line has or lacks the copy.** The last one fits a stock whose sequenced flies did not carry the junction that the PCR showed, and it fits a copy whose sequence at the junction differs from the annotated one by more than two bases. It cannot tell these apart, and it does not rule out reads that were not mapped at all. If the reads of the ends of the intron are about twice as many as at the places for comparison would suggest, the report says so, since a copy that kept the intron would look like that. That, too, is a description.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error, stop, and report it. Do not patch and continue. **The job is run once.** If it is interrupted, report what is there and start nothing again without a decision of Rhyker.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **One gene of one line.** The commands below pass the records of three transcripts and of one place of the genome to the script, and the script ends on any other record. Open no other table of run 019 and no record of another gene, and search no raw read. An extension to unmapped reads or to another search is a specification of its own.
4. Choose no setting from what a table of this run shows, and repeat no step with another setting.
5. **Look no gene up.** Nothing in the report comes from FlyBase, from a list of known retrogenes, from the paper of Tan et al., or from the web. Do not say that the line has or lacks a copy.
6. **What is committed:** the tables of counts of this one gene that "Deliverables" lists. The two tables of the records step have read names and stay on the cluster. Commit no SAM or BAM file, no read name, and no base of a read.
7. Read only from the checkout, from the three reference files of runs 004 and 005, and from the three files of run 019 that "Inputs" names. Write everything under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run020/work`.
8. Run every step under Slurm, in one job. Nothing of it runs on a login node.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- `C` is a clean clone at `RUN_COMMIT`. **`RUN_COMMIT` is given in the message that starts the run, as 40 hex digits, and is typed into the job script from that message.** The job ends unless its checkout is at that commit and clean.
- Python 3.10 or later, with nothing beyond the standard library. `samtools` 1.16.1, as in run 019. `git` must be on the path of the job.

## Inputs

| Name below | What | Where | SHA-256 |
|---|---|---|---|
| `C` | The checkout of this run | yours | `RUN_COMMIT` |
| `J` | The junction table of run 005 | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` |
| `TX` | The spliced transcripts of run 005 | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa` | `a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c` |
| `GENOME` | Release 6, as run 004 holds it | `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa` | `4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415` |
| `R19` | The copy of run 019 on project storage | `/tgen_labs/barthel/user/rranallo-benavidez/RetroDetector/run019` | by file, from `left-on-cluster.tsv` of run report 019: |
| | The mapped records of the line on the transcripts | `$R19/bam/335/transcripts.bam` | `5ca35a3959b24e620d686972329ec8f47daa49711376e43d6c840de0dec358fe` |
| | The mapped records of the line on the genome | `$R19/bam/335/genome.bam` | `608458787d33e9cf1d73a0ea43e389d77b463a042b8a3b3dd2311b118caada43` |
| | The introns of the line under the three conditions | `$R19/junction/335/335.aligned.introns.tsv` | `e3ab635cb90f2c7ef9b4a63eaac127e1031a77ee2aa7170a452cbb730c270767` |

Both files of records hold mapped records only, as run 019 wrote them (`samtools view -F 4`). They are not sorted, so each is read once from its start to its end.

**If a file is gone or has another checksum, stop and report.** Nothing is made again from another source without a decision.

## Steps

One job. Use Bash, with the work directory as the current directory, and start the job script with:

```sh
set -euo pipefail
unset RETRODETECTOR_REVISION
test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"
test -z "$(git -C $C status --porcelain --untracked-files=no)"
mkdir provenance locus records out
{ samtools --version; python --version; git --version; } > provenance/versions.txt
test "$(sed -n 1p provenance/versions.txt)" = "samtools 1.16.1"
T9="python $C/docs/dev/run-specs/020/reads_at_the_junction.py"
```

`mkdir` ends the job when one of the folders is there already, so the job cannot run over an earlier one. Record the wall time and the peak memory from `sacct`.

### A. The inputs

```sh
cat > provenance/inputs.sha256 <<EOF
cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1  $J
a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c  $TX
4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415  $GENOME
5ca35a3959b24e620d686972329ec8f47daa49711376e43d6c840de0dec358fe  $R19/bam/335/transcripts.bam
608458787d33e9cf1d73a0ea43e389d77b463a042b8a3b3dd2311b118caada43  $R19/bam/335/genome.bam
EOF
sha256sum -c provenance/inputs.sha256
```

### B. The place, from the reference files alone

```sh
$T9 locus --junctions $J --transcripts $TX --genome $GENOME --out locus/t09.locus.json
```

The step reads no read. It ends with an error unless the gene is annotated as written above and each transcript is the sequence of its exons in the genome.

### C. The records of the gene, in both mappings

```sh
samtools view -e 'rname=="NM_142141.3" || rname=="NM_169605.3" || rname=="NM_206490.3"' \
    $R19/bam/335/transcripts.bam \
    | $T9 records --space transcripts --locus locus/t09.locus.json \
        --out records/transcripts.records.tsv
samtools view -e 'rname=="NT_033777.3" && pos>=14878957 && pos<=14883131' \
    $R19/bam/335/genome.bam \
    | $T9 records --space genome --locus locus/t09.locus.json \
        --out records/genome.records.tsv
```

`samtools` passes only the records of the three transcripts, and only the records of the genome that begin within the place. The script ends on a record of another reference or of another place, on an unmapped record, and on a record whose read group is not one of the two runs. The two tables have read names. They stay on the cluster and are opened by nobody: step D reads them.

### D. The tables

```sh
$T9 tables --locus locus/t09.locus.json \
    --records records/transcripts.records.tsv records/genome.records.tsv --outdir out
```

It writes `out/t09.reading.tsv`, `out/t09.points.tsv`, and `out/t09.summary.json`, and prints the outcome. Every row of both tables is written, also when its count is zero, so the tables have 1,890 and 2,520 rows below their headers whatever the reads say.

### E. What run 019 counted at the introns of this gene

```sh
$T9 rows-of-the-gene --table $R19/junction/335/335.aligned.introns.tsv \
    --sha256 e3ab635cb90f2c7ef9b4a63eaac127e1031a77ee2aa7170a452cbb730c270767 \
    --out out/t09.run019_introns.tsv
```

The published score says that three introns of the gene have support in this line and names one of them. This step copies the rows of this gene from the table of the line, and no row of another gene, so that the counts of this run can be set beside those of run 019 intron by intron. The script checks the table by its checksum before it reads it.

## What the report says, and in what order

1. **The outcome,** as `out/t09.summary.json` has it, with `S`, `W`, and `C` for the two runs apart and together. Then, in one sentence: the result of run 019 for T09 is zero and is not changed.
2. **The reading at the intron of the assay and at the comparator** (`out/t09.reading.tsv`): every reading, for the transcripts, the genome, and either, for each run and both, with the counts by primary records alone beside them.
3. **Whether this run and run 019 agree where they count the same thing.** Run 019 had no molecule over the junction of the assay with ten bases on each side. So `aligned_over_the_junction` at `10+` should be 0 molecules for the transcripts at the intron of the assay. Say what it is. Set the same count at the other introns beside `out/t09.run019_introns.tsv`. The two counts are not defined alike (this one asks for one stretch without a gap, and the package for a window), so a small difference is no error, and a large one is reported.
4. **The points table** for the intron of the assay and for the comparator: the ends at the exons with their clipped bases, the reads over the ends of the intron, and the same at the four places for comparison, for each run.
5. **The other four introns,** as one table of their readings. They decide nothing.
6. The share of mapped reads of each run, from `bam/335/reads_in.tsv` of run report 019, beside the counts of each run.
7. Wall time, peak memory, and anything surprising.

**Do not interpret beyond the table of outcomes above.** Say what the tables say.

## What I expect, written before the run

**Inferred, from the preflight and the reference alone, and no result.** The model of the preflight has 0.36 mates beginning at each base of the genome in line 335 (9.37 mates over the 26 places at which a mate of 45 bases has ten bases on each side of a junction).

| | Places of a mate | Mean mates |
|---|---:|---:|
| `spliced` at the intron of the assay, if a copy with this junction is on both chromosomes | 39 (four or more bases left of the junction, and three or more right of it) | 14.0, or 10.4 with the share of mapped reads of the line (74.1%) applied |
| `with_intron` at the intron of the assay, from the gene itself | 83 over the two ends of the intron | about 30 |
| `spliced` at the comparator | | 11 molecules or more, since run 019 counted 11 there with ten bases on each side |

With a mean of 14.0 the chance of no mate is below one in a million under a Poisson model, and with 10.4 the chance of fewer than five is about 2%. A copy on one chromosome halves the means. Both adjustments are mechanical and not calibrated for this place.

**Ran, on made-up pairs and no read of a line (14 December 2026):** pairs of 45 bases drawn from the reference sequence of the place at 16.2x, mapped with the commands of run 019 and taken through steps C and D as written.

| Made-up sample | `S` | `W` | `C` | Outcome |
|---|---:|---:|---:|---|
| The gene, and a full copy of `NM_142141.3` at the same depth | 18 | 36 | 15 | `spliced_reads_are_among_the_mapped_reads` |
| The gene alone | 0 | 36 | 0 | `unresolved_the_comparator_does_not_read_as_spliced` |
| The gene, and a copy that kept the intron of the assay | 0 | 65 | 14 | `no_spliced_read_among_the_mapped_reads` |

In those files every read has one record on each of the three transcripts, one primary and two supplementary, which is what the counts of run 019 for this line look like (about two supplementary records for each primary one). So I expect the records on the transcripts to be about three times the molecules, and the counts by primary records alone to equal the counts of molecules.

**I have no expectation of which outcome the real reads give.**

## Known limits of this run

- One gene in one line, chosen after the result was known. Nothing here is a test, and no rate comes from it.
- Both files hold mapped records only. A read that the aligner placed nowhere is not seen.
- Records on other transcripts and at other places of the genome are not read. A read of this junction that the aligner placed at another gene is not seen.
- The reading allows two differing bases. A copy that differs from the annotated transcript at more bases near the junction reads as `neither`, which is counted and not explained.
- A molecule whose two mates lie on the two sides of the junction, with neither over it, is not counted.
- The places for comparison are four, in one gene. They describe this gene in this line and are no model of coverage.
- The cutoff of 5 and the allowance of 2 and 3 bases were set beforehand from a simple model and from made-up reads, and have not been calibrated on real data.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/020-the-mapped-reads-of-line-335-at-the-junction-of-t09` that adds `docs/dev/run-reports/020/` containing:

1. `020-report.md`, as "What the report says" asks, with the commit, the tool versions, the exact job script, the job number with its state, and every deviation from this specification.
2. `provenance/`: `inputs.sha256`, `versions.txt`, the job script, and the record of `sacct`.
3. `locus/t09.locus.json`, which holds reference sequence and no read.
4. `out/t09.reading.tsv`, `out/t09.points.tsv`, `out/t09.summary.json`, `out/t09.run019_introns.tsv`, and `out/t09.run019_introns.tsv.summary.json`.
5. `records/transcripts.records.tsv.summary.json` and `records/genome.records.tsv.summary.json`, which count the records that were read and name none.
6. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and SHA-256 of the two tables of records, which stay on the cluster.
