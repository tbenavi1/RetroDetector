# Run specification 010: the short-read stages on the real pairs of ISO1

For: the HPC implementation agent
Written by: Claude, 11 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 3 (transcripts that share an intron, and competing genes) and Phase 6 (fly, parent detection), and `docs/dev/truth-sets/tan-2016/scoring-rule.md`, "Open before the freeze", points 5 and 6

**Run this only from a commit of `dev` that contains this specification, `docs/dev/benchmarks/tag_places.py`, and `docs/dev/benchmarks/between_genes.py` as merged after review.** If a pull request that brings one of them is still in review, wait.

## Purpose

The rule for the held-out data of Tan et al. names a path: `bwa mem` to the spliced transcripts of the annotation of run 005 with the workflow's options, `bwa mem` to the genome with its defaults, `retrodetector junction-evidence` with its defaults, and `retrodetector genome-evidence --probe 10`. That path has run on simulated pairs only. The held-out lines are scored in one run that cannot be made twice, so the path is run here first on development data: the public pairs of ISO1 that run 001 used (SRR10728584, 41,037,539 pairs of 150 bases). ISO1 is the strain of the reference, and none of the nine lines of Tan et al.

It answers six questions.

1. **Does the path run on a real sample, and what does it cost?** Wall time and peak memory of every step, so that the scored run can be sized. Line 303 has 2.4 times the bases of this sample.
2. **Are there places that are only in a tag?** The workflow's options hold `-X 10.0`, which is `bwa`'s mask level. A second place of a read is put into an `XA` tag only when it overlaps a better one by more than that share of the shorter of the two, and no overlap is ten times a length. So with these options `bwa` should write a second place as a record and not in an `XA` tag (read, in `bwa`'s source, and ran, on simulated pairs: with `bwa`'s defaults 4,071 records of a sample had the tag, and with `-X 10.0` added none had, and the other places were supplementary records). That is what the simulated samples showed, and no more than that. Other filters of `bwa` still apply to what it writes, so this is checked and not assumed: this run audits the tags of two real alignments made with those options, the one of run 001 and the new one. The review agent asked for this audit before the rule for Tan et al. is frozen: the records with an `XA` tag, the places that only such a tag has, the places of `SA` tags that a record has, and those that none has. If a place is only in a tag in the new alignment, the stages are run a second time with those places added (step G).
3. **What does the path call on a real sample?** The introns and genes with ten molecules before and after the genome stage, and the molecules in each category.
4. **How many molecules count for introns of two genes, and which gene do they fit better?** On simulated pairs a parent's close paralog is called with it, and most molecules that count for both fit the parent better (`docs/dev/benchmarks/paralog_places/`). Here nobody knows where a molecule came from, so the answer is a description.
5. **How do the lists compare in size with those of the legacy workflow on the same reads?** A look, and no measure: the legacy lists are of another program on other transcripts. The legacy script made "alternate" places of a read from its `XA` and `SA` tags, and the review agent found 99 genes in its list with them and 56 without. If no record has an `XA` tag, those alternates were all places of `SA` tags, which `bwa` writes as supplementary records as well, and which the package counts as records.
6. **Do the tables of the paralog benchmark come out the same on the cluster?** The review agent asked that they be made again under Slurm before a count of theirs is used for the rule.

**This run measures no accuracy.** There is no truth for these reads here. Nothing is compared with the panel of Bai et al., and nobody opens `docs/dev/truth-sets/bai-panel-curation/` for this run. No default is changed by it, and no setting is chosen from a table of it.

## Rules

1. Do not modify tracked files. If a command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. **This run has nothing to do with the reads of Tan et al., and touches none of them.** It reads no file of run 008. The rule for those lines stands: until its freeze record exists, nobody runs RetroDetector, or any mapping to spliced transcripts, on a read of the nine lines.
4. Do not commit FASTQ, BAM, or SAM files, or the evidence tables. They stay on cluster storage. List their paths, sizes, line counts, and checksums.
5. Read only from the checkouts and work directories of runs 001, 004, and 005. Write everything for this run under a new directory, `/scratch/rranallo-benavidez/retrodetector-work/run010/work`.
6. Choose no setting from what a table of this run shows. The settings are those written here.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`, branch `dev`.
- Use a commit of `dev` that contains this specification. Record the exact commit.
- A fresh environment with Python 3.10 or later, then `python -m pip install -e .` in the checkout. The scripts need nothing beyond the standard library.
- bwa 0.7.17 and samtools 1.16.1, as in run 001. Record what you use.

## Inputs

| Name below | What | Where | Check |
|---|---|---|---|
| `R1`, `R2` | The pairs of ISO1, SRR10728584 | `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/Downloads/SRR10728584_1.fastq.gz` and `SRR10728584_2.fastq.gz` | `provenance/inputs/downloads.sha256` of run report 001 |
| `TX` | The spliced transcripts of the annotation of run 005 | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.multiexon.fa` | `left-on-cluster.tsv` of run report 005. SHA-256 `a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c` |
| `J` | The junction table of the same annotation | `/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv` | the same. SHA-256 `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` |
| `GENOME` | Release 6, as run 004 holds it | `/scratch/rranallo-benavidez/retrodetector-work/run004/work/fa/ref.fa` | `left-on-cluster.tsv` of run report 004 |
| `OLD_TX_BAM` | The same pairs aligned to the legacy transcripts with the workflow's options, run 001 | `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector/results/BAMS/ncbi_dmel/ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam` | `provenance/counts/merged_bams.sha256` of run report 001 |
| `C` | The checkout of this run | yours | |
| `LEGACY` | The three lists of the legacy workflow for these reads | `$C/docs/dev/run-reports/001/result-files/Summary/ncbi_dmel/ISO1/short` | `result-files.sha256` of run report 001 |

`TX` and `J` are the two files whose checksums the rule for Tan et al. names (`docs/dev/truth-sets/tan-2016/README.md`). Verify every input before anything else. If a checksum differs, stop and report.

`THREADS` is the number of cores of the job. Record it.

## Steps

Run every `bwa`, `samtools`, `retrodetector`, and `python` command under `/usr/bin/time -v`, and record wall time and maximum resident set size. Use Bash, and start every job script with:

```sh
set -euo pipefail
S=$C/docs/dev/run-specs/010
B=$C/docs/dev/benchmarks
mkdir -p index bam tags evidence genome compare benchmark
```

### A. The two indexes

```sh
bwa index -p index/transcripts $TX
bwa index -p index/genome $GENOME
```

### B. The pairs, mapped as the rule says

```sh
RG='@RG\tID:SRR10728584\tSM:ISO1\tPL:ILLUMINA'
bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -t $THREADS -R "$RG" \
    index/transcripts $R1 $R2 | samtools view -F 4 -b -o bam/transcripts.bam -
bwa mem -K 100000000 -t $THREADS -R "$RG" \
    index/genome $R1 $R2 | samtools view -F 4 -b -o bam/genome.bam -
samtools flagstat bam/transcripts.bam > bam/transcripts.flagstat.txt
samtools flagstat bam/genome.bam > bam/genome.flagstat.txt
```

These are the two commands of the workflow (`workflow/rules/map_reads.smk`) with two additions, and its conversion (`samtools view -F 4`, which keeps mapped records only).

- `-R` gives the run a read group. The rule for Tan et al. counts a molecule by its read group and its read name, and a line there has up to three runs.
- `-K 100000000` makes `bwa` take the reads in batches of a fixed number of bases. Without it the size of a batch follows the number of threads, and `bwa` estimates the length of the fragments for each batch, so the alignments of a pair can depend on how many threads the job had.

The files are not sorted. `bwa` writes the records of a read together, and step C needs them so. Nothing below needs a sorted file or an index.

Report the records, and how many are primary, secondary, and supplementary, for both files. **I expect** no secondary record in either.

### C. The tags, in the archived alignment and in the new one

```sh
old_xa=$(samtools view -c -d XA $OLD_TX_BAM)
old_sa=$(samtools view -c -d SA $OLD_TX_BAM)
new_xa=$(samtools view -c -d XA bam/transcripts.bam)
new_sa=$(samtools view -c -d SA bam/transcripts.bam)
samtools collate -O -u $OLD_TX_BAM tags/archive.collate | samtools view -h - \
    | python $B/tag_places.py --made tags/archive.made.tsv \
        --summary tags/archive.summary.json > /dev/null
samtools view -h bam/transcripts.bam \
    | python $B/tag_places.py --made tags/new.made.tsv \
        --summary tags/new.summary.json > /dev/null
python $S/tag_audit.py --alignment archive tags/archive.summary.json $old_xa $old_sa \
    --alignment new tags/new.summary.json $new_xa $new_sa --out tags/audit.tsv
```

`samtools view -c -d XA` counts the records that have the tag, in the file itself. Each count is assigned before it is used, so that a failed count ends the script. `tag_places.py` compares every place of a tag with the records of the same read group, read, and mate, and so needs the records of a read together. The new alignment has them so. The archived one is sorted by position, and `samtools collate` groups it first. The SAM that `tag_places.py` writes is not kept here. It holds the name of every read that it has seen, about 41 million of them, so give it some gigabytes of memory. `tag_audit.py` writes one row for each alignment and ends with an error when a summary's count of tagged records is not the direct count.

**Both alignments get the same audit,** because a count of records with an `SA` tag does not say how many of the places in those tags lack a record. That matters for reading the legacy lists: the legacy script made a second place of a read from every tag, whether or not a record already had it.

Put `tags/audit.tsv` and the two summaries in the report, whole. **I expect**, in both alignments, no record with an `XA` tag, `XA_places_added` of 0, and `SA_places_without_a_record` of 0: every place of a read is a record. If the two alignments differ in any of this, say so, and say which. A place of an `SA` tag without a record is reported and changes nothing below: `SA` is audited, and no record is made from it.

**Step G depends on the new alignment alone.** If `XA_places_added` of `tags/new.summary.json` is 0, counting with the places of tags and counting records are the same thing for the alignment that the steps below use, and step G is not run. If it is not 0, say so at the top of the report, give the first twenty lines of `tags/new.made.tsv`, go on with steps D to F, which count records, and then run step G.

### D. The evidence at the junctions

```sh
samtools view -h bam/transcripts.bam | retrodetector junction-evidence \
    --junctions $J --outdir evidence --prefix iso1
```

The defaults: 10 transcript bases on each side of a junction, at most 10 read bases inserted there, and a minimum of 10 molecules. Put the summary JSON in the report, whole, and the line that the command prints.

### E. The genome records of the supporting reads, and the genome stage

```sh
E=evidence/iso1/iso1.junction_evidence.tsv
cut -f3 $E | tail -n +2 | sort -u > genome/read_names.txt
samtools view -N genome/read_names.txt -o genome/supporting.sam bam/genome.bam
retrodetector genome-evidence --junctions $J --evidence $E \
    --sam genome/supporting.sam --outdir genome --prefix iso1 --probe 10
```

`--probe 10` is the probe of the rule for Tan et al. Everything else is a default. Put the summary JSON in the report, whole, and state from it:

- the genome records read, used, secondary, of other reads, and **of another length**. That last count should be zero. If it is not, report ten such records beside the `read_length` of their reads in the evidence table, and go on.
- the molecules, and the molecules with a genome record
- the rows and the molecule-junction pairs in each of the five categories
- the junctions, introns, and genes that meet the minimum support before and after, and on resolved molecules alone
- `introns_of_several_transcripts`, `introns_meeting_min_support_with_no_junction_that_does`, and `introns_not_meeting_min_support_with_a_junction_that_does`
- from `genome_intron_support.tsv`, the introns that meet the minimum by `junction_informative` (`yes`, `no`, `unknown`)

**I have no number to offer for any of these.** On simulated pairs few molecules are resolved, since a mate that ends ten bases past a junction says little about where it lies. Report what you find.

### F. Molecules that count for two genes

```sh
samtools view bam/transcripts.bam | python $B/between_genes.py distances \
    --evidence $E --out compare/distances.tsv
L=$LEGACY/ncbi_dmel.ISO1.junctover10.insertthresh10.totalsupport10.1000.shortreads
python $B/between_genes.py compare --evidence $E \
    --rows genome/iso1/iso1.genome_evidence.tsv \
    --introns genome/iso1/iso1.genome_intron_support.tsv \
    --distances compare/distances.tsv \
    --legacy all=$L.numspannedjunctions.tsv \
    --legacy no_alternate=$L.no_alternate.numspannedjunctions.tsv \
    --legacy no_non_overlapping=$L.no_non_overlapping.numspannedjunctions.tsv \
    --out compare/between_genes
```

The first command reads the same file again, `bam/transcripts.bam`, in the order in which step D read it, and writes the edit distance of every record that the evidence table names. It stops when a record is not the one that the table names, by read name, flag, transcript, and first base. **The comparison is among junction evidence:** the rows of the evidence table, which are the records that cross a junction. It says nothing of where a read lies or of where it came from. The second writes four files, which the first lines of the script explain. If either stops with a message, report it and stop this step. Do not change a file to make it pass.

Put `compare/between_genes.summary.json` and `compare/between_genes.legacy.tsv` in the report, whole. State:

- the molecules with a row at two or more genes, and those that count for two or more
- shared molecules: the supporting molecules with a row at another gene by either mate, and the called introns and genes that have one
- competition within a mate: the supporting molecules of which one mate has a row at an intron and at another gene, and the called introns and genes that have one
- of the introns that are called, how many would still meet the minimum without the molecules that fit another gene better, and with the molecules that fit this gene best alone, by each of the two measures
- the same for genes
- the ten pairs of genes with the most molecules at both, as rows of `compare/between_genes.gene_pairs.tsv`

**This step describes, and it is no rule.** A molecule that fits another gene better is not thereby shown to come from it, and an intron that would lose its call is not thereby shown to be wrong. Do not say of a gene that it has or lacks a copy.

### G. With the places of tags added, only if step C found one

Skip this step when `XA_places_added` of `tags/new.summary.json` is 0, and say in the report that it was skipped for that reason. The archived alignment has no part in this step.

```sh
samtools view -h bam/transcripts.bam \
    | python $B/tag_places.py --made tags/new.made.again.tsv \
        --summary tags/new.summary.again.json \
    | retrodetector junction-evidence --junctions $J --outdir evidence --prefix iso1.tags
cmp tags/new.made.tsv tags/new.made.again.tsv
cmp tags/new.summary.json tags/new.summary.again.json
ET=evidence/iso1.tags/iso1.tags.junction_evidence.tsv
cut -f3 $ET | tail -n +2 | sort -u > genome/read_names.tags.txt
samtools view -N genome/read_names.tags.txt -o genome/supporting.tags.sam bam/genome.bam
retrodetector genome-evidence --junctions $J --evidence $ET \
    --sam genome/supporting.tags.sam --outdir genome --prefix iso1.tags --probe 10
python $S/with_tags.py --records genome/iso1/iso1.genome_intron_support.tsv \
    --with-tags genome/iso1.tags/iso1.tags.genome_intron_support.tsv --out compare/with_tags
samtools view bam/transcripts.bam \
    | python $B/tag_places.py --made tags/new.made.third.tsv \
        --summary tags/new.summary.third.json \
    | python $B/between_genes.py distances --evidence $ET --out compare/distances.tags.tsv
python $B/between_genes.py compare --evidence $ET \
    --rows genome/iso1.tags/iso1.tags.genome_evidence.tsv \
    --introns genome/iso1.tags/iso1.tags.genome_intron_support.tsv \
    --distances compare/distances.tags.tsv --out compare/between_genes.tags
```

The added records carry the read group of their read, so a molecule is counted once with them as without. `with_tags.py` sets the two tables of introns side by side and stops when an intron has fewer molecules with the tags than without, which an added record cannot bring about. Put `compare/with_tags.summary.json` and `compare/between_genes.tags.summary.json` in the report, whole, and state the introns and genes that cross ten molecules with the tags only, and the molecules that count for two or more genes with and without them.

### H. The paralog benchmark, made again

```sh
for length in 150 76 45; do
    python $B/paralog_places.py --seeds 11 12 13 14 15 --read-lengths $length \
        --out benchmark/calls_$length.tsv
    if cmp <(tail -n +3 benchmark/calls_$length.tsv) <(tail -n +3 $B/paralog_places/calls_$length.tsv); then
        echo "calls_$length.tsv equals the committed table"
    else
        echo "calls_$length.tsv differs from the committed table" >&2
        diff <(tail -n +3 benchmark/calls_$length.tsv) <(tail -n +3 $B/paralog_places/calls_$length.tsv) \
            > benchmark/difference_$length.txt || true
    fi
done
```

Each table is made on one core and needs `bwa` and `samtools` on the path. The three can run side by side. The second line of a table names the versions of the tools, so the comparison starts at the third. Report the second line of each new table beside that of the committed one, and whether each table is the same. If one differs, put its difference file in the report and go on. The comparison stands inside a condition so that a difference does not end the script under `set -e`.

## Known limits of this run

- One sample of the strain of the reference, with pairs of 150 bases. Most runs of the lines of Tan et al. have mates of 45 to 75 bases.
- No truth. A call here is an intron with ten molecules that are not shown to hold the intron at the gene. `elsewhere` says where a read aligned, away from the intron, and does not establish a copy.
- The legacy lists are of another program, with other rules for a pair and for other places of a read, on the transcripts of another file of the same annotation. A gene in one list and not in the other says nothing by itself.
- The edit distance of a record says how well the aligned part fits. The second measure adds the clipped bases. Neither is the score of the aligner, and neither was chosen from data.
- `genome/supporting.sam` holds mapped records only, so a read without a genome record is `not_aligned` and counts.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/010-short-read-stages-on-iso1` that adds `docs/dev/run-reports/010/` containing:

1. `010-report.md` with:
   - the commit, the tool versions, the number of threads, and the checksum checks of the inputs
   - the exact commands, the Slurm scripts, and every deviation from this specification
   - wall time and peak memory of each step
   - the results of steps B to H, with what is asked for above
   - anything surprising
2. `bam/transcripts.flagstat.txt` and `bam/genome.flagstat.txt`, `tags/audit.tsv`, `tags/archive.summary.json`, and `tags/new.summary.json`.
3. The summary JSON of step D and of step E.
4. `genome/iso1/iso1.genome_support.tsv` and `genome/iso1/iso1.genome_intron_support.tsv`, each if it is under 5 MB. Otherwise its size, line count, and checksum.
5. `compare/between_genes.introns.tsv` and `compare/between_genes.gene_pairs.tsv`, each if it is under 5 MB, and `compare/between_genes.summary.json` and `compare/between_genes.legacy.tsv`.
6. If step G ran: the summary JSON of its two stages, `compare/with_tags.introns.tsv` if it is under 5 MB, `compare/with_tags.summary.json`, and `compare/between_genes.tags.summary.json`.
7. The three tables of step H, and each difference file if there is one.
8. `files.sha256` over everything in the folder but itself, and `left-on-cluster.tsv` with the path, size, line count, and checksum of each file that stays on the cluster: the two BAM files, `tags/archive.made.tsv`, `tags/new.made.tsv`, the evidence table and its support table, `genome/read_names.txt`, `genome/supporting.sam`, `genome/iso1/iso1.genome_evidence.tsv`, `compare/distances.tsv`, the files of step G if it ran, and any table of points 4 to 6 that is not in the folder. The two indexes can be deleted, and the report says whether they were.

The pull request must not change any tracked file outside `docs/dev/run-reports/010/`.
