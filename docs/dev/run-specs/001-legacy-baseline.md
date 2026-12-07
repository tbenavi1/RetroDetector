# Run specification 001: legacy baseline on the public fly example

For: the HPC implementation agent
Written by: Claude, 4 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 5, item 1
Amended: 4 December 2026, after review by the independent review agent. The amendments change what to collect and report, not how to run. They apply to a run that has already started.

## Purpose

Run the existing Snakemake workflow end to end on the two public *Drosophila melanogaster* runs in the example configuration. Nobody has run this revision on real data. The run answers three questions:

1. Does the legacy workflow complete, and if not, where does it stop?
2. What does it call on these samples? These outputs become the reference that ported code is compared against.
3. What does it cost in wall time, memory, and scratch space?

It also produces the alignments that later specifications will reuse, so that mapping is not repeated.

This run does not measure accuracy. There is no truth set for these samples yet.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`
- Branch `dev`, commit `4785bbe`. Record the exact commit you check out.
- Do not use `main`. It has known defects that stop the short-read branch.

## Inputs

| Input | Source | Path expected by `config/config.yaml` |
|---|---|---|
| Genome | NCBI assembly `GCF_000001215.4` (Release 6 plus ISO1 MT), file ending `_genomic.fna.gz` | `Downloads/ncbi_dmel.genome.fna.gz` |
| Annotated transcripts | Same assembly, file ending `_rna_from_genomic.fna.gz` | `Downloads/ncbi_dmel.transcriptome.fna.gz` |
| Illumina paired-end, sample `ISO1` | SRA run `SRR10728584` | `Downloads/SRR10728584_1.fastq.gz` and `Downloads/SRR10728584_2.fastq.gz` |
| PacBio HiFi, sample `A4xISO1_F1` | SRA run `SRR10238607` | `Downloads/SRR10238607.fastq.gz` |

NCBI directory for the two reference files:
`https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/`

Notes:

- The two read sets are different biological samples. `ISO1` is the reference strain. `A4xISO1_F1` is F1 females from an A4 by ISO1 cross. Do not merge them under one sample name.
- Use the shipped `config/config.yaml` unchanged.
- Download the reads with whichever method is reliable on your cluster (SRA Toolkit or ENA). Record the method.
- While staging, confirm from the archive record that `SRR10238607` belongs to BioSample `SAMN12476704`, and write what you find in the report. This link has not been verified independently.

## Rules for this run

1. **Do not modify tracked files.** If the workflow cannot proceed without a code change, stop that part, keep the log, and report it. Do not patch and continue.
2. **Environment workarounds are allowed, and must be recorded.** For example, if the pinned conda environments fail to solve, or a `script:` rule fails because its environment lacks Python or a module, you may supply the missing software another way. Record exactly what you did and keep the pinned tool versions: bwa 0.7.17, minimap2 2.24, samtools 1.16.1, and EMBOSS 6.6.0.
3. **Run from the repository root.** Several rules call `python workflow/scripts/...` by relative path.
4. **Do not use `--notemp`.** The uncompressed SAM intermediates are large. The merged, sorted BAMs under `results/BAMS/` are not temporary and are the files to keep.
5. **Label every statement in the report** as ran, read, inferred, or proposed.

## Steps

1. Stage the inputs. Record URLs, file sizes, and SHA-256 checksums.
2. Record versions: Snakemake, conda or mamba, Python, and the operating system image.
3. Dry run:
   ```sh
   snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all
   ```
   Expected: 62 jobs. With placeholder inputs, Snakemake 9.13.7 and 9.27.2 both planned 62. Report the count you get.
4. Full run inside a Slurm allocation, with `--use-conda` and `--cores` set to the allocated CPU count. Several rules request up to 32 threads. A starting request of 32 CPUs and 64 GB of memory is a guess, not a measurement, so adjust it and report what was needed.
5. After a successful run, repeat the dry run. Expected: nothing to do. If Snakemake wants to rerun jobs, list them and the reasons it gives. Three rules run `bgzip` on their own inputs, which may cause this.

   > **Correction after the run (6 December 2026).** Repeat the dry run with `--use-conda`, like the full run: `snakemake --snakefile workflow/Snakefile --use-conda --cores 1 --dry-run all`. As written above, the command made Snakemake 9.14.3 plan all 62 jobs again, because the full run had recorded its software environments with `--use-conda` and the dry run compared against none. With the flag, it reported nothing to do. The `bgzip` rules were not the cause. See run report 001, section 5.
6. Collect the deliverables below.

Stop and report if any single rule runs longer than 24 hours, or if the run fails twice at the same rule.

## Known risks

These come from reading the code. None has been observed on real data.

- Rules with a `script:` directive run in a conda environment that declares only samtools.
- The matched-sample comparison and plotting rules (`paper_results`, `density_plots`, and `upset_plots`) should not be scheduled, because no sample has both technologies. If they are scheduled, report it.
- `find_short_alignments_overlapping_genes.py` runs one `samtools view` per transcript and may be slow.
- `get_retrogene_consensus_sequences.py` and `get_retrogene_needles.py` do not check whether their subprocesses succeed. Inspect their logs and outputs even if the rules report success.
- `chrom_movement` expects chromosome names from the `chroms` mapping in the config.

## Deliverables

### 1. Report

A markdown file named `001-legacy-baseline-report.md` that states:

- whether the run completed, and if not, the failing rule, the command, and the last 50 lines of its log
- every deviation from this specification and every environment workaround
- the exact commands and the Slurm submission script
- input checksums and all software versions
- wall time, peak memory, and peak scratch use for the whole run, and per rule where your setup makes that practical
- the counts listed under "Numbers to report"

### 2. Small result files

Copy these, unmodified, with a SHA-256 manifest. Skip any single file larger than 5 MB and report its size, line count, and checksum instead.

Long reads (`A4xISO1_F1`):

- `results/retrogenes/ncbi_dmel/A4xISO1_F1/long/*.retrogenes.final.results.tsv`
- the matching `*.final.mainchrom.results.tsv`, `*.duplicate.results.tsv`, `*.lowconfidence.results.tsv`, and `*.chrommovement.results.tsv`
- `results/retrogenes/ncbi_dmel/A4xISO1_F1/long/novel/*.novel`
- `results/AS/ncbi_dmel/A4xISO1_F1/*.genome.clustered.AS`, `*.genome.best.AS`, `*.genome.best.AS.diff`, and `*.genome.best.AS.same`
- `results/final_outputs/ncbi_dmel/A4xISO1_F1/A4xISO1_F1.retrogene_consensus_sequences.fa`

Short reads (`ISO1`):

- `results/Summary/ncbi_dmel/ISO1/short/*.numspannedjunctions.tsv`
- `results/Summary/ncbi_dmel/ISO1/short/*.coverage.across.junctions.tsv`

Expect three files for each pattern: unfiltered, `no_alternate`, and `no_non_overlapping`. Report it if you find a different number.

Reference tables:

- `results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.coords.tsv`, `.junctions.tsv`, `.introns.tsv`, and `.intronlengths.tsv`

Logs, compressed:

- the `logs/` directory and the Snakemake log
- Slurm standard output and standard error for every job, including failed ones. Several rules declare a log file but do not redirect the tool's standard error into it. The bwa mapping rules are an example, so their diagnostics appear only in the job's standard error.

### 3. Files to keep on cluster storage

Do not delete these. Record their absolute paths and sizes in the report.

- `results/BAMS/ncbi_dmel/*/genome/*/*.sorted.bam` and their indexes
- `results/BAMS/ncbi_dmel/*/transcriptome/*/*.sorted.bam`
- `results/Spanned/`, `results/Anchor/`, and `results/AS/` in full
- the staged inputs under `Downloads/`, including all FASTQ files. The merged BAMs leave out unmapped reads, so a later comparison that starts from all reads needs the FASTQ files.

### Numbers to report

- reads in each input FASTQ
- alignment records in each of the four merged BAMs (`samtools view -c`). Label these as alignment records, not reads. One read can have several records.
- transcripts and junctions in the reference tables
- long reads: junctions with at least `read_support` supporting reads, rows in each `AS` file, and rows in each of the final, main-chromosome, duplicate, and low-confidence tables
- short reads: rows in `spannedjunctions.tsv` by evidence class (overlapping and non-overlapping), and transcripts and distinct genes in each `numspannedjunctions.tsv`
- per-candidate consensus and alignment check. For every row of `*.genome.best.AS.diff`, look for that candidate's `*.consensus.fasta` and `*.needle` files under `results/retrogenes/ncbi_dmel/A4xISO1_F1/long/consensus/`, and count the candidates in each of these states:
  - consensus FASTA: missing, header only or empty, or has sequence
  - `needle` report: missing, empty, present with no `# Identity:` line that can be read, or present with a readable identity

  Counting only the files that exist would miss absent ones. Both scripts can report success after their command has failed.

## Where to put the results

Open a pull request against `dev` from a branch named `hpc/001-legacy-baseline` that adds `docs/dev/run-reports/001/` containing the report, the manifest, and the small result files. Do not commit BAM, SAM, or FASTQ files.

## Out of scope

Do not tune parameters, change aligner versions, fix defects, or run the new `retrodetector` command. Those belong to later specifications.
