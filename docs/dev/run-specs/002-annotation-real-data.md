# Run specification 002: `prepare-annotation` on real annotations

> **Note added after the run.** This specification was run on 6 December 2026 at commit `1ec781e`, and the commands below are the ones that were run. Later code writes each run to `<outdir>/<prefix>/` and has no `--force`. To repeat this run with later code, pass `--outdir out --prefix <run>`, which gives the same file paths as below. In step 9, expect an error that names the existing directory.

For: the HPC implementation agent
Written by: Claude, 6 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 1 (annotation input) and Phase 5
Amended: 6 December 2026, after review by the independent review agent

## Purpose

`retrodetector prepare-annotation` builds the transcript reference from a genome FASTA plus GTF or GFF3. It has only been tested on small handwritten and synthetic inputs. This run tries it on full-size, real annotations from four providers and three organisms, and answers:

1. Does it complete on each file, and at what cost in time and memory?
2. Are the coordinates and strands right? The splice-site ends of the introns are an independent check.
3. Which records does it leave out, and why?
4. Do GTF and GFF3 from the same source give the same introns?
5. Does it reproduce the introns that the legacy parser derives for fly?

This run is short. Each job should take minutes on one CPU. It is independent of run 001 and can run at the same time, in a separate working directory. Do not touch the run 001 directory except to read the files named in step 6.

## Code revision

- Repository: `https://github.com/tbenavi1/RetroDetector`
- Branch `dev`, at or after the commit that merged this specification. Record the exact commit.
- Install into a fresh environment with Python 3.10 or later:
  ```sh
  python -m pip install -e .
  retrodetector --version
  ```

## Inputs

Record the release name, every URL, file sizes, and SHA-256 checksums. I could not reach these servers from my workspace. The independent review agent checked the locations below on 6 December 2026: the three fly files for runs C and D answered, and the directory listings for the others contained the right kinds of files (GENCODE v50, and Ensembl Plants release 63 for TAIR10). Report any location that differs when you download.

Runs C and D are pinned to Ensembl Metazoa release 63 so that the pair stays comparable. The main Ensembl site no longer has a fly GTF directory. For the other runs, use the current release.

| Run | Organism | Annotation | Genome | Expected location |
|---|---|---|---|---|
| A | *D. melanogaster* | NCBI RefSeq GFF3, `*_genomic.gff.gz` | `*_genomic.fna.gz` | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/` |
| B | *D. melanogaster* | NCBI RefSeq GTF, `*_genomic.gtf.gz` | same as A | same as A |
| C | *D. melanogaster* | Ensembl Metazoa GTF, `Drosophila_melanogaster.BDGP6.54.63.gtf.gz` | `Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa.gz` | `https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-63/gtf/drosophila_melanogaster/` and `https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-63/fasta/drosophila_melanogaster/dna/` |
| D | *D. melanogaster* | Ensembl Metazoa GFF3, `Drosophila_melanogaster.BDGP6.54.63.gff3.gz` | same as C | `https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-63/gff3/drosophila_melanogaster/` |
| E | Human | GENCODE comprehensive GTF, `gencode.v*.primary_assembly.annotation.gtf.gz` | `GRCh38.primary_assembly.genome.fa.gz` | `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/` |
| F | Human | GENCODE comprehensive GFF3, `gencode.v*.primary_assembly.annotation.gff3.gz` | same as E | same as E |
| G | Human | NCBI RefSeq GFF3, `*_genomic.gff.gz` | `*_genomic.fna.gz` | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/` |
| H | *A. thaliana* | Ensembl Plants GFF3 | Ensembl Plants `dna.toplevel.fa.gz` | `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/gff3/arabidopsis_thaliana/` and `fasta` |

Each annotation must be paired with the genome from the same provider and release, because contig names differ between providers. Pass the files gzip-compressed, as downloaded.

## Rules for this run

1. Do not modify tracked files. If the command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. Do not commit large files. The spliced FASTA files stay on cluster storage.

## Steps

For each run A to H, with `<run>` as the output directory name:

1. Run the command under `/usr/bin/time -v` and keep standard error. Create `out/` first, because the shell opens the standard error file before the command can create the directory:
   ```sh
   mkdir -p out
   /usr/bin/time -v retrodetector prepare-annotation \
       --genome <genome.fa.gz> --annotation <annotation.gz> \
       --outdir out/<run> --prefix <run> --legacy-tables \
       2> out/<run>.stderr
   ```
   Record the exit code, wall time, and maximum resident set size.
2. Keep `out/<run>/<run>.summary.json`.
3. From `out/<run>/<run>.skipped.tsv`, count records by reason and keep the first 20 records for each reason. Keep the whole file if it is under 5 MB. For the fraction of transcripts left out, use the summary: `transcripts_left_out` divided by `transcripts` plus `transcripts_left_out`. Report `features_without_transcript` as a separate count. It covers features that could not be attached to any transcript, such as an exon with no parent, and it is not part of that fraction. Transcripts that a file declares without any exon features are outside both counts.
4. Check the FASTA against the transcript table:
   - `samtools faidx out/<run>/<run>.multiexon.fa`
   - the number of FASTA records equals `multi_exon_transcripts` in the summary
   - every sequence length in the `.fai` equals the `length` column of `<run>.transcripts.tsv` for that transcript
   - report the number of mismatches, with up to 20 examples
5. Check that an aligner accepts the FASTA: `minimap2 -x map-hifi -d out/<run>/<run>.mmi out/<run>/<run>.multiexon.fa`. Record the minimap2 version and whether it succeeded.

Then, across runs:

6. **Legacy comparison (fly).** Run 001 writes `results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.introns.tsv` early in its workflow. Each row holds a gene, a transcript, and then one `contig:start-end` field per intron. Compare the set of distinct `(contig, start, end)` introns in that file with the set from run A's `A.junctions.tsv` (columns `contig`, `intron_start`, and `intron_end`). Report the size of each set, the intersection, and each difference, with 20 examples from each difference. The legacy parser leaves out partial transcripts, transcripts marked as exceptions, and non-coding RNA, so introns found only by the new command are expected. Introns found only by the legacy parser are not expected. For up to 20 of those, look up the transcript in the NCBI files and say why it differs. If the run 001 file does not exist yet, skip this step and say so.
7. **GTF against GFF3.** For each pair (A and B, C and D, E and F):
   - Compare the sets of distinct `(contig, intron_start, intron_end, strand)` from the two junction tables. Report set sizes, the intersection, and each difference with 20 examples.
   - Compare transcript by transcript. Two annotations can contain the same introns and still assign them to different transcripts or genes. Match transcript identifiers after removing a leading `rna-` or `transcript:` from the GFF3 side, and gene identifiers after removing a leading `gene-` or `gene:`. Say what share of transcripts could be matched this way. For matched transcripts, compare contig, strand, the ordered list of introns, and the gene. Report how many agree on all four, and 20 examples of each kind of disagreement. If the identifiers cannot be matched reliably for a pair, say so and skip this part for that pair.
8. **Repeatability.** Run A a second time into a different output directory and confirm that every output file except the summary has the same SHA-256 checksum. The summary records input paths and should otherwise be identical.
9. **Refusal to overwrite.** Run A again into its original output directory without `--force`. Expected: exit code 2, an error naming the existing files, and no file changed.

## What I expect, and what would be a problem

These are expectations from reading, not measurements.

- **Splice sites.** In fly, human, and *Arabidopsis*, the large majority of introns should end in GT-AG, GC-AG, or AT-AC. The summary reports the counts under `splice_sites`, with three further classes: `other` for a readable non-standard pair, `ambiguous_bases` when an end contains a base other than A, C, G, or T, and `shorter_than_4bp`. Report all six counts per run. A standard fraction below about 95% in any run is my threshold for investigating, and suggests a coordinate or strand error. If you see that, list 20 introns in the `other` class with their coordinates, strand, and the genome sequence 10 bases either side of each end. The command itself only warns below 80%, and only when there are at least 20 introns.
- **Short introns.** The summary reports `introns_10bp_or_shorter`. NCBI models sometimes use very short gaps to represent frameshifts. Report the count per run and 20 examples where it is not zero.
- **Left-out records.** Some are expected, for example trans-spliced genes whose exons lie on both strands, and transcripts on contigs absent from a primary-assembly FASTA. A large fraction left out for one reason in any run is a problem. Report the fraction of transcripts left out per run, as defined in step 3.
- **Identifiers.** With `--legacy-tables`, the command warns when identifiers contain `:` or `-`. Report the count from `legacy_incompatible_identifiers` per run. I expect it to be high for Ensembl GFF3 and NCBI GFF3.
- **Memory.** The command holds one contig in memory at a time. I expect a peak of roughly 1 to 2 GB for human. Report it if it is much higher.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/002-annotation-real-data` that adds `docs/dev/run-reports/002/` containing:

1. `002-annotation-real-data-report.md` with:
   - the commit, tool versions, and the input manifest
   - one table with a row per run: exit code, wall time, peak memory, transcripts, multi-exon transcripts, junctions, distinct introns, percent with standard splice-site ends, the six splice-site class counts, introns of 10 bp or shorter, transcripts left out (count and percent, as defined in step 3), features without a transcript, and legacy-incompatible identifiers
   - the results of steps 4 to 9
   - anything surprising
2. The eight `summary.json` files.
3. The left-out counts and examples from step 3.
4. The standard error file for each run.

If you cannot push to GitHub, give the same files to Rhyker.

## Out of scope

Do not run the Snakemake workflow with these outputs, and do not change run 001.
