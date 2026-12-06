# Run specification 002: `prepare-annotation` on real annotations

For: the HPC implementation agent
Written by: Claude, 6 December 2026
Plan reference: `docs/dev/PLAN.md`, Phase 1 (annotation input) and Phase 5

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

Use the current release from each provider and record the release name, every URL, file sizes, and SHA-256 checksums. The locations below are where I expect the files to be. I could not check them from my workspace, so verify each one and report any that differ.

| Run | Organism | Annotation | Genome | Expected location |
|---|---|---|---|---|
| A | *D. melanogaster* | NCBI RefSeq GFF3, `*_genomic.gff.gz` | `*_genomic.fna.gz` | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/` |
| B | *D. melanogaster* | NCBI RefSeq GTF, `*_genomic.gtf.gz` | same as A | same as A |
| C | *D. melanogaster* | Ensembl GTF | Ensembl `dna.toplevel.fa.gz` | `https://ftp.ensembl.org/pub/current_gtf/drosophila_melanogaster/` and `current_fasta` |
| D | *D. melanogaster* | Ensembl GFF3 | same as C | `https://ftp.ensembl.org/pub/current_gff3/drosophila_melanogaster/` |
| E | Human | GENCODE comprehensive GTF, `gencode.v*.primary_assembly.annotation.gtf.gz` | `GRCh38.primary_assembly.genome.fa.gz` | `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/` |
| F | Human | GENCODE comprehensive GFF3, `gencode.v*.primary_assembly.annotation.gff3.gz` | same as E | same as E |
| G | Human | NCBI RefSeq GFF3, `*_genomic.gff.gz` | `*_genomic.fna.gz` | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/` |
| H | *A. thaliana* | Ensembl Plants GFF3 | Ensembl Plants `dna.toplevel.fa.gz` | `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/gff3/arabidopsis_thaliana/` and `fasta` |

Each annotation must be paired with the genome from the same provider and release, because contig names differ between providers. Pass the files gzip-compressed, as downloaded.

If Ensembl no longer hosts fly on its main site, use Ensembl Metazoa and say so.

## Rules for this run

1. Do not modify tracked files. If the command fails, keep its full standard error and report it. Do not patch and continue.
2. Label every statement in the report as ran, read, inferred, or proposed.
3. Do not commit large files. The spliced FASTA files stay on cluster storage.

## Steps

For each run A to H, with `<run>` as the output directory name:

1. Run the command under `/usr/bin/time -v` and keep standard error:
   ```sh
   /usr/bin/time -v retrodetector prepare-annotation \
       --genome <genome.fa.gz> --annotation <annotation.gz> \
       --outdir out/<run> --prefix <run> --legacy-tables \
       2> out/<run>.stderr
   ```
   Record the exit code, wall time, and maximum resident set size.
2. Keep `out/<run>/<run>.summary.json`.
3. From `out/<run>/<run>.skipped.tsv`, count records by reason and keep the first 20 records for each reason. Keep the whole file if it is under 5 MB.
4. Check the FASTA against the transcript table:
   - `samtools faidx out/<run>/<run>.multiexon.fa`
   - the number of FASTA records equals `multi_exon_transcripts` in the summary
   - every sequence length in the `.fai` equals the `length` column of `<run>.transcripts.tsv` for that transcript
   - report the number of mismatches, with up to 20 examples
5. Check that an aligner accepts the FASTA: `minimap2 -x map-hifi -d out/<run>/<run>.mmi out/<run>/<run>.multiexon.fa`. Record the minimap2 version and whether it succeeded.

Then, across runs:

6. **Legacy comparison (fly).** Run 001 writes `results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.introns.tsv` early in its workflow. Each row holds a gene, a transcript, and then one `contig:start-end` field per intron. Compare the set of distinct `(contig, start, end)` introns in that file with the set from run A's `A.junctions.tsv` (columns `contig`, `intron_start`, and `intron_end`). Report the size of each set, the intersection, and each difference, with 20 examples from each difference. The legacy parser leaves out partial transcripts, transcripts marked as exceptions, and non-coding RNA, so introns found only by the new command are expected. Introns found only by the legacy parser are not expected. For up to 20 of those, look up the transcript in the NCBI files and say why it differs. If the run 001 file does not exist yet, skip this step and say so.
7. **GTF against GFF3.** For each pair (A and B, C and D, E and F), compare the sets of distinct `(contig, intron_start, intron_end, strand)` from the two junction tables. Report set sizes, the intersection, and each difference with 20 examples.
8. **Repeatability.** Run A a second time into a different output directory and confirm that every output file except the summary has the same SHA-256 checksum. The summary records input paths and should otherwise be identical.
9. **Refusal to overwrite.** Run A again into its original output directory without `--force`. Expected: exit code 2, an error naming the existing files, and no file changed.

## What I expect, and what would be a problem

These are expectations from reading, not measurements.

- **Splice sites.** In fly, human, and *Arabidopsis*, the large majority of introns should end in GT-AG, GC-AG, or AT-AC. The summary reports the counts under `splice_sites`. A canonical fraction below about 95% in any run suggests a coordinate or strand error. If you see that, list 20 introns in the `other` class with their coordinates, strand, and the genome sequence 10 bases either side of each end.
- **Short introns.** The summary reports `introns_10bp_or_shorter`. NCBI models sometimes use very short gaps to represent frameshifts. Report the count per run and 20 examples where it is not zero.
- **Left-out records.** Some are expected, for example trans-spliced genes whose exons lie on both strands, and transcripts on contigs absent from a primary-assembly FASTA. A large fraction left out for one reason in any run is a problem. Report the fraction of transcripts left out per run.
- **Identifiers.** With `--legacy-tables`, the command warns when identifiers contain `:` or `-`. Report the count from `legacy_incompatible_identifiers` per run. I expect it to be high for Ensembl GFF3 and NCBI GFF3.
- **Memory.** The command holds one contig in memory at a time. I expect a peak of roughly 1 to 2 GB for human. Report it if it is much higher.

## Deliverables

Open a pull request against `dev` from a branch named `hpc/002-annotation-real-data` that adds `docs/dev/run-reports/002/` containing:

1. `002-annotation-real-data-report.md` with:
   - the commit, tool versions, and the input manifest
   - one table with a row per run: exit code, wall time, peak memory, transcripts, multi-exon transcripts, junctions, distinct introns, percent with standard splice-site ends, introns of 10 bp or shorter, transcripts left out (count and percent), and legacy-incompatible identifiers
   - the results of steps 4 to 9
   - anything surprising
2. The eight `summary.json` files.
3. The left-out counts and examples from step 3.
4. The standard error file for each run.

If you cannot push to GitHub, give the same files to Rhyker.

## Out of scope

Do not run the Snakemake workflow with these outputs, and do not change run 001.
