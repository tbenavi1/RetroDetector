# Run report 002: `prepare-annotation` on real annotations

Specification: `docs/dev/run-specs/002-annotation-real-data.md`
Run by: the HPC implementation agent (Claude), 6 December 2026
Status: complete. All nine steps ran.

Every statement carries one of four labels:

- **[ran]** I ran the command or check and this is its result.
- **[read]** I read this in a file, a log, or a server listing, and did not test it.
- **[inferred]** My interpretation of results. Not tested directly.
- **[proposed]** A suggestion for a later change or run.

## 1. Summary

- **[ran]** All eight runs (A to H) exited with code 0. No run needed a code change, and no tracked file was modified.
- **[ran]** In every run, at least 99.36% of distinct introns end in GT-AG, GC-AG, or AT-AC. No run is near the 95% threshold for investigation, so I did not list introns from the `other` class.
- **[ran]** Every spliced FASTA has one record per multi-exon transcript, and every record length equals the `length` column of the transcript table (0 mismatches in all eight runs). samtools and minimap2 accepted all eight files.
- **[ran]** The legacy fly parser's introns are a subset of run A's: 57,043 legacy introns, all 57,043 present in A, none found only by the legacy parser.
- **[ran]** GTF and GFF3 from the same source agree on every transcript that can be matched by identifier, in all three pairs. The differences are transcripts present in only one file of a pair (section 6).
- **[ran]** Peak memory for the human runs was 2.23 to 4.98 GiB. This is above the 1 to 2 GB the specification expected.
- **[ran]** Repeating run A gave identical checksums for every output file, and running into an existing output directory without `--force` exited with code 2 and changed nothing.

## 2. Code, environment, and commands

- **[ran]** Commit: `1ec781e9a7d588c401d873b21910be738f1d376f` (branch `dev`, the merge of pull request 4). `git status` reported no tracked changes before or after.
- **[ran]** Environment: a fresh conda environment created with `conda create --override-channels -c conda-forge -c bioconda python=3.12 pip samtools minimap2`, then `python -m pip install -e .` in the checkout.
- **[ran]** Versions: `retrodetector 0.2.0.dev0`, Python 3.12.16, pip 26.3, samtools 1.25, minimap2 2.31-r1302, conda 26.1.0, Rocky Linux 9.7, kernel 5.14.0-687.44.1.el9_8.x86_64, Slurm 24.11.6. The full package list is in `provenance/env.explicit.txt`.
- **[ran]** Each run was one task of a Slurm array with 1 CPU and a 16 GB memory request. The command was the one in the specification:
  ```sh
  mkdir -p out
  /usr/bin/time -v retrodetector prepare-annotation \
      --genome <genome.fa.gz> --annotation <annotation.gz> \
      --outdir out/<run> --prefix <run> --legacy-tables \
      2> out/<run>.stderr
  ```
- **[ran]** The same array task then ran `samtools faidx` and `minimap2 -x map-hifi -d` (steps 4 and 5). Their time and memory are not part of the figures in section 4.
- **[read]** The job scripts are in `provenance/scripts/`, and the Slurm standard output and standard error of every job, including the failed one, are in `provenance/slurm-logs/`.

Slurm jobs:

| Job | Purpose | Result |
|---|---|---|
| 41580901 | Environment, install, downloads (first attempt) | **[ran]** Failed, exit 1, on three downloads (section 3) |
| 41580964 | Same, with serial downloads | **[ran]** Completed |
| 41580965, tasks 1 to 8 | Runs A to H, steps 1, 4, and 5 | **[ran]** All completed |
| 41580966 | Steps 8 and 9 | **[ran]** Completed |
| 41581023, 41581112 | Cross-run checks, steps 3, 4, 6, and 7 (`analyze.py`) | **[ran]** Completed. The second run added step 6 and the comparison over all transcripts |

### Deviations from the specification

- **[ran]** None in how the command was run.
- **[ran]** The first setup job failed because `ftp.ebi.ac.uk` refused connections for three GENCODE files. Nothing had run at that point except the install. The second job downloaded serially and succeeded. Details are in section 3.
- **[ran]** Step 7's transcript comparison covers every transcript in the two transcript tables, not only multi-exon transcripts. Single-exon transcripts have an empty intron list.
- **[ran]** I added one check that the specification does not ask for: among transcripts that could not be matched by identifier, how many have a partner in the other file with the same gene, contig, strand, and exon coordinates. It is reported separately in section 6 and does not change the matching rule.

## 3. Inputs

- **[ran]** I listed every directory named in the specification on 6 December 2026 before downloading. All eight locations exist and contain the expected files. No location differs from the specification.
- **[ran]** All 13 data files match the checksums published beside them: MD5 for NCBI (`md5checksums.txt`) and GENCODE (`MD5SUMS`), and the BSD `sum` values in the Ensembl `CHECKSUMS` files. The comparison is in `provenance/inputs.provider-checksums.tsv`.

Releases:

| Runs | Provider and release |
|---|---|
| A, B | **[read]** NCBI RefSeq `GCF_000001215.4_Release_6_plus_ISO1_MT`. The GFF3 and GTF are dated 27 December 2023 on the server. I did not find a release name for the annotation in the file names |
| C, D | **[read]** Ensembl Metazoa release 63, assembly BDGP6.54, as pinned by the specification |
| E, F | **[read]** GENCODE v50. `latest_release` pointed to v50 on the day of the run |
| G | **[read]** NCBI RefSeq `GCF_000001405.40_GRCh38.p14`. The directory holds a file named `README_GCF_000001405.40-RS_2026_11`, and the GFF3 is dated 18 November 2026 |
| H | **[read]** Ensembl Plants release 63, assembly TAIR10. `current` pointed to release 63 on the day of the run |

Files, with sizes in bytes and SHA-256 checksums. Full URLs are in `provenance/inputs.manifest.tsv`.

| File | Bytes | SHA-256 |
|---|---|---|
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz` | 44235956 | `e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d` |
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gff.gz` | 8688226 | `9a372f10f86f4fe4222d070a101716b7565affdd6cb96efae249e8afa3b2c726` |
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` | 7472346 | `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` |
| `Drosophila_melanogaster.BDGP6.54.dna.toplevel.fa.gz` | 43290101 | `f4e13ad38156784b7bc2ed2ddab0e09f0da0964acd90c9a75348862429e136c1` |
| `Drosophila_melanogaster.BDGP6.54.63.gtf.gz` | 7128823 | `a2e52d7672380dcf8acbd6dc6383ce57e65da006f39e1ae5d60c39b5444a332e` |
| `Drosophila_melanogaster.BDGP6.54.63.gff3.gz` | 5816989 | `b2b46794cd1210af05b782767b6e87c7e7aa32a4ce9aa1769ef115f365fe943c` |
| `GRCh38.primary_assembly.genome.fa.gz` | 845635028 | `b760d18dbb651dd14dfc290083371b3ef3bff122d43a9cefb13ca4ecf38f05ca` |
| `gencode.v50.primary_assembly.annotation.gtf.gz` | 124650284 | `89bbad69a8c89fee5fadec0a2f14a098752d27a4ef7f24e4de9bac681e1b18f4` |
| `gencode.v50.primary_assembly.annotation.gff3.gz` | 160763187 | `272f9972d1bfffa344889c7ae47973bbd79a75e933c55505f347cd25121876fb` |
| `GCF_000001405.40_GRCh38.p14_genomic.fna.gz` | 972898531 | `11912a45a545bf01a10b2a7f10eb7a42924436b4d19b476b1899834fb7ba74a3` |
| `GCF_000001405.40_GRCh38.p14_genomic.gff.gz` | 78351486 | `90945e3f8d132d87c109e35ca559bca36cf5f7cbe47dffae1366f587a48a8009` |
| `Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz` | 36462703 | `80a13166003333ba4982b57abdb3d2b62037bc831f4da29ea378c1b776fff8e2` |
| `Arabidopsis_thaliana.TAIR10.63.gff3.gz` | 9571450 | `39f97354999cc9599ee93198c196d23355f1c34162ae0b98e2b82197cf325903` |

Directory locations used:

| Runs | Location |
|---|---|
| A, B | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/` |
| C | `https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-63/gtf/drosophila_melanogaster/` and `.../release-63/fasta/drosophila_melanogaster/dna/` |
| D | `https://ftp.ensemblgenomes.ebi.ac.uk/pub/metazoa/release-63/gff3/drosophila_melanogaster/` |
| E, F | `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/latest_release/` |
| G | `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/405/GCF_000001405.40_GRCh38.p14/` |
| H | `https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/current/gff3/arabidopsis_thaliana/` and `.../plants/current/fasta/arabidopsis_thaliana/dna/` |

### Download failure on the first attempt

- **[ran]** Job 41580901 ran four downloads at a time. `ftp.ebi.ac.uk` refused connections for the GENCODE GTF, GFF3, and `MD5SUMS` through 20 retries each, while the GENCODE genome from the same server downloaded.
- **[ran]** `ftp.ebi.ac.uk` resolves to 193.62.193.165. Test requests from the cluster succeeded 3 of 3 when no download was active, and failed 10 of 10 while one download from that server was active.
- **[inferred]** That server accepts about one connection at a time from this cluster's address. I have not confirmed this with the provider.
- **[ran]** `ftp.ensemblgenomes.ebi.ac.uk` resolves to a different address (193.62.193.161), and its files downloaded in parallel without refusals.
- **[ran]** Job 41580964 downloaded one file at a time with more retries, and completed.

## 4. Results per run

Wall time and peak memory are from `/usr/bin/time -v` and cover only the `prepare-annotation` command. Peak memory is the maximum resident set size, in GiB.

| Run | Source | Exit | Wall (m:ss) | Peak RSS (GiB) | Transcripts | Multi-exon | Junctions | Distinct introns | Standard ends | Left out | No transcript | Legacy-incompatible IDs |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| A | NCBI fly GFF3 | 0 | 0:07.41 | 0.28 | 35,668 | 29,373 | 154,995 | 60,489 | 99.74% | 9 (0.025%) | 0 | 29,373 |
| B | NCBI fly GTF | 0 | 0:06.40 | 0.25 | 35,357 | 29,234 | 154,743 | 60,237 | 99.79% | 9 (0.025%) | 0 | 0 |
| C | Ensembl fly GTF | 0 | 0:06.51 | 0.28 | 41,590 | 29,396 | 155,040 | 60,508 | 99.74% | 0 (0%) | 0 | 0 |
| D | Ensembl fly GFF3 | 0 | 0:05.94 | 0.28 | 41,600 | 29,404 | 155,064 | 60,509 | 99.74% | 0 (0%) | 0 | 29,404 |
| E | GENCODE v50 GTF | 0 | 2:25.63 | 2.91 | 646,577 | 617,543 | 4,441,212 | 698,612 | 99.36% | 0 (0%) | 0 | 0 |
| F | GENCODE v50 GFF3 | 0 | 2:48.09 | 4.98 | 646,577 | 617,543 | 4,441,212 | 698,612 | 99.36% | 0 (0%) | 0 | 0 |
| G | NCBI human GFF3 | 0 | 1:24.42 | 2.23 | 208,475 | 193,661 | 2,124,074 | 388,001 | 99.46% | 0 (0%) | 0 | 193,661 |
| H | Ensembl Plants GFF3 | 0 | 0:07.49 | 0.27 | 54,013 | 43,227 | 259,939 | 132,526 | 99.58% | 0 (0%) | 0 | 43,227 |

**[ran]** Every figure in this table. "Left out" is `transcripts_left_out`, and the percentage is that count divided by `transcripts` plus `transcripts_left_out`. "No transcript" is `features_without_transcript`.

Splice-site classes of distinct introns, and short introns:

| Run | GT-AG | GC-AG | AT-AC | other | ambiguous_bases | shorter_than_4bp | Introns of 10 bp or shorter |
|---|---|---|---|---|---|---|---|
| A | 59,741 | 569 | 20 | 153 | 5 | 1 | 2 |
| B | 59,526 | 562 | 20 | 124 | 5 | 0 | 0 |
| C | 59,759 | 569 | 20 | 154 | 5 | 1 | 2 |
| D | 59,760 | 569 | 20 | 154 | 5 | 1 | 2 |
| E | 681,735 | 12,065 | 306 | 4,479 | 0 | 27 | 37 |
| F | 681,735 | 12,065 | 306 | 4,479 | 0 | 27 | 37 |
| G | 381,544 | 4,057 | 301 | 1,849 | 8 | 242 | 243 |
| H | 130,333 | 1,475 | 157 | 561 | 0 | 0 | 28 |

**[ran]** Every figure in this table.

### Short introns

**[ran]** Lengths of the distinct introns of 10 bp or shorter, counted from each junction table:

| Run | Lengths |
|---|---|
| A, C, D | one of 2 bp, one of 10 bp |
| B | none |
| E, F | 12 of 1 bp, 11 of 2 bp, 4 of 3 bp, 3 of 4 bp, and 7 between 5 and 9 bp |
| G | 144 of 1 bp, 98 of 2 bp, one of 10 bp |
| H | 23 of 10 bp, and 5 between 4 and 9 bp |

- **[ran]** Up to 20 examples per run are in `comparisons/<run>.short_introns.examples.tsv`.
- **[ran]** In run A, the 2 bp intron is `NT_033777.3:25268976-25268977` in `gene-Dmel_CR13656`, and the 10 bp intron is in `gene-Dmel_CR30374`. Both are pseudogene models that run B does not contain (section 6).
- **[inferred]** The 242 introns of 1 or 2 bp in run G are NCBI's representation of frameshifts, as the specification anticipated. I did not check individual records against NCBI's notes.

### Left-out records (step 3)

- **[ran]** Only runs A and B left anything out. Each left out 9 transcripts, all for the reason "exons are on both strands". The `skipped.tsv` files of the other six runs contain only the header.
- **[ran]** The nine are the same in both runs: `NM_001260299.1`, `NM_001260300.1`, and `NM_176521.1` to `NM_176527.1`.
- **[inferred]** These are the trans-spliced `mod(mdg4)` transcripts, an expected case. I did not look up the gene for each accession.
- **[ran]** No run reported any feature without a transcript.
- **[read]** Counts, examples, and the whole `skipped.tsv` for each run (all under 5 MB) are in `left-out/`.

## 5. FASTA and aligner checks (steps 4 and 5)

| Run | FASTA records | Equals `multi_exon_transcripts` | Length mismatches | `samtools faidx` | `minimap2 -x map-hifi -d` |
|---|---|---|---|---|---|
| A | 29,373 | yes | 0 | exit 0 | exit 0 |
| B | 29,234 | yes | 0 | exit 0 | exit 0 |
| C | 29,396 | yes | 0 | exit 0 | exit 0 |
| D | 29,404 | yes | 0 | exit 0 | exit 0 |
| E | 617,543 | yes | 0 | exit 0 | exit 0 |
| F | 617,543 | yes | 0 | exit 0 | exit 0 |
| G | 193,661 | yes | 0 | exit 0 | exit 0 |
| H | 43,227 | yes | 0 | exit 0 | exit 0 |

- **[ran]** Every figure in this table. A mismatch is a FASTA record whose name is missing from the transcript table or whose length differs from the `length` column.
- **[ran]** minimap2 version 2.31-r1302. Its logs are in `stderr/<run>.minimap2.log`. Indexing run E took 35 s and 5.2 GB by minimap2's own report.

## 6. GTF against GFF3 (step 7)

Distinct introns, as `(contig, intron_start, intron_end, strand)`:

| Pair | GTF run | GFF3 run | Intersection | Only in GTF | Only in GFF3 |
|---|---|---|---|---|---|
| NCBI fly | B: 60,237 | A: 60,489 | 60,237 | 0 | 252 |
| Ensembl fly | C: 60,508 | D: 60,509 | 60,508 | 0 | 1 |
| GENCODE | E: 698,612 | F: 698,612 | 698,612 | 0 | 0 |

Transcript by transcript, after removing a leading `rna-` or `transcript:` from GFF3 transcript identifiers and a leading `gene-` or `gene:` from GFF3 gene identifiers:

| Pair | Transcripts, GTF | Transcripts, GFF3 | Matched | Share of GTF | Share of GFF3 | Matched and agreeing on contig, strand, introns, and gene |
|---|---|---|---|---|---|---|
| NCBI fly (B, A) | 35,357 | 35,668 | 35,025 | 99.06% | 98.20% | 35,025 (all) |
| Ensembl fly (C, D) | 41,590 | 41,600 | 41,590 | 100% | 99.98% | 41,590 (all) |
| GENCODE (E, F) | 646,577 | 646,577 | 646,577 | 100% | 100% | 646,577 (all) |

- **[ran]** Every figure in both tables. No matched transcript disagrees on any of the four properties, so there are no disagreement examples to list. No two GFF3 identifiers collided after the prefix was removed.
- **[read]** Examples of each difference are in `comparisons/step7.*`. The complete lists of unmatched transcripts are in `comparisons/step7.*.unmatched_transcripts.all.tsv`.

### NCBI fly: why A and B differ

- **[ran]** 332 transcripts in B have identifiers of the form `unassigned_transcript_<number>`. The matching 332 in A have identifiers of the form `rna-Dmel_CR...`. The specification's rule cannot match these.
- **[ran]** All 332 pair up one to one when matched by gene, contig, strand, and exon coordinates instead of by identifier.
- **[inferred]** The NCBI GTF gives a placeholder identifier to transcripts that have no accession, and the GFF3 names them after the locus tag. The two files describe the same 332 models.
- **[ran]** 311 transcripts in A have an identifier that starts with `gene-`, and B has no counterpart for them. 139 of the 311 are multi-exon. They account for the 311 extra transcripts in A.
- **[read]** In the GFF3, these are `pseudogene` features whose `exon` features name the gene as their parent, with no transcript feature between. The file has 563 such exon lines. For the one gene I looked up in the GTF (`Dmel_CR10032`), the GTF has a gene line with an empty `transcript_id` and no exon lines.
- **[ran]** All 252 introns found only in A are carried by these `gene-` models and by no other transcript.
- **[inferred]** The command builds a transcript from each such pseudogene in the GFF3, with the gene identifier as the transcript identifier. The GTF gives it nothing to build from.
- **[proposed]** Decide whether pseudogene models with exons directly under the gene should be kept. Keeping them makes GFF3 and GTF from the same NCBI release give different references. They are also where the 2 bp and 10 bp fly introns come from.

### Ensembl fly: why C and D differ

- **[ran]** Ten transcripts are in D and not in C: `FBtr0084079` to `FBtr0084085`, `FBtr0307759`, and `FBtr0307760` of gene `FBgn0002781`, and `FBtr0089347` of gene `FBgn0283521`. Eight of the ten are multi-exon.
- **[ran]** None of the ten identifiers occurs anywhere in the Ensembl GTF. Each occurs 4 to 15 times in the GFF3.
- **[read]** The GFF3 names these genes `mod(mdg4)` and `lola`.
- **[inferred]** The difference is in the Ensembl files, not in the command: release 63's GTF omits ten transcripts that its GFF3 includes. Both genes are known for trans-splicing, which may be why.
- **[ran]** The one intron found only in D is `3R:21375913-21376818` on the minus strand, inside `mod(mdg4)`.

## 7. Legacy comparison for fly (step 6)

- **[ran]** Run 001 had written `results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.introns.tsv` by the time this step ran. I read that file and nothing else from the run 001 directory. It has 27,191 rows.

| Set of distinct `(contig, start, end)` introns | Size |
|---|---|
| Legacy parser (run 001) | 57,043 |
| Run A `A.junctions.tsv` | 60,489 |
| Intersection | 57,043 |
| Only in legacy | 0 |
| Only in A | 3,446 |

- **[ran]** Every figure in this table. Every field of the legacy file parsed as `contig:start-end`.
- **[ran]** No intron is found only by the legacy parser, so there are no transcripts to look up.
- **[ran]** Grouping the 3,446 introns found only in A by the first transcript that carries each: 1,638 on `NM_` transcripts, 1,554 on `NR_` transcripts, 252 on `gene-Dmel_...` pseudogene models, and 2 on `gnl|FlyBase|...` transcripts. Twenty examples are in `comparisons/step6.introns_only_in_A.examples.tsv`.
- **[inferred]** This matches what the specification expected: the legacy parser leaves out non-coding RNA, partial transcripts, and transcripts marked as exceptions. I did not check which of those three applies to each `NM_` transcript.

## 8. Repeatability and refusal to overwrite (steps 8 and 9)

- **[ran]** Step 8. Run A repeated into `out/A_repeat` with the same prefix exited 0 in 6.5 s. All nine output files, the summary included, have the same SHA-256 checksum as the first run. The checksum lists are `comparisons/step8.A.sha256` and `comparisons/step8.A_repeat.sha256`.
- **[ran]** The summary is identical because it records the input paths and not the output directory, and the inputs were the same.
- **[ran]** Step 9. Run A repeated into `out/A` without `--force` exited with code 2. The message was: `retrodetector: error: outputs with prefix 'A' already exist in out/A (A.multiexon.fa, A.transcripts.tsv, A.junctions.tsv, A.skipped.tsv, A.summary.json, A.legacy.coords.tsv, A.legacy.junctions.tsv, A.legacy.introns.tsv, A.legacy.intronlengths.tsv). Choose another prefix or output directory, or replace the whole set with overwrite=True (--force on the command line).`
- **[ran]** The checksum, size, and modification time of all nine files were the same before and after (`comparisons/step9.before.txt` and `comparisons/step9.after.txt`).

## 9. Anything surprising

1. **Human memory is above the expectation.**
   - **[ran]** Peak resident memory was 2.91 GiB for the GENCODE GTF, 4.98 GiB for the GENCODE GFF3, and 2.23 GiB for the NCBI GFF3. The specification expected roughly 1 to 2 GB.
   - **[ran]** The same annotation cost 1.7 times as much memory as GFF3 as it did as GTF (runs F and E).
   - **[inferred]** The annotation records held in memory, not the contig sequence, set the peak. I did not profile the command.
2. **GENCODE v50 is large.**
   - **[ran]** Runs E and F wrote 646,577 transcripts and a 1.49 GB spliced FASTA. The minimap2 index of it is 2.08 GB.
3. **The NCBI human reference includes sequences outside the primary assembly.**
   - **[ran]** The NCBI genome FASTA has 705 sequences, and run G placed transcripts on 532 of them. 20,810 of its 208,475 transcripts are on `NT_` or `NW_` sequences.
   - **[inferred]** Many of those are alternate-locus or patch copies of genes on the primary chromosomes, so the run G reference contains near-duplicate transcripts. I did not count them.
   - **[proposed]** If run G's reference is used for mapping, decide first whether to restrict it to the primary assembly.
4. **NCBI GFF3 and GTF give different transcript sets for the same release**, because of the pseudogene models described in section 6.
5. **Ensembl's GTF and GFF3 for the same release differ by ten transcripts**, as described in section 6.
6. **Legacy-incompatible identifiers.**
   - **[ran]** The count equals the number of multi-exon transcripts in all four NCBI and Ensembl GFF3 runs (A, D, G, and H), and is 0 in the GTF runs and in the GENCODE GFF3 run.
   - **[inferred]** The warning counts only transcripts that are written to the FASTA. In the affected runs, every one of them is affected.
7. **No transcript was left out for a contig missing from the genome.**
   - **[ran]** The reason "contig is not in the genome FASTA" did not occur in any run, including the two that pair a GENCODE primary-assembly annotation with the primary-assembly genome.

## 10. Files

In this directory:

| Path | Contents |
|---|---|
| `summaries/` | **[ran]** The eight `summary.json` files, and the one from the repeat of A |
| `left-out/` | **[ran]** Per run: counts by reason, the first 20 records per reason, and the whole `skipped.tsv` |
| `stderr/` | **[ran]** Standard error of each run with the `/usr/bin/time -v` report, the minimap2 logs, and the standard error of steps 8 and 9 |
| `comparisons/` | **[ran]** `results.json` with every number in this report, and the example tables for steps 6 to 9 |
| `provenance/` | **[ran]** Input manifest and provider checksum comparison, versions, job scripts, Slurm logs, and SHA-256 checksums and sizes of every output file |

On cluster storage, not committed:

| Path | Size | Contents |
|---|---|---|
| `/scratch/rranallo-benavidez/retrodetector-work/run002/work/out/` | **[ran]** 12 GB | Outputs of runs A to H and the repeat of A, with the spliced FASTA files, their `.fai` indexes, and the minimap2 indexes |
| `/scratch/rranallo-benavidez/retrodetector-work/run002/work/inputs/` | **[ran]** 2.2 GB | The downloaded genomes and annotations, with the providers' checksum files |
| `/scratch/rranallo-benavidez/retrodetector-work/run002/env/` | | **[ran]** The conda environment |
