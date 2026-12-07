# Run report 001: legacy baseline on the public fly example

Specification: `docs/dev/run-specs/001-legacy-baseline.md`
Run by: the HPC implementation agent (Claude), 6 December 2026
Status: complete. **[ran]** The workflow finished all 62 jobs on the first attempt.
Corrected: 7 December 2026, by Claude, after the review agent's note. In section 1, the statement that the outputs are not affected by the thread sharing was labeled as ran. It is an inference, as section 7 already said. Both places now say so, and say that it is untested. Nothing else is changed.

Every statement carries one of four labels:

- **[ran]** I ran the command or check and this is its result.
- **[read]** I read this in a file, a log, source code, or an archive record, and did not test it.
- **[inferred]** My interpretation of results. Not tested directly.
- **[proposed]** A suggestion for a later change or run.

## 1. Summary

- **[ran]** The legacy workflow completed: 62 of 62 jobs, Snakemake exit status 0, no failed or retried job. No tracked file was modified, and `config/config.yaml` was used as shipped.
- **[ran]** Cost of the full run on 32 CPUs with a 64 GB request: 1 h 10 min 59 s wall time, 24.7 CPU hours, 53.9 GiB peak process memory, and 185.6 GiB peak size of `results/`. The 64 GB request was enough and was not adjusted.
- **[ran]** Long reads (`A4xISO1_F1`): 1,501 transcript junctions have at least 10 supporting reads. The final table has 145 rows, the main-chromosome table 144, the duplicate table 24 rows plus a header line, and the low-confidence table 17.
- **[ran]** Short reads (`ISO1`): `spannedjunctions.tsv` has 31,353 rows (23,730 overlapping, 7,623 non-overlapping). The unfiltered `numspannedjunctions.tsv` lists 219 transcripts from 99 genes.
- **[ran]** All 186 candidates in `best.AS.diff` have a consensus FASTA with sequence and a `needle` report with a readable identity line. None is missing or empty.
- **[ran]** The repeat dry run with the specification's command planned all 62 jobs again. The cause is that the command has no `--use-conda`. With `--use-conda` added, Snakemake reports nothing to do (section 5).
- **[ran]** Snakemake 9.14.3 ran the four mapping jobs at the same time, asking for 126 threads on 32 CPUs, and the run succeeded. The per-rule wall times and the peak memory include this sharing (section 7). **[inferred]** The outputs are not affected. Whether a correctly scheduled run gives the same outputs is untested.
- **[ran]** `SRR10238607` belongs to BioSample `SAMN12476704` in both the NCBI and the ENA record (section 4).

**[proposed]** Start the review with section 11. It has three things to look at first: three transcripts that are missing from the junction tables, the minimap2 preset used for the transcriptome, and the size of `results/AS/`.

## 2. Code, environment, and commands

- **[ran]** Checkout: `https://github.com/tbenavi1/RetroDetector` at commit `4785bbe0e83d36586e4322ad0135c8acb5015ddf`, detached. `git status` reported no tracked changes before the run, after the run, and after the counting job. The untracked directories are `Downloads/`, `results/`, `logs/`, and `.snakemake/`.
- **[ran]** All commands ran from the repository root, `/scratch/rranallo-benavidez/retrodetector-work/RetroDetector`.
- **[ran]** Versions: Snakemake 9.14.3, Python 3.12.3, conda 26.1.0 (libmamba solver, flexible channel priority), mamba 2.4.0, Slurm 24.11.6, Rocky Linux 9.7 (Blue Onyx), kernel 5.14.0-687.44.1.el9_8.x86_64, GNU sort (coreutils) 8.32, gzip 1.12, bash 5.1.8. The compute node has Intel Xeon Gold 6342 CPUs at 2.80 GHz.
- **[ran]** Snakemake created the four rule environments from the pinned files in `workflow/envs/`. Installed versions: samtools 1.16.1 (build `h00cdaf9_2`), bwa 0.7.17 (`he4a0461_11`), minimap2 2.24 (`h7132678_1`), and EMBOSS 6.6.0 (`h008e53c_10`). These are the versions the specification pins.
- **[ran]** conda paired samtools 1.16.1 with htslib 1.21. `samtools --version` prints `samtools 1.16.1` and `Using htslib 1.21`. The environment file pins only samtools.
- **[ran]** No copy of samtools, bgzip, bwa, minimap2, or needle exists in any other directory on the job's `PATH`. **[inferred]** So every call to these tools used the pinned rule environments.
- **[ran]** `gunzip`, `sort`, and `cut` come from the operating system (`/usr/bin`), because no rule environment provides them.
- **[read]** Full package lists are in `provenance/environment/`, and all job scripts are in `provenance/scripts/`.

**[ran]** Slurm jobs:

| Job | Script | Purpose | Result |
|---|---|---|---|
| 41580453 | `stage_inputs.attempt1-ena.sbatch` | Step 1, reads from ENA | **[ran]** Failed, exit 1, after 2 s. ENA refused the connections (section 3) |
| 41580456 | `stage_inputs.sbatch` | Step 1, reads from the NCBI SRA bucket | **[ran]** Completed in 56 min 47 s |
| 41580861 | `prep.sbatch` | Step 2, step 3, and creation of the rule environments | **[ran]** Completed in 3 min 52 s |
| 41580911 | `run.sbatch` | Step 4 and step 5 | **[ran]** Completed in 1 h 11 min 17 s |
| 41581880 | `collect.sbatch` | Step 6 counts, checksums, and two extra dry runs | **[ran]** Completed in 4 min 26 s |
| 41581882 | `dryrun_mtime.sbatch` | One extra dry run, repeated after a typing mistake | **[ran]** Completed in 5 s |

**[ran]** Commands, in order:

```sh
# Step 3 (job 41580861) and step 5 (job 41580911), as in the specification
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all

# Rule environments, created before the full run (job 41580861)
snakemake --snakefile workflow/Snakefile --use-conda --conda-create-envs-only --cores 4 all

# Step 4 (job 41580911, 32 CPUs, 64 GB)
/usr/bin/time -v -o time-v.txt \
  snakemake --snakefile workflow/Snakefile --use-conda --cores 32 \
    --printshellcmds --show-failed-logs --keep-going all
```

**[read]** The Slurm submission script for the full run is reproduced in appendix A.

## 3. Deviations and environment workarounds

- **[ran]** Python for the workflow's scripts. None of the four rule environments contains Python. The 17 jobs whose rule has a `script:` directive, and the two shell rules that call `python workflow/scripts/...`, ran with the Python 3.12.3 of the Snakemake environment. I did not install anything for this. The job scripts keep the Snakemake environment's `bin` directory on `PATH`.
- **[inferred]** When a rule runs, conda puts the rule environment in front of that directory, so a rule environment that had its own Python would use it.
- **[read]** Every script the scheduled rules use imports only the Python standard library. `density_plots.py` needs matplotlib and scipy, and its rule was not scheduled.
- **[ran]** Read download. The first staging job used ENA and failed in 2 s, because `ftp.sra.ebi.ac.uk` refused the connections. The second job downloaded the `.sra` files from the NCBI SRA public bucket on AWS, converted them with `fasterq-dump --split-3` (SRA Toolkit 3.4.1), and compressed them with pigz 2.8. The specification allows either source.
- **[ran]** The read names therefore follow the `fasterq-dump` default, for example `@SRR10728584.1 1 length=150`. The names differ from those in ENA's FASTQ files, and the compressed files will not match ENA's checksums.
- **[ran]** Extra Snakemake flags in step 4: `--printshellcmds`, `--show-failed-logs`, and `--keep-going`. They change what is logged and what happens after a failure. No job failed, so `--keep-going` had no effect.
- **[ran]** The rule environments were created in a separate job before the full run, so that the run's wall time does not include package downloads.
- **[ran]** Environment settings in every job (`provenance/scripts/env_setup.sh`):
  - `PATH` was reset to the Snakemake environment, conda's `condabin`, Slurm, and the system directories. The login shell had an unrelated conda environment active, and this removes it.
  - `LANG=C.UTF-8` with `LC_ALL` unset, the same as the submitting shell. This sets the order used by the rules that call `sort`.
  - `CONDA_PKGS_DIRS` and `TMPDIR` point to scratch storage.
- **[ran]** Measurement wrappers: `/usr/bin/time -v` around Snakemake, and a background script that sampled memory and disk use every 30 s (`provenance/scripts/sampler.sh`).
- **[ran]** Step 5 has three dry runs beyond the one the specification asks for (section 5). In the first counting job I mistyped one of them: `--rerun-triggers mtime all` made Snakemake read the target `all` as a trigger name, and it exited with an argument error. I repeated it correctly in job 41581882. Both outputs are in `provenance/dry-runs/`.
- **[ran]** Resources: the starting request of 32 CPUs and 64 GB was used unchanged.

## 4. Inputs

| File under `Downloads/` | Bytes | Records | SHA-256 |
|---|---:|---:|---|
| `ncbi_dmel.genome.fna.gz` | 44,235,956 | 1,870 sequences | `e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d` |
| `ncbi_dmel.transcriptome.fna.gz` | 17,310,353 | 35,353 sequences | `ec896a15c85b7d3b55fab94e7212cc2098cf5ac00b4d0c71f6a3fe37df7bcf87` |
| `SRR10728584_1.fastq.gz` | 3,553,497,189 | 41,037,539 reads | `6750e29916be345ae1e66d48923edaf4878895f19d32dfaf0cf3f3324f6854c2` |
| `SRR10728584_2.fastq.gz` | 3,833,028,678 | 41,037,539 reads | `050de6f7f1355f419ca7bd3aa6ad9a3934b8b8694db03187483f02e0e078d166` |
| `SRR10238607.fastq.gz` | 24,352,867,439 | 1,057,390 reads | `6959c4032da649cbdb42ce21ee60e72ce47b0258f0e0570a161b9efb70e07b33` |

- **[ran]** All counts and checksums in the table were computed in job 41580456.
- **[ran]** Sources:
  - Genome: `https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz`
  - Transcripts: the same directory, `GCF_000001215.4_Release_6_plus_ISO1_MT_rna_from_genomic.fna.gz`
  - Reads: `https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR10728584/SRR10728584` and `https://sra-pub-run-odp.s3.amazonaws.com/sra/SRR10238607/SRR10238607`
- **[ran]** The two reference files match the MD5 values in NCBI's `md5checksums.txt` (`869cf40e4f5c7ca27d04ca9ae7baee4f` and `770e72b6bb928e55dd3e37be8d9ab5ad`).
- **[ran]** The two `.sra` files match the MD5 values that NCBI's locator service reports (`41f091aec8d103e9661c7d9a61fb45ec` for `SRR10728584`, 5,086,482,830 bytes, and `66515f908913ab319813db1f01687cf2` for `SRR10238607`, 21,591,485,228 bytes).
- **[ran]** Bases: 6,155,630,850 in each Illumina file and 25,844,041,905 in the HiFi file. The read and base totals equal the spot and base counts in the NCBI and ENA run records.
- **[read]** The compressed FASTQ files were written by pigz here, so their checksums are specific to this run. `provenance/inputs/fastq_uncompressed.sha256` has the SHA-256 of each uncompressed stream, which another `fasterq-dump` conversion can be compared with.

### BioSample check

- **[read]** NCBI's run record for `SRR10238607` gives BioSample `SAMN12476704`, sample name "Dmel A4 X ISO1 F1 Females", library `Dmel_A4xISO1_HiFi_24kb`, PacBio Sequel II, BioProject `PRJNA573706`.
- **[read]** ENA's record for the same run gives sample `SAMN12476704`, title "Drosophila melanogaster F1 females from A4 X ISO1 cross".
- **[read]** `SRR10728584` belongs to BioSample `SAMN13624064`, sample name `1_isoG`, ENA title `mel_iso1_gDNA`, Illumina HiSeq 4000, paired, BioProject `PRJNA518878`.
- **[inferred]** The link stated in the specification and in the comment in `config/config.yaml` is correct. The two read sets are different samples, as the specification says.
- **[read]** The records as downloaded on 6 December 2026 are in `provenance/inputs/archive-records/`.

## 5. Dry runs (steps 3 and 5)

- **[ran]** Step 3, before the run: 62 jobs, as expected.
- **[ran]** `paper_results`, `density_plots`, and `upset_plots` do not appear in either dry run or in the log of the full run.
- **[ran]** Step 5, after the run, with the specification's command: 62 jobs again, not "nothing to do".
- **[read]** Snakemake gives a reason of its own for two rules only, `unzip_genome` and `unzip_transcriptome`: "Missing output files" and "Software environment definition has changed since last execution". All 60 other jobs are listed with "Input files updated by another job", some also with "Missing output files". The full list of jobs and reasons is in `provenance/dry-runs/dryrun.post.txt`.
- **[ran]** The same dry run with `--use-conda` added reports "Nothing to be done (all requested files are present and up to date)."
- **[ran]** The specification's command with `--rerun-triggers mtime` added also reports nothing to be done.
- **[read]** Snakemake 9.14.3 computes a software-environment hash for each job, and the hash includes the conda environment only when `--use-conda` is given (`persistence.py`, `_software_stack_hash`). It checks jobs in dependency order and skips the check for everything downstream of a job that already has to run (`dag.py`, `update_needrun`).
- **[inferred]** The full run recorded hashes with `--use-conda`. The specification's dry run has no `--use-conda`, so every job with a conda environment looks changed. Only the two rules at the start of the graph are named, because everything else is downstream of them.
- **[inferred]** The three rules that run `bgzip` on their own inputs are not the cause. Their inputs are gone after the run (`ncbi_dmel.genome.fna`, `ncbi_dmel.transcriptome.fna`, and `ncbi_dmel.multiexontranscriptome.fna`), and Snakemake still reports nothing to do when `--use-conda` is given.
- **[proposed]** Add `--use-conda` to the dry-run command in step 5 of the specification, so that it matches the command of the full run.

## 6. Outcome of the full run and the known risks

- **[ran]** Snakemake finished 62 of 62 steps and exited with status 0. No job failed, so there is no failing rule, command, or log to report.
- **[ran]** No rule ran longer than 24 hours. The longest was `minimap_transcriptome_long` at 47 min.
- **[ran]** The run's standard error has no warning or error lines from samtools, bwa, minimap2, or needle. Apart from Snakemake's own messages and the tools' progress lines, it contains 186 `needle` banner lines.
- **[ran]** All 61 files under `logs/` are empty. **[read]** No rule redirects output into its declared log, so every tool message is in the Slurm standard error of job 41580911.

**[ran]** Checks of the known risks from the specification:

- **[ran]** `script:` rules in an environment without Python: they ran with the Snakemake environment's Python (section 3). All 17 such jobs finished.
- **[ran]** `paper_results`, `density_plots`, and `upset_plots` were not scheduled.
- **[ran]** `find_short_alignments_overlapping_genes` took 1,497 s on one thread. It is the third-longest job and the longest single-threaded one.
- **[ran]** That script writes a temporary file, `gene_ncbi_dmel_ISO1.sam`, in the repository root. It reached 251 MiB and was gone at the end of the run. **[read]** The script deletes it in its last line.
- **[ran]** `get_retrogene_consensus_sequences` and `get_retrogene_needles`: I checked every candidate's files instead of trusting the rules' success. All 186 are complete (section 8).
- **[ran]** `chrom_movement`: the output uses the chromosome names from the `chroms` mapping. It counts 88 candidates whose parent and copy are on different chromosomes: 41 autosome to autosome, 16 autosome to X, 31 X to autosome, and 0 X to X.

## 7. Cost

### Whole run

| Measure | Value | Source |
|---|---|---|
| Wall time, Snakemake | 1 h 10 min 59 s | **[ran]** `/usr/bin/time -v` |
| Wall time, Slurm job including the repeat dry run | 1 h 11 min 17 s | **[ran]** `sacct` |
| CPU time | 88,858 s (24.7 hours), 2,086% of one CPU on average | **[ran]** `/usr/bin/time -v` |
| Peak process memory of the job | 53.9 GiB (57,901,867,008 bytes) | **[ran]** `anon` in the job's cgroup `memory.stat`, sampled every 30 s |
| Peak memory of the job including file cache | 64.0 GiB, the job's limit | **[ran]** cgroup `memory.peak` |
| Largest single process | 26.1 GiB (27,344,960 kB) | **[ran]** `/usr/bin/time -v` |
| Peak size of `results/` | 185.6 GiB, 26 min 48 s after the sampler started | **[ran]** `du -sk`, sampled every 30 s |
| Final size of `results/` | 78.3 GiB (84,072,575,677 bytes) | **[ran]** `du -sb` |
| Peak size of `TMPDIR` | 159 MiB | **[ran]** `du -sk`, sampled every 30 s |
| `Downloads/` | 29.6 GiB | **[ran]** `du -sb` |
| `.snakemake/`, mostly the rule environments | 1.2 GiB | **[ran]** `du -sb` |

- **[inferred]** The sampled peaks are lower bounds, because a peak between two samples is not seen.
- **[inferred]** The job reached its 64 GB limit only through file cache, which the kernel gives back under pressure. No process was killed: the job state is `COMPLETED` and Snakemake reported no failed job.
- **[inferred]** Peak scratch use of the run was about 216 GiB: 185.6 GiB under `results/` plus the inputs and the rule environments. Most of the peak is uncompressed SAM output of the four mapping jobs, which the workflow deletes after conversion.
- **[ran]** Staging cost 56 min 47 s on 8 CPUs and left 24.8 GiB of `.sra` files outside the checkout.

### Jobs ran at the same time on more threads than CPUs

- **[ran]** Snakemake printed "Provided cores: 32", and then started jobs whose thread requests add up to more than 32. The requests exceeded 32 for 3,019 of the 4,250 s between the first job's start and the last job's end.
- **[ran]** From 307 s to 1,469 s, four mapping jobs ran together and requested 126 threads: `minimap_genome_long` (31), `minimap_transcriptome_long` (31), `bwa_mem_genome_short` (32), and `bwa_mem_transcriptome_short` (32).
- **[read]** In Snakemake 9.14.3, `job_scheduler.py` returns early when exactly one job is ready to start, and does not subtract that job's threads from the free cores. The threads are still added back when the job ends.
- **[inferred]** This is the cause. Most scheduling rounds in this workflow have one ready job, and the log shows "Execute 1 jobs..." 45 times.
- **[ran]** At the start Snakemake also printed that its ILP solver was not available and that it fell back to the greedy scheduler. **[inferred]** That message is unrelated, because the early return does not depend on which scheduler is in use.
- **[inferred]** The outputs are not affected. Whether a correctly scheduled run gives the same outputs is untested. The per-rule wall times below are for jobs that shared CPUs, and the 53.9 GiB memory peak is the sum of jobs that a correct schedule would have run one after another.
- **[proposed]** For a clean per-rule baseline, repeat the mapping stage with a Snakemake version that does not have this behaviour. I have not checked which versions are affected, and I know of no command-line option that avoids it in 9.14.3.
- **[proposed]** Keep the 64 GB request while this Snakemake version is used. The largest single contributors were about 26 GiB each (next section), so a run without overlap may need much less. That is not measured.

### Per rule: wall time

- **[ran]** The table lists every job, from the timestamps in the Snakemake log. Start times are seconds after the first job started (14:26:25). The same data is in `provenance/measurements/rule-timings.tsv`.

| Rule | Threads requested | Start (s) | Wall time (s) |
|---|---:|---:|---:|
| `unzip_transcriptome` | 1 | 0 | 1 |
| `unzip_genome` | 1 | 0 | 1 |
| `bgzip_transcriptome` | 1 | 1 | 3 |
| `bgzip_genome` | 1 | 1 | 8 |
| `process_transcriptome` | 1 | 4 | 9 |
| `bwa_index_genome` | 1 | 9 | 155 |
| `minimap_index_genome` | 3 | 9 | 4 |
| `bgzip_multiexontranscriptome` | 1 | 13 | 3 |
| `minimap_genome_long` | 31 | 13 | 2,310 |
| `bwa_index_transcriptome` | 1 | 16 | 291 |
| `minimap_index_transcriptome` | 3 | 16 | 3 |
| `minimap_transcriptome_long` | 31 | 19 | 2,818 |
| `bwa_mem_genome_short` | 32 | 164 | 1,305 |
| `bwa_mem_transcriptome_short` | 32 | 307 | 1,195 |
| `sam_to_bam_genome_short` | 32 | 1,469 | 149 |
| `sam_to_bam_transcriptome_short` | 32 | 1,502 | 387 |
| `sort_bam_genome_short` | 32 | 1,619 | 171 |
| `merge_bam_genome_short` | 32 | 1,790 | 120 |
| `sort_bam_transcriptome_short` | 32 | 1,893 | 433 |
| `index_bam_genome_short` | 32 | 1,911 | 23 |
| `find_short_alignments_overlapping_genes` | 1 | 1,934 | 1,497 |
| `sam_to_bam_genome_long` | 32 | 2,323 | 223 |
| `merge_bam_transcriptome_short` | 32 | 2,326 | 268 |
| `sort_bam_genome_long` | 32 | 2,549 | 267 |
| `index_bam_transcriptome_short` | 32 | 2,595 | 47 |
| `merge_bam_genome_long` | 32 | 2,816 | 143 |
| `sam_to_bam_transcriptome_long` | 32 | 2,837 | 11 |
| `sort_bam_transcriptome_long` | 32 | 2,848 | 8 |
| `merge_bam_transcriptome_long` | 32 | 2,856 | 7 |
| `find_retrogene_alignments_long` | 1 | 2,863 | 494 |
| `index_bam_genome_long` | 32 | 2,961 | 62 |
| `subset_transcriptome_bam` | 1 | 3,357 | 6 |
| `subset_genome_bam` | 1 | 3,363 | 111 |
| `bam_subset_transcriptome_bam` | 1 | 3,363 | 4 |
| `sort_subset_transcriptome_bam` | 32 | 3,367 | 1 |
| `long_supporting_transcriptome` | 1 | 3,368 | 1 |
| `index_subset_transcriptome_bam` | 32 | 3,368 | 0 |
| `find_shortreads_alignments` | 1 | 3,431 | 816 |
| `add_geneid_to_subset_sams` | 1 | 3,474 | 14 |
| `sort_transcriptome_geneid_sam` | 1 | 3,488 | 1 |
| `sort_genome_geneid_sam` | 1 | 3,488 | 6 |
| `analyze_anchors` | 1 | 3,494 | 119 |
| `sort_anchors` | 1 | 3,613 | 475 |
| `cluster_anchors` | 1 | 4,088 | 4 |
| `best_AS` | 1 | 4,092 | 1 |
| `sort_clustered_anchors` | 1 | 4,092 | 0 |
| `categorize_AS` | 1 | 4,093 | 0 |
| `final_genome_alignments` | 1 | 4,093 | 36 |
| `bam_final_genome_alignments` | 32 | 4,129 | 4 |
| `sort_final_genome_alignments` | 32 | 4,133 | 4 |
| `index_final_genome_alignments` | 32 | 4,137 | 2 |
| `get_retrogene_consensus_sequences` | 1 | 4,139 | 43 |
| `long_supporting_genome` | 1 | 4,139 | 1 |
| `get_retrogene_needles` | 1 | 4,182 | 17 |
| `final_results` | 1 | 4,199 | 2 |
| `filter_mainchroms` | 1 | 4,201 | 0 |
| `chrom_movement` | 1 | 4,201 | 1 |
| `find_novel_sequence` | 1 | 4,201 | 1 |
| `retrogene_consensus_sequences` | 1 | 4,201 | 1 |
| `summarize_alignments_short` | 1 | 4,247 | 3 |
| `short_supporting_transcriptome` | 1 | 4,247 | 1 |
| `all` | 1 | 4,250 | 0 |

### Per rule: memory

- **[ran]** The sampler recorded the summed resident memory of the job's processes by program name every 30 s (`provenance/measurements/sampler.procs.tsv`).
- **[inferred]** The assignment to rules below uses the time windows in the table above. Where two jobs ran the same program at once, only the sum is known.

| Rule or rules | Program | Peak resident memory | Note |
|---|---|---:|---|
| `minimap_genome_long` and `minimap_transcriptome_long` together | minimap2 | 29.65 GiB | Two processes |
| `minimap_transcriptome_long` alone | minimap2 | 7.05 GiB | After the genome job ended |
| `bwa_mem_genome_short` and `bwa_mem_transcriptome_short` together | bwa | 11.76 GiB | Two processes |
| `bwa_mem_transcriptome_short` alone | bwa | 7.38 GiB | One sample after the genome job ended |
| `sort_bam_genome_short` | samtools | 26.12 GiB | Includes under 0.5 GiB of a second samtools job |
| `sort_bam_transcriptome_short` | samtools | 25.06 GiB | |
| `sort_bam_genome_long` | samtools | 24.10 GiB | |
| `find_shortreads_alignments` | python | 10.51 GiB | |
| `analyze_anchors` | python | 0.19 GiB | |
| `find_short_alignments_overlapping_genes` | python | 0.06 GiB | |
| `find_retrogene_alignments_long` | python | 0.03 GiB | |
| `sort_anchors` | sort | 0.01 GiB | Sorts 13 columns cut from the 26 GiB `genome.AS` file |

- **[inferred]** The three `samtools sort` jobs use about 24 to 26 GiB because they run with 32 threads and samtools' default memory per thread.
- **[ran]** No other program exceeded 0.2 GiB in any sample.

## 8. Numbers to report

**[ran]** All counts are in `provenance/counts/numbers.json`, produced by `provenance/scripts/collect_numbers.py` in job 41581880.

### Reads in each input FASTQ

- **[ran]** `SRR10728584_1.fastq.gz`: 41,037,539 reads. `SRR10728584_2.fastq.gz`: 41,037,539 reads. `SRR10238607.fastq.gz`: 1,057,390 reads.

### Alignment records in the merged BAMs

**[read]** These are alignment records, not reads. One read can have several records.

| Merged BAM under `results/BAMS/ncbi_dmel/` | Alignment records | Primary | Secondary | Supplementary |
|---|---:|---:|---:|---:|
| `ISO1/genome/short/ncbi_dmel.ISO1.genome.short.sorted.bam` | 78,941,959 | 78,362,598 | 0 | 579,361 |
| `ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam` | 80,475,773 | 28,193,198 | 0 | 52,282,575 |
| `A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam` | 1,885,122 | 1,054,583 | 413,142 | 417,397 |
| `A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam` | 16,783,462 | 0 | 16,780,368 | 3,094 |

- **[ran]** The record totals are from `samtools view -c` and the other columns from `samtools flagstat`, both with the pinned samtools 1.16.1. `samtools quickcheck` accepted all four files.
- **[read]** The workflow converts SAM to BAM with `samtools view -F 4`, so the BAMs hold mapped records only.
- **[ran]** The long-read transcriptome BAM has no primary records. **[read]** Its mapping rule runs minimap2 with `-P`. **[inferred]** With `-P`, minimap2 does not pick a primary chain, which would explain the flags. I did not test this.

### Reference tables

| Table | Rows | Content |
|---|---:|---|
| `ncbi_dmel.transcriptome.coords.tsv` | 27,194 | **[ran]** 27,194 transcripts from 11,370 genes |
| `ncbi_dmel.transcriptome.junctions.tsv` | 27,191 | **[ran]** 27,191 transcripts from 11,369 genes, 149,545 junctions |
| `ncbi_dmel.transcriptome.introns.tsv` | 27,191 | **[ran]** 149,545 introns, 57,043 distinct coordinates |
| `ncbi_dmel.transcriptome.intronlengths.tsv` | 149,545 | **[ran]** One row per junction |

- **[ran]** The input transcript file has 35,353 sequences, and the multi-exon FASTA the workflow maps to has 27,194.
- **[ran]** Three transcripts are in the coordinate table and the multi-exon FASTA but not in the junction and intron tables (section 11).
- **[ran]** The 57,043 distinct introns equal the number that run report 002 found for the legacy parser on the same input.

### Long reads (`A4xISO1_F1`)

- **[ran]** `spannedjunctions.tsv` has 673,272 rows covering 3,196 distinct transcript and junction pairs, from 60,986 distinct reads.
- **[ran]** 1,501 of those pairs have at least 10 distinct supporting reads, the `read_support` value. They belong to 1,158 transcripts and 462 genes. I counted this the way `subset_transcriptome_bam.py` does, by distinct read names for each transcript and junction.
- **[ran]** 59,657 distinct reads support those pairs, which equals the number of lines in the workflow's `spannedjunctions.readnames.txt`.

- **[ran]** Rows and sizes of every file under `results/AS/`:

| File under `results/AS/ncbi_dmel/A4xISO1_F1/` | Rows | Bytes |
|---|---:|---:|
| `*.genome.AS` | 727,224 | 27,905,753,229 |
| `*.genome.sorted.AS` | 727,224 | 123,247,321 |
| `*.genome.clustered.AS` | 2,019 | 3,269,075 |
| `*.genome.clustered.sorted.AS` | 2,019 | 3,269,075 |
| `*.genome.best.AS` | 553 | 1,333,753 |
| `*.genome.best.AS.diff` | 186 | 487,217 |
| `*.genome.best.AS.same` | 367 | 842,243 |

| Result table | Rows |
|---|---:|
| `*.retrogenes.final.results.tsv` | **[ran]** 145, from 96 genes |
| `*.retrogenes.final.mainchrom.results.tsv` | **[ran]** 144, from 96 genes |
| `*.retrogenes.duplicate.results.tsv` | **[ran]** 24, plus one header line (25 lines) |
| `*.retrogenes.lowconfidence.results.tsv` | **[ran]** 17 |
| `*.retrogenes.chrommovement.results.tsv` | **[ran]** 4 summary lines (section 6) |
| `novel/*.novel` | **[ran]** 144 |
| `A4xISO1_F1.retrogene_consensus_sequences.fa` | **[ran]** 144 sequences, 145,848 bases |

- **[ran]** The one row in the final table that is not in the main-chromosome table has its copy on `NW_007931083.1`, a sequence that is not in the `chroms` mapping.
- **[ran]** The final, duplicate, and low-confidence row counts add up to 186, the number of rows in `best.AS.diff`. I did not check that the three tables divide those rows between them.

### Short reads (`ISO1`)

- **[ran]** `spannedjunctions.tsv` has 31,353 rows: 23,730 overlapping and 7,623 non-overlapping.
- **[ran]** 26,818 of the rows are distinct (19,195 overlapping and 7,623 non-overlapping). The other 4,535 repeat an earlier row exactly.
- **[ran]** There are three `numspannedjunctions.tsv` files and three `coverage.across.junctions.tsv` files, as expected. Each coverage file has the same transcripts as its partner.

- **[ran]** Transcripts and distinct genes in each file:

| `numspannedjunctions.tsv` | Transcripts | Distinct genes |
|---|---:|---:|
| Unfiltered | 219 | 99 |
| `no_alternate` | 91 | 56 |
| `no_non_overlapping` | 217 | 97 |

### Per-candidate consensus and alignment check

- **[ran]** For each of the 186 rows of `best.AS.diff`, I built the two file names the way the scripts do and looked for them under `results/retrogenes/ncbi_dmel/A4xISO1_F1/long/consensus/`. The 186 rows give 186 different names.

- **[ran]** States of the 186 candidates:

| Consensus FASTA | Candidates |
|---|---:|
| Missing | 0 |
| Header only or empty | 0 |
| Has sequence | 186 |

| `needle` report | Candidates |
|---|---:|
| Missing | 0 |
| Empty | 0 |
| Present, no readable `# Identity:` line | 0 |
| Present, readable identity | 186 |

- **[ran]** No consensus consists only of `N`. The 186 consensus sequences total 191,015 bases, of which 653 are `N`.
- **[ran]** The identities in the `needle` reports range from 54.5% to 99.8%, with a median of 77.6%.
- **[ran]** The directory holds 374 files: the 372 above and the two marker files the rules declare as outputs. There is no file that the 186 rows do not account for.
- **[read]** `get_retrogene_needles.py` writes each parent transcript to `results/Consensus/`, in a file named after the gene only. **[ran]** The 186 rows cover 124 genes, and that directory has 124 files. **[inferred]** For a gene with several candidates, the file was overwritten each time, after `needle` had read it.
- **[read]** The state of every candidate is in `provenance/counts/consensus_needle_states.tsv`.

## 9. Files in this directory

- **[ran]** `result-files/` holds 19 result files, copied unmodified. `result-files/X` is the run's `results/X`. `result-files.sha256` is the SHA-256 manifest. It was computed from the originals on the cluster and then verified against the copies with `sha256sum -c`.
- **[read]** The directories are not named `results/` and `logs/` because the repository's `.gitignore` ignores directories with those names at any depth.
- **[ran]** Two requested files are larger than 5 MB and were not copied. They are listed in `result-files.not-copied.tsv`:

| File | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.introns.tsv` | 5,650,531 | 27,191 | `3235cad0a77db8f88e75fa02146f09721e1d3d003cd51746991d72b49f2d45bf` |
| `results/Transcriptome/ncbi_dmel/ncbi_dmel.transcriptome.intronlengths.tsv` | 8,412,581 | 149,545 | `1ee8567527e0d0cb9c78b53c3137de544ded65b20227678f34db8ee2f935e507` |

- **[ran]** `log-archives/` holds three compressed archives: the workflow's `logs/` directory (61 empty files), Snakemake's own logs for the environment creation and the full run, and the Slurm standard output and standard error of all six jobs, including the failed one.
- **[read]** Snakemake did not write a log file of its own for the dry runs. Their output is in `provenance/dry-runs/`.
- **[ran]** `provenance/` holds the job scripts, the input checksums and archive records, the package lists, the dry-run outputs, the measurements, and the counts.
- **[ran]** The directory contains no BAM, SAM, or FASTQ file. It has 83 files and takes 11 MB.

## 10. Files kept on cluster storage

- **[ran]** All paths below are under `/scratch/rranallo-benavidez/retrodetector-work/`. Sizes are from job 41581880. The list with full paths is in `provenance/counts/kept_files.sizes.tsv`.
- **[ran]** Nothing in the checkout was deleted after the run. The whole of `results/` is still there, 78.3 GiB.
- **[read]** I have not checked the retention policy of this scratch file system. **[proposed]** If files there can expire, move the kept files to lab storage before the next specification needs them.

| Path | Bytes | GiB |
|---|---:|---:|
| `RetroDetector/Downloads/SRR10238607.fastq.gz` | 24,352,867,439 | 22.68 |
| `RetroDetector/Downloads/SRR10728584_1.fastq.gz` | 3,553,497,189 | 3.31 |
| `RetroDetector/Downloads/SRR10728584_2.fastq.gz` | 3,833,028,678 | 3.57 |
| `RetroDetector/Downloads/ncbi_dmel.genome.fna.gz` | 44,235,956 | 0.04 |
| `RetroDetector/Downloads/ncbi_dmel.transcriptome.fna.gz` | 17,310,353 | 0.02 |
| `RetroDetector/results/AS/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.AS` | 27,905,753,229 | 25.99 |
| `RetroDetector/results/AS/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.best.AS` | 1,333,753 | 0.00 |
| `RetroDetector/results/AS/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.best.AS.diff` | 487,217 | 0.00 |
| `RetroDetector/results/AS/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.best.AS.same` | 842,243 | 0.00 |
| `RetroDetector/results/AS/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.clustered.AS` | 3,269,075 | 0.00 |
| `RetroDetector/results/AS/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.clustered.sorted.AS` | 3,269,075 | 0.00 |
| `RetroDetector/results/AS/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.sorted.AS` | 123,247,321 | 0.11 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.long.subset.geneid.sam` | 3,510,104,988 | 3.27 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.long.subset.geneid.sorted.sam` | 3,510,104,988 | 3.27 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.genome.long.subset.sam` | 3,078,880,664 | 2.87 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.transcriptome.long.subset.bam` | 42,870,728 | 0.04 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.transcriptome.long.subset.geneid.sam` | 176,569,022 | 0.16 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.transcriptome.long.subset.geneid.sorted.sam` | 176,569,022 | 0.16 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.transcriptome.long.subset.sam` | 173,906,311 | 0.16 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.transcriptome.long.subset.sorted.bam` | 42,870,728 | 0.04 |
| `RetroDetector/results/Anchor/ncbi_dmel/A4xISO1_F1/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.transcriptome.long.subset.sorted.bam.bai` | 314,432 | 0.00 |
| `RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam` | 23,911,783,979 | 22.27 |
| `RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/genome/long/ncbi_dmel.A4xISO1_F1.genome.long.sorted.bam.bai` | 1,865,440 | 0.00 |
| `RetroDetector/results/BAMS/ncbi_dmel/A4xISO1_F1/transcriptome/long/ncbi_dmel.A4xISO1_F1.transcriptome.long.sorted.bam` | 645,151,447 | 0.60 |
| `RetroDetector/results/BAMS/ncbi_dmel/ISO1/genome/short/ncbi_dmel.ISO1.genome.short.sorted.bam` | 5,008,699,845 | 4.66 |
| `RetroDetector/results/BAMS/ncbi_dmel/ISO1/genome/short/ncbi_dmel.ISO1.genome.short.sorted.bam.bai` | 571,096 | 0.00 |
| `RetroDetector/results/BAMS/ncbi_dmel/ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam` | 11,141,691,649 | 10.38 |
| `RetroDetector/results/BAMS/ncbi_dmel/ISO1/transcriptome/short/ncbi_dmel.ISO1.transcriptome.short.sorted.bam.bai` | 2,233,248 | 0.00 |
| `RetroDetector/results/Spanned/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.longreads.spannedjunctions.tsv` | 47,837,041 | 0.04 |
| `RetroDetector/results/Spanned/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.longreads.spanningalignments.sam` | 174,734,007 | 0.16 |
| `RetroDetector/results/Spanned/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.longreads.spanningalignments.txt` | 201,660,313 | 0.19 |
| `RetroDetector/results/Spanned/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10.insertthresh10.totalsupport10.longreads.spannedjunctions.readnames.txt` | 1,130,522 | 0.00 |
| `RetroDetector/results/Spanned/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.shortreads.spannedjunctions.tsv` | 3,672,371 | 0.00 |
| `RetroDetector/results/Spanned/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.junctover10.insertthresh10.shortreads.spanningalignments.sam` | 10,412,246 | 0.01 |
| `RetroDetector/results/Spanned/ncbi_dmel/ISO1/short/ncbi_dmel.ISO1.shortreads.overlapping.genes.tsv` | 1,881,621,162 | 1.75 |
| `sra/SRR10238607.sra` | 21,591,485,228 | 20.11 |
| `sra/SRR10728584.sra` | 5,086,482,830 | 4.74 |
| Total, 37 files | 140,262,364,835 | 130.63 |

- **[ran]** The long-read transcriptome BAM has no index. **[read]** The workflow has no rule that makes one.
- **[ran]** SHA-256 checksums of the four merged BAMs and their indexes are in `provenance/counts/merged_bams.sha256`.
- **[ran]** The two `.sra` files are a by-product of staging and are not needed to rerun the workflow. They can be deleted if space is short.

## 11. Observations for the reviewer

- **[ran]** Three transcripts are missing from the junction and intron tables: `NM_166691.4` (`CG30423`), and `NM_001298905.1` and `NM_176013.2` (both `Gyc32E`, `CG33114`). They are present in the coordinate table and in the multi-exon FASTA, so reads can map to them, but they have no junctions to span.
- **[ran]** Each of the three has one exon that is a single base, which the NCBI header writes as one number without `..`. These are the only three such locations in the transcript file. **[inferred]** The legacy parser does not handle that form.
- **[ran]** The run mapped the HiFi reads to the transcriptome with `minimap2 -x map-ont --sam-hit-only -P` and built that index with `-x map-ont`. It mapped the same reads to the genome with `-x map-hifi`. **[read]** The transcriptome rules have `map-ont` written into the command, and the genome rules choose the preset from the technology. **[proposed]** Decide whether that is intended before the ported code is compared against these alignments.
- **[ran]** In the short-read transcriptome BAM, 52,282,575 of 80,475,773 records are supplementary. **[read]** That rule runs `bwa mem -B 3 -D 0.0 -X 10.0 -h 1000`. I report the count without interpreting it.
- **[ran]** `results/AS/` takes 26.1 GiB, almost all of it the unsorted `genome.AS` file. `sort_anchors` uses only its first 13 columns, which take 0.11 GiB. **[proposed]** If later specifications do not need the other columns, the file could be dropped from the list of files to keep.
- **[ran]** `results/Anchor/` takes 10.0 GiB, mostly three uncompressed SAM files of 2.9 to 3.3 GiB each.
- **[ran]** `clustered.AS` and `clustered.sorted.AS` have the same size and row count, but they are not identical byte for byte.

## Appendix A: Slurm submission script for the full run

**[ran]** This is `provenance/scripts/run.sbatch`, submitted with `sbatch` and no other options.

```sh
#!/bin/bash
#SBATCH --job-name=rd001_run
#SBATCH --cpus-per-task=32
#SBATCH --mem=64G
#SBATCH --time=4-00:00:00
#SBATCH --output=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.out
#SBATCH --error=/scratch/rranallo-benavidez/retrodetector-work/hpc/slurm/%x-%j.err
# Run specification 001, steps 4 and 5: full run of the legacy workflow, then the repeat dry run.
# Extra Snakemake flags can be passed through RD_EXTRA (for example --rerun-incomplete on a restart).
set -uo pipefail
source /scratch/rranallo-benavidez/retrodetector-work/hpc/scripts/env_setup.sh
OUT=$WORK/hpc/run/run-$SLURM_JOB_ID; mkdir -p "$OUT"
export TMPDIR=$WORK/tmp/$SLURM_JOB_ID; mkdir -p "$TMPDIR"
cd "$REPO"
{
  echo "start: $(date -Is)"; echo "host: $(hostname)"; echo "cpus: $SLURM_CPUS_PER_TASK"; echo "mem request: ${SLURM_MEM_PER_NODE:-?} MB"
  echo "commit: $(git rev-parse HEAD)"; echo "tracked changes: [$(git status --porcelain --untracked-files=no)]"
  echo "snakemake: $(snakemake --version)"; echo "python: $(python --version 2>&1) ($(command -v python))"
  echo "TMPDIR=$TMPDIR"; echo "LANG=$LANG"; echo "PATH=$PATH"; echo "RD_EXTRA=${RD_EXTRA:-}"
  echo "cpu model: $(lscpu | awk -F: '/Model name/{print $2}' | xargs)"
} | tee "$OUT/run-info.txt"

"$WORK/hpc/scripts/sampler.sh" "$OUT/sampler" 30 "$REPO" "$TMPDIR" &
SAMPLER=$!

echo "== full run (step 4): $(date -Is)"
set -x
/usr/bin/time -v -o "$OUT/time-v.txt" \
  snakemake --snakefile workflow/Snakefile --use-conda --cores "$SLURM_CPUS_PER_TASK" \
    --printshellcmds --show-failed-logs --keep-going ${RD_EXTRA:-} all
RC=$?
set +x
echo "== snakemake exit status: $RC at $(date -Is)" | tee -a "$OUT/run-info.txt"
kill $SAMPLER 2>/dev/null
cat "$OUT/time-v.txt"

echo "== repeat dry run (step 5): $(date -Is)"
snakemake --snakefile workflow/Snakefile --cores 1 --dry-run all > "$OUT/dryrun.post.txt" 2>&1
echo "post dry-run exit: $?"; tail -40 "$OUT/dryrun.post.txt"
echo "tracked changes after run: [$(git status --porcelain --untracked-files=no)]" | tee -a "$OUT/run-info.txt"
git status --porcelain | head -20
cgj=/sys/fs/cgroup$(awk -F: '$1==0{print $3}' /proc/self/cgroup); cgj=${cgj%%/step_*}
echo "cgroup memory.peak bytes: $(cat "$cgj/memory.peak")" | tee -a "$OUT/run-info.txt"
echo "end: $(date -Is)" | tee -a "$OUT/run-info.txt"
echo RUN_DONE rc=$RC
exit $RC
```
