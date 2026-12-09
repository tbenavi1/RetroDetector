# Run report 004: the truth-set scripts on four fly assemblies

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 9 December 2026. Revised the same day after the review of pull request 22 (section 18).
Specification: `docs/dev/run-specs/004-truth-scripts-on-fly-assemblies.md`
Commit: `bcfa2d17fcb496a968d8724014f2c324630ca6ff` on `dev` (after pull requests 20 and 21)

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what I ran or read. **[proposed]** a suggestion, not done. Every table in this report is **[ran]** unless the line above it says otherwise. All files named without a leading `/` are in this directory, `docs/dev/run-reports/004/`.

## 1. The control on Release 6 (step E)

Every one of the 154,743 annotated junctions gets one outcome at its own gene, on the assembly the annotation belongs to. With `k11_w3`, the only setting that got a full run under the rules of the specification:

<!--INCLUDE:control_top-->

- 99.579% of the junctions are `exact` or `exact_after_shift`. That is above the 95% line of the specification, so the tables of steps F to H carry no warning from this rule. **[ran]**
- `uninformative` cannot occur: the annotation has no intron of 10 bases or fewer. The shortest is 20 bases. **[ran]** (section 7 and section 10.1.)
- 651 junctions (0.42%) have another outcome. Most of them lie next to an exon of fewer than 20 bases: 117 of the 139 `no_intron_at_gene`, 102 of the 153 `other_gap_at_gene`, 299 of the 327 `no_row_at_gene`, and 12 of the 32 `intron_elsewhere_in_gene`. Of all 154,743 junctions, 664 have such an exon next to them. **[ran]** Examples and what they have in common are in section 10.
- Junctions that the script reports **without their intron at their own gene** make places like any other. 77 of the 953 places of Release 6 lie at the annotated gene of one of their junctions. 74 of them contain a junction whose control outcome is `no_intron_at_gene`, 2 contain only `exact` junctions, and 1 contains other outcomes. 62 of the 77 are `occupied` in the newer ISO1 assembly, and 53 of those 62 have a member junction next to an exon under 20 bases. **[ran]** So an error of this kind can repeat in a second assembly and then count as agreement. **[inferred]** See section 16, point 3.

Two more seed settings got full runs **outside the specification**, with 8 threads: `k13_w5`, which Rhyker asked for on 8 December, and `k15_w5`, which I added as a baseline (section 15). Their control, for comparison: **[ran]**

<!--INCLUDE:control_top_extra-->

## 2. Short answers to the five questions

1. **Cost.** With `k11_w3` on 32 threads, one assembly took 5.1 to 7.9 hours of wall time, 158 to 248 CPU hours, and 73 to 82 GiB of memory. The BAM files are 14 to 18 MB. The junction script took 26 to 36 seconds and 0.3 GiB. **[ran]** `k9_w3` got no full run: its pilot predicts 60 hours for one assembly, over the limit of 24. **[ran]** The pilot predicted 10.1 hours for `k11_w3` on Release 6, and the run took 5.1. **[ran]** The pilot predicted memory badly: 50 GiB for 293 transcripts, 76 GiB for all 29,234. **[ran]**
2. **The control.** 99.58% of the junctions come out `exact` or `exact_after_shift`. The rest is mostly short exons. 139 junctions (0.09%) are reported without their intron at their own gene, which is wrong on this assembly. **[ran]**
3. **Candidates.** With `k11_w3`: 2,345 candidate rows in 885 stretches on Release 6 (away from the annotated gene), and 4,294 / 4,388 / 4,104 rows in 1,693 / 1,680 / 1,369 stretches on `iso1` / `a4` / `a4old`. **[ran]** Five groups of genes hold 59% to 76% of the places: two long non-coding RNAs full of transposable-element sequence (`lncRNA:CR46482` and `lncRNA:flam`), two 28S ribosomal RNA pseudogenes, three histone variant genes that align to the histone gene cluster, and the three `Hsc70` genes. **[ran]** The first four groups are repeats and gene families, not retrocopies of the gene named. **[inferred]** The 12 places of the `Hsc70` group on Release 6 all overlap an annotated gene of the same family: 6 overlap single-exon `Hsp70` genes, 1 overlaps `Hsp68` (one exon), and 5 overlap `Hsc70-1`, `Hsc70-2` (two places), `Hsc70-3`, or `Hsc70-4`, which have transcripts with two or more exons. **[ran]** (section 11.2.)
4. **Matching between assemblies.** Only 18% to 35% of the places get a stated answer (`occupied`, `empty`, or `with_introns`) in another assembly. 63% to 80% are `unknown`, and nearly all of those for one reason: a flank does not lie once in its own assembly, or is not placed there at all. **[ran]** The five gene groups above account for most of it. For the places of all other genes (387 to 439 per assembly), 71% to 83% get a stated answer and 15% to 23% are `unknown`. **[ran]**
5. **The older A4 assembly.** The panel has 175 places of `a4`. The older assembly holds 165 of them (`occupied`), none is `empty` or `with_introns`, 8 are `unresolved`, and 2 are `unknown`. **[ran]** The 8 places that are `empty` in both ISO1 assemblies are all in the panel: 7 are `occupied` in the older A4 assembly and 1 is `unresolved`. **[ran]**

What looks wrong or surprising is collected in section 16. The run built no truth set and nothing here has been verified. No threshold or setting of the two scripts was changed, and no filter was added. **[ran]**

## 3. Code revision, tools, and environment

- Repository `https://github.com/tbenavi1/RetroDetector`, a new clone at `/scratch/rranallo-benavidez/retrodetector-work/run004/RetroDetector`, detached at `bcfa2d17fcb496a968d8724014f2c324630ca6ff` ("Merge pull request #21 from tbenavi1/claude/run-spec-004", 8 December 2026 14:23 MST). `git status --porcelain --untracked-files=no` printed nothing after the installation and again after step 0. **[ran]**
- Installed as the specification says: `python -m pip install -e ".[dev]"`, then `python -m pip install mappy==2.31`. **[ran]**

<!--FILE:hpc/run/environment/versions.txt-->

- minimap2 2.31 and mappy 2.31 are the versions the specification asks for. **[ran]**
- samtools prints `samtools 1.16.1 Using htslib 1.21`. **[ran]**
- The package lists are in `provenance/environment/`. **[ran]**
- Cluster: TGen Slurm, partition `compute`. Each job script starts with the lines of the specification and then sources `provenance/scripts/common.sh`, which sets the paths, a clean `PATH`, and `THREADS` to the number of cores of the job. **[ran]**

## 4. Inputs (step A)

### 4.1 The four NCBI assembly reports, checked before any download

`datasets summary genome accession ACCESSION` (NCBI Datasets command line 18.42.0) on 8 December 2026 at 14:51 MST, before any assembly was downloaded. I also asked for every version of each accession (`--assembly-version all`). The answers are in `provenance/ncbi-reports/`. **[ran]**

| Name | Accession | Status | Organism | Strain | Sex | Assembly name | Level | Submitter | Released | Total length | Ungapped length | Gap bases | Scaffolds | Contigs | Spanned gaps |
|---|---|---|---|---|---|---|---|---|---|---:|---:|---:|---:|---:|---:|
| `ref` | `GCF_000001215.4` | current | *Drosophila melanogaster* (taxon 7227) | not given at this level. BioSample `SAMN02803731`: `iso-1` | BioSample: mixed | Release 6 plus ISO1 MT | Chromosome | The FlyBase Consortium/Berkeley Drosophila Genome Project/Celera Genomics | 2014-08-01 | 143,706,478 | 142,553,500 | 1,152,978 | 1,869 | 2,441 | 572 |
| `iso1` | `GCA_042606445.1` | current | *Drosophila melanogaster* (taxon 7227) | ISO-1 | male | ASM4260644v1 | Chromosome | University of California, Irvine | 2024-10-04 | 168,557,140 | 168,533,140 | 24,000 | 211 | 235 | 24 |
| `a4` | `GCA_042606465.1` | current | *Drosophila melanogaster* (taxon 7227) | A4 | male | ASM4260646v1 | Chromosome | University of California, Irvine | 2024-10-04 | 170,239,231 | 170,221,231 | 18,000 | 258 | 276 | 18 |
| `a4old` | `GCA_002300595.1` | current | *Drosophila melanogaster* (taxon 7227) | A4 | female | Dmel_A4_1.0 | Chromosome | University of California, Irvine | 2017-09-15 | 144,107,024 | 144,103,624 | 3,400 | 159 | 193 | 34 |

- All columns but the last are **[read]** from the `datasets` answers. "Spanned gaps" is **[read]** from the `assembly_stats.txt` file of each assembly's FTP directory.
- No stop condition applies: all four are *Drosophila melanogaster*, `iso1` is strain ISO-1, `a4` and `a4old` are strain A4, and for each accession the version used is the one with the status `current`. For `GCF_000001215`, versions 2 and 3 are `previous` and version 1 is `suppressed`. The three GenBank accessions have one version each. **[read]**
- The table of the specification says the same: ISO-1 male, A4 male, A4 female with 144,107,024 bases. **[read]**
- NCBI's totals leave the mitochondrion out. The FASTA files of `ref` and `a4old` hold it, so they have one sequence and 19,524 or 18,338 bases more than the table (section 4.2). **[read]** (the `assembly_report.txt` files list `NC_024511.2`, 19,524 bases, and `CM008274.1`, 18,338 bases, as the mitochondrion.) The two HiFi assemblies list no mitochondrion. **[read]**
- Other facts from the same answers: `iso1` and `a4` were assembled with HiFiasm 0.16.1 from PacBio reads (BioProject `PRJNA1122219`), `a4old` with "WGS v. 8.3rc1; DBG2OLC v. 1" from PacBio reads (BioProject `PRJNA380132`). **[read]**

### 4.2 Downloads, checksums, and the four FASTA files

The three GenBank assemblies came from their FTP directories (`provenance/ncbi-reports/ftp_directories.tsv`) with `wget`, each `_genomic.fna.gz` with the `md5checksums.txt` beside it. **[ran]**

| Name | File | MD5 in NCBI's `md5checksums.txt` | MD5 of the download | SHA-256 of the download |
|---|---|---|---|---|
| `iso1` | `GCA_042606445.1_ASM4260644v1_genomic.fna.gz` | `05afb3b57d2b9468a0cc71a891f1cfe2` | same | `8a49f5631f61e3f4e069e99784cb4796b3dca803fa05062fdde00be4cc25df3a` |
| `a4` | `GCA_042606465.1_ASM4260646v1_genomic.fna.gz` | `3b7c9a96e6416f8fbbdd8cb9ea745da1` | same | `9211ac6f14963d380f57e69c2103d1f943e6811f8b483d8ae9191a82c8940a64` |
| `a4old` | `GCA_002300595.1_Dmel_A4_1.0_genomic.fna.gz` | `5d90400ca1d0777640c0f649703210e9` | same | `d4bb9218be9ecc3c27626dfc328a11adb4369875c3d6b42b81b97a254c5eb8cd` |

The two files of run 002 were checked with `sha256sum -c` before use, and both passed: **[ran]**

| File (under `/scratch/rranallo-benavidez/retrodetector-work/run002/work/inputs/ncbi_fly/`) | SHA-256 |
|---|---|
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.fna.gz` | `e69e907b5e87ce756236dcef93e82001cfd08f1a0ed5f22e36cbbd3a87ebc57d` |
| `GCF_000001215.4_Release_6_plus_ISO1_MT_genomic.gtf.gz` | `3eb27f65bb48208006ffc4e5d556dfb6a5e4df37b6e340985bb476d75b57f8aa` |

The four uncompressed files (`gzip -dc`), counted by `provenance/scripts/fasta_stats.py`: **[ran]**

| File | SHA-256 | Sequences | Total length | `N` or `n` bases | Sequences with an N | Characters other than A, C, G, T, N | Longest sequence |
|---|---|---:|---:|---:|---:|---:|---:|
| `fa/ref.fa` | `4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415` | 1,870 | 143,726,002 | 1,152,978 | 193 | 0 | 32,079,331 |
| `fa/iso1.fa` | `082d0fd6b2b8304c38a1e9d13b0edde2b637a4c97c2baf78d1da95252fc0e8c1` | 211 | 168,557,140 | 24,000 | 6 | 0 | 34,070,894 |
| `fa/a4.fa` | `e2eda9c91c02b765190d066ba24fd68e761003df2991324cff6e936f97c27a38` | 258 | 170,239,231 | 18,000 | 5 | 0 | 34,418,861 |
| `fa/a4old.fa` | `34e801a5d6e7eb8f111f38d755350f832fed56fbe4d0275d3615e53c564d417a` | 160 | 144,125,362 | 3,400 | 6 | 0 | 31,815,305 |

The N counts equal NCBI's gap bases for all four. **[ran]** The gaps of the two HiFi assemblies are 1,000 bases each (24 and 18 gaps), and those of the older A4 assembly 100 bases each (34 gaps). **[inferred]** from the gap counts and gap bases.

## 5. Commands, Slurm jobs, and deviations

### 5.1 Jobs

All commands of steps 0 and B to H ran in Slurm jobs. The scripts are in `provenance/scripts/`, their standard output and standard error in `provenance/slurm-logs/`, and the `/usr/bin/time -v` files in `provenance/time/`. **[ran]**

| Job | Script | What | State | Started (MST) | Elapsed | Cores | Memory asked |
|---|---|---|---|---|---:|---:|---:|
| 41614215 | `setup.attempt1.sbatch` | environment, one conda environment | FAILED in the solver | 8 Dec 14:30 | 0:00:23 | 4 | 16G |
| 41614216 | `step0.sbatch` | step 0, waiting for 41614215 | never ran; Rhyker cancelled it | | | | |
| 41614243 | `setup.sbatch` | environment, two conda environments | COMPLETED | 8 Dec 14:31 | 0:03:38 | 4 | 16G |
| 41614244 | `step0.sbatch` | step 0 | COMPLETED | 8 Dec 14:35 | 0:15:29 | 4 | 16G |
| 41614840 | `stepAB.sbatch` | step A downloads and FASTA files, step B | COMPLETED | 8 Dec 14:52 | 0:00:48 | 4 | 24G |
| 41614841 | `pilot.sbatch` | step C | COMPLETED | 8 Dec 14:56 | 0:40:28 | 32 | 96G |
| 41615434_1 to _4 | `def.sbatch` | steps D, E, and F (places) for `k11_w3` on `ref`, `iso1`, `a4`, `a4old` | COMPLETED | 8 Dec 15:24 to 15:28 | 5:08:19, 6:55:14, 7:52:26, 5:03:56 | 32 | 384G |
| 41615459 | `gh.sbatch` | steps G and H | COMPLETED | 8 Dec 23:20 | 0:02:20 | 32 | 96G |
| 41616794_5 to _12 | `def.sbatch` | **outside the specification**: the same steps for `k13_w5` (tasks 5 to 8) and `k15_w5` (9 to 12) | COMPLETED | 8 Dec 15:45 | 0:02:26 to 0:13:30 | 8 | 32G |
| 41617385 | `extra_batch.sbatch` | **outside the specification**: `k13_w5` on `ref` with `-K 20M` and `-K 2M` | COMPLETED | 8 Dec 16:00 | 0:18:27 | 8 | 32G |
| 41627062 | `checksums.sbatch` | sizes and checksums of the files left on cluster storage | COMPLETED | 9 Dec 09:44 | 0:00:06 | 4 | 8G |

The table is **[ran]** (`sacct`, saved as `provenance/sacct.tsv`).

Not in a job, in the login shell: the `datasets summary` calls and two small downloads of step A.1, the three `compare_places.py` comparisons between seed settings (section 15, on 9 December, after the panel was chosen), and the scripts that make the tables of this report. **[ran]**

### 5.2 The commands

The commands of the specification are in the job scripts as written there. The ones that matter most, from `def.sbatch` and `gh.sbatch`, with `$1 $2` the seed setting and `$a` the assembly: **[ran]**

```sh
/usr/bin/time -v -o logs/$name.$a.minimap2.time \
    minimap2 -a -x splice -k $1 -w $2 --eqx -P -t $THREADS fa/$a.fa $TX \
    | samtools view -b -o aln/$name.$a.bam -
samtools view -h aln/$name.$a.bam \
    | /usr/bin/time -v -o logs/$name.$a.junctions.time \
        python $T/assembly_junctions.py $J rows/$name.$a $annotated
python $S/junction_table_summary.py $J rows/$name.$a.junctions.tsv summary/$name.$a
python $T/locus_alleles.py places rows/$name.$a.junctions.tsv fa/$a.fa places/$name.$a --name $a

minimap2 -a --eqx -x asm20 -s 100 -P -t $THREADS fa/$b.fa places/$name.$a.flanks.fa > flanks/$a.on_$b.sam
python $T/locus_alleles.py compare places/$name.$a.places.tsv alleles/$a.at_$b \
    --own-sam flanks/$a.on_$a.sam --other-sam flanks/$a.on_$b.sam \
    --source-assembly fa/$a.fa --other-assembly fa/$b.fa \
    --other-junctions rows/$name.$b.junctions.tsv \
    --other-places places/$name.$b.places.tsv $annotation

python $S/panel.py choose alleles/a4.at_ref.alleles.tsv alleles/a4.at_iso1.alleles.tsv panel/a4
sha256sum panel/a4.panel.tsv
python $S/panel.py report panel/a4.panel.tsv alleles/a4.at_a4old.alleles.tsv panel/a4
```

`$annotated` is `--annotated-assembly` for `ref` and empty otherwise, and `$annotation` is `--annotation $J` when `$b` is `ref`. **[ran]** The BAM files were not sorted. **[ran]**

### 5.3 Deviations from the specification

1. **Two conda environments instead of one.** samtools 1.16.1 needs zlib below 1.3, and minimap2 2.31 needs libzlib 1.3.2 or later, so the solver refused one environment (job 41614215, `provenance/slurm-logs/rd004_setup-41614215.err`). `env/` holds Python 3.12, minimap2 2.31, and the NCBI `datasets` program. `tools/` holds samtools 1.16.1 and bwa 0.7.17. Both are on the `PATH`, `env/bin` first. **[ran]**
2. **Steps D, E, and F as array tasks.** The specification writes loops over settings and assemblies. I ran one Slurm array task per pass of the loops (one setting and one assembly: step D, then step E, then the first command of step F), so that the four assemblies ran side by side. The commands and their order within a task are those of the specification. Steps G and H ran in one job, in the order written. **[ran]**
3. **The second command of step F did not run as written.** It compares `k11_w3` with `k9_w3`, and `k9_w3` has no full run (section 8). **[ran]**
4. **The decision about `k9_w3` was taken before its pilot had finished.** At 15:16:52 on 8 December its pilot alignment had run 837 seconds and was not done. The pilot time that predicts 24 hours is 820 seconds (86,400 divided by the ratio of bases, 105.37). So I submitted the full runs of `k11_w3` alone. The pilot finished at 2,061 seconds, which predicts 60.3 hours. **[ran]**
5. **Limits used in step C:** those of the specification (24 hours and 200 GB). Slurm allows 14 days on this partition, and scratch had 72 TB free. **[read]** (`sinfo`, `df`.)
6. **Environment variables.** `common.sh` sets `PYTHONNOUSERSITE=1` (my home directory has Python packages that would otherwise be imported), `PYTHONDONTWRITEBYTECODE=1` (so that nothing is written into the checkout), `LC_ALL=C`, and `TMPDIR` under the run directory. **[ran]** None of them changes a result. **[inferred]**
7. **Added commands that measure only:** `samtools view -c` and `stat` for the record counts and sizes, `grep -c` and `awk` for transcripts and bases, `fasta_stats.py` in step A, a check of the four numbers of step B that exits with an error when one differs, and `date` after the panel was chosen. **[ran]**
8. **Memory and time allowances.** Pilot: 96 GB. Full `k11_w3` runs: 384 GB and 2 days, chosen after the pilot used 50 GiB on 293 transcripts. No job ran out of memory, so `-K 20M` was not needed for a run of the specification. **[ran]**
9. **`a4old` files before the panel.** The specification says to run the first command of step H before opening any file with `a4old` in its name. What happened: **[ran]**
   - Step A needs the NCBI report and the FASTA statistics of `a4old`, and I read both on 8 December. **[ran]**
   - The commands of steps D to G, as written, write and read `a4old` files (for example `ref.at_a4old`), and they ran before `panel.py choose`. The measuring commands I added to the job script (`samtools view -c`, `stat`, `wc`) also ran on them inside the job and wrote counts to log files. Nothing else opened such a file before the panel was chosen. **[ran]**
   - `panel.py choose` ran in job 41615459 directly after the last command of step G, and `panel/a4.panel.tsv` got its checksum at 23:22:52 on 8 December. `panel.py report` followed in the same job. **[ran]**
   - I looked at no `a4old` output of steps D to G, no `/usr/bin/time` file of an `a4old` task, and no Slurm log of an `a4old` task until 9 December, after that checksum existed. Before that I saw only the Slurm states of those tasks (`RUNNING`, `COMPLETED`). **[ran]**
10. **Outputs of RetroDetector.** I opened no output of `retrodetector` on any sample, and nothing of run 001 or run 003. I read from the run 002 directory only: the two input files of section 4.2 and its setup script, as a model for mine. Once I listed the file names of `docs/dev/run-reports/003/` in the checkout, to copy the layout of a report directory, and opened none of them. **[ran]**
11. **Outside the specification, at Rhyker's request (8 December):** full runs of `k13_w5` on the four assemblies, for a deeper comparison of the settings. **And of my own accord:** the same runs for `k15_w5` as a baseline, 8 threads for both, the comparisons of the places between settings with `compare_places.py`, and a check of the minimap2 batch size on memory. Both are in section 15, and every table that holds them says so. Steps G and H use `k11_w3` only, as the specification says. **[ran]**
12. **Tables in this report that the specification does not ask for** (gene groups, the three settings side by side, places at the annotated gene, lists of `with_introns` and `empty` places) describe the outputs. They are made by `provenance/scripts/extra_tables.py`, which changes no output and leaves no place out. Gene symbols and descriptions in them are **[read]** from the GTF.

## 6. Step 0: the code gives the published simulation results on the cluster

- Tests (`python -m pytest -q`): `343 passed, 3 xfailed in 184.53s (0:03:04)`, with `RETRODETECTOR_REQUIRE_ALIGNERS=1`. No test was skipped. **[ran]** (`step0/pytest.txt`.)
- The five tables, 743 seconds together in a job with 4 cores: **[ran]**

<!--FILE:work/step0/table_comparison.txt-->

- `flank_rival_check.py` exited without an error. With the options of step G it shows the flank on `first` and the second copy on `second`, and without `-P` only the first: **[ran]**

<!--FILE:work/step0/flank_rival_check.out.txt-->

All three are what the specification expects. **[ran]** Since no table differs, no table file is included. **[ran]**

## 7. Step B: the annotation

`retrodetector prepare-annotation -g fa/ref.fa -a $GTF -o ann --prefix fly` took 7.3 seconds and 0.25 GiB. **[ran]** It printed:

<!--FILE:work/logs/stepB.prepare-annotation.txt-->

The check against the numbers of run 002, run B:

<!--FILE:work/logs/stepB.check.txt-->

All four are as expected. **[ran]** The 9 transcripts left out are annotated on both strands. The first of them, `NM_176521.1`, belongs to the gene `mod(mdg4)` in the GTF. **[read]** So the trans-spliced transcripts of `mod(mdg4)` that the specification mentions are not in the junction table and cannot appear in the control. **[inferred]** for the other eight, which I did not look up.

## 8. Step C: the pilot

<!--INCLUDE:pilot-->

- 293 transcripts, as expected. **[ran]**
- Predictions are the pilot value times the ratio of bases, 105.37. **[ran]**
- **`k11_w3` qualifies:** 10.07 hours and 8.4 MB predicted, against limits of 24 hours and 200 GB. It ran on all four assemblies. **[ran]**
- **`k9_w3` does not qualify:** 60.33 hours predicted for one assembly. It was left out. Its predicted BAM (10.8 MB) is no obstacle. **[ran]**
- In the pilot, `k9_w3` has 4 fewer `exact` junctions than the other three settings, 3 more with no row at the gene, and 13 candidate rows where the others have 7 or 8. **[ran]**
- The 1,587 junctions of the 293 pilot transcripts are those that can have rows. The other 153,156 are `no_row_at_gene` by construction. **[ran]**
- The simulation of the specification gave under a second for 40 transcripts with `-k 11 -w 3` and 32 seconds with `-k 9 -w 3`, on 2 threads. **[read]** On Release 6, 293 transcripts cost 6,088 and 51,310 CPU seconds. **[ran]** Per transcript and CPU second that is far more, as the specification expected. **[inferred]**

The eight pilot summaries are in `pilot/`. **[ran]**

## 9. Step D: the full alignments

Times, memory, records, and sizes are in section 14. Two observations about the output of minimap2:

- **With `-P`, nearly every record is flagged as secondary and has no sequence.** In `aln/k11_w3.ref.bam`: 59,792 records with flag 256, 62,311 with flag 272, 19 with flag 2048, 17 with flag 2064, and 16 with flag 4 (unmapped). 52 of the 122,155 records hold a sequence. **[ran]** That is why the BAM files are a few megabytes. The junction script reads the CIGAR strings and does not need the sequence. **[inferred]** from the script having given the expected control with these files.
- **A few transcripts are not aligned at all.** Unmapped records with `k11_w3`: 16 on `ref`, 17 on `iso1`, 14 on `a4`, 30 on `a4old`. `k13_w5` and `k15_w5` give the same numbers, except 32 on `a4old` with `k15_w5`. **[ran]** The 16 on `ref` are all transfer RNA transcripts of 73 to 83 bases with one intron. **[ran]** They are 16 of the 327 `no_row_at_gene` junctions of the control.

## 10. Step E: junctions with and without their introns

### 10.1 The control, `k11_w3`: the outcomes to look at

The examples are spread evenly over the lines of each outcome in `summary/k11_w3.ref.control.tsv`: with n lines, the lines at the 20 positions `round(i × (n − 1) / 19)`. I chose this rule before looking at any line. "Junction of" is the number of the junction and the number of junctions of the transcript. "Exon before" and "exon after" are the lengths of the two exons that meet at the junction, in transcript order. **[ran]**

<!--INCLUDE:control_k11-->

### 10.2 What the examples have in common

- **Short exons.** 84% of the `no_intron_at_gene` junctions, 67% of the `other_gap_at_gene`, 91% of the `no_row_at_gene`, and 38% of the `intron_elsewhere_in_gene` have an exon of fewer than 20 bases next to them. Among all junctions it is 0.43% (664 of 154,743). **[ran]**
- **The outcomes come in pairs at one short exon.** Example: `Dmel_CG4399`, transcript `NM_080125.5`. Its third exon has 7 bases. Junction 2 (intron of 75 bases) is `no_intron` with a gap of 2, and junction 3 (intron of 618 bases) is `intron_like` with a gap of 692. 75 + 618 is 693. **[ran]** So the aligner laid the 7 bases directly after the second exon, inside the first of the two introns, and spanned the rest of both introns with one gap. The first junction then shows no intron, and the second an intron at other coordinates. **[inferred]** `Dmel_CG32521` (exon of 5 bases, junctions 1 and 2) and `Dmel_CG34381` (exon of 15 bases, junctions 6 and 7) show the same pair in the tables above. **[ran]** Where the gap that spans both introns is not within 20% of the one annotated intron, the second junction is `other_gap_at_gene` instead. **[inferred]** from the rule in the docstring. Example: `Dmel_CG17835`, transcript `NM_165839.3`, junction 3, has a gap of 28,795 bases where its own intron has 1,134. The intron on the other side of its 6-base exon has 27,659 (transcript `NM_165838.3`, junction 1, which is `no_intron`).
- **`no_row_at_gene`:** 299 of the 327 have an exon under 20 bases next to them, and 16 more are the unmapped transfer RNA transcripts. **[ran]** The junction script writes no row for a junction next to an exon without enough aligned bases. **[read]** (its docstring.) So here the aligner left the short exon out. **[inferred]** The other 12 are in nine genes: `Dmel_CR32665` (2), `Dmel_CG32451` (2), `Dmel_CG46527` (2), `Dmel_CG32580`, `Dmel_CR46037` (`lncRNA:flam`), `Dmel_CG1548`, `Dmel_CR32865`, `Dmel_CG1783`, and `Dmel_CG17866`, with one each. Six of the 12 have an exon of 20 to 22 bases next to them, just over the line I drew at 20. **[ran]** I did not look further into them.
- **Not the cause:** very long introns (the medians of the four outcomes are 403 to 1,377 bases and the first quartiles 103 to 618), the mitochondrion (it has no junction in any of these outcomes), and `mod(mdg4)` (not in the junction table, section 7). **[ran]** The Y chromosome (`NC_024512.1`, 86 annotated junctions) has 2 `exact_after_shift`, 1 `intron_elsewhere_in_gene`, 2 `other_gap_at_gene`, and 1 `no_row_at_gene`. **[ran]**
- **`exact_after_shift`** (95 junctions, not an error): the aligner had placed the intron 1 to 10 transcript bases beside the junction, most often 1 base before it (33 rows), and the script moved it back. **[ran]**
- **`also_without_intron_at_gene`** is 13: junctions that are `exact` and have a row without the intron at the gene as well. **[ran]**

Nothing was changed to make any of these go away. **[ran]**

### 10.3 The candidates, `k11_w3`

<!--INCLUDE:candidates_k11-->

- For `ref`, a candidate is a row without the intron that does not lie at the annotated gene. For the other three, every row without the intron is one, so their counts include introns lost at the gene and the errors at short exons that the control shows on `ref`. **[read]** (the specification and the summary script.)
- The 213 rows without the intron at the annotated gene on `ref` (2,558 − 2,345) are not candidates there, but they do become places in step F. **[ran]**
- No candidate row has a shifted gap. **[ran]**
- The two HiFi assemblies have about 800 more stretches than Release 6, and the older A4 assembly about 480 more. The difference is in the gene groups of section 11.2, mostly the ribosomal RNA pseudogenes and the histone cluster. **[ran]**
- 40% to 42% of the candidate rows have a weaker flank with an identity of 0.6 to under 0.7, just above the threshold of 0.6. **[ran]**

## 11. Step F: places

### 11.1 Places, flanks, and sequences, `k11_w3`

<!--INCLUDE:places_k11-->

- Flanks not written are few: 52 of 1,906 on `ref` (42 at a contig end, 10 with a gap), and 11 to 22 on the others, with a gap only on `a4old` (3). **[ran]**
- On the two HiFi assemblies one chromosome arm has about twice the density of places of the others: `CM090846.1` with 13.5 per million bases and `CM090840.1` with 14.1. **[ran]** Both are chromosome arm 2L. **[read]** (the assembly reports.) The histone gene cluster lies on 2L, and the excess is of the size of the histone group of section 11.2. **[inferred]** On Release 6, 2L (`NT_033779.5`) has no such excess.
- Unplaced sequences hold many places for their length: 17 to 77 per million bases for the ones in the tables of the HiFi assemblies, and 343 to 442 for five short sequences of the older A4 assembly. **[ran]**
- Y-linked and unplaced sequences are not masked, as the specification says. On `ref`, the Y (`NC_024512.1`) holds 31 places. **[ran]**

### 11.2 A few genes hold most of the places

This table is not asked for by the specification. It explains most of sections 11 and 12.

<!--INCLUDE:x_genes-->

- `lncRNA:CR46482` and `lncRNA:flam` (flamenco) are long non-coding RNAs. flamenco is known as a locus full of transposable-element fragments. **[read]** (the GTF for the names; what flamenco is, from my general knowledge, not checked in this run.) Their spliced transcripts hold sequence that lies at hundreds of places in each assembly, with nothing between the two sides of a junction. **[ran]** Those places are copies of a transposable element and not copies of the gene. **[inferred]**
- `CR40596` and `CR45851` are 28S ribosomal RNA pseudogenes, annotated on the unplaced scaffold `NW_007931121.1`. They have 7 and 9 places on Release 6 and 205 to 314 on the HiFi assemblies. **[ran]** The HiFi assemblies hold much more of the ribosomal DNA. **[inferred]**
- `His3.3A`, `His3.3B`, and `His4r` are histone variant genes with introns. Each has 23 or 24 places on Release 6 and 111 to 120 on the other three. **[ran]** The example I looked at is a run of identical 500-base flanks about 5,000 bases apart on `NT_033779.5` near position 21,450,000. **[ran]** That is the tandem array of the histone genes, which have no introns: members of the same gene family, and not retrocopies. **[inferred]**
- `Hsc70-1`, `Hsc70-2`, and `Hsc70-3` have 10 to 13 places each, most of them shared between the three (12 to 15 places name one of them). **[ran]** The 12 places of Release 6, one by one, with the annotated genes they overlap:

<!--INCLUDE:x_hsc70-->

- Read place by place: **[ran]** for what each place overlaps, **[inferred]** for what that means.
  - **Six places overlap `Hsp70Aa`, `Hsp70Ab`, `Hsp70Ba`, `Hsp70Bb`, `Hsp70Bbb`, and `Hsp70Bc`**, one each. Every transcript of these genes has one exon. Junctions of `Hsc70-1`, `Hsc70-2`, and `Hsc70-3` align to them without the intron. **[ran]** These six are intronless members of the same gene family. **[inferred]** All six are `unknown` in the other three assemblies. **[ran]**
  - **One place overlaps `Hsp68`**, also a gene with one exon, and is `occupied` in all three other assemblies. **[ran]**
  - **Five places overlap `Hsc70` genes that have introns themselves:** one at `Hsc70-3` (named by junctions of `Hsc70-1`, `Hsc70-2`, and `Hsc70-5`), two at `Hsc70-2` (one named by a junction of `Hsc70-3`, one by a junction of `Hsc70-1`), one at `Hsc70-4` (transcripts of one and two exons), and one at `Hsc70-1` (named by junctions of `Hsc70-2` and `Hsc70-3`). None lies at the annotated gene of its own junctions. **[ran]** Here a junction of one `Hsc70` gene aligns to another `Hsc70` gene that has no intron at that position. These are not intronless genes. They are other members of the family with a different exon structure. **[inferred]**
  - So none of the 12 is an unannotated copy, and the group is not simply "the intronless `Hsp70` genes", as the first version of this report said. **[ran]** I did not look at the sequences, and the other three assemblies have no annotation to repeat this with. **[ran]**

<!--INCLUDE:x_groups_places-->

With `k11_w3`, the five groups hold 59% of the places of `ref` (566 of 953) and 69% to 76% on the other three. **[ran]**

## 12. Step G: what the other assemblies hold at each place

Everything here uses the places of `k11_w3`. The 16 alignments of the flanks took 61 seconds on 32 threads, and step G as a whole 132 seconds. **[ran]**

<!--INCLUDE:alleles_g1g2-->

**This is the answer to question 4.**

- 63% to 80% of the places are `unknown`. **[ran]**
- The reason is in the place's own assembly in nearly every case: `flank_not_unique_in_source` (490 to 1,103 places) and `flank_not_placed_in_source` (58 to 212). A flank at a contig end or with a gap is rare (5 to 34 places). **[ran]**
- The second assembly adds little: `flank_not_placed` 2 to 50 places, and `flank_not_unique` 4 to 24. **[ran]**
- `unresolved` is 0.5% to 2.6%. The most common reason is `sequence_in_other_without_junction_rows` (8 to 28 places). The reason for a tandem copy, `the_place_or_the_same_sequence_beside_it`, does not occur once. **[ran]** Tandem arrays such as the histone cluster end as `unknown` before that rule is reached, since their flanks are not unique. **[inferred]**
- `left` reasons outnumber `right` ones because the script names the first problem it finds. **[read]** (the docstring.)

The same states by gene group (not asked for by the specification):

<!--INCLUDE:x_groups_states-->

- For the places of all other genes, 71% to 83% get a stated answer and 15% to 23% are `unknown`, again mostly for a flank that is not unique in its own assembly (62 to 76 places). **[ran]**
- The five groups are `unknown` almost entirely: for example 1,256 of the 1,287 places of `iso1` in these groups, looked up in `ref`. **[ran]**
- Flanks that are not placed in their own assembly are nearly all from the ribosomal RNA pseudogenes: of the 212 such places of `iso1`, 203 name `CR40596` or `CR45851`. **[ran]** I did not find out why a flank cut from an assembly is not placed there. One possibility is that minimap2 leaves out seeds that occur very often. **[proposed]** to check.

### 12.1 The two ISO1 assemblies against each other (G3)

<!--INCLUDE:alleles_g3-->

- No place of Release 6 is `empty` or `with_introns` in the newer ISO1 assembly. **[ran]**
- Two places of the newer assembly are `empty` in Release 6. Both name `lncRNA:CR46482` and are 407 and 418 bases long. **[ran]** They look like two insertions of a transposable element that Release 6 lacks. **[inferred]**
- Three places of the newer assembly are `with_introns` in Release 6: `Dmel_CG3019`, `Dmel_CG1358`, and `Dmel_CG32443`, with annotated introns of 7,579, 5,150, and 9,107 bases. **[ran]** See section 12.3 for what such places probably are.
- Whether each is an assembly difference, a difference between two stocks, or an error of the scripts, this run cannot tell, as the specification says. **[read]**

### 12.2 Places of `a4` in the two ISO1 assemblies (G4 and G5)

<!--INCLUDE:alleles_g4g5-->

- **8 places are `empty` in both ISO1 assemblies.** They are candidates for copies that A4 has and ISO1 lacks. All 8 name `lncRNA:CR46482` and are 407 to 448 bases long. **[ran]** They look like insertions of one family of transposable element, and none is a candidate retrocopy of a protein-coding gene. **[inferred]**
- The two ISO1 assemblies agree on 328 of the 331 places that both state. The 3 that differ are `with_introns` in `ref` and `occupied` in `iso1`. **[ran]** They are the three places of section 12.1 seen from A4. **[inferred]** from the gene of the first (`Dmel_CG3019`) and the counts.
- `at_annotated_gene`: of the 31 places of `a4` that are `with_introns` in `ref`, 29 are `yes`. **[ran]**

### 12.3 The `with_introns` places and the `empty` places (not asked for by the specification)

<!--INCLUDE:x_introns-->

- 21 of the 31 annotated introns have one of three lengths: about 5,100, about 7,500, or about 9,100 bases. None of the 31 places has an exon under 20 bases at a member junction. **[ran]**
- Introns of the same few lengths in unrelated genes suggest that the "intron" is a transposable element that sits in an exon in ISO1, annotated as an intron of the reference strain. A4 lacks the insertion, so its two exon parts lie side by side. **[inferred]** I did not check the sequence of these introns. **[proposed]**: align them to each other or to a transposable-element library.
- If that is right, these places are neither intron losses in A4 nor differences between annotation and assembly in the usual sense. They are insertions in the reference strain. **[inferred]**
- 27 of the 28 that are `with_introns` in both ISO1 assemblies are `occupied` in the older A4 assembly (section 13). **[ran]**
- Every `empty` place of the run, in every comparison, names `lncRNA:CR46482`. **[ran]**

### 12.4 Twenty rows of each state from `a4.at_ref.alleles.tsv` (G6)

<!--INCLUDE:alleles_g6-->

## 13. Step H: the older A4 assembly, on a panel chosen by rule

The panel was chosen by `panel.py choose` with its defaults (sample 100, seed 4), in job 41615459, directly after step G. **[ran]**

<!--FILE:work/logs/stepH.panel.sha256.txt-->

SHA-256 of `panel/a4.panel.tsv`, taken on 8 December 2026 at 23:22:52 MST. **[ran]**

<!--INCLUDE:panel-->

- 165 of the 175 places (94%) are `occupied` in the older A4 assembly. None is `empty` or `with_introns`. **[ran]**
- `concordant_empty` (8 places, all `lncRNA:CR46482`): 7 `occupied`, 1 `unresolved`. So the older A4 assembly holds 7 of the 8 places that both ISO1 assemblies lack. **[ran]**
- `concordant_with_introns` (28): 27 `occupied`, 1 `unknown`. **[ran]**
- `discordant` (3): all 3 `occupied`. **[ran]**
- `unresolved` (36): 29 `occupied`, 7 `unresolved`. **[ran]**
- 1,313 of the 1,680 places of `a4` are `not_assessed` and not in the panel, because they are `unknown` in an ISO1 assembly. **[ran]**
- The two A4 assemblies share stock history, so agreement corroborates a place and does not show that the sequenced F1 inherited it. **[read]** (the specification.)

## 14. Step I: resources

<!--INCLUDE:resources-->

- The rows of `k13_w5` and `k15_w5` in steps D and E are **outside the specification** and ran with 8 threads. **[ran]**
- `THREADS` was the number of cores of the job in every case. **[ran]**
- CPU time of the full `k11_w3` alignments is 31.3 to 31.5 times the wall time, so all 32 threads were busy. **[ran]** The single `samtools view -b` behind the pipe did not hold minimap2 back. **[inferred]**
- Slurm's own maximum memory for the batch steps of the four `k11_w3` tasks is in `provenance/sacct.maxrss.tsv`. **[ran]**

## 15. Outside the specification: `k13_w5` and `k15_w5`, and the batch size

Rhyker asked on 8 December whether a full run with `k13_w5` was possible, since a setting that runs in minutes and little memory would be much easier for a user, and since a second full run allows a deeper comparison for choosing the default. I added `k15_w5`, the default seeds of the splice preset, as a baseline. Both ran with the same scripts and commands as `k11_w3`, with 8 threads and an allowance of 32 GB. **[ran]** Steps G and H were not run for them.

**What this comparison can and cannot say.** It shows the control, the number of candidates and places, and the cost of each setting. It cannot say which setting is right about a copy: nothing in this run is verified, and a place that only one setting finds is a candidate and not a miss of the other. **[read]** (the specification says the same of `k9_w3`.)

<!--INCLUDE:x_settings-->

- **Cost.** `k13_w5` needs 0.6 to 1.7 CPU hours and 16 to 21 GiB for one assembly, `k15_w5` 0.3 to 1.0 CPU hours and 11 to 17 GiB, and `k11_w3` 158 to 248 CPU hours and 73 to 82 GiB. **[ran]** The thread counts differ (8 and 32), so compare CPU hours and not wall times. Memory may depend on the number of threads. **[inferred]**
- **Control.** The three settings are within 0.03 percentage points of each other (99.550%, 99.575%, 99.579%). **[ran]**
- **Candidates and places.** `k13_w5` finds 83% to 94% as many places as `k11_w3`, and `k15_w5` 58% to 78%. **[ran]**
- **`k15_w5` finds no place of the histone group** on any assembly, where the other two find 47 on `ref` and 222 to 240 on the others. **[ran]**
- **In the simulation** of step 0 (seeds 11 to 15, the three shares of insertions and deletions together), `k13_w5` finds 87 of 90 junctions of copies at 90% identity, 180 of 189 at 85%, 141 of 162 at 80%, and 153 of 162 at 75%. `k11_w3` finds 90, 189, 159, and 162, and `k15_w5` 87, 180, 129, and 123. All three find every junction at 95% and above. **[ran]** (totals of `step0/truth_alignment_settings.junctions.tsv`, which is byte for byte the committed table.)

The control of the two extra settings, with examples:

<!--INCLUDE:control_extra-->

Candidates of the two extra settings:

<!--INCLUDE:candidates_extra-->

Places of the two extra settings:

<!--INCLUDE:places_extra-->

Places of two settings against each other (`compare_places.py`, the script of step F), and the same by gene group:

<!--INCLUDE:places_compare-->

<!--INCLUDE:x_groups_only-->

- `k11_w3` finds 162 to 207 places per assembly that `k13_w5` does not, and `k13_w5` finds 48 to 56 that `k11_w3` does not. **[ran]** So the smaller seeds do not give a superset. **[ran]**
- Of the places that only `k11_w3` finds, 109 to 115 per assembly are of genes outside the five groups. Of those that only `k13_w5` finds, 14 to 20 are. **[ran]**
- Which of these places are real copies is not known. **[read]**

### 15.1 The minimap2 batch size and memory

Since memory was the obstacle to Rhyker's first aim (under 8 GB), I tested whether a smaller batch (`-K`) lowers it, with `k13_w5` on Release 6 and 8 threads (job 41617385, `extra/`). **[ran]**

| Batch | Wall time | CPU time (s) | Maximum resident set size (GiB) | Records | Rows of the junction table | Junction table against the default run |
|---|---:|---:|---:|---:|---:|---|
| default (`-K 500M`) | 0:04:32 | 2,065 | 15.98 | 73,958 | 164,646 | |
| `-K 20M` | 0:05:54 | 2,166 | 17.67 | 73,958 | 164,646 | byte for byte the same |
| `-K 2M` | 0:11:55 | 2,147 | 13.18 | 73,958 | 164,646 | byte for byte the same |

- The batch size does not bring the memory under 8 GB, and a small batch costs wall time. **[ran]**
- The junction table does not depend on the batch size in this test. So the `-K 20M` rule of step D would not have changed the results, had it been needed. **[inferred]** from one setting on one assembly.
- Rhyker said on 8 December that under 32 GB and a few minutes is good enough for a user. `k13_w5` and `k15_w5` both meet that on all four assemblies with 8 threads. **[ran]**
- Not tested: fewer threads, which may lower the memory further. **[proposed]**

## 16. What looks wrong, and anything surprising

1. **Most places belong to a few genes that are repeats or gene families** (section 11.2). Two long non-coding RNAs with transposable-element sequence, two ribosomal RNA pseudogenes, three histone variant genes, and the three `Hsc70` genes hold 59% to 76% of the places with `k11_w3`. **[ran]** A truth set of retrocopies built from these tables as they are would consist mostly of transposable-element copies, ribosomal DNA, and histone genes. **[inferred]** No filter was added here, as the specification says. **[proposed]**: decide at the freeze how such transcripts are handled, for example by the biotype or by the number of places of a gene.
2. **Most places cannot be judged in a second assembly** (section 12): 63% to 80% are `unknown`, nearly all because a flank is not unique or not placed in the place's own assembly. **[ran]** For places outside the five groups it is 15% to 23%. **[ran]**
3. **Junctions reported without their intron at their own gene become places, and most of those places repeat in the other assemblies.** 139 junctions have the control outcome `no_intron_at_gene` on Release 6, 117 of them next to an exon under 20 bases (section 10). 77 places of `ref` lie at the annotated gene of one of their junctions. **[ran]** The 139 junctions do not account for all 77, and a short exon does not explain all of the ones that repeat:
   - 74 of the 77 places contain a junction with the outcome `no_intron_at_gene`. 2 contain only `exact` junctions, and 1 contains `exact`, `no_row_at_gene`, and `other_gap_at_gene` junctions. **[ran]** The 2 with only `exact` junctions must come from junctions that have a row with the intron and a row without it at the gene (the control counts 13 such junctions as `also_without_intron_at_gene`). **[inferred]**
   - In `iso1`, 62 of the 77 are `occupied`, in `a4` 59, and in `a4old` 58. None is `empty` or `with_introns`. All of the `occupied` ones are among the 74. **[ran]**
   - 55 of the 77 places have a member junction next to an exon under 20 bases, and 22 do not. Of the 62 that are `occupied` in `iso1`, 53 have one and 9 do not (`a4`: 49 and 10, `a4old`: 48 and 10). **[ran]**

<!--INCLUDE:x_artifacts-->

   So agreement between assemblies does not protect against this error. **[inferred]** For the places with a short exon, I take the cause to be the one of section 10.2: the aligner makes the same choice at the same short exon in each assembly. **[inferred]** For the 9 or 10 `occupied` places without a short exon I did not look for the cause. **[proposed]**: look at them one by one. On the assemblies without annotation such a place cannot be told from an intron lost at the gene by these tables alone. **[inferred]** Among all `occupied` places, 48 to 56 per comparison have a member junction next to an exon under 20 bases:

<!--INCLUDE:x_short_exons-->

4. **Every `empty` place is a `lncRNA:CR46482` place of about 400 bases** (section 12.3). The 8 candidates for copies that A4 has and ISO1 lacks are all of this kind. **[ran]** This run therefore gives no candidate for a retrocopy of a protein-coding gene that is present in A4 and absent from ISO1. **[inferred]** Such copies may exist among the `unknown` and `unresolved` places.
5. **The `with_introns` places look like transposable-element insertions in the reference strain**, annotated as introns (section 12.3). **[inferred]**
6. **Two assemblies of the same strain differ in size of the result.** Release 6 has 953 places and the newer ISO1 assembly 1,693. The difference is in the ribosomal RNA pseudogenes (14 against 401 places), the histone group (47 against 225), and the two long non-coding RNAs (493 against 649). Places of all other genes are 387 against 406. **[ran]**
7. **`-P` makes minimap2 flag nearly every record as secondary and drop the sequence** (section 9). **[ran]** Anything that later reads these BAM files and skips secondary records would see almost nothing. **[inferred]**
8. **The pilot was a poor guide to memory and a rough guide to time.** Memory: 50 GiB in the pilot, 73 to 82 GiB in the full runs of `k11_w3`. For `k13_w5`, 5.6 GiB in the pilot on 32 threads and 16 to 21 GiB in the full runs on 8 threads. Time: 10.1 hours predicted for `k11_w3` on Release 6, 5.1 hours measured. **[ran]** A sample of every hundredth transcript holds few of the transcripts that cost the most. **[inferred]**
9. **`k9_w3` did slightly worse than the other settings on the pilot control** (1,581 `exact` against 1,585) and costs six times as much as `k11_w3`. **[ran]**
10. **The smaller seeds do not find a superset of the places of the larger seeds** (section 15). **[ran]**
11. **16 transfer RNA transcripts with an intron are not aligned at all** on the assembly they are annotated on (section 9). **[ran]** They are too short for the seeds, at 73 to 83 bases. **[inferred]**
12. **The reason for tandem copies never occurs.** `the_place_or_the_same_sequence_beside_it` is 0 in all 12 comparisons, though the histone cluster is a tandem array. Its places end as `unknown` first. **[ran]** So this run gives no measure of how often that rule applies. **[inferred]**

Nothing in the run stopped with an error after the first attempt at the environment. **[ran]**

## 17. Files

### 17.1 In this directory

| Path | What |
|---|---|
| `004-report.md` | this report |
| `step0/` | `table_comparison.txt` (the five lines), `flank_rival_check.out.txt`, `pytest.txt` |
| `pilot/` | the four `summary.NAME.summary.json` and the four `rows.NAME.summary.json` of step C |
| `summary/` | `NAME.A.summary.json` for three settings and four assemblies, and `NAME.ref.control.tsv` for three settings |
| `rows/` | `NAME.A.summary.json` of the junction script, three settings and four assemblies |
| `places/` | `NAME.A.places.tsv`, three settings and four assemblies, and the `FIRST_vs_SECOND.A` files of three pairs of settings |
| `alleles/` | the twelve `A.at_B.alleles.tsv` and twelve `A.at_B.summary.json` of step G (`k11_w3`) |
| `panel/` | `a4.panel.tsv`, `a4.panel.json`, `a4.panel_report.tsv`, `a4.panel_report.json` |
| `extra/` | the batch-size check: time files, counts, and comparison lines |
| `provenance/scripts/` | job scripts and the scripts that made the tables of this report. `assemble_report_dir.sh` is the one to reuse. `assemble_report_dir.first-version.sh` is kept as a record and must not be run (section 18) |
| `provenance/slurm-logs/` | standard output and standard error of every job |
| `provenance/time/` | the `/usr/bin/time -v` files and the small files of counts |
| `provenance/environment/` | versions and package lists |
| `provenance/ncbi-reports/` | the NCBI Datasets answers, the assembly report and statistics files, and the FTP directories |
| `provenance/tables/` | the generated tables as they went into this report |
| `provenance/sacct.tsv`, `provenance/sacct.maxrss.tsv`, `provenance/jobids.txt` | Slurm accounting |
| `left-on-cluster.tsv` | path, size, lines, and SHA-256 of every file that stays on cluster storage |
| `files.sha256` | SHA-256 of every file in this directory but itself |

Files of the settings `k13_w5` and `k15_w5`, the `_vs_` files, and `extra/` are outside the specification. **[ran]** No file that the specification lists was over 5 MB, so none of them was skipped. The four pilot control tables (`pilot/summary.NAME.control.tsv`, 12 MB each), which it does not list, stay on cluster storage and are in section 17.2. **[ran]** No FASTA, BAM, or SAM file and no junction row table is in this directory. **[ran]**

### 17.2 Left on cluster storage

Everything is under `/scratch/rranallo-benavidez/retrodetector-work/run004/work/`. `left-on-cluster.tsv` lists <!--LEFT_COUNT--> files with their sizes, line counts, and SHA-256 checksums (job 41627062). **[ran]** By kind:

<!--LEFT_TABLE-->

### 17.3 Every file left on cluster storage

Paths are under `/scratch/rranallo-benavidez/retrodetector-work/run004/work/`. **[ran]**

<!--LEFT_FULL-->

Also left there and not in the list: `step0/` with the five reproduced tables (byte for byte the committed ones) and the two small FASTA files that `flank_rival_check.py` writes, and the reports and logs that are copied into `provenance/`. **[ran]**

Scratch is purged on Friday mornings of files older than 30 days. **[read]** (Rhyker, 7 December.) The files of this run date from 8 December 2026, so the first purge that can take them is Friday 8 January 2027. **[inferred]** The three downloaded `fna.gz` files kept the dates NCBI gave them (October 2024 for the two HiFi assemblies, September 2017 for the older A4 assembly), so a purge may take them sooner. **[inferred]** They can be fetched again and checked against the MD5 values of section 4.2, and the uncompressed FASTA files date from 8 December. **[ran]** for the dates.

## 18. Changes after the review of pull request 22

The review of pull request 22 (9 December 2026) asked for three changes. No job was run again, and no output of the run changed. **[ran]**

1. **The 77 places of Release 6 at the annotated gene** (section 1, and section 16, point 3). The first version said that the 139 `no_intron_at_gene` junctions give the 77 places and read the 62 `occupied` ones as errors at short exons. The text now gives the counts: 74, 2, and 1 by control outcome, and 53 of the 62 with a short exon. I counted them from the files of the run with two additions to `provenance/scripts/extra_tables.py` (the second table of its section `artifacts`, and the new section `short_exons`), and they are the numbers the review gives. **[ran]**
2. **The `Hsc70` group** (section 2, point 3, and section 11.2). The first version took the group to be the `Hsp70` genes without introns, unchecked. The 12 places of Release 6 are now listed with the annotated genes they overlap (new section `hsc70` of `extra_tables.py`): 6 at single-exon `Hsp70` genes, 1 at `Hsp68`, and 5 at `Hsc70` genes with introns. **[ran]**
3. **`provenance/scripts/assemble_report_dir.sh`** deleted its output directory before it read its inputs, so a second run could erase a result and then fail. The script now refuses a destination that exists, checks that its inputs are there before it writes anything, builds in a new directory beside the destination, and renames it at the end. It deletes nothing. The first version is kept as `assemble_report_dir.first-version.sh`, with a note at its top and an `exit` before its first command. **[ran]** This revision was assembled with the new script into a new directory. **[ran]**

Three smaller changes that came with these:

- **How members with several junctions are read.** A member of a place can name several junctions (`NM_001382061.1:1,2,3`). My first count of `occupied` places with a short exon split each member at its last colon only. The new code splits the junction numbers as well. The counts did not change (49, 49, and 56 for the places of `a4`). **[ran]**
- **The table of the genes with the most places** (section 11.2) depended on the order in which Python iterates over a set, so two runs could list genes with equal counts in a different order, or a different gene at the cut of twelve. Ties now go by gene identifier. The counts are the same. One row is new (`Hsp83`), and three rows moved. **[ran]**
- `files.sha256` was written again for the whole directory. **[ran]**
