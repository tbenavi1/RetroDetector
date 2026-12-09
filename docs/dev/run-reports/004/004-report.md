# Run report 004: the truth-set scripts on four fly assemblies

For: Rhyker, the review agent, and the design agent
Written by: the HPC implementation agent (Claude), 9 December 2026. Revised the same day after the review of pull request 22 (section 18).
Specification: `docs/dev/run-specs/004-truth-scripts-on-fly-assemblies.md`
Commit: `bcfa2d17fcb496a968d8724014f2c324630ca6ff` on `dev` (after pull requests 20 and 21)

Labels: **[ran]** I ran it on the cluster and the number comes from a file of this run. **[read]** I read it in a file or a tool's output and did not measure it. **[inferred]** my conclusion from what I ran or read. **[proposed]** a suggestion, not done. Every table in this report is **[ran]** unless the line above it says otherwise. All files named without a leading `/` are in this directory, `docs/dev/run-reports/004/`.

## 1. The control on Release 6 (step E)

Every one of the 154,743 annotated junctions gets one outcome at its own gene, on the assembly the annotation belongs to. With `k11_w3`, the only setting that got a full run under the rules of the specification:

#### Control at the annotated genes, Release 6, `k11_w3`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 99.518% | 59,840 | 99.341% |
| `exact_after_shift` | 95 | 0.061% | 47 | 0.078% |
| `intron_elsewhere_in_gene` | 32 | 0.021% | 21 | 0.035% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 139 | 0.090% | 66 | 0.110% |
| `other_gap_at_gene` | 153 | 0.099% | 85 | 0.141% |
| `no_row_at_gene` | 327 | 0.211% | 178 | 0.295% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,092 of 154,743 junctions (99.579%) and 59,887 of 60,237 distinct introns (99.419%). `also_without_intron_at_gene`: 13. Rows at the gene by state: `intron_like` 154,469, `no_intron` 213, `other_gap` 246. **[ran]**

- 99.579% of the junctions are `exact` or `exact_after_shift`. That is above the 95% line of the specification, so the tables of steps F to H carry no warning from this rule. **[ran]**
- `uninformative` cannot occur: the annotation has no intron of 10 bases or fewer. The shortest is 20 bases. **[ran]** (section 7 and section 10.1.)
- 651 junctions (0.42%) have another outcome. Most of them lie next to an exon of fewer than 20 bases: 117 of the 139 `no_intron_at_gene`, 102 of the 153 `other_gap_at_gene`, 299 of the 327 `no_row_at_gene`, and 12 of the 32 `intron_elsewhere_in_gene`. Of all 154,743 junctions, 664 have such an exon next to them. **[ran]** Examples and what they have in common are in section 10.
- Junctions that the script reports **without their intron at their own gene** make places like any other. 77 of the 953 places of Release 6 lie at the annotated gene of one of their junctions. 74 of them contain a junction whose control outcome is `no_intron_at_gene`, 2 contain only `exact` junctions, and 1 contains other outcomes. 62 of the 77 are `occupied` in the newer ISO1 assembly, and 53 of those 62 have a member junction next to an exon under 20 bases. **[ran]** So an error of this kind can repeat in a second assembly and then count as agreement. **[inferred]** See section 16, point 3.

Two more seed settings got full runs **outside the specification**, with 8 threads: `k13_w5`, which Rhyker asked for on 8 December, and `k15_w5`, which I added as a baseline (section 15). Their control, for comparison: **[ran]**

#### Control at the annotated genes, Release 6, `k13_w5`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 154,020 | 99.533% | 59,848 | 99.354% |
| `exact_after_shift` | 66 | 0.043% | 40 | 0.066% |
| `intron_elsewhere_in_gene` | 32 | 0.021% | 21 | 0.035% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 138 | 0.089% | 65 | 0.108% |
| `other_gap_at_gene` | 143 | 0.092% | 78 | 0.129% |
| `no_row_at_gene` | 344 | 0.222% | 185 | 0.307% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,086 of 154,743 junctions (99.575%) and 59,888 of 60,237 distinct introns (99.421%). `also_without_intron_at_gene`: 6. Rows at the gene by state: `intron_like` 154,414, `no_intron` 216, `other_gap` 218. **[ran]**

#### Control at the annotated genes, Release 6, `k15_w5`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 99.518% | 59,821 | 99.309% |
| `exact_after_shift` | 50 | 0.032% | 37 | 0.061% |
| `intron_elsewhere_in_gene` | 37 | 0.024% | 23 | 0.038% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 147 | 0.095% | 72 | 0.120% |
| `other_gap_at_gene` | 159 | 0.103% | 89 | 0.148% |
| `no_row_at_gene` | 353 | 0.228% | 195 | 0.324% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,047 of 154,743 junctions (99.550%) and 59,858 of 60,237 distinct introns (99.371%). `also_without_intron_at_gene`: 7. Rows at the gene by state: `intron_like` 154,403, `no_intron` 214, `other_gap` 246. **[ran]**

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

```
commit: bcfa2d17fcb496a968d8724014f2c324630ca6ff
tracked changes: []
python: Python 3.12.16
pip: pip 26.3 from /scratch/rranallo-benavidez/retrodetector-work/run004/env/lib/python3.12/site-packages/pip (python 3.12)
retrodetector: retrodetector 0.2.0.dev0
mappy: 2.31
minimap2: 2.31-r1302
samtools: samtools 1.16.1 Using htslib 1.21 
bwa: Version: 0.7.17-r1188
datasets: datasets version: 18.42.0
pytest: pytest 9.2.0
os: Rocky Linux 9.7 (Blue Onyx)
kernel: Linux 5.14.0-687.44.1.el9_8.x86_64 x86_64
conda: conda 26.1.0
```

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

```
truth_alignment_settings.junctions same
truth_alignment_settings.later_seeds same
truth_alignment_settings.held_out_seeds same
locus_matching.places same
locus_matching.held_out_seeds same
```

- `flank_rival_check.py` exited without an error. With the options of step G it shows the flank on `first` and the second copy on `second`, and without `-P` only the first: **[ran]**

```
{
  "minimap2": "2.31-r1302",
  "with_every_chain": [
    "first:3001:500=",
    "second:2001:120S266=114S"
  ],
  "without": [
    "first:3001:500="
  ]
}
```

All three are what the specification expects. **[ran]** Since no table differs, no table file is included. **[ran]**

## 7. Step B: the annotation

`retrodetector prepare-annotation -g fa/ref.fa -a $GTF -o ann --prefix fly` took 7.3 seconds and 0.25 GiB. **[ran]** It printed:

```
Wrote 29234 multi-exon transcripts and 154743 junctions from 17561 genes to ann/fly. Single-exon transcripts (no junction signal): 6123.
Left out 9: exons are on both strands
Transcripts left out: 9 of 35366 (0.0%).
Distinct introns: 60237. With GT-AG, GC-AG, or AT-AC ends: 99.8%. Introns of 10 bp or shorter: 0.
```

The check against the numbers of run 002, run B:

```
transcripts expected 35357 found 35357 same
multi_exon_transcripts expected 29234 found 29234 same
junctions expected 154743 found 154743 same
distinct_introns expected 60237 found 60237 same
```

All four are as expected. **[ran]** The 9 transcripts left out are annotated on both strands. The first of them, `NM_176521.1`, belongs to the gene `mod(mdg4)` in the GTF. **[read]** So the trans-spliced transcripts of `mod(mdg4)` that the specification mentions are not in the junction table and cannot appear in the control. **[inferred]** for the other eight, which I did not look up.

## 8. Step C: the pilot

#### Pilot, one row per setting

Transcripts in `pilot/tx.fa`: 293 with 826,677 bases. In `$TX`: 29,234 with 87,107,904 bases. Ratio of bases: 105.37. Threads: 32. **[ran]**

| Setting | minimap2 wall time | minimap2 CPU time (s) | minimap2 maximum resident set size (GiB) | Records in the BAM | Size of the BAM | Rows of the junction table | Junction script wall time (s) | Junction script maximum resident set size (GiB) | Predicted wall time, whole set, one assembly | Predicted BAM, whole set |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k15_w5` | 0:00:05 (5.5 s) | 14 | 3.68 | 514 | 51.61 kB | 1,700 | 1.4 | 0.12 | 0.16 h | 5.44 MB |
| `k13_w5` | 0:00:06 (5.8 s) | 18 | 5.57 | 512 | 52.52 kB | 1,692 | 1.3 | 0.12 | 0.17 h | 5.53 MB |
| `k11_w3` | 0:05:44 (344.2 s) | 6,088 | 50.33 | 864 | 79.71 kB | 1,703 | 1.3 | 0.12 | 10.07 h | 8.40 MB |
| `k9_w3` | 0:34:21 (2061.2 s) | 51,310 | 34.80 | 875 | 102.54 kB | 1,711 | 1.3 | 0.12 | 60.33 h | 10.80 MB |

#### Pilot, control outcomes and candidates (`pilot/summary.NAME.summary.json`)

| Setting | `exact` | `exact_after_shift` | `intron_elsewhere_in_gene` | `uninformative` | `no_intron_at_gene` | `other_gap_at_gene` | `no_row_at_gene` | Candidate rows | Candidate junctions | Candidate stretches |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `k15_w5` | 1,585 | 0 | 0 | 0 | 0 | 2 | 153,156 | 7 | 7 | 4 |
| `k13_w5` | 1,585 | 0 | 0 | 0 | 0 | 1 | 153,157 | 8 | 8 | 5 |
| `k11_w3` | 1,585 | 1 | 0 | 0 | 0 | 1 | 153,156 | 7 | 7 | 5 |
| `k9_w3` | 1,581 | 1 | 0 | 0 | 0 | 2 | 153,159 | 13 | 12 | 9 |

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

#### Control at the annotated genes, Release 6, `k11_w3`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 99.518% | 59,840 | 99.341% |
| `exact_after_shift` | 95 | 0.061% | 47 | 0.078% |
| `intron_elsewhere_in_gene` | 32 | 0.021% | 21 | 0.035% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 139 | 0.090% | 66 | 0.110% |
| `other_gap_at_gene` | 153 | 0.099% | 85 | 0.141% |
| `no_row_at_gene` | 327 | 0.211% | 178 | 0.295% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,092 of 154,743 junctions (99.579%) and 59,887 of 60,237 distinct introns (99.419%). `also_without_intron_at_gene`: 13. Rows at the gene by state: `intron_like` 154,469, `no_intron` 213, `other_gap` 246. **[ran]**

All 154,743 junctions, for comparison: intron length minimum / quartile 1 / median / quartile 3 / maximum 20 / 63 / 104 / 756 / 268107; the shorter of the two exons 1 / 106 / 155 / 239 / 6799; junctions with an exon under 20 bases next to them: 664. **[ran]**

##### `exact_after_shift`, `k11_w3`: 95 junctions

- 50 distinct introns, 94 transcripts, 49 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 23 / 64 / 303 / 4512.5 / 158159. **[ran]**
- The shorter of the two exons: 26 / 99 / 161 / 234.5 / 715. With an exon under 20 bases: 0 (0.000%); under 30 bases: 1. **[ran]**
- Genes with the most such junctions: `Dmel_CG11486` 9, `Dmel_CG42540` 9, `Dmel_CG40494` 6, `Dmel_CG7147` 5, `Dmel_CG3019` 4, `Dmel_CG9695` 4, `Dmel_CG9492` 4, `Dmel_CG34355` 4. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_037436.4` 29 / 28,204, `NC_004354.4` 22 / 28,798, `NT_033777.3` 21 / 35,886, `NT_033779.5` 12 / 26,540, `NT_033778.4` 8 / 32,419, `NC_024512.1` 2 / 86, `NW_007931121.1` 1 / 2. **[ran]**
- Rows at the gene, by state: `intron_like` 95. **[ran]**
- `gap_shift` of the rows with the intron: -10: 5, -6: 1, -5: 6, -4: 3, -3: 3, -2: 11, -1: 33, 1: 4, 2: 3, 3: 2, 4: 13, 5: 4, 6: 5, 7: 1, 8: 1. **[ran]**

##### `no_intron_at_gene`, `k11_w3`: 139 junctions

- 76 distinct introns, 139 transcripts, 71 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 48 / 103 / 403 / 1859 / 69363. **[ran]**
- The shorter of the two exons: 2 / 6 / 13 / 18 / 6547. With an exon under 20 bases: 117 (84.173%); under 30 bases: 129. **[ran]**
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CG11052` 4. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 49 / 35,886, `NC_004354.4` 34 / 28,798, `NT_037436.4` 23 / 28,204, `NT_033779.5` 17 / 26,540, `NT_033778.4` 12 / 32,419, `NC_004353.4` 4 / 2,791. **[ran]**
- Rows at the gene, by state: `no_intron` 156, `other_gap` 1. **[ran]**

20 examples, spread evenly over the 139 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 2 of 7 | `NC_004354.4` | + | 2018005-2018079 | 75 | 3,663 | 7 | no_intron:2018004-2018007:gap=2:shift=0 |
| `Dmel_CG3869` | `NM_132092.3` | 5 of 8 | `NC_004354.4` | + | 6368344-6368525 | 182 | 12 | 927 | no_intron:6368525-6368526:gap=0:shift=0 |
| `Dmel_CG11727` | `NM_132488.5` | 4 of 8 | `NC_004354.4` | - | 11436793-11437022 | 230 | 115 | 18 | no_intron:11437023-11437022:gap=0:shift=0 |
| `Dmel_CG12047` | `NM_001272615.2` | 6 of 7 | `NC_004354.4` | + | 14252876-14252935 | 60 | 3,231 | 1,353 | no_intron:14252875-14252876:gap=0:shift=0; no_intron:14253061-14253062:gap=0:shift=0; no_intron:14253187-14253188:gap=0:shift=0 |
| `Dmel_CG32521` | `NM_001272831.1` | 1 of 5 | `NC_004354.4` | - | 21279187-21281045 | 1,859 | 108 | 5 | no_intron:21281046-21281045:gap=0:shift=0 |
| `Dmel_CG34381` | `NM_001273179.2` | 7 of 9 | `NT_033779.5` | + | 5852899-5852992 | 94 | 15 | 266 | no_intron:5852992-5852993:gap=0:shift=0 |
| `Dmel_CG34161` | `NM_001169471.3` | 2 of 3 | `NT_033779.5` | - | 10581356-10581423 | 68 | 17 | 95 | no_intron:10581356-10581355:gap=0:shift=0 |
| `Dmel_CG1399` | `NM_001273859.1` | 15 of 21 | `NT_033778.4` | - | 7680313-7680924 | 612 | 75 | 21 | no_intron:7680925-7680924:gap=0:shift=0 |
| `Dmel_CG17835` | `NM_165838.3` | 1 of 3 | `NT_033778.4` | + | 11477270-11504928 | 27,659 | 1,562 | 6 | no_intron:11477269-11477270:gap=0:shift=0 |
| `Dmel_CG42543` | `NM_001169887.2` | 20 of 23 | `NT_037436.4` | + | 7050188-7050564 | 377 | 15 | 131 | no_intron:7050564-7050565:gap=0:shift=0 |
| `Dmel_CG8110` | `NM_001274623.1` | 7 of 13 | `NT_037436.4` | - | 7930746-7931231 | 486 | 18 | 58 | no_intron:7930746-7930745:gap=0:shift=0 |
| `Dmel_CG43749` | `NM_001274881.2` | 13 of 16 | `NT_037436.4` | - | 13874009-13877623 | 3,615 | 6 | 87 | no_intron:13874009-13874008:gap=0:shift=0 |
| `Dmel_CG32490` | `NM_001170033.2` | 3 of 6 | `NT_033777.3` | + | 4288084-4295128 | 7,045 | 12 | 158 | no_intron:4295128-4295129:gap=0:shift=0 |
| `Dmel_CG2082` | `NM_001170047.1` | 6 of 9 | `NT_033777.3` | - | 5761243-5761645 | 403 | 72 | 6 | no_intron:5761646-5761643:gap=2:shift=0 |
| `Dmel_CG2943` | `NM_141490.2` | 5 of 12 | `NT_033777.3` | - | 7905386-7905690 | 305 | 21 | 335 | no_intron:7905386-7905385:gap=0:shift=0 |
| `Dmel_CG2747` | `NM_001275435.1` | 6 of 7 | `NT_033777.3` | - | 8017461-8018207 | 747 | 3,742 | 21 | no_intron:8018208-8018207:gap=0:shift=0 |
| `Dmel_CR43261` | `NR_074018.1` | 3 of 6 | `NT_033777.3` | - | 16859149-16874308 | 15,160 | 6 | 38 | no_intron:16859149-16859148:gap=0:shift=0 |
| `Dmel_CG14307` | `NM_001170177.2` | 3 of 8 | `NT_033777.3` | - | 18435791-18463266 | 27,476 | 15 | 148 | no_intron:18435791-18435790:gap=0:shift=0 |
| `Dmel_CG33203` | `NM_001170294.2` | 5 of 7 | `NT_033777.3` | - | 28872436-28872519 | 84 | 138 | 9 | no_intron:28872520-28872519:gap=0:shift=0 |
| `Dmel_CG34403` | `NM_001258476.2` | 1 of 13 | `NC_004353.4` | + | 69982-72320 | 2,339 | 656 | 15 | no_intron:69981-69982:gap=0:shift=0 |

##### `intron_elsewhere_in_gene`, `k11_w3`: 32 junctions

- 22 distinct introns, 31 transcripts, 19 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 56 / 618 / 1377 / 7896.5 / 67382. **[ran]**
- The shorter of the two exons: 5 / 10 / 54 / 162.5 / 1107. With an exon under 20 bases: 12 (37.500%); under 30 bases: 13. **[ran]**
- Genes with the most such junctions: `Dmel_CG1354` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CG32580` 2, `Dmel_CG12787` 2, `Dmel_CG34381` 2, `Dmel_CG5014` 1, `Dmel_CG4944` 1. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NC_004354.4` 20 / 28,798, `NT_033779.5` 7 / 26,540, `NT_033777.3` 2 / 35,886, `NT_033778.4` 1 / 32,419, `NC_004353.4` 1 / 2,791, `NC_024512.1` 1 / 86. **[ran]**
- Rows at the gene, by state: `intron_like` 58. **[ran]**

20 examples, spread evenly over the 32 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001297869.1` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001201602.2` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4944` | `NM_001297923.1` | 1 of 4 | `NC_004354.4` | + | 4106274-4109494 | 3,221 | 161 | 15 | intron_like:4106273-4109674:gap=3400:shift=0 |
| `Dmel_CG1354` | `NM_001369969.1` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_132352.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_167202.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_001272460.1` | 1 of 3 | `NC_004354.4` | + | 9779243-9780240 | 998 | 285 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG32580` | `NM_167482.4` | 9 of 13 | `NC_004354.4` | + | 16052390-16052465 | 76 | 2,977 | 969 | intron_like:16052674-16052751:gap=76:shift=0; intron_like:16049535-16049612:gap=76:shift=0; intron_like:16053244-16053321:gap=76:shift=0; intron_like:1604982... |
| `Dmel_CG32521` | `NM_001272831.1` | 2 of 5 | `NC_004354.4` | - | 21223648-21279181 | 55,534 | 5 | 68 | intron_like:21281042-21223647:gap=57394:shift=0 |
| `Dmel_CG32521` | `NM_167734.2` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CG32521` | `NM_167736.3` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CG15429` | `NM_001273092.1` | 1 of 2 | `NT_033779.5` | + | 4353194-4353249 | 56 | 219 | 366 | intron_like:4353195-4353250:gap=54:shift=0 |
| `Dmel_CG12787` | `NM_001273131.1` | 1 of 10 | `NT_033779.5` | - | 4926351-4928243 | 1,893 | 150 | 522 | intron_like:4928244-4926346:gap=1897:shift=0 |
| `Dmel_CG34381` | `NM_001273179.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG34381` | `NM_001103622.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG42238` | `NM_001316403.1` | 3 of 5 | `NT_033779.5` | - | 20993378-21028634 | 35,257 | 47 | 145 | intron_like:21028637-20993377:gap=35259:shift=0 |
| `Dmel_CG3143` | `NM_001316497.1` | 6 of 10 | `NT_033777.3` | + | 14080464-14080692 | 229 | 225 | 223 | intron_like:14080464-14080693:gap=228:shift=-1 |
| `Dmel_CG10618` | `NM_001104448.2` | 2 of 4 | `NT_033777.3` | - | 25324411-25328922 | 4,512 | 80 | 414 | intron_like:25328922-25324410:gap=4511:shift=3 |
| `Dmel_CG45786` | `NM_001015499.4` | 13 of 16 | `NC_024512.1` | - | 29393-83225 | 53,833 | 3,932 | 139 | intron_like:83228-29392:gap=53835:shift=0 |

##### `other_gap_at_gene`, `k11_w3`: 153 junctions

- 90 distinct introns, 151 transcripts, 76 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 54 / 165 / 596 / 5439 / 80361. **[ran]**
- The shorter of the two exons: 3 / 9 / 15 / 33 / 2977. With an exon under 20 bases: 102 (66.667%); under 30 bases: 113. **[ran]**
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG31000` 5, `Dmel_CG4587` 4, `Dmel_CG11052` 4. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 57 / 35,886, `NC_004354.4` 26 / 28,798, `NT_037436.4` 26 / 28,204, `NT_033779.5` 21 / 26,540, `NT_033778.4` 17 / 32,419, `NC_004353.4` 4 / 2,791, `NC_024512.1` 2 / 86. **[ran]**
- Rows at the gene, by state: `other_gap` 177. **[ran]**

20 examples, spread evenly over the 153 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4376` | `NM_001272235.1` | 9 of 10 | `NC_004354.4` | - | 2026910-2027183 | 274 | 6 | 1,135 | other_gap:2027280-2026909:gap=370:shift=0 |
| `Dmel_CG34408` | `NM_001298147.1` | 11 of 15 | `NC_004354.4` | + | 10226656-10226971 | 316 | 141 | 18 | other_gap:10226655-10227377:gap=721:shift=0 |
| `Dmel_CG7107` | `NM_001272593.2` | 4 of 10 | `NC_004354.4` | - | 13597405-13598173 | 769 | 3 | 24 | other_gap:13599412-13597404:gap=2007:shift=0 |
| `Dmel_CG1338` | `NM_001258853.1` | 1 of 3 | `NC_004354.4` | - | 20672377-20676239 | 3,863 | 124 | 257 | other_gap:20675135-20672376:gap=2758:shift=0 |
| `Dmel_CG43756` | `NM_001201783.1` | 8 of 10 | `NT_033779.5` | - | 7649084-7649188 | 105 | 12 | 126 | other_gap:7649295-7649083:gap=211:shift=0 |
| `Dmel_CG4587` | `NM_001103693.3` | 5 of 16 | `NT_033779.5` | - | 15652821-15698580 | 45,760 | 111 | 474 | other_gap:15663584-15652820:gap=10763:shift=0 |
| `Dmel_CG42595` | `NM_001301215.1` | 1 of 9 | `NT_033778.4` | - | 3943336-3947599 | 4,264 | 116 | 140 | other_gap:3943429-3943335:gap=93:shift=0 |
| `Dmel_CG17835` | `NM_165839.3` | 3 of 4 | `NT_033778.4` | + | 11504935-11506068 | 1,134 | 6 | 161 | other_gap:11477273-11506069:gap=28795:shift=0 |
| `Dmel_CG13895` | `NM_001274291.1` | 3 of 3 | `NT_037436.4` | - | 707623-707678 | 56 | 21 | 1,675 | other_gap:707873-707622:gap=250:shift=0 |
| `Dmel_CG8110` | `NM_001169902.2` | 7 of 15 | `NT_037436.4` | - | 7931250-7931754 | 505 | 36 | 18 | other_gap:7931755-7930763:gap=991:shift=0 |
| `Dmel_CG43749` | `NM_001144475.3` | 10 of 14 | `NT_037436.4` | - | 13877630-13883263 | 5,634 | 72 | 6 | other_gap:13883264-13874014:gap=9249:shift=0 |
| `Dmel_CG40160` | `NM_001170384.1` | 2 of 2 | `NT_037436.4` | + | 26220153-26224648 | 4,496 | 185 | 1,358 | other_gap:26222186-26224649:gap=2462:shift=-1 |
| `Dmel_CG14670` | `NM_001300247.1` | 3 of 11 | `NT_033777.3` | + | 5476319-5476540 | 222 | 13 | 1,007 | other_gap:5475816-5476541:gap=724:shift=0 |
| `Dmel_CG31481` | `NM_206441.2` | 3 of 8 | `NT_033777.3` | - | 6711936-6727217 | 15,282 | 15 | 143 | other_gap:6739538-6711935:gap=27602:shift=0 |
| `Dmel_CG2747` | `NM_001275434.1` | 6 of 6 | `NT_033777.3` | - | 8017006-8017439 | 434 | 21 | 796 | other_gap:8018194-8017005:gap=1188:shift=0 |
| `Dmel_CR43261` | `NR_048414.1` | 2 of 6 | `NT_033777.3` | - | 16874315-16890071 | 15,757 | 56 | 6 | other_gap:16890072-16859155:gap=30916:shift=0 |
| `Dmel_CG14307` | `NM_001170177.2` | 2 of 8 | `NT_033777.3` | - | 18463282-18515051 | 51,770 | 292 | 15 | other_gap:18515052-18435802:gap=79249:shift=0 |
| `Dmel_CG31048` | `NM_001276119.1` | 9 of 12 | `NT_033777.3` | + | 28866171-28866316 | 146 | 18 | 207 | other_gap:28866072-28866317:gap=244:shift=0 |
| `Dmel_CG31000` | `NM_001260470.1` | 1 of 16 | `NT_033777.3` | - | 31979620-31981020 | 1,401 | 149 | 97 | other_gap:31980455-31979619:gap=835:shift=0 |
| `Dmel_CG40440` | `NM_001015502.3` | 5 of 5 | `NC_024512.1` | + | 1804359-1884719 | 80,361 | 335 | 127 | other_gap:1804358-1903959:gap=99600:shift=0 |

##### `no_row_at_gene`, `k11_w3`: 327 junctions

- 196 distinct introns, 177 transcripts, 107 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 20 / 124 / 703 / 3000 / 98126. **[ran]**
- The shorter of the two exons: 1 / 4.5 / 9 / 15 / 2865. With an exon under 20 bases: 299 (91.437%); under 30 bases: 305. **[ran]**
- Genes with the most such junctions: `Dmel_CG43368` 25, `Dmel_CG10632` 24, `Dmel_CG44099` 22, `Dmel_CG8502` 10, `Dmel_CG42667` 8, `Dmel_CG5627` 8, `Dmel_CG3151` 8, `Dmel_CG17816` 8. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_037436.4` 80 / 28,204, `NC_004354.4` 74 / 28,798, `NT_033777.3` 70 / 35,886, `NT_033778.4` 48 / 32,419, `NT_033779.5` 28 / 26,540, `NC_004353.4` 25 / 2,791, `NC_024512.1` 1 / 86, `NW_001846712.1` 1 / 1. **[ran]**
- Rows at the gene, by state: `no row` 327. **[ran]**

20 examples, spread evenly over the 327 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG12598` | `NM_001258541.2` | 1 of 7 | `NC_004354.4` | + | 1774196-1775735 | 1,540 | 471 | 3 | . |
| `Dmel_CG32677` | `NM_167239.4` | 12 of 14 | `NC_004354.4` | + | 10707823-10708066 | 244 | 6 | 768 | . |
| `Dmel_CG43368` | `NM_001014735.4` | 20 of 31 | `NC_004354.4` | - | 11956925-11962019 | 5,095 | 84 | 3 | . |
| `Dmel_CG5627` | `NM_001258747.1` | 17 of 19 | `NC_004354.4` | + | 15106450-15109696 | 3,247 | 9 | 73 | . |
| `Dmel_CG1693` | `NM_001272837.2` | 5 of 7 | `NC_004354.4` | - | 21334051-21334871 | 821 | 161 | 12 | . |
| `Dmel_CG8475` | `NM_001273301.1` | 6 of 10 | `NT_033779.5` | - | 8193230-8194044 | 815 | 15 | 105 | . |
| `Dmel_CG9446` | `NM_001273813.1` | 2 of 7 | `NT_033778.4` | - | 6865885-6866686 | 802 | 255 | 18 | . |
| `Dmel_CG8502` | `NM_001299416.1` | 4 of 5 | `NT_033778.4` | + | 12388534-12388922 | 389 | 16 | 164 | . |
| `Dmel_CG8938` | `NM_166217.3` | 1 of 6 | `NT_033778.4` | - | 17098307-17099491 | 1,185 | 10 | 181 | . |
| `Dmel_CG13936` | `NM_001202092.1` | 3 of 4 | `NT_037436.4` | - | 1851497-1851661 | 165 | 310 | 12 | . |
| `Dmel_CG18815` | `NM_001274790.1` | 5 of 5 | `NT_037436.4` | + | 11629599-11630466 | 868 | 18 | 283 | . |
| `Dmel_CG10632` | `NM_168503.5` | 6 of 11 | `NT_037436.4` | - | 12541378-12544318 | 2,941 | 3 | 90 | . |
| `Dmel_CG44099` | `NM_001038935.3` | 14 of 16 | `NT_037436.4` | - | 15852698-15858100 | 5,403 | 51 | 3 | . |
| `Dmel_CG9674` | `NM_001259875.2` | 5 of 15 | `NT_037436.4` | - | 16794666-16794836 | 171 | 3 | 167 | . |
| `Dmel_CG17816` | `NM_001275421.1` | 6 of 14 | `NT_033777.3` | - | 7865762-7868368 | 2,607 | 4 | 61 | . |
| `Dmel_CG11963` | `NM_001316546.1` | 6 of 7 | `NT_033777.3` | + | 8941317-8941407 | 91 | 3 | 425 | . |
| `Dmel_CG46527` | `NM_001414137.1` | 3 of 7 | `NT_033777.3` | - | 16874315-16876574 | 2,260 | 20 | 6 | . |
| `Dmel_CG5930` | `NM_057647.4` | 2 of 6 | `NT_033777.3` | + | 27254729-27255015 | 287 | 201 | 9 | . |
| `Dmel_CG42314` | `NM_001201588.2` | 17 of 18 | `NC_004353.4` | - | 330340-337535 | 7,196 | 12 | 69 | . |
| `Dmel_CG40635` | `NM_001110696.2` | 1 of 1 | `NW_001846712.1` | - | 815-868 | 54 | 11 | 253 | . |

### 10.2 What the examples have in common

- **Short exons.** 84% of the `no_intron_at_gene` junctions, 67% of the `other_gap_at_gene`, 91% of the `no_row_at_gene`, and 38% of the `intron_elsewhere_in_gene` have an exon of fewer than 20 bases next to them. Among all junctions it is 0.43% (664 of 154,743). **[ran]**
- **The outcomes come in pairs at one short exon.** Example: `Dmel_CG4399`, transcript `NM_080125.5`. Its third exon has 7 bases. Junction 2 (intron of 75 bases) is `no_intron` with a gap of 2, and junction 3 (intron of 618 bases) is `intron_like` with a gap of 692. 75 + 618 is 693. **[ran]** So the aligner laid the 7 bases directly after the second exon, inside the first of the two introns, and spanned the rest of both introns with one gap. The first junction then shows no intron, and the second an intron at other coordinates. **[inferred]** `Dmel_CG32521` (exon of 5 bases, junctions 1 and 2) and `Dmel_CG34381` (exon of 15 bases, junctions 6 and 7) show the same pair in the tables above. **[ran]** Where the gap that spans both introns is not within 20% of the one annotated intron, the second junction is `other_gap_at_gene` instead. **[inferred]** from the rule in the docstring. Example: `Dmel_CG17835`, transcript `NM_165839.3`, junction 3, has a gap of 28,795 bases where its own intron has 1,134. The intron on the other side of its 6-base exon has 27,659 (transcript `NM_165838.3`, junction 1, which is `no_intron`).
- **`no_row_at_gene`:** 299 of the 327 have an exon under 20 bases next to them, and 16 more are the unmapped transfer RNA transcripts. **[ran]** The junction script writes no row for a junction next to an exon without enough aligned bases. **[read]** (its docstring.) So here the aligner left the short exon out. **[inferred]** The other 12 are in nine genes: `Dmel_CR32665` (2), `Dmel_CG32451` (2), `Dmel_CG46527` (2), `Dmel_CG32580`, `Dmel_CR46037` (`lncRNA:flam`), `Dmel_CG1548`, `Dmel_CR32865`, `Dmel_CG1783`, and `Dmel_CG17866`, with one each. Six of the 12 have an exon of 20 to 22 bases next to them, just over the line I drew at 20. **[ran]** I did not look further into them.
- **Not the cause:** very long introns (the medians of the four outcomes are 403 to 1,377 bases and the first quartiles 103 to 618), the mitochondrion (it has no junction in any of these outcomes), and `mod(mdg4)` (not in the junction table, section 7). **[ran]** The Y chromosome (`NC_024512.1`, 86 annotated junctions) has 2 `exact_after_shift`, 1 `intron_elsewhere_in_gene`, 2 `other_gap_at_gene`, and 1 `no_row_at_gene`. **[ran]**
- **`exact_after_shift`** (95 junctions, not an error): the aligner had placed the intron 1 to 10 transcript bases beside the junction, most often 1 base before it (33 rows), and the script moved it back. **[ran]**
- **`also_without_intron_at_gene`** is 13: junctions that are `exact` and have a row without the intron at the gene as well. **[ran]**

Nothing was changed to make any of these go away. **[ran]**

### 10.3 The candidates, `k11_w3`

#### Candidates, `k11_w3`

| | `ref` | `iso1` | `a4` | `a4old` |
|---|---:|---:|---:|---:|
| Records read by the junction script | 122,155 | 161,276 | 160,612 | 122,207 |
| Alignments covering no junction | 80,154 | 110,795 | 107,132 | 77,427 |
| Rows of the junction table | 166,472 | 177,167 | 182,649 | 170,400 |
| Rows in state `intron_like` | 161,915 | 169,538 | 172,609 | 162,052 |
| Rows in state `no_intron` | 2,558 | 4,294 | 4,388 | 4,104 |
| Rows in state `other_gap` | 1,999 | 3,335 | 5,652 | 4,244 |
| Rows in state `uninformative` | 0 | 0 | 0 | 0 |
| Junctions without a row | 321 | 368 | 444 | 517 |
| Junctions with a place without the intron | 1,268 | 1,285 | 1,351 | 1,339 |
| Places left out for the identity of a flank | 1,531 | 1,913 | 2,505 | 1,656 |
| **Candidate rows** | 2,345 | 4,294 | 4,388 | 4,104 |
| of them with a shifted gap | 0 | 0 | 0 | 0 |
| Junctions they belong to | 1,129 | 1,285 | 1,351 | 1,339 |
| Transcripts | 626 | 792 | 851 | 840 |
| Genes | 254 | 329 | 360 | 353 |
| **Stretches of the assembly** | 885 | 1,693 | 1,680 | 1,369 |
| Stretches, best alignment identity `0.99_and_above` | 57 | 325 | 350 | 267 |
| Stretches, best alignment identity `0.95_and_above` | 234 | 501 | 444 | 310 |
| Stretches, best alignment identity `0.90_and_above` | 150 | 215 | 214 | 139 |
| Stretches, best alignment identity `0.85_and_above` | 140 | 162 | 176 | 144 |
| Stretches, best alignment identity `0.80_and_above` | 120 | 307 | 306 | 310 |
| Stretches, best alignment identity `0.75_and_above` | 154 | 156 | 164 | 176 |
| Stretches, best alignment identity `under_0.75` | 30 | 27 | 26 | 23 |
| Stretches with 1 rows | 593 | 1,064 | 1,028 | 763 |
| Stretches with 2 rows | 83 | 221 | 237 | 175 |
| Stretches with 3 rows | 24 | 34 | 38 | 35 |
| Stretches with 4 rows | 70 | 165 | 164 | 172 |
| Stretches with 5 or more rows | 115 | 209 | 213 | 224 |
| Rows, weaker flank identity 0.6 to under 0.7 | 995 | 1,752 | 1,773 | 1,730 |
| Rows, weaker flank identity 0.7 to under 0.8 | 656 | 1,103 | 1,164 | 1,210 |
| Rows, weaker flank identity 0.8 to under 0.9 | 250 | 335 | 346 | 350 |
| Rows, weaker flank identity 0.9 to under 1.0 | 211 | 784 | 757 | 514 |
| Rows, weaker flank identity 1.0 | 233 | 320 | 348 | 300 |
| Rows in state `intron_like` that are not candidates (for `ref`: not at the annotated gene) | 7,446 | 169,538 | 172,609 | 162,052 |
| Rows in state `other_gap` that are not candidates (for `ref`: not at the annotated gene) | 1,753 | 3,335 | 5,652 | 4,244 |

- `ref`: rows without the intron that do not lie at the annotated gene. **[read]** (the summary script)
- `iso1`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)
- `a4`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)
- `a4old`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)

- For `ref`, a candidate is a row without the intron that does not lie at the annotated gene. For the other three, every row without the intron is one, so their counts include introns lost at the gene and the errors at short exons that the control shows on `ref`. **[read]** (the specification and the summary script.)
- The 213 rows without the intron at the annotated gene on `ref` (2,558 − 2,345) are not candidates there, but they do become places in step F. **[ran]**
- No candidate row has a shifted gap. **[ran]**
- The two HiFi assemblies have about 800 more stretches than Release 6, and the older A4 assembly about 480 more. The difference is in the gene groups of section 11.2, mostly the ribosomal RNA pseudogenes and the histone cluster. **[ran]**
- 40% to 42% of the candidate rows have a weaker flank with an identity of 0.6 to under 0.7, just above the threshold of 0.6. **[ran]**

## 11. Step F: places

### 11.1 Places, flanks, and sequences, `k11_w3`

#### Places, `k11_w3`

| | `ref` | `iso1` | `a4` | `a4old` |
|---|---:|---:|---:|---:|
| Places | 953 | 1,693 | 1,680 | 1,369 |
| `left_flank` is `contig_end` | 28 | 6 | 5 | 8 |
| `left_flank` is `gap` | 3 | 0 | 0 | 3 |
| `left_flank` is `ok` | 922 | 1,687 | 1,675 | 1,358 |
| `right_flank` is `contig_end` | 14 | 5 | 7 | 11 |
| `right_flank` is `gap` | 7 | 0 | 0 | 0 |
| `right_flank` is `ok` | 932 | 1,688 | 1,673 | 1,358 |
| Flanks written (records in `flanks.fa`) | 1,854 | 3,375 | 3,348 | 2,716 |
| Places with both flanks written | 902 | 1,682 | 1,668 | 1,347 |
| Length of a place, minimum / quartile 1 / median / quartile 3 / maximum | 44 / 325 / 465 / 760 / 20730 | 44 / 378 / 585 / 1586 / 25137 | 44 / 373.75 / 581 / 1448.75 / 28634 | 44 / 337 / 535 / 1236 / 25277 |
| Junctions of a place, minimum / quartile 1 / median / quartile 3 / maximum | 1 / 1 / 1 / 1 / 8 | 1 / 1 / 1 / 1 / 9 | 1 / 1 / 1 / 1 / 9 | 1 / 1 / 1 / 1 / 9 |

Places per sequence of `ref`, the ten with the most (75 of 1,870 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `NT_033777.3` | 32,079,331 | 215 | 6.7 |
| `NT_037436.4` | 28,110,227 | 178 | 6.3 |
| `NC_004354.4` | 23,542,271 | 152 | 6.5 |
| `NT_033779.5` | 23,513,712 | 146 | 6.2 |
| `NT_033778.4` | 25,286,936 | 145 | 5.7 |
| `NC_024512.1` | 3,667,352 | 31 | 8.5 |
| `NC_004353.4` | 1,348,131 | 8 | 5.9 |
| `NW_007931121.1` | 76,973 | 6 | 77.9 |
| `NW_007931076.1` | 76,224 | 3 | 39.4 |
| `NW_007931082.1` | 86,267 | 2 | 23.2 |
| everything else (1,860 sequences) | 5,938,578 | 67 | 11.3 |

Places per sequence of `iso1`, the ten with the most (64 of 211 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM090846.1` | 24,266,334 | 327 | 13.5 |
| `CM090845.1` | 27,447,821 | 245 | 8.9 |
| `CM090849.1` | 34,070,894 | 240 | 7.0 |
| `CM090848.1` | 28,948,966 | 190 | 6.6 |
| `CM090847.1` | 25,878,355 | 162 | 6.3 |
| `JBEUIO010000187.1` | 2,582,040 | 92 | 35.6 |
| `JBEUIO010000051.1` | 697,092 | 42 | 60.3 |
| `JBEUIO010000022.1` | 802,127 | 36 | 44.9 |
| `JBEUIO010000198.1` | 476,290 | 33 | 69.3 |
| `JBEUIO010000145.1` | 478,838 | 29 | 60.6 |
| everything else (201 sequences) | 22,908,383 | 297 | 13.0 |

Places per sequence of `a4`, the ten with the most (91 of 258 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM090840.1` | 24,085,515 | 340 | 14.1 |
| `CM090839.1` | 27,727,683 | 245 | 8.8 |
| `CM090843.1` | 34,418,861 | 244 | 7.1 |
| `CM090842.1` | 28,897,970 | 178 | 6.2 |
| `CM090841.1` | 25,269,289 | 163 | 6.5 |
| `JBEUIN010000017.1` | 452,650 | 32 | 70.7 |
| `JBEUIN010000015.1` | 465,067 | 30 | 64.5 |
| `JBEUIN010000010.1` | 1,093,549 | 25 | 22.9 |
| `JBEUIN010000024.1` | 313,807 | 24 | 76.5 |
| `JBEUIN010000008.1` | 1,393,433 | 23 | 16.5 |
| everything else (248 sequences) | 26,121,407 | 376 | 14.4 |

Places per sequence of `a4old`, the ten with the most (115 of 160 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM008269.1` | 23,785,505 | 230 | 9.7 |
| `CM008272.1` | 31,815,305 | 215 | 6.8 |
| `CM008271.1` | 29,305,389 | 175 | 6.0 |
| `CM008270.1` | 25,479,258 | 171 | 6.7 |
| `CM008268.1` | 23,611,144 | 164 | 6.9 |
| `NDWT01000073.1` | 75,848 | 28 | 369.2 |
| `NDWT01000123.1` | 67,079 | 23 | 342.9 |
| `NDWT01000126.1` | 61,680 | 22 | 356.7 |
| `NDWT01000125.1` | 46,251 | 19 | 410.8 |
| `NDWT01000124.1` | 36,220 | 16 | 441.7 |
| everything else (150 sequences) | 9,841,683 | 306 | 31.1 |

- Flanks not written are few: 52 of 1,906 on `ref` (42 at a contig end, 10 with a gap), and 11 to 22 on the others, with a gap only on `a4old` (3). **[ran]**
- On the two HiFi assemblies one chromosome arm has about twice the density of places of the others: `CM090846.1` with 13.5 per million bases and `CM090840.1` with 14.1. **[ran]** Both are chromosome arm 2L. **[read]** (the assembly reports.) The histone gene cluster lies on 2L, and the excess is of the size of the histone group of section 11.2. **[inferred]** On Release 6, 2L (`NT_033779.5`) has no such excess.
- Unplaced sequences hold many places for their length: 17 to 77 per million bases for the ones in the tables of the HiFi assemblies, and 343 to 442 for five short sequences of the older A4 assembly. **[ran]**
- Y-linked and unplaced sequences are not masked, as the specification says. On `ref`, the Y (`NC_024512.1`) holds 31 places. **[ran]**

### 11.2 A few genes hold most of the places

This table is not asked for by the specification. It explains most of sections 11 and 12.

#### The genes with the most places, `k11_w3`

A place that names several genes is counted for each of them. Symbol, description, and biotype are from the GTF. **[ran]** for the counting rule, **[read]** for the names

| Gene | Symbol | Description | Biotype | Annotated at | Places in `ref` | Places in `iso1` | Places in `a4` | Places in `a4old` |
|---|---|---|---|---|---:|---:|---:|---:|
| `Dmel_CR46482` | `lncRNA:CR46482` | long non-coding RNA:CR46482 | lncRNA | `NT_037436.4:27821333-27881412` | 276 | 350 | 346 | 293 |
| `Dmel_CR46037` | `lncRNA:flam` | flamenco | lncRNA | `NC_004354.4:21631891-21790731` | 217 | 299 | 317 | 211 |
| `Dmel_CR40596` | `28SrRNA-Psi:CR40596` | 28S ribosomal RNA pseudogene:CR40596 | rRNA_pseudogene | `NW_007931121.1:16936-22940` | 7 | 314 | 269 | 149 |
| `Dmel_CR45851` | `28SrRNA-Psi:CR45851` | 28S ribosomal RNA pseudogene:CR45851 | rRNA_pseudogene | `NW_007931121.1:35941-38740` | 9 | 205 | 206 | 113 |
| `Dmel_CG3379` | `His4r` | Histone H4 replacement | protein_coding | `NT_033777.3:14625755-14626614` | 23 | 111 | 111 | 120 |
| `Dmel_CG5825` | `His3.3A` | Histone H3.3A | protein_coding | `NT_033779.5:5055058-5056149` | 24 | 114 | 112 | 120 |
| `Dmel_CG8989` | `His3.3B` | Histone H3.3B | protein_coding | `NC_004354.4:9152523-9156669` | 24 | 114 | 112 | 120 |
| `Dmel_CG4147` | `Hsc70-3` | Heat shock protein 70 cognate 3 | protein_coding | `NC_004354.4:11801696-11807117` | 10 | 10 | 13 | 13 |
| `Dmel_CG7756` | `Hsc70-2` | Heat shock protein 70 cognate 2 | protein_coding | `NT_033777.3:13044759-13047388` | 10 | 10 | 13 | 13 |
| `Dmel_CG8937` | `Hsc70-1` | Heat shock protein 70 cognate 1 | protein_coding | `NT_037436.4:13974061-13977761` | 10 | 10 | 13 | 13 |
| `Dmel_CR46483` | `lncRNA:CR46483` | long non-coding RNA:CR46483 | lncRNA | `NT_037436.4:24957239-24975495` | 9 | 11 | 7 | 7 |
| `Dmel_CG18000` | `sw` | short wing | protein_coding | `NC_004354.4:20227961-20236382` | 8 | 7 | 6 | 6 |
| `Dmel_CG6593` | `Pp1alpha-96A` | Protein phosphatase 1alpha at 96A | protein_coding | `NT_033777.3:24518270-24522331` | 7 | 5 | 6 | 8 |
| `Dmel_CG9579` | `AnxB10` | Annexin B10 | protein_coding | `NC_004354.4:20171445-20173514` | 8 | 7 | 6 | 6 |
| `Dmel_CG1242` | `Hsp83` | Heat shock protein 83 | protein_coding | `NT_037436.4:3192969-3197059` | 5 | 6 | 6 | 0 |
| genes named by a place | | | | | 316 | 329 | 360 | 353 |
| of them with one place | | | | | 241 | 250 | 271 | 262 |
| with two to four | | | | | 55 | 58 | 70 | 74 |
| with five or more | | | | | 20 | 21 | 19 | 17 |

- `lncRNA:CR46482` and `lncRNA:flam` (flamenco) are long non-coding RNAs. flamenco is known as a locus full of transposable-element fragments. **[read]** (the GTF for the names; what flamenco is, from my general knowledge, not checked in this run.) Their spliced transcripts hold sequence that lies at hundreds of places in each assembly, with nothing between the two sides of a junction. **[ran]** Those places are copies of a transposable element and not copies of the gene. **[inferred]**
- `CR40596` and `CR45851` are 28S ribosomal RNA pseudogenes, annotated on the unplaced scaffold `NW_007931121.1`. They have 7 and 9 places on Release 6 and 205 to 314 on the HiFi assemblies. **[ran]** The HiFi assemblies hold much more of the ribosomal DNA. **[inferred]**
- `His3.3A`, `His3.3B`, and `His4r` are histone variant genes with introns. Each has 23 or 24 places on Release 6 and 111 to 120 on the other three. **[ran]** The example I looked at is a run of identical 500-base flanks about 5,000 bases apart on `NT_033779.5` near position 21,450,000. **[ran]** That is the tandem array of the histone genes, which have no introns: members of the same gene family, and not retrocopies. **[inferred]**
- `Hsc70-1`, `Hsc70-2`, and `Hsc70-3` have 10 to 13 places each, most of them shared between the three (12 to 15 places name one of them). **[ran]** The 12 places of Release 6, one by one, with the annotated genes they overlap:

#### The places of `ref` of the group `Hsc70-1`, `Hsc70-2`, `Hsc70-3`, and the annotated genes they overlap, `k11_w3`

Genes overlapped: every gene of the GTF whose span shares a base with the place, on either strand, with the number of exons of its transcripts. **[ran]**

| Place | Length | Genes of the member junctions | `at_annotated_locus` | Genes overlapped | State in `iso1` | State in `a4` | State in `a4old` |
|---|---:|---|---|---|---|---|---|
| `ref:NC_004354.4:11802922-11804430` | 1,509 | `Hsc70-2`, `Hsc70-5`, `Hsc70-1` | no | `Hsc70-3` (`Dmel_CG4147`, protein_coding, 2 to 3 exons) | `occupied` | `unknown` | `unknown` |
| `ref:NT_033777.3:11954521-11956294` | 1,774 | `Hsc70-3`, `Hsc70-2`, `Hsc70-1` | no | `Hsp70Aa` (`Dmel_CG31366`, protein_coding, 1 exon) | `unknown` | `unknown` | `unknown` |
| `ref:NT_033777.3:11958788-11960557` | 1,770 | `Hsc70-3`, `Hsc70-2`, `Hsc70-1` | no | `Hsp70Ab` (`Dmel_CG18743`, protein_coding, 1 exon) | `unknown` | `unknown` | `unknown` |
| `ref:NT_033777.3:12465973-12467558` | 1,586 | `Hsc70-3`, `Hsc70-2`, `Hsc70-1` | no | `Hsp70Ba` (`Dmel_CG31449`, protein_coding, 1 exon) | `unknown` | `unknown` | `unknown` |
| `ref:NT_033777.3:12502751-12504658` | 1,908 | `Hsc70-3`, `Hsc70-2`, `Hsc70-1` | no | `Hsp70Bbb` (`Dmel_CG5834`, protein_coding, 1 exon) | `unknown` | `unknown` | `unknown` |
| `ref:NT_033777.3:12506034-12507941` | 1,908 | `Hsc70-3`, `Hsc70-2`, `Hsc70-1` | no | `Hsp70Bb` (`Dmel_CG31359`, protein_coding, 1 exon) | `unknown` | `unknown` | `unknown` |
| `ref:NT_033777.3:12509317-12511086` | 1,770 | `Hsc70-3`, `Hsc70-2`, `Hsc70-1` | no | `Hsp70Bc` (`Dmel_CG6489`, protein_coding, 1 exon) | `unknown` | `unknown` | `unknown` |
| `ref:NT_033777.3:13044950-13045128` | 179 | `Hsc70-3` | no | `Hsc70-2` (`Dmel_CG7756`, protein_coding, 2 exons) | `occupied` | `occupied` | `occupied` |
| `ref:NT_033777.3:13045585-13047189` | 1,605 | `Hsc70-1` | no | `Hsc70-2` (`Dmel_CG7756`, protein_coding, 2 exons) | `occupied` | `unknown` | `unknown` |
| `ref:NT_033777.3:15244378-15246200` | 1,823 | `Hsc70-3`, `Hsc70-2`, `Hsc70-1` | no | `Hsc70-4` (`Dmel_CG4264`, protein_coding, 1 to 2 exons) | `occupied` | `occupied` | `occupied` |
| `ref:NT_033777.3:24055338-24057128` | 1,791 | `Hsc70-3`, `Hsc70-2`, `Hsc70-1` | no | `Hsp68` (`Dmel_CG5436`, protein_coding, 1 exon) | `occupied` | `occupied` | `occupied` |
| `ref:NT_037436.4:13974592-13974775` | 184 | `Hsc70-3`, `Hsc70-2` | no | `Hsc70-1` (`Dmel_CG8937`, protein_coding, 2 to 4 exons) | `occupied` | `occupied` | `occupied` |

Places by what they overlap: only genes whose transcripts all have one exon 7, a gene with a transcript of two or more exons 5. **[ran]**

- Read place by place: **[ran]** for what each place overlaps, **[inferred]** for what that means.
  - **Six places overlap `Hsp70Aa`, `Hsp70Ab`, `Hsp70Ba`, `Hsp70Bb`, `Hsp70Bbb`, and `Hsp70Bc`**, one each. Every transcript of these genes has one exon. Junctions of `Hsc70-1`, `Hsc70-2`, and `Hsc70-3` align to them without the intron. **[ran]** These six are intronless members of the same gene family. **[inferred]** All six are `unknown` in the other three assemblies. **[ran]**
  - **One place overlaps `Hsp68`**, also a gene with one exon, and is `occupied` in all three other assemblies. **[ran]**
  - **Five places overlap `Hsc70` genes that have introns themselves:** one at `Hsc70-3` (named by junctions of `Hsc70-1`, `Hsc70-2`, and `Hsc70-5`), two at `Hsc70-2` (one named by a junction of `Hsc70-3`, one by a junction of `Hsc70-1`), one at `Hsc70-4` (transcripts of one and two exons), and one at `Hsc70-1` (named by junctions of `Hsc70-2` and `Hsc70-3`). None lies at the annotated gene of its own junctions. **[ran]** Here a junction of one `Hsc70` gene aligns to another `Hsc70` gene that has no intron at that position. These are not intronless genes. They are other members of the family with a different exon structure. **[inferred]**
  - So none of the 12 is an unannotated copy, and the group is not simply "the intronless `Hsp70` genes", as the first version of this report said. **[ran]** I did not look at the sequences, and the other three assemblies have no annotation to repeat this with. **[ran]**

#### Places by gene group, per setting and assembly

A place belongs to the first group in this order that one of its genes is in. **[ran]** (the rule of `extra_tables.py`)

| Setting | Assembly | Places | `lncRNA:CR46482` | `lncRNA:flam` | 28S rRNA pseudogenes `CR40596`, `CR45851` | `His3.3A`, `His3.3B`, `His4r` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | all other genes |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `k15_w5` | `ref` | 552 | 189 | 98 | 14 | 0 | 12 | 239 |
| `k15_w5` | `iso1` | 1,210 | 359 | 286 | 296 | 0 | 12 | 257 |
| `k15_w5` | `a4` | 1,304 | 363 | 297 | 337 | 0 | 15 | 292 |
| `k15_w5` | `a4old` | 948 | 283 | 184 | 184 | 0 | 15 | 282 |
| `k13_w5` | `ref` | 793 | 242 | 184 | 14 | 47 | 12 | 294 |
| `k13_w5` | `iso1` | 1,573 | 337 | 292 | 401 | 224 | 12 | 307 |
| `k13_w5` | `a4` | 1,571 | 340 | 305 | 340 | 222 | 15 | 349 |
| `k13_w5` | `a4old` | 1,251 | 292 | 194 | 185 | 230 | 15 | 335 |
| `k11_w3` | `ref` | 953 | 276 | 217 | 14 | 47 | 12 | 387 |
| `k11_w3` | `iso1` | 1,693 | 350 | 299 | 401 | 225 | 12 | 406 |
| `k11_w3` | `a4` | 1,680 | 346 | 317 | 340 | 223 | 15 | 439 |
| `k11_w3` | `a4old` | 1,369 | 293 | 211 | 185 | 240 | 15 | 425 |

With `k11_w3`, the five groups hold 59% of the places of `ref` (566 of 953) and 69% to 76% on the other three. **[ran]**

## 12. Step G: what the other assemblies hold at each place

Everything here uses the places of `k11_w3`. The 16 alignments of the flanks took 61 seconds on 32 threads, and step G as a whole 132 seconds. **[ran]**

#### G1. States, one row per comparison

| Places of | Looked up in | Places | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` | Stated (first three) |
|---|---|---:|---:|---:|---:|---:|---:|---:|
| `ref` | `iso1` | 953 | 336 (35.2%) | 0 (0.0%) | 0 (0.0%) | 13 (1.3%) | 604 (63.3%) | 336 (35.2%) |
| `ref` | `a4` | 953 | 296 (31.0%) | 10 (1.0%) | 0 (0.0%) | 24 (2.5%) | 623 (65.3%) | 306 (32.1%) |
| `ref` | `a4old` | 953 | 299 (31.3%) | 10 (1.0%) | 0 (0.0%) | 17 (1.7%) | 627 (65.7%) | 309 (32.4%) |
| `iso1` | `ref` | 1,693 | 336 (19.8%) | 2 (0.1%) | 3 (0.1%) | 19 (1.1%) | 1,333 (78.7%) | 341 (20.1%) |
| `iso1` | `a4` | 1,693 | 306 (18.0%) | 12 (0.7%) | 0 (0.0%) | 25 (1.4%) | 1,350 (79.7%) | 318 (18.7%) |
| `iso1` | `a4old` | 1,693 | 300 (17.7%) | 12 (0.7%) | 0 (0.0%) | 27 (1.5%) | 1,354 (79.9%) | 312 (18.4%) |
| `a4` | `ref` | 1,680 | 293 (17.4%) | 8 (0.4%) | 31 (1.8%) | 35 (2.0%) | 1,313 (78.1%) | 332 (19.7%) |
| `a4` | `iso1` | 1,680 | 302 (17.9%) | 8 (0.4%) | 28 (1.6%) | 31 (1.8%) | 1,311 (78.0%) | 338 (20.1%) |
| `a4` | `a4old` | 1,680 | 373 (22.2%) | 0 (0.0%) | 0 (0.0%) | 9 (0.5%) | 1,298 (77.2%) | 373 (22.2%) |
| `a4old` | `ref` | 1,369 | 295 (21.5%) | 7 (0.5%) | 31 (2.2%) | 32 (2.3%) | 1,004 (73.3%) | 333 (24.3%) |
| `a4old` | `iso1` | 1,369 | 295 (21.5%) | 7 (0.5%) | 28 (2.0%) | 36 (2.6%) | 1,003 (73.2%) | 330 (24.1%) |
| `a4old` | `a4` | 1,369 | 373 (27.2%) | 0 (0.0%) | 0 (0.0%) | 10 (0.7%) | 986 (72.0%) | 373 (27.2%) |

#### G2. Reasons for `unresolved` and `unknown`, per comparison


`unknown` (columns: places of A looked up in B, written A→B) **[ran]**

| Reason | ref→iso1 | ref→a4 | ref→a4old | iso1→ref | iso1→a4 | iso1→a4old | a4→ref | a4→iso1 | a4→a4old | a4old→ref | a4old→iso1 | a4old→a4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `left_flank_not_unique_in_source` | 406 | 406 | 406 | 971 | 971 | 971 | 979 | 979 | 979 | 761 | 761 | 761 |
| `left_flank_not_placed_in_source` | 34 | 34 | 34 | 212 | 212 | 212 | 178 | 178 | 178 | 77 | 77 | 77 |
| `right_flank_not_unique_in_source` | 87 | 86 | 84 | 132 | 125 | 123 | 106 | 106 | 118 | 99 | 100 | 116 |
| `left_flank_not_placed` | 2 | 10 | 15 | 2 | 22 | 26 | 21 | 30 | 9 | 24 | 40 | 14 |
| `left_flank_at_contig_end` | 28 | 28 | 28 | 6 | 6 | 6 | 5 | 5 | 5 | 8 | 8 | 8 |
| `left_flank_not_unique` | 8 | 10 | 12 | 9 | 4 | 5 | 13 | 3 | 6 | 22 | 3 | 6 |
| `right_flank_not_placed_in_source` | 24 | 24 | 24 | 0 | 0 | 0 | 0 | 0 | 2 | 0 | 0 | 1 |
| `right_flank_not_placed` | 0 | 8 | 8 | 0 | 8 | 8 | 9 | 9 | 0 | 9 | 10 | 0 |
| `right_flank_not_unique` | 9 | 11 | 12 | 0 | 2 | 3 | 1 | 1 | 1 | 1 | 1 | 0 |
| `left_flank_with_gap` | 3 | 3 | 3 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 3 | 3 |
| `right_flank_at_contig_end` | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `right_flank_with_gap` | 1 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `gap_between_flanks` | 0 | 0 | 0 | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| all | 604 | 623 | 627 | 1,333 | 1,350 | 1,354 | 1,313 | 1,311 | 1,298 | 1,004 | 1,003 | 986 |

`unresolved` (columns: places of A looked up in B, written A→B) **[ran]**

| Reason | ref→iso1 | ref→a4 | ref→a4old | iso1→ref | iso1→a4 | iso1→a4old | a4→ref | a4→iso1 | a4→a4old | a4old→ref | a4old→iso1 | a4old→a4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `sequence_in_other_without_junction_rows` | 11 | 17 | 10 | 17 | 18 | 20 | 28 | 23 | 8 | 25 | 28 | 8 |
| `junctions_in_other_and_size_differs` | 0 | 4 | 4 | 0 | 4 | 4 | 3 | 4 | 0 | 3 | 4 | 1 |
| `junctions_with_and_without_introns_in_other` | 2 | 1 | 1 | 2 | 0 | 0 | 4 | 4 | 1 | 4 | 4 | 1 |
| `place_in_other_at_empty_site` | 0 | 1 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| `not_the_source_with_one_stretch_left_out` | 0 | 1 | 1 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| `size_differs` | 0 | 0 | 0 | 0 | 1 | 1 | 0 | 0 | 0 | 0 | 0 | 0 |
| all | 13 | 24 | 17 | 19 | 25 | 27 | 35 | 31 | 9 | 32 | 36 | 10 |

`unknown`, with `left` and `right` taken together **[ran]**

| Reason | ref→iso1 | ref→a4 | ref→a4old | iso1→ref | iso1→a4 | iso1→a4old | a4→ref | a4→iso1 | a4→a4old | a4old→ref | a4old→iso1 | a4old→a4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `flank_not_unique_in_source` | 493 | 492 | 490 | 1,103 | 1,096 | 1,094 | 1,085 | 1,085 | 1,097 | 860 | 861 | 877 |
| `flank_not_placed_in_source` | 58 | 58 | 58 | 212 | 212 | 212 | 178 | 178 | 180 | 77 | 77 | 78 |
| `flank_not_placed` | 2 | 18 | 23 | 2 | 30 | 34 | 30 | 39 | 9 | 33 | 50 | 14 |
| `flank_at_contig_end` | 30 | 30 | 28 | 6 | 6 | 6 | 5 | 5 | 5 | 8 | 8 | 8 |
| `flank_not_unique` | 17 | 21 | 24 | 9 | 6 | 8 | 14 | 4 | 7 | 23 | 4 | 6 |
| `flank_with_gap` | 4 | 4 | 4 | 0 | 0 | 0 | 0 | 0 | 0 | 3 | 3 | 3 |
| `gap_between_flanks` | 0 | 0 | 0 | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |

**This is the answer to question 4.**

- 63% to 80% of the places are `unknown`. **[ran]**
- The reason is in the place's own assembly in nearly every case: `flank_not_unique_in_source` (490 to 1,103 places) and `flank_not_placed_in_source` (58 to 212). A flank at a contig end or with a gap is rare (5 to 34 places). **[ran]**
- The second assembly adds little: `flank_not_placed` 2 to 50 places, and `flank_not_unique` 4 to 24. **[ran]**
- `unresolved` is 0.5% to 2.6%. The most common reason is `sequence_in_other_without_junction_rows` (8 to 28 places). The reason for a tandem copy, `the_place_or_the_same_sequence_beside_it`, does not occur once. **[ran]** Tandem arrays such as the histone cluster end as `unknown` before that rule is reached, since their flanks are not unique. **[inferred]**
- `left` reasons outnumber `right` ones because the script names the first problem it finds. **[read]** (the docstring.)

The same states by gene group (not asked for by the specification):

#### States by gene group, per comparison (`k11_w3`)

| Places of | Looked up in | Gene group | Places | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` |
|---|---|---|---:|---:|---:|---:|---:|---:|
| `ref` | `iso1` | `lncRNA:CR46482` | 276 | 18 | 0 | 0 | 0 | 258 |
| `ref` | `iso1` | `lncRNA:flam` | 217 | 4 | 0 | 0 | 0 | 213 |
| `ref` | `iso1` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 14 | 0 | 0 | 0 | 0 | 14 |
| `ref` | `iso1` | `His3.3A`, `His3.3B`, `His4r` | 47 | 0 | 0 | 0 | 0 | 47 |
| `ref` | `iso1` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 12 | 6 | 0 | 0 | 0 | 6 |
| `ref` | `iso1` | all other genes | 387 | 308 | 0 | 0 | 13 | 66 |
| `ref` | `a4` | `lncRNA:CR46482` | 276 | 2 | 10 | 0 | 3 | 261 |
| `ref` | `a4` | `lncRNA:flam` | 217 | 3 | 0 | 0 | 0 | 214 |
| `ref` | `a4` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 14 | 0 | 0 | 0 | 0 | 14 |
| `ref` | `a4` | `His3.3A`, `His3.3B`, `His4r` | 47 | 0 | 0 | 0 | 0 | 47 |
| `ref` | `a4` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 12 | 4 | 0 | 0 | 0 | 8 |
| `ref` | `a4` | all other genes | 387 | 287 | 0 | 0 | 21 | 79 |
| `ref` | `a4old` | `lncRNA:CR46482` | 276 | 2 | 10 | 0 | 3 | 261 |
| `ref` | `a4old` | `lncRNA:flam` | 217 | 3 | 0 | 0 | 0 | 214 |
| `ref` | `a4old` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 14 | 0 | 0 | 0 | 0 | 14 |
| `ref` | `a4old` | `His3.3A`, `His3.3B`, `His4r` | 47 | 0 | 0 | 0 | 0 | 47 |
| `ref` | `a4old` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 12 | 4 | 0 | 0 | 0 | 8 |
| `ref` | `a4old` | all other genes | 387 | 290 | 0 | 0 | 14 | 83 |
| `iso1` | `ref` | `lncRNA:CR46482` | 350 | 18 | 2 | 0 | 1 | 329 |
| `iso1` | `ref` | `lncRNA:flam` | 299 | 4 | 0 | 0 | 0 | 295 |
| `iso1` | `ref` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 401 | 0 | 0 | 0 | 0 | 401 |
| `iso1` | `ref` | `His3.3A`, `His3.3B`, `His4r` | 225 | 0 | 0 | 0 | 0 | 225 |
| `iso1` | `ref` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 12 | 6 | 0 | 0 | 0 | 6 |
| `iso1` | `ref` | all other genes | 406 | 308 | 0 | 3 | 18 | 77 |
| `iso1` | `a4` | `lncRNA:CR46482` | 350 | 3 | 12 | 0 | 4 | 331 |
| `iso1` | `a4` | `lncRNA:flam` | 299 | 3 | 0 | 0 | 0 | 296 |
| `iso1` | `a4` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 401 | 0 | 0 | 0 | 0 | 401 |
| `iso1` | `a4` | `His3.3A`, `His3.3B`, `His4r` | 225 | 0 | 0 | 0 | 0 | 225 |
| `iso1` | `a4` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 12 | 4 | 0 | 0 | 0 | 8 |
| `iso1` | `a4` | all other genes | 406 | 296 | 0 | 0 | 21 | 89 |
| `iso1` | `a4old` | `lncRNA:CR46482` | 350 | 3 | 12 | 0 | 4 | 331 |
| `iso1` | `a4old` | `lncRNA:flam` | 299 | 3 | 0 | 0 | 0 | 296 |
| `iso1` | `a4old` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 401 | 0 | 0 | 0 | 0 | 401 |
| `iso1` | `a4old` | `His3.3A`, `His3.3B`, `His4r` | 225 | 0 | 0 | 0 | 0 | 225 |
| `iso1` | `a4old` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 12 | 4 | 0 | 0 | 0 | 8 |
| `iso1` | `a4old` | all other genes | 406 | 290 | 0 | 0 | 23 | 93 |
| `a4` | `ref` | `lncRNA:CR46482` | 346 | 2 | 8 | 0 | 1 | 335 |
| `a4` | `ref` | `lncRNA:flam` | 317 | 3 | 0 | 0 | 0 | 314 |
| `a4` | `ref` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 340 | 0 | 0 | 0 | 0 | 340 |
| `a4` | `ref` | `His3.3A`, `His3.3B`, `His4r` | 223 | 0 | 0 | 0 | 0 | 223 |
| `a4` | `ref` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 15 | 3 | 0 | 0 | 0 | 12 |
| `a4` | `ref` | all other genes | 439 | 285 | 0 | 31 | 34 | 89 |
| `a4` | `iso1` | `lncRNA:CR46482` | 346 | 3 | 8 | 0 | 1 | 334 |
| `a4` | `iso1` | `lncRNA:flam` | 317 | 3 | 0 | 0 | 0 | 314 |
| `a4` | `iso1` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 340 | 0 | 0 | 0 | 0 | 340 |
| `a4` | `iso1` | `His3.3A`, `His3.3B`, `His4r` | 223 | 0 | 0 | 0 | 0 | 223 |
| `a4` | `iso1` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 15 | 3 | 0 | 0 | 0 | 12 |
| `a4` | `iso1` | all other genes | 439 | 293 | 0 | 28 | 30 | 88 |
| `a4` | `a4old` | `lncRNA:CR46482` | 346 | 13 | 0 | 0 | 1 | 332 |
| `a4` | `a4old` | `lncRNA:flam` | 317 | 4 | 0 | 0 | 0 | 313 |
| `a4` | `a4old` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 340 | 0 | 0 | 0 | 0 | 340 |
| `a4` | `a4old` | `His3.3A`, `His3.3B`, `His4r` | 223 | 0 | 0 | 0 | 0 | 223 |
| `a4` | `a4old` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 15 | 5 | 0 | 0 | 0 | 10 |
| `a4` | `a4old` | all other genes | 439 | 351 | 0 | 0 | 8 | 80 |
| `a4old` | `ref` | `lncRNA:CR46482` | 293 | 2 | 7 | 0 | 1 | 283 |
| `a4old` | `ref` | `lncRNA:flam` | 211 | 3 | 0 | 0 | 0 | 208 |
| `a4old` | `ref` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 185 | 0 | 0 | 0 | 0 | 185 |
| `a4old` | `ref` | `His3.3A`, `His3.3B`, `His4r` | 240 | 0 | 0 | 0 | 0 | 240 |
| `a4old` | `ref` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 15 | 3 | 0 | 0 | 0 | 12 |
| `a4old` | `ref` | all other genes | 425 | 287 | 0 | 31 | 31 | 76 |
| `a4old` | `iso1` | `lncRNA:CR46482` | 293 | 3 | 7 | 0 | 1 | 282 |
| `a4old` | `iso1` | `lncRNA:flam` | 211 | 3 | 0 | 0 | 0 | 208 |
| `a4old` | `iso1` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 185 | 0 | 0 | 0 | 0 | 185 |
| `a4old` | `iso1` | `His3.3A`, `His3.3B`, `His4r` | 240 | 0 | 0 | 0 | 0 | 240 |
| `a4old` | `iso1` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 15 | 3 | 0 | 0 | 0 | 12 |
| `a4old` | `iso1` | all other genes | 425 | 286 | 0 | 28 | 35 | 76 |
| `a4old` | `a4` | `lncRNA:CR46482` | 293 | 13 | 0 | 0 | 0 | 280 |
| `a4old` | `a4` | `lncRNA:flam` | 211 | 4 | 0 | 0 | 0 | 207 |
| `a4old` | `a4` | 28S rRNA pseudogenes `CR40596`, `CR45851` | 185 | 0 | 0 | 0 | 0 | 185 |
| `a4old` | `a4` | `His3.3A`, `His3.3B`, `His4r` | 240 | 0 | 0 | 0 | 0 | 240 |
| `a4old` | `a4` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | 15 | 5 | 0 | 0 | 0 | 10 |
| `a4old` | `a4` | all other genes | 425 | 351 | 0 | 0 | 10 | 64 |

#### Reasons for `unknown`, places of all other genes only (`k11_w3`)

| Reason (`left` and `right` together) | ref→iso1 | ref→a4 | ref→a4old | iso1→ref | iso1→a4 | iso1→a4old | a4→ref | a4→iso1 | a4→a4old | a4old→ref | a4old→iso1 | a4old→a4 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `flank_not_unique_in_source` | 62 | 62 | 62 | 76 | 76 | 75 | 76 | 76 | 76 | 64 | 64 | 64 |
| `flank_not_placed` | 1 | 12 | 14 | 0 | 11 | 14 | 12 | 12 | 1 | 12 | 12 | 0 |
| `flank_not_unique` | 1 | 3 | 5 | 0 | 2 | 4 | 0 | 0 | 3 | 0 | 0 | 0 |
| `flank_at_contig_end` | 2 | 2 | 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| `gap_between_flanks` | 0 | 0 | 0 | 1 | 0 | 0 | 1 | 0 | 0 | 0 | 0 | 0 |
| all | 66 | 79 | 83 | 77 | 89 | 93 | 89 | 88 | 80 | 76 | 76 | 64 |

- For the places of all other genes, 71% to 83% get a stated answer and 15% to 23% are `unknown`, again mostly for a flank that is not unique in its own assembly (62 to 76 places). **[ran]**
- The five groups are `unknown` almost entirely: for example 1,256 of the 1,287 places of `iso1` in these groups, looked up in `ref`. **[ran]**
- Flanks that are not placed in their own assembly are nearly all from the ribosomal RNA pseudogenes: of the 212 such places of `iso1`, 203 name `CR40596` or `CR45851`. **[ran]** I did not find out why a flank cut from an assembly is not placed there. One possibility is that minimap2 leaves out seeds that occur very often. **[proposed]** to check.

### 12.1 The two ISO1 assemblies against each other (G3)

#### G3. The two ISO1 assemblies against each other


`ref.at_iso1`: 953 places; `occupied` 336, `empty` 0, `with_introns` 0, `unresolved` 13, `unknown` 604. **[ran]**

`ref.at_iso1`, `empty`: 0 places. **[ran]**

`ref.at_iso1`, `with_introns`: 0 places. **[ran]**

`iso1.at_ref`: 1,693 places; `occupied` 336, `empty` 2, `with_introns` 3, `unresolved` 19, `unknown` 1,333. **[ran]**

`iso1.at_ref`, `empty`: 2 places **[ran]**

| `place_id` | `assembly` | `contig` | `start` | `end` | `length` | `gene_ids` | `members` | `junctions` | `introns` | `junctions_with_introns_in_alignment` | `at_annotated_locus` | `state` | `reason` | `other_contig` | `other_start` | `other_end` | `other_strand` | `source_span` | `other_span` | `size_fits` | `shared_sequence` | `shared_without_overhang` | `one_stretch_left_out` | `left_out_in_source` | `left_out_could_start` | `other_junctions_without_intron` | `other_junctions_with_intron` | `other_places` | `at_annotated_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| iso1:CM090847.1:13798917-13799334 | iso1 | CM090847.1 | 13798917 | 13799334 | 418 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_033778.4 | 13279893 | 13280177 | + | 718 | 285 | empty | 0.00 | 0.00 | 1.00 | 13798908-13799340 | 13798899-13798929 | 0 | 0 | . | no |
| iso1:CM090849.1:33997264-33997670 | iso1 | CM090849.1 | 33997264 | 33997670 | 407 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_033777.3 | 32014770 | 32015043 | + | 707 | 274 | empty | 0.00 | 0.00 | 1.00 | 33997256-33997688 | 33997244-33997268 | 0 | 0 | . | no |

`iso1.at_ref`, `with_introns`: 3 places **[ran]**

| `place_id` | `assembly` | `contig` | `start` | `end` | `length` | `gene_ids` | `members` | `junctions` | `introns` | `junctions_with_introns_in_alignment` | `at_annotated_locus` | `state` | `reason` | `other_contig` | `other_start` | `other_end` | `other_strand` | `source_span` | `other_span` | `size_fits` | `shared_sequence` | `shared_without_overhang` | `one_stretch_left_out` | `left_out_in_source` | `left_out_could_start` | `other_junctions_without_intron` | `other_junctions_with_intron` | `other_places` | `at_annotated_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| iso1:CM090845.1:1025103-1027628 | iso1 | CM090845.1 | 1025103 | 1027628 | 2526 | Dmel_CG3019 | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057... | 1 | 7579 | 8 | . | with_introns | . | NC_004354.4 | 1033166 | 1043571 | + | 2826 | 10406 | with_introns | 1.00 | 1.00 | . | . | . | 0 | 6 | . | yes |
| iso1:CM090847.1:8098873-8099836 | iso1 | CM090847.1 | 8098873 | 8099836 | 964 | Dmel_CG1358 | NM_136457.6:1 | 1 | 5150 | 9 | . | with_introns | . | NT_033778.4 | 7608272 | 7614685 | + | 1264 | 6414 | with_introns | 1.00 | 1.00 | . | . | . | 0 | 1 | . | no |
| iso1:CM090848.1:21336397-21338635 | iso1 | CM090848.1 | 21336397 | 21338635 | 2239 | Dmel_CG32443 | NM_079475.3:2 | 1 | 9107 | 1 | . | with_introns | . | NT_037436.4 | 21305988 | 21317632 | + | 2539 | 11645 | with_introns | 1.00 | 1.00 | . | . | . | 0 | 1 | ref:NT_037436.4:21306200-21306898;ref:NT_037436.4:2131472... | yes |

- No place of Release 6 is `empty` or `with_introns` in the newer ISO1 assembly. **[ran]**
- Two places of the newer assembly are `empty` in Release 6. Both name `lncRNA:CR46482` and are 407 and 418 bases long. **[ran]** They look like two insertions of a transposable element that Release 6 lacks. **[inferred]**
- Three places of the newer assembly are `with_introns` in Release 6: `Dmel_CG3019`, `Dmel_CG1358`, and `Dmel_CG32443`, with annotated introns of 7,579, 5,150, and 9,107 bases. **[ran]** See section 12.3 for what such places probably are.
- Whether each is an assembly difference, a difference between two stocks, or an error of the scripts, this run cannot tell, as the specification says. **[read]**

### 12.2 Places of `a4` in the two ISO1 assemblies (G4 and G5)

#### G4. Places of `a4`: state in `ref` against state in `iso1`

| State in `ref` ↓ / in `iso1` → | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` | all |
|---|---:|---:|---:|---:|---:|---:|
| `occupied` | 292 | 0 | 0 | 1 | 0 | 293 |
| `empty` | 0 | 8 | 0 | 0 | 0 | 8 |
| `with_introns` | 3 | 0 | 28 | 0 | 0 | 31 |
| `unresolved` | 5 | 0 | 0 | 30 | 0 | 35 |
| `unknown` | 2 | 0 | 0 | 0 | 1,311 | 1,313 |
| all | 302 | 8 | 28 | 31 | 1,311 | 1,680 |

`empty` in both: 8 places. **[ran]**

#### G5. `at_annotated_gene`, for the comparisons with `ref` as the other assembly

| Places of | State in `ref` | `yes` | `no` | `.` |
|---|---|---:|---:|---:|
| `iso1` | `occupied` | 0 | 336 | 0 |
| `iso1` | `empty` | 0 | 2 | 0 |
| `iso1` | `with_introns` | 2 | 1 | 0 |
| `iso1` | `unresolved` | 2 | 17 | 0 |
| `iso1` | `unknown` | 0 | 1 | 1,332 |
| `a4` | `occupied` | 0 | 293 | 0 |
| `a4` | `empty` | 0 | 8 | 0 |
| `a4` | `with_introns` | 29 | 2 | 0 |
| `a4` | `unresolved` | 4 | 31 | 0 |
| `a4` | `unknown` | 0 | 1 | 1,312 |
| `a4old` | `occupied` | 0 | 295 | 0 |
| `a4old` | `empty` | 0 | 7 | 0 |
| `a4old` | `with_introns` | 29 | 2 | 0 |
| `a4old` | `unresolved` | 4 | 28 | 0 |
| `a4old` | `unknown` | 0 | 0 | 1,004 |

- **8 places are `empty` in both ISO1 assemblies.** They are candidates for copies that A4 has and ISO1 lacks. All 8 name `lncRNA:CR46482` and are 407 to 448 bases long. **[ran]** They look like insertions of one family of transposable element, and none is a candidate retrocopy of a protein-coding gene. **[inferred]**
- The two ISO1 assemblies agree on 328 of the 331 places that both state. The 3 that differ are `with_introns` in `ref` and `occupied` in `iso1`. **[ran]** They are the three places of section 12.1 seen from A4. **[inferred]** from the gene of the first (`Dmel_CG3019`) and the counts.
- `at_annotated_gene`: of the 31 places of `a4` that are `with_introns` in `ref`, 29 are `yes`. **[ran]**

### 12.3 The `with_introns` places and the `empty` places (not asked for by the specification)

#### Places of `a4` that `ref` holds with introns (`a4.at_ref`, state `with_introns`), `k11_w3`

| Place | Gene | Symbol | Members | Length of the place | Annotated introns of its junctions (bases) | Junctions with introns in the alignment | `at_annotated_gene` | State in `iso1` | State in `a4old` |
|---|---|---|---|---:|---:|---:|---|---|---|
| `a4:CM090839.1:916271-918794` | `Dmel_CG3019` | `su(w[a])` | `NM_001258528.2:1;NM_001258529.2:1;NM_...` | 2,524 | 7,579 | 8 | yes | `occupied` | `occupied` |
| `a4:CM090839.1:1602826-1604348` | `Dmel_CG14808` | `Scgdelta` | `NM_001169168.2:6;NM_001169169.2:6` | 1,523 | 9,110 | 5 | yes | `with_introns` | `occupied` |
| `a4:CM090839.1:10110537-10112346` | `Dmel_CG42275` | `alpha-Man-Ia` | `NM_078550.4:6;NM_167223.3:7` | 1,810 | 9,097 | 6 | yes | `with_introns` | `occupied` |
| `a4:CM090839.1:10185271-10186351` | `Dmel_CG2221` | `l(1)G0289` | `NM_001316627.1:7` | 1,081 | 7,512 | 6 | yes | `with_introns` | `occupied` |
| `a4:CM090839.1:15066577-15067564` | `Dmel_CG32594` | `be` | `NM_132762.4:6;NM_167424.2:6` | 988 | 7,475 | 5 | yes | `with_introns` | `occupied` |
| `a4:CM090839.1:17281263-17283059` | `Dmel_CG5055` | `baz` | `NM_001347807.1:7` | 1,797 | 5,033 | 5 | yes | `with_introns` | `occupied` |
| `a4:CM090839.1:19255525-19256320` | `Dmel_CG42274` | `RhoGAP18B` | `NM_133124.4:7` | 796 | 6,867 | 6 | yes | `with_introns` | `unknown` |
| `a4:CM090840.1:387928-390832` | `Dmel_CG4574` | `Plc21C` | `NM_205884.3:17` | 2,905 | 7,447 | 16 | yes | `with_introns` | `occupied` |
| `a4:CM090840.1:6480178-6480476` | `Dmel_CG9527` | `Acox3` | `NM_001298742.1:9` | 299 | 18,207 | 8 | yes | `with_introns` | `occupied` |
| `a4:CM090840.1:10909572-10909903` | `Dmel_CR43807` | `lncRNA:CR43807` | `NR_073756.1:1` | 332 | 1,560 | 1 | yes | `with_introns` | `occupied` |
| `a4:CM090840.1:20684756-20687131` | `Dmel_CG2637` | `Fs(2)Ket` | `NM_001259179.2:7` | 2,376 | 7,821 | 7 | no | `with_introns` | `occupied` |
| `a4:CM090841.1:7527852-7527972` | `Dmel_CG1358` | `HisT` | `NM_136457.6:1` | 121 | 5,150 | 9 | no | `occupied` | `occupied` |
| `a4:CM090841.1:12689644-12691436` | `Dmel_CR45137` | `asRNA:CR45137` | `NR_124529.1:1` | 1,793 | 8,305 | 4 | yes | `with_introns` | `occupied` |
| `a4:CM090841.1:14420709-14423548` | `Dmel_CG10110` | `Cpsf160` | `NM_206111.3:4` | 2,840 | 1,113 | 3 | yes | `with_introns` | `occupied` |
| `a4:CM090841.1:23505360-23505952` | `Dmel_CG17632` | `bw` | `NM_001299840.1:3;NM_079100.3:3` | 593 | 7,522 | 7 | yes | `with_introns` | `occupied` |
| `a4:CM090841.1:24144034-24146054` | `Dmel_CG3333` | `Nop60B` | `NM_001014547.4:6;NM_001169815.3:6;NM_...` | 2,021 | 7,431 | 11 | yes | `with_introns` | `occupied` |
| `a4:CM090841.1:24704860-24705494` | `Dmel_CG3894` | `CG3894` | `NM_138119.7:1` | 635 | 1,923 | 2 | yes | `with_introns` | `occupied` |
| `a4:CM090842.1:7876088-7877159` | `Dmel_CG8110` | `syd` | `NM_001300046.1:13` | 1,072 | 9,118 | 12 | yes | `with_introns` | `occupied` |
| `a4:CM090842.1:9022586-9023140` | `Dmel_CG4821` | `teq` | `NM_001169922.3:6;NM_140031.3:6` | 555 | 7,507 | 17 | yes | `with_introns` | `occupied` |
| `a4:CM090842.1:9077364-9078162` | `Dmel_CG4760` | `bol` | `NM_168320.2:1` | 799 | 3,708 | 6 | yes | `with_introns` | `occupied` |
| `a4:CM090842.1:11519850-11520591` | `Dmel_CG33267` | `CG33267` | `NM_206324.4:1` | 742 | 7,572 | 0 | yes | `with_introns` | `occupied` |
| `a4:CM090842.1:13530541-13538881` | `Dmel_CG43744` | `bru3` | `NM_001202166.4:12` | 8,341 | 7,743 | 11 | yes | `with_introns` | `occupied` |
| `a4:CM090842.1:16946103-16946390` | `Dmel_CG13027` | `Obp73a` | `NM_001347747.1:3` | 288 | 9,100 | 2 | yes | `with_introns` | `occupied` |
| `a4:CM090842.1:21258024-21260262` | `Dmel_CG32443` | `Pc` | `NM_079475.3:2` | 2,239 | 9,107 | 1 | yes | `occupied` | `occupied` |
| `a4:CM090842.1:22794779-22795356` | `Dmel_CG33170` | `CG33170` | `NM_176391.4:3` | 578 | 1,081 | 2 | yes | `with_introns` | `occupied` |
| `a4:CM090843.1:10162231-10162765` | `Dmel_CG7900` | `CG7900` | `NM_001104237.2:4` | 535 | 3,032 | 2 | yes | `with_introns` | `occupied` |
| `a4:CM090843.1:12264529-12265642` | `Dmel_CG6284` | `Sirt6` | `NM_141733.3:1` | 1,114 | 5,387 | 0 | yes | `with_introns` | `occupied` |
| `a4:CM090843.1:23938387-23939505` | `Dmel_CG42335` | `CG42335` | `NM_169967.3:5` | 1,119 | 7,339 | 5 | yes | `with_introns` | `occupied` |
| `a4:CM090843.1:26042045-26044412` | `Dmel_CG34355` | `CG34355` | `NM_001104419.6:13;NM_001260340.3:14;N...` | 2,368 | 7,614 | 12 | yes | `with_introns` | `occupied` |
| `a4:CM090843.1:28070532-28072051` | `Dmel_CG5878` | `alpha4GT2` | `NM_143177.4:1` | 1,520 | 9,129 | 0 | yes | `with_introns` | `occupied` |
| `a4:CM090843.1:31894542-31894832` | `Dmel_CG1969` | `Gnpnat` | `NM_001276150.1:1` | 291 | 1,414 | 4 | yes | `with_introns` | `occupied` |

Annotated intron lengths, sorted: 1,081, 1,113, 1,414, 1,560, 1,923, 3,032, 3,708, 5,033, 5,150, 5,387, 6,867, 7,339, 7,431, 7,447, 7,475, 7,507, 7,512, 7,522, 7,572, 7,579, 7,614, 7,743, 7,821, 8,305, 9,097, 9,100, 9,107, 9,110, 9,118, 9,129, 18,207. **[ran]**

Of the 31: 3 are 5,000 to 5,499 bases, 12 are 7,300 to 7,899, and 6 are 9,000 to 9,199. **[ran]**

#### All `empty` places, every comparison, `k11_w3`

| Places of | Looked up in | `empty` places | Genes | Length of the place, minimum to maximum | `one_stretch_left_out`, minimum |
|---|---|---:|---|---:|---:|
| `ref` | `iso1` | 0 | | | |
| `ref` | `a4` | 10 | `lncRNA:CR46482` 10 | 397 to 476 | 0.90 |
| `ref` | `a4old` | 10 | `lncRNA:CR46482` 10 | 397 to 476 | 0.90 |
| `iso1` | `ref` | 2 | `lncRNA:CR46482` 2 | 407 to 418 | 1.00 |
| `iso1` | `a4` | 12 | `lncRNA:CR46482` 12 | 263 to 477 | 0.90 |
| `iso1` | `a4old` | 12 | `lncRNA:CR46482` 12 | 263 to 477 | 0.90 |
| `a4` | `ref` | 8 | `lncRNA:CR46482` 8 | 407 to 448 | 0.95 |
| `a4` | `iso1` | 8 | `lncRNA:CR46482` 8 | 407 to 448 | 0.95 |
| `a4` | `a4old` | 0 | | | |
| `a4old` | `ref` | 7 | `lncRNA:CR46482` 7 | 387 to 441 | 0.95 |
| `a4old` | `iso1` | 7 | `lncRNA:CR46482` 7 | 387 to 441 | 0.95 |
| `a4old` | `a4` | 0 | | | |

- 21 of the 31 annotated introns have one of three lengths: about 5,100, about 7,500, or about 9,100 bases. None of the 31 places has an exon under 20 bases at a member junction. **[ran]**
- Introns of the same few lengths in unrelated genes suggest that the "intron" is a transposable element that sits in an exon in ISO1, annotated as an intron of the reference strain. A4 lacks the insertion, so its two exon parts lie side by side. **[inferred]** I did not check the sequence of these introns. **[proposed]**: align them to each other or to a transposable-element library.
- If that is right, these places are neither intron losses in A4 nor differences between annotation and assembly in the usual sense. They are insertions in the reference strain. **[inferred]**
- 27 of the 28 that are `with_introns` in both ISO1 assemblies are `occupied` in the older A4 assembly (section 13). **[ran]**
- Every `empty` place of the run, in every comparison, names `lncRNA:CR46482`. **[ran]**

### 12.4 Twenty rows of each state from `a4.at_ref.alleles.tsv` (G6)

#### G6. Twenty rows of each state from `a4.at_ref.alleles.tsv`, in the order of the file


`occupied` (293 places) **[ran]**

| `place_id` | `assembly` | `contig` | `start` | `end` | `length` | `gene_ids` | `members` | `junctions` | `introns` | `junctions_with_introns_in_alignment` | `at_annotated_locus` | `state` | `reason` | `other_contig` | `other_start` | `other_end` | `other_strand` | `source_span` | `other_span` | `size_fits` | `shared_sequence` | `shared_without_overhang` | `one_stretch_left_out` | `left_out_in_source` | `left_out_could_start` | `other_junctions_without_intron` | `other_junctions_with_intron` | `other_places` | `at_annotated_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:1025487-1026066 | a4 | CM090839.1 | 1025487 | 1026066 | 580 | Dmel_CG4035 | NM_001274697.1:4;NM_001274698.1:3;NM_080090.3:3;NM_168333... | 2 | 127 | 0 | . | occupied | . | NC_004354.4 | 1158672 | 1159551 | + | 880 | 880 | occupied | 1.00 | 1.00 | . | . | . | 9 | 0 | ref:NC_004354.4:1158822-1159401 | no |
| a4:CM090839.1:1867529-1871199 | a4 | CM090839.1 | 1867529 | 1871199 | 3671 | Dmel_CG4399 | NM_001201601.2:2;NM_001201602.2:2;NM_001297869.1:2;NM_080... | 1 | 75 | 6 | . | occupied | . | NC_004354.4 | 2014192 | 2018162 | + | 3971 | 3971 | occupied,with_introns | 1.00 | 1.00 | . | . | . | 4 | 0 | ref:NC_004354.4:2014342-2018012 | no |
| a4:CM090839.1:1880471-1880653 | a4 | CM090839.1 | 1880471 | 1880653 | 183 | Dmel_CG4376 | NM_001272235.1:8 | 1 | 94 | 8 | . | occupied | . | NC_004354.4 | 2027130 | 2027612 | + | 483 | 483 | occupied | 1.00 | 1.00 | . | . | . | 1 | 0 | ref:NC_004354.4:2027280-2027462 | no |
| a4:CM090839.1:2958093-2958703 | a4 | CM090839.1 | 2958093 | 2958703 | 611 | Dmel_CG4125 | NM_001297906.1:3;NM_080319.5:3 | 1 | 203 | 0 | . | occupied | . | NC_004354.4 | 3129386 | 3130287 | + | 911 | 902 | occupied | 0.95 | 0.94 | . | . | . | 2 | 0 | ref:NC_004354.4:3129530-3130312 | no |
| a4:CM090839.1:3918228-3918378 | a4 | CM090839.1 | 3918228 | 3918378 | 151 | Dmel_CG4944 | NM_001297923.1:2 | 1 | 179 | 3 | . | occupied | . | NC_004354.4 | 4109524 | 4109974 | + | 451 | 451 | occupied | 1.00 | 1.00 | . | . | . | 1 | 0 | ref:NC_004354.4:4109674-4109824 | no |
| a4:CM090839.1:5139551-5140172 | a4 | CM090839.1 | 5139551 | 5140172 | 622 | Dmel_CG11217 | NM_001259263.2:2,3;NM_080135.4:2,3 | 2 | 752 | 0 | . | occupied | . | NC_004354.4 | 5333255 | 5334176 | + | 922 | 922 | occupied | 0.98 | 0.97 | . | . | . | 4 | 0 | ref:NC_004354.4:5333405-5334008 | no |
| a4:CM090839.1:5701936-5703294 | a4 | CM090839.1 | 5701936 | 5703294 | 1359 | Dmel_CG10067;Dmel_CG5178;Dmel_CG7478 | NM_001275271.1:1;NM_079076.4:1;NM_079486.4:2;NM_079643.2:2 | 1 | 61 | 0 | . | occupied | . | NC_004354.4 | 5902543 | 5904201 | + | 1659 | 1659 | occupied,with_introns | 1.00 | 1.00 | . | . | . | 4 | 0 | ref:NC_004354.4:5902693-5904051 | no |
| a4:CM090839.1:5820467-5821222 | a4 | CM090839.1 | 5820467 | 5821222 | 756 | Dmel_CG4766 | NM_132059.3:1 | 1 | 493 | 0 | . | occupied | . | NC_004354.4 | 6011911 | 6012966 | + | 1056 | 1056 | occupied | 1.00 | 1.00 | . | . | . | 1 | 0 | ref:NC_004354.4:6012061-6012816 | no |
| a4:CM090839.1:6046424-6046697 | a4 | CM090839.1 | 6046424 | 6046697 | 274 | Dmel_CG14445 | NM_001298005.1:2 | 1 | 460 | 3 | . | occupied | . | NC_004354.4 | 6237851 | 6238424 | + | 574 | 574 | occupied | 1.00 | 1.00 | . | . | . | 1 | 0 | ref:NC_004354.4:6238001-6238274 | no |
| a4:CM090839.1:6098480-6099200 | a4 | CM090839.1 | 6098480 | 6099200 | 721 | Dmel_CG7257 | NM_001300110.1:1;NM_140268.2:1 | 1 | 72 | 0 | . | occupied | . | NC_004354.4 | 6289905 | 6290925 | + | 1021 | 1021 | occupied | 1.00 | 1.00 | . | . | . | 2 | 0 | ref:NC_004354.4:6290055-6290775 | no |
| a4:CM090839.1:6174080-6175016 | a4 | CM090839.1 | 6174080 | 6175016 | 937 | Dmel_CG3869 | NM_132092.3:5 | 1 | 182 | 6 | . | occupied | . | NC_004354.4 | 6368366 | 6369602 | + | 1237 | 1237 | occupied | 1.00 | 1.00 | . | . | . | 1 | 0 | ref:NC_004354.4:6368516-6369452 | no |
| a4:CM090839.1:7937005-7937690 | a4 | CM090839.1 | 7937005 | 7937690 | 686 | Dmel_CG12399 | NM_001273063.1:3;NM_057669.3:3 | 1 | 221 | 0 | . | occupied | . | NC_004354.4 | 8139098 | 8140083 | + | 986 | 986 | occupied | 1.00 | 1.00 | . | . | . | 2 | 0 | ref:NC_004354.4:8139257-8139948 | no |
| a4:CM090839.1:7937845-7938396 | a4 | CM090839.1 | 7937845 | 7938396 | 552 | Dmel_CG12399 | NM_001273063.1:2;NM_057669.3:2 | 1 | 66 | 0 | . | occupied | . | NC_004354.4 | 8139938 | 8140789 | + | 852 | 852 | occupied | 1.00 | 1.00 | . | . | . | 2 | 0 | ref:NC_004354.4:8139257-8139948;ref:NC_004354.4:8140119-8... | no |
| a4:CM090839.1:8104872-8105152 | a4 | CM090839.1 | 8104872 | 8105152 | 281 | Dmel_CG12414 | NM_001104199.5:2,3;NM_001259966.3:2,3 | 2 | 16232 | 0 | . | occupied | . | NC_004354.4 | 8306856 | 8307435 | + | 581 | 580 | occupied | 1.00 | 1.00 | . | . | . | 4 | 0 | ref:NC_004354.4:8307006-8307286 | no |
| a4:CM090839.1:8308102-8308250 | a4 | CM090839.1 | 8308102 | 8308250 | 149 | Dmel_CG33181 | NM_001103440.2:2 | 1 | 1103 | 9 | . | occupied | . | NC_004354.4 | 8510406 | 8510854 | + | 449 | 449 | occupied | 1.00 | 1.00 | . | . | . | 1 | 0 | ref:NC_004354.4:8510556-8510704 | no |
| a4:CM090839.1:8910245-8910334 | a4 | CM090839.1 | 8910245 | 8910334 | 90 | Dmel_CG9113 | NM_001258661.2:7;NM_176717.4:7;NM_176718.4:6 | 1 | 510 | 13 | . | occupied | . | NC_004354.4 | 9112013 | 9112408 | + | 397 | 396 | occupied | 1.00 | 1.00 | . | . | . | 3 | 0 | ref:NC_004354.4:9112163-9112252 | no |
| a4:CM090839.1:9876464-9877185 | a4 | CM090839.1 | 9876464 | 9877185 | 722 | Dmel_CG11129 | NM_001298299.1:2;NM_078593.4:2 | 1 | 72 | 0 | . | occupied | . | NC_004354.4 | 10054390 | 10055411 | + | 1022 | 1022 | occupied | 1.00 | 1.00 | . | . | . | 2 | 0 | ref:NC_004354.4:10054548-10055261 | no |
| a4:CM090839.1:10070139-10070719 | a4 | CM090839.1 | 10070139 | 10070719 | 581 | Dmel_CG34408 | NM_001298147.1:12 | 1 | 413 | 13 | . | occupied | . | NC_004354.4 | 10227220 | 10228107 | + | 881 | 888 | occupied | 0.95 | 0.94 | . | . | . | 1 | 0 | ref:NC_004354.4:10227377-10227957 | no |
| a4:CM090839.1:10243758-10244101 | a4 | CM090839.1 | 10243758 | 10244101 | 344 | Dmel_CG6593 | NM_001275990.1:3;NM_079760.3:3 | 1 | 58 | 0 | . | occupied | . | NC_004354.4 | 10406612 | 10407255 | + | 644 | 644 | occupied | 1.00 | 1.00 | . | . | . | 2 | 0 | ref:NC_004354.4:10406762-10407105;ref:NC_004354.4:1040716... | no |
| a4:CM090839.1:10244162-10244414 | a4 | CM090839.1 | 10244162 | 10244414 | 253 | Dmel_CG6593 | NM_001275990.1:4;NM_079760.3:4 | 1 | 255 | 0 | . | occupied | . | NC_004354.4 | 10407016 | 10407566 | + | 553 | 551 | occupied | 0.94 | 0.89 | . | . | . | 2 | 0 | ref:NC_004354.4:10406762-10407105;ref:NC_004354.4:1040716... | no |

`empty` (8 places) **[ran]**

| `place_id` | `assembly` | `contig` | `start` | `end` | `length` | `gene_ids` | `members` | `junctions` | `introns` | `junctions_with_introns_in_alignment` | `at_annotated_locus` | `state` | `reason` | `other_contig` | `other_start` | `other_end` | `other_strand` | `source_span` | `other_span` | `size_fits` | `shared_sequence` | `shared_without_overhang` | `one_stretch_left_out` | `left_out_in_source` | `left_out_could_start` | `other_junctions_without_intron` | `other_junctions_with_intron` | `other_places` | `at_annotated_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:13694861-13695308 | a4 | CM090839.1 | 13694861 | 13695308 | 448 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NC_004354.4 | 13859798 | 13860114 | + | 748 | 317 | empty | 0.01 | 0.00 | 0.99 | 13694861-13695292 | 13694847-13694872 | 0 | 0 | . | no |
| a4:CM090840.1:23285094-23285511 | a4 | CM090840.1 | 23285094 | 23285511 | 418 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_033779.5 | 22751223 | 22751507 | + | 718 | 285 | empty | 0.00 | 0.00 | 0.99 | 23285089-23285521 | 23285076-23285105 | 0 | 0 | . | no |
| a4:CM090841.1:20507989-20508395 | a4 | CM090841.1 | 20507989 | 20508395 | 407 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_033778.4 | 20546366 | 20546639 | + | 707 | 274 | empty | 0.00 | 0.00 | 0.97 | 20507984-20508416 | 20507970-20508001 | 0 | 0 | . | no |
| a4:CM090842.1:2657024-2657471 | a4 | CM090842.1 | 2657024 | 2657471 | 448 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_037436.4 | 2671056 | 2671357 | + | 748 | 302 | empty | 0.01 | 0.00 | 0.95 | 2657024-2657457 | 2657007-2657030 | 0 | 0 | . | no |
| a4:CM090842.1:4944905-4945311 | a4 | CM090842.1 | 4944905 | 4945311 | 407 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_037436.4 | 4978425 | 4978697 | + | 707 | 273 | empty | 0.00 | 0.00 | 0.98 | 4944900-4945332 | 4944890-4944917 | 0 | 0 | . | no |
| a4:CM090842.1:18659135-18659552 | a4 | CM090842.1 | 18659135 | 18659552 | 418 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_037436.4 | 18653495 | 18653778 | + | 718 | 284 | empty | 0.00 | 0.00 | 0.98 | 18659130-18659562 | 18659123-18659147 | 0 | 0 | . | no |
| a4:CM090843.1:14598626-14599043 | a4 | CM090843.1 | 14598626 | 14599043 | 418 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_033777.3 | 12522674 | 12522958 | + | 718 | 285 | empty | 0.00 | 0.00 | 0.96 | 14598621-14599053 | 14598611-14598638 | 0 | 0 | . | no |
| a4:CM090843.1:26905413-26905845 | a4 | CM090843.1 | 26905413 | 26905845 | 433 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | empty | . | NT_033777.3 | 24698119 | 24698419 | + | 733 | 301 | empty | 0.00 | 0.00 | 1.00 | 26905413-26905844 | 26905394-26905424 | 0 | 0 | . | no |

`with_introns` (31 places) **[ran]**

| `place_id` | `assembly` | `contig` | `start` | `end` | `length` | `gene_ids` | `members` | `junctions` | `introns` | `junctions_with_introns_in_alignment` | `at_annotated_locus` | `state` | `reason` | `other_contig` | `other_start` | `other_end` | `other_strand` | `source_span` | `other_span` | `size_fits` | `shared_sequence` | `shared_without_overhang` | `one_stretch_left_out` | `left_out_in_source` | `left_out_could_start` | `other_junctions_without_intron` | `other_junctions_with_intron` | `other_places` | `at_annotated_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:916271-918794 | a4 | CM090839.1 | 916271 | 918794 | 2524 | Dmel_CG3019 | NM_001258528.2:1;NM_001258529.2:1;NM_001272187.2:1;NM_057... | 1 | 7579 | 8 | . | with_introns | . | NC_004354.4 | 1033166 | 1043571 | + | 2824 | 10406 | with_introns | 0.99 | 0.99 | . | . | . | 0 | 6 | . | yes |
| a4:CM090839.1:1602826-1604348 | a4 | CM090839.1 | 1602826 | 1604348 | 1523 | Dmel_CG14808 | NM_001169168.2:6;NM_001169169.2:6 | 1 | 9110 | 5 | . | with_introns | . | NC_004354.4 | 1735793 | 1746729 | + | 1823 | 10937 | with_introns | 0.99 | 0.99 | . | . | . | 0 | 2 | ref:NC_004354.4:1737154-1739945;ref:NC_004354.4:1745589-1... | yes |
| a4:CM090839.1:10110537-10112346 | a4 | CM090839.1 | 10110537 | 10112346 | 1810 | Dmel_CG42275 | NM_078550.4:6;NM_167223.3:7 | 1 | 9097 | 6 | . | with_introns | . | NC_004354.4 | 10266642 | 10277852 | + | 2110 | 11211 | with_introns | 0.99 | 0.99 | . | . | . | 0 | 2 | ref:NC_004354.4:10267358-10270126;ref:NC_004354.4:1027576... | yes |
| a4:CM090839.1:10185271-10186351 | a4 | CM090839.1 | 10185271 | 10186351 | 1081 | Dmel_CG2221 | NM_001316627.1:7 | 1 | 7512 | 6 | . | with_introns | . | NC_004354.4 | 10348531 | 10357380 | + | 1381 | 8850 | with_introns | 0.89 | 0.88 | . | . | . | 0 | 1 | ref:NC_004354.4:10356829-10357820 | yes |
| a4:CM090839.1:15066577-15067564 | a4 | CM090839.1 | 15066577 | 15067564 | 988 | Dmel_CG32594 | NM_132762.4:6;NM_167424.2:6 | 1 | 7475 | 5 | . | with_introns | . | NC_004354.4 | 15033456 | 15042209 | + | 1288 | 8754 | with_introns | 0.97 | 0.97 | . | . | . | 0 | 2 | . | yes |
| a4:CM090839.1:17281263-17283059 | a4 | CM090839.1 | 17281263 | 17283059 | 1797 | Dmel_CG5055 | NM_001347807.1:7 | 1 | 5033 | 5 | . | with_introns | . | NC_004354.4 | 17193749 | 17200878 | + | 2097 | 7130 | with_introns | 0.99 | 0.99 | . | . | . | 0 | 1 | . | yes |
| a4:CM090839.1:19255525-19256320 | a4 | CM090839.1 | 19255525 | 19256320 | 796 | Dmel_CG42274 | NM_133124.4:7 | 1 | 6867 | 6 | . | with_introns | . | NC_004354.4 | 19135957 | 19143918 | + | 1096 | 7962 | with_introns | 0.92 | 0.91 | . | . | . | 0 | 1 | . | yes |
| a4:CM090840.1:387928-390832 | a4 | CM090840.1 | 387928 | 390832 | 2905 | Dmel_CG4574 | NM_205884.3:17 | 1 | 7447 | 16 | . | with_introns | . | NT_033779.5 | 345065 | 355716 | + | 3205 | 10652 | with_introns | 0.98 | 0.98 | . | . | . | 0 | 1 | . | yes |
| a4:CM090840.1:6480178-6480476 | a4 | CM090840.1 | 6480178 | 6480476 | 299 | Dmel_CG9527 | NM_001298742.1:9 | 1 | 18207 | 8 | . | with_introns | . | NT_033779.5 | 6426574 | 6445379 | + | 599 | 18806 | with_introns | 0.97 | 0.96 | . | . | . | 0 | 1 | ref:NT_033779.5:6426911-6427593;ref:NT_033779.5:6436014-6... | yes |
| a4:CM090840.1:10909572-10909903 | a4 | CM090840.1 | 10909572 | 10909903 | 332 | Dmel_CR43807 | NR_073756.1:1 | 1 | 1560 | 1 | . | with_introns | . | NT_033779.5 | 10862644 | 10864849 | + | 632 | 2206 | with_introns | 0.86 | 0.79 | . | . | . | 0 | 1 | . | yes |
| a4:CM090840.1:20684756-20687131 | a4 | CM090840.1 | 20684756 | 20687131 | 2376 | Dmel_CG2637 | NM_001259179.2:7 | 1 | 7821 | 7 | . | with_introns | . | NT_033779.5 | 20739040 | 20749542 | + | 2676 | 10503 | with_introns | 0.96 | 0.96 | . | . | . | 0 | 1 | . | no |
| a4:CM090841.1:7527852-7527972 | a4 | CM090841.1 | 7527852 | 7527972 | 121 | Dmel_CG1358 | NM_136457.6:1 | 1 | 5150 | 9 | . | with_introns | . | NT_033778.4 | 7608270 | 7613819 | + | 421 | 5550 | with_introns | 0.75 | 0.48 | . | . | . | 0 | 1 | . | no |
| a4:CM090841.1:12689644-12691436 | a4 | CM090841.1 | 12689644 | 12691436 | 1793 | Dmel_CR45137 | NR_124529.1:1 | 1 | 8305 | 4 | . | with_introns | . | NT_033778.4 | 12788811 | 12799409 | + | 2093 | 10599 | with_introns | 0.86 | 0.86 | . | . | . | 0 | 1 | ref:NT_033778.4:12789349-12791294;ref:NT_033778.4:1279701... | yes |
| a4:CM090841.1:14420709-14423548 | a4 | CM090841.1 | 14420709 | 14423548 | 2840 | Dmel_CG10110 | NM_206111.3:4 | 1 | 1113 | 3 | . | with_introns | . | NT_033778.4 | 14497197 | 14501446 | + | 3140 | 4250 | with_introns | 0.92 | 0.91 | . | . | . | 0 | 1 | . | yes |
| a4:CM090841.1:23505360-23505952 | a4 | CM090841.1 | 23505360 | 23505952 | 593 | Dmel_CG17632 | NM_001299840.1:3;NM_079100.3:3 | 1 | 7522 | 7 | . | with_introns | . | NT_033778.4 | 23529442 | 23537857 | + | 893 | 8416 | with_introns | 0.91 | 0.89 | . | . | . | 0 | 2 | . | yes |
| a4:CM090841.1:24144034-24146054 | a4 | CM090841.1 | 24144034 | 24146054 | 2021 | Dmel_CG3333 | NM_001014547.4:6;NM_001169815.3:6;NM_001169818.3:6 | 1 | 7431 | 11 | . | with_introns | . | NT_033778.4 | 24176743 | 24186493 | + | 2321 | 9751 | with_introns | 0.88 | 0.89 | . | . | . | 0 | 3 | . | yes |
| a4:CM090841.1:24704860-24705494 | a4 | CM090841.1 | 24704860 | 24705494 | 635 | Dmel_CG3894 | NM_138119.7:1 | 1 | 1923 | 2 | . | with_introns | . | NT_033778.4 | 24763017 | 24765874 | + | 935 | 2858 | with_introns | 0.99 | 0.99 | . | . | . | 0 | 1 | . | yes |
| a4:CM090842.1:7876088-7877159 | a4 | CM090842.1 | 7876088 | 7877159 | 1072 | Dmel_CG8110 | NM_001300046.1:13 | 1 | 9118 | 12 | . | with_introns | . | NT_037436.4 | 7916500 | 7926987 | + | 1372 | 10488 | with_introns | 0.88 | 0.87 | . | . | . | 0 | 1 | ref:NT_037436.4:7917034-7917576;ref:NT_037436.4:7925175-7... | yes |
| a4:CM090842.1:9022586-9023140 | a4 | CM090842.1 | 9022586 | 9023140 | 555 | Dmel_CG4821 | NM_001169922.3:6;NM_140031.3:6 | 1 | 7507 | 17 | . | with_introns | . | NT_037436.4 | 9076708 | 9085069 | + | 855 | 8362 | with_introns | 0.82 | 0.81 | . | . | . | 0 | 2 | . | yes |
| a4:CM090842.1:9077364-9078162 | a4 | CM090842.1 | 9077364 | 9078162 | 799 | Dmel_CG4760 | NM_168320.2:1 | 1 | 3708 | 6 | . | with_introns | . | NT_037436.4 | 9129747 | 9134555 | + | 1099 | 4809 | with_introns | 0.95 | 0.94 | . | . | . | 0 | 1 | . | yes |

`unresolved` (35 places) **[ran]**

| `place_id` | `assembly` | `contig` | `start` | `end` | `length` | `gene_ids` | `members` | `junctions` | `introns` | `junctions_with_introns_in_alignment` | `at_annotated_locus` | `state` | `reason` | `other_contig` | `other_start` | `other_end` | `other_strand` | `source_span` | `other_span` | `size_fits` | `shared_sequence` | `shared_without_overhang` | `one_stretch_left_out` | `left_out_in_source` | `left_out_could_start` | `other_junctions_without_intron` | `other_junctions_with_intron` | `other_places` | `at_annotated_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:2486462-2486508 | a4 | CM090839.1 | 2486462 | 2486508 | 47 | Dmel_CG2621 | NM_001169178.1:3 | 1 | 4317 | 9 | . | unresolved | sequence_in_other_without_junction_rows | NC_004354.4 | 2645226 | 2645564 | + | 347 | 339 | occupied | 0.88 | 0.88 | . | . | . | 0 | 0 | . | no |
| a4:CM090839.1:5414770-5415198 | a4 | CM090839.1 | 5414770 | 5415198 | 429 | Dmel_CG33980 | NM_001038743.1:4 | 1 | 1123 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NC_004354.4 | 5610695 | 5611423 | + | 729 | 729 | occupied | 1.00 | 1.00 | . | . | . | 0 | 0 | . | no |
| a4:CM090839.1:9282753-9282966 | a4 | CM090839.1 | 9282753 | 9282966 | 214 | Dmel_CG4013 | NM_167334.2:2 | 1 | 15664 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NC_004354.4 | 9485079 | 9485577 | + | 514 | 499 | occupied | 0.89 | 0.84 | . | . | . | 0 | 0 | . | no |
| a4:CM090839.1:9371187-9372037 | a4 | CM090839.1 | 9371187 | 9372037 | 851 | Dmel_CG42395;Dmel_CG4686 | NM_001144710.3:1;NM_001275815.1:2;NM_142580.3:2 | 1 | 1116 | 0 | . | unresolved | junctions_with_and_without_introns_in_other | NC_004354.4 | 9574976 | 9576397 | + | 1151 | 1422 | . | 0.92 | 0.91 | . | . | . | 2 | 1 | ref:NC_004354.4:9575323-9575704 | yes |
| a4:CM090839.1:10186385-10186941 | a4 | CM090839.1 | 10186385 | 10186941 | 557 | Dmel_CG2221 | NM_001414066.1:7 | 1 | 181 | 5 | . | unresolved | junctions_in_other_and_size_differs | NC_004354.4 | 10357148 | 10357970 | + | 857 | 823 | . | 0.89 | 0.86 | . | . | . | 1 | 0 | ref:NC_004354.4:10356829-10357820 | no |
| a4:CM090839.1:12771422-12771689 | a4 | CM090839.1 | 12771422 | 12771689 | 268 | Dmel_CG3151 | NM_001298640.1:3;NM_057589.3:4;NM_134300.4:5 | 1 | 275 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NC_004354.4 | 12943043 | 12943608 | + | 568 | 566 | occupied | 0.93 | 0.90 | . | . | . | 0 | 0 | . | no |
| a4:CM090839.1:12773468-12773751 | a4 | CM090839.1 | 12773468 | 12773751 | 284 | Dmel_CG3151 | NM_001014462.3:7 | 1 | 92 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NC_004354.4 | 12945076 | 12945659 | + | 584 | 584 | occupied | 1.00 | 1.00 | . | . | . | 0 | 0 | . | no |
| a4:CM090839.1:14297146-14309842 | a4 | CM090839.1 | 14297146 | 14309842 | 12697 | Dmel_CG12047;Dmel_CR46473 | NM_001272615.2:6;NM_001272616.1:6;NR_167854.1:1;NR_167855... | 1 | 378 | 10 | . | unresolved | junctions_with_and_without_introns_in_other | NC_004354.4 | 14243152 | 14256318 | + | 12997 | 13167 | occupied,with_introns | 0.97 | 0.97 | . | . | . | 5 | 1 | ref:NC_004354.4:14249645-14259236 | yes |
| a4:CM090839.1:14331900-14341838 | a4 | CM090839.1 | 14331900 | 14341838 | 9939 | Dmel_CG32602 | NM_001382061.1:1,2,3 | 3 | 246 | 1 | . | unresolved | junctions_with_and_without_introns_in_other | NC_004354.4 | 14278054 | 14288055 | + | 10239 | 10002 | occupied,with_introns | 0.98 | 0.98 | . | . | . | 3 | 3 | ref:NC_004354.4:14278204-14287905 | yes |
| a4:CM090839.1:21622612-21622717 | a4 | CM090839.1 | 21622612 | 21622717 | 106 | Dmel_CG1710 | NM_166756.3:3;NM_205873.3:3 | 1 | 57 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NC_004354.4 | 21479019 | 21479424 | + | 406 | 406 | occupied | 0.68 | 0.37 | . | . | . | 0 | 0 | . | no |
| a4:CM090840.1:5489565-5490298 | a4 | CM090840.1 | 5489565 | 5490298 | 734 | Dmel_CG6604 | NM_001298698.1:5;NM_135082.3:5 | 1 | 1144 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NT_033779.5 | 5465744 | 5466777 | + | 1034 | 1034 | occupied | 0.82 | 0.79 | . | . | . | 0 | 0 | . | no |
| a4:CM090840.1:22381078-22383417 | a4 | CM090840.1 | 22381078 | 22383417 | 2340 | Dmel_CG2528;Dmel_CG5355 | NM_135553.4:2,3,4,5,7,8;NM_136285.3:1 | 6 | 360 | 0 | . | unresolved | junctions_with_and_without_introns_in_other | NT_033779.5 | 21981329 | 21993083 | + | 2640 | 11755 | . | 0.95 | 0.95 | . | . | . | 6 | 1 | ref:NT_033779.5:21990161-21992535 | yes |
| a4:CM090840.1:22754040-22754183 | a4 | CM090840.1 | 22754040 | 22754183 | 144 | Dmel_CG17018 | NM_165415.2:1 | 1 | 42773 | 4 | . | unresolved | sequence_in_other_without_junction_rows | NT_033779.5 | 22311777 | 22312220 | + | 444 | 444 | occupied | 1.00 | 1.00 | . | . | . | 0 | 0 | . | no |
| a4:CM090841.1:4510920-4511135 | a4 | CM090841.1 | 4510920 | 4511135 | 216 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unresolved | junctions_in_other_and_size_differs | NT_033778.4 | 4550854 | 4551540 | + | 516 | 687 | . | 1.00 | 1.00 | . | . | . | 1 | 0 | ref:NT_033778.4:4551004-4551549 | no |
| a4:CM090841.1:4994981-4995344 | a4 | CM090841.1 | 4994981 | 4995344 | 364 | Dmel_CR32865 | NR_002020.1:1 | 1 | 1575 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NT_033778.4 | 5043996 | 5044657 | + | 667 | 662 | occupied | 0.85 | 0.85 | . | . | . | 0 | 0 | . | no |
| a4:CM090841.1:10025227-10025325 | a4 | CM090841.1 | 10025227 | 10025325 | 99 | Dmel_CG31196 | NM_169796.2:2;NM_169799.2:2 | 1 | 68 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NT_033778.4 | 10106204 | 10106602 | + | 399 | 399 | occupied | 0.93 | 0.87 | . | . | . | 0 | 0 | . | no |
| a4:CM090841.1:10026334-10026488 | a4 | CM090841.1 | 10026334 | 10026488 | 155 | Dmel_CG31196 | NM_169796.2:3 | 1 | 63 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NT_033778.4 | 10107314 | 10107768 | + | 455 | 455 | occupied | 1.00 | 1.00 | . | . | . | 0 | 0 | . | no |
| a4:CM090841.1:13318098-13318265 | a4 | CM090841.1 | 13318098 | 13318265 | 168 | Dmel_CG4013 | NM_080536.4:2;NM_167334.2:2;NM_167335.2:3 | 1 | 15664 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NT_033778.4 | 13396445 | 13396930 | + | 468 | 486 | occupied | 1.00 | 1.00 | . | . | . | 0 | 0 | . | no |
| a4:CM090841.1:19053440-19053776 | a4 | CM090841.1 | 19053440 | 19053776 | 337 | Dmel_CG2135 | NM_143636.3:1 | 1 | 57 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NT_033778.4 | 19123362 | 19123998 | + | 637 | 637 | occupied | 0.66 | 0.64 | . | . | . | 0 | 0 | . | no |
| a4:CM090841.1:19308282-19308686 | a4 | CM090841.1 | 19308282 | 19308686 | 405 | Dmel_CG9416 | NM_001274159.1:6;NM_137571.2:6 | 1 | 63 | 0 | . | unresolved | sequence_in_other_without_junction_rows | NT_033778.4 | 19378121 | 19378825 | + | 705 | 705 | occupied | 0.92 | 0.90 | . | . | . | 0 | 0 | . | no |

`unknown` (1,313 places) **[ran]**

| `place_id` | `assembly` | `contig` | `start` | `end` | `length` | `gene_ids` | `members` | `junctions` | `introns` | `junctions_with_introns_in_alignment` | `at_annotated_locus` | `state` | `reason` | `other_contig` | `other_start` | `other_end` | `other_strand` | `source_span` | `other_span` | `size_fits` | `shared_sequence` | `shared_without_overhang` | `one_stretch_left_out` | `left_out_in_source` | `left_out_could_start` | `other_junctions_without_intron` | `other_junctions_with_intron` | `other_places` | `at_annotated_gene` |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| a4:CM090839.1:11937-12632 | a4 | CM090839.1 | 11937 | 12632 | 696 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 996 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:20510-21164 | a4 | CM090839.1 | 20510 | 21164 | 655 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 955 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:365225-365683 | a4 | CM090839.1 | 365225 | 365683 | 459 | Dmel_CG13373 | NM_001103388.4:2;NM_130484.3:1 | 1 | 81 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 759 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:606785-607776 | a4 | CM090839.1 | 606785 | 607776 | 992 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 1292 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3403762-3404441 | a4 | CM090839.1 | 3403762 | 3404441 | 680 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | right_flank_not_unique_in_source | . | . | . | . | 980 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3407666-3410451 | a4 | CM090839.1 | 3407666 | 3410451 | 2786 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 3086 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3413978-3417009 | a4 | CM090839.1 | 3413978 | 3417009 | 3032 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 3332 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3420236-3423019 | a4 | CM090839.1 | 3420236 | 3423019 | 2784 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 3084 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3490351-3491033 | a4 | CM090839.1 | 3490351 | 3491033 | 683 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | right_flank_not_unique_in_source | . | . | . | . | 983 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3499018-3499445 | a4 | CM090839.1 | 3499018 | 3499445 | 428 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 728 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3507941-3508882 | a4 | CM090839.1 | 3507941 | 3508882 | 942 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 1242 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3619646-3620038 | a4 | CM090839.1 | 3619646 | 3620038 | 393 | Dmel_CG32788 | NM_166990.4:2 | 1 | 1431 | 1 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 693 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:3905941-3906196 | a4 | CM090839.1 | 3905941 | 3906196 | 256 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | right_flank_not_placed | . | . | . | . | 556 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:4982675-4983889 | a4 | CM090839.1 | 4982675 | 4983889 | 1215 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | right_flank_not_unique_in_source | . | . | . | . | 1515 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:4989937-4990308 | a4 | CM090839.1 | 4989937 | 4990308 | 372 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 672 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:5046638-5047258 | a4 | CM090839.1 | 5046638 | 5047258 | 621 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 921 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:5728202-5730983 | a4 | CM090839.1 | 5728202 | 5730983 | 2782 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 3082 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:5736676-5737531 | a4 | CM090839.1 | 5736676 | 5737531 | 856 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 1156 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:6243777-6244475 | a4 | CM090839.1 | 6243777 | 6244475 | 699 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | right_flank_not_unique_in_source | . | . | . | . | 999 | . | . | . | . | . | . | . | . | . | . | . |
| a4:CM090839.1:6251431-6252676 | a4 | CM090839.1 | 6251431 | 6252676 | 1246 | Dmel_CR46482 | NR_167870.1:1 | 1 | 52102 | 0 | . | unknown | left_flank_not_unique_in_source | . | . | . | . | 1546 | . | . | . | . | . | . | . | . | . | . | . |

## 13. Step H: the older A4 assembly, on a panel chosen by rule

The panel was chosen by `panel.py choose` with its defaults (sample 100, seed 4), in job 41615459, directly after step G. **[ran]**

```
9f25d7cdaf13119e1b9d2781c21cf3f9b20a8cf04932e308b4b41c26ffd72cf5  panel/a4.panel.tsv
```

SHA-256 of `panel/a4.panel.tsv`, taken on 8 December 2026 at 23:22:52 MST. **[ran]**

`panel/a4.panel.json` **[ran]**

```json
{
  "first": "alleles/a4.at_ref.alleles.tsv",
  "second": "alleles/a4.at_iso1.alleles.tsv",
  "sample": 100,
  "seed": 4,
  "places": 1680,
  "places_by_group": {
    "concordant_empty": 8,
    "concordant_occupied": 292,
    "concordant_with_introns": 28,
    "discordant": 3,
    "not_assessed": 1313,
    "unresolved": 36
  },
  "in_panel_by_group": {
    "concordant_empty": 8,
    "concordant_occupied": 100,
    "concordant_with_introns": 28,
    "discordant": 3,
    "unresolved": 36
  },
  "in_panel": 175
}
```

`panel/a4.panel_report.json` **[ran]**

```json
{
  "panel": "panel/a4.panel.tsv",
  "older": "alleles/a4.at_a4old.alleles.tsv",
  "places": 175,
  "state_at_older_by_group": {
    "concordant_empty": {
      "occupied": 7,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 1,
      "unknown": 0
    },
    "concordant_occupied": {
      "occupied": 99,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 0,
      "unknown": 1
    },
    "concordant_with_introns": {
      "occupied": 27,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 0,
      "unknown": 1
    },
    "discordant": {
      "occupied": 3,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 0,
      "unknown": 0
    },
    "unresolved": {
      "occupied": 29,
      "empty": 0,
      "with_introns": 0,
      "unresolved": 7,
      "unknown": 0
    }
  }
}
```

The same as a table **[ran]**:

| Group | Places | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` |
|---|---:|---:|---:|---:|---:|---:|
| `concordant_empty` | 8 | 7 | 0 | 0 | 1 | 0 |
| `concordant_occupied` | 100 | 99 | 0 | 0 | 0 | 1 |
| `concordant_with_introns` | 28 | 27 | 0 | 0 | 0 | 1 |
| `discordant` | 3 | 3 | 0 | 0 | 0 | 0 |
| `unresolved` | 36 | 29 | 0 | 0 | 7 | 0 |

- 165 of the 175 places (94%) are `occupied` in the older A4 assembly. None is `empty` or `with_introns`. **[ran]**
- `concordant_empty` (8 places, all `lncRNA:CR46482`): 7 `occupied`, 1 `unresolved`. So the older A4 assembly holds 7 of the 8 places that both ISO1 assemblies lack. **[ran]**
- `concordant_with_introns` (28): 27 `occupied`, 1 `unknown`. **[ran]**
- `discordant` (3): all 3 `occupied`. **[ran]**
- `unresolved` (36): 29 `occupied`, 7 `unresolved`. **[ran]**
- 1,313 of the 1,680 places of `a4` are `not_assessed` and not in the panel, because they are `unknown` in an ISO1 assembly. **[ran]**
- The two A4 assemblies share stock history, so agreement corroborates a place and does not show that the sequenced F1 inherited it. **[read]** (the specification.)

## 14. Step I: resources

#### Resources of the `minimap2` and `assembly_junctions.py` commands of steps C to E

| Step | Setting | Assembly | Command | Threads | Wall time | Wall time (s) | CPU time (s) | Maximum resident set size (GiB) | Records | Output | Output size | Exit status |
|---|---|---|---|---:|---:|---:|---:|---:|---:|---|---:|---:|
| C | `k15_w5` | `ref`, pilot | `minimap2` | 32 | 0:00:05 | 5.5 | 14 | 3.68 | 514 | `pilot/k15_w5.bam` | 51.61 kB | 0 |
| C | `k15_w5` | `ref`, pilot | `assembly_junctions.py` | 1 | 0:00:01 | 1.4 | 1 | 0.12 | 1,700 | `pilot/rows.k15_w5.junctions.tsv` | 338.47 kB | 0 |
| C | `k13_w5` | `ref`, pilot | `minimap2` | 32 | 0:00:06 | 5.8 | 18 | 5.57 | 512 | `pilot/k13_w5.bam` | 52.52 kB | 0 |
| C | `k13_w5` | `ref`, pilot | `assembly_junctions.py` | 1 | 0:00:01 | 1.3 | 1 | 0.12 | 1,692 | `pilot/rows.k13_w5.junctions.tsv` | 336.92 kB | 0 |
| C | `k11_w3` | `ref`, pilot | `minimap2` | 32 | 0:05:44 | 344.2 | 6,088 | 50.33 | 864 | `pilot/k11_w3.bam` | 79.71 kB | 0 |
| C | `k11_w3` | `ref`, pilot | `assembly_junctions.py` | 1 | 0:00:01 | 1.3 | 1 | 0.12 | 1,703 | `pilot/rows.k11_w3.junctions.tsv` | 339.47 kB | 0 |
| C | `k9_w3` | `ref`, pilot | `minimap2` | 32 | 0:34:21 | 2061.2 | 51,310 | 34.80 | 875 | `pilot/k9_w3.bam` | 102.54 kB | 0 |
| C | `k9_w3` | `ref`, pilot | `assembly_junctions.py` | 1 | 0:00:01 | 1.3 | 1 | 0.12 | 1,711 | `pilot/rows.k9_w3.junctions.tsv` | 341.00 kB | 0 |
| D | `k11_w3` | `ref` | `minimap2` | 32 | 5:07:48 | 18468.0 | 578,315 | 76.18 | 122,155 | `aln/k11_w3.ref.bam` | 13.79 MB | 0 |
| E | `k11_w3` | `ref` | `assembly_junctions.py` | 1 | 0:00:26 | 26.3 | 26 | 0.28 | 166,472 | `rows/k11_w3.ref.junctions.tsv` | 33.49 MB | 0 |
| D | `k11_w3` | `iso1` | `minimap2` | 32 | 6:54:36 | 24876.0 | 782,374 | 82.32 | 161,276 | `aln/k11_w3.iso1.bam` | 16.77 MB | 0 |
| E | `k11_w3` | `iso1` | `assembly_junctions.py` | 1 | 0:00:33 | 33.5 | 33 | 0.29 | 177,167 | `rows/k11_w3.iso1.junctions.tsv` | 35.19 MB | 0 |
| D | `k11_w3` | `a4` | `minimap2` | 32 | 7:51:46 | 28306.0 | 891,026 | 73.11 | 160,612 | `aln/k11_w3.a4.bam` | 17.80 MB | 0 |
| E | `k11_w3` | `a4` | `assembly_junctions.py` | 1 | 0:00:36 | 35.9 | 36 | 0.30 | 182,649 | `rows/k11_w3.a4.junctions.tsv` | 36.17 MB | 0 |
| D | `k11_w3` | `a4old` | `minimap2` | 32 | 5:03:23 | 18203.0 | 569,530 | 78.15 | 122,207 | `aln/k11_w3.a4old.bam` | 14.62 MB | 0 |
| E | `k11_w3` | `a4old` | `assembly_junctions.py` | 1 | 0:00:29 | 29.0 | 29 | 0.28 | 170,400 | `rows/k11_w3.a4old.junctions.tsv` | 33.69 MB | 0 |
| D | `k13_w5` | `ref` | `minimap2` | 8 | 0:04:32 | 272.2 | 2,065 | 15.98 | 73,958 | `aln/k13_w5.ref.bam` | 6.77 MB | 0 |
| E | `k13_w5` | `ref` | `assembly_junctions.py` | 1 | 0:00:19 | 18.7 | 18 | 0.28 | 164,646 | `rows/k13_w5.ref.junctions.tsv` | 33.08 MB | 0 |
| D | `k13_w5` | `iso1` | `minimap2` | 8 | 0:12:06 | 726.3 | 5,637 | 19.73 | 105,847 | `aln/k13_w5.iso1.bam` | 9.82 MB | 0 |
| E | `k13_w5` | `iso1` | `assembly_junctions.py` | 1 | 0:00:23 | 22.8 | 22 | 0.28 | 171,042 | `rows/k13_w5.iso1.junctions.tsv` | 33.91 MB | 0 |
| D | `k13_w5` | `a4` | `minimap2` | 8 | 0:13:02 | 782.4 | 6,073 | 21.10 | 109,000 | `aln/k13_w5.a4.bam` | 10.81 MB | 0 |
| E | `k13_w5` | `a4` | `assembly_junctions.py` | 1 | 0:00:25 | 24.5 | 24 | 0.28 | 169,625 | `rows/k13_w5.a4.junctions.tsv` | 33.62 MB | 0 |
| D | `k13_w5` | `a4old` | `minimap2` | 8 | 0:13:02 | 781.5 | 6,044 | 19.77 | 97,331 | `aln/k13_w5.a4old.bam` | 9.74 MB | 0 |
| E | `k13_w5` | `a4old` | `assembly_junctions.py` | 1 | 0:00:24 | 23.8 | 23 | 0.28 | 169,010 | `rows/k13_w5.a4old.junctions.tsv` | 33.37 MB | 0 |
| D | `k15_w5` | `ref` | `minimap2` | 8 | 0:02:05 | 124.6 | 931 | 11.43 | 69,131 | `aln/k15_w5.ref.bam` | 6.05 MB | 0 |
| E | `k15_w5` | `ref` | `assembly_junctions.py` | 1 | 0:00:17 | 16.9 | 17 | 0.28 | 163,302 | `rows/k15_w5.ref.junctions.tsv` | 32.82 MB | 0 |
| D | `k15_w5` | `iso1` | `minimap2` | 8 | 0:08:17 | 497.5 | 3,748 | 17.41 | 91,165 | `aln/k15_w5.iso1.bam` | 8.30 MB | 0 |
| E | `k15_w5` | `iso1` | `assembly_junctions.py` | 1 | 0:00:20 | 20.3 | 20 | 0.28 | 164,003 | `rows/k15_w5.iso1.junctions.tsv` | 32.53 MB | 0 |
| D | `k15_w5` | `a4` | `minimap2` | 8 | 0:06:50 | 409.6 | 3,033 | 15.86 | 98,528 | `aln/k15_w5.a4.bam` | 9.45 MB | 0 |
| E | `k15_w5` | `a4` | `assembly_junctions.py` | 1 | 0:00:23 | 23.3 | 23 | 0.28 | 167,674 | `rows/k15_w5.a4.junctions.tsv` | 33.22 MB | 0 |
| D | `k15_w5` | `a4old` | `minimap2` | 8 | 0:03:48 | 227.9 | 1,709 | 16.54 | 84,127 | `aln/k15_w5.a4old.bam` | 8.34 MB | 0 |
| E | `k15_w5` | `a4old` | `assembly_junctions.py` | 1 | 0:00:22 | 21.6 | 21 | 0.28 | 166,355 | `rows/k15_w5.a4old.junctions.tsv` | 32.87 MB | 0 |

Step G (`logs/stepG.seconds.txt`, threads 32): step G alignments: 61 seconds; step G as a whole: 132 seconds. **[ran]**

- The rows of `k13_w5` and `k15_w5` in steps D and E are **outside the specification** and ran with 8 threads. **[ran]**
- `THREADS` was the number of cores of the job in every case. **[ran]**
- CPU time of the full `k11_w3` alignments is 31.3 to 31.5 times the wall time, so all 32 threads were busy. **[ran]** The single `samtools view -b` behind the pipe did not hold minimap2 back. **[inferred]**
- Slurm's own maximum memory for the batch steps of the four `k11_w3` tasks is in `provenance/sacct.maxrss.tsv`. **[ran]**

## 15. Outside the specification: `k13_w5` and `k15_w5`, and the batch size

Rhyker asked on 8 December whether a full run with `k13_w5` was possible, since a setting that runs in minutes and little memory would be much easier for a user, and since a second full run allows a deeper comparison for choosing the default. I added `k15_w5`, the default seeds of the splice preset, as a baseline. Both ran with the same scripts and commands as `k11_w3`, with 8 threads and an allowance of 32 GB. **[ran]** Steps G and H were not run for them.

**What this comparison can and cannot say.** It shows the control, the number of candidates and places, and the cost of each setting. It cannot say which setting is right about a copy: nothing in this run is verified, and a place that only one setting finds is a candidate and not a miss of the other. **[read]** (the specification says the same of `k9_w3`.)

#### The three seed settings side by side

| | `k15_w5` | `k13_w5` | `k11_w3` |
|---|---:|---:|---:|
| Release 6 control: `exact`, `exact_after_shift`, or `uninformative` | 154,047 (99.550%) | 154,086 (99.575%) | 154,092 (99.579%) |
| Release 6 control: `exact` | 153,997 | 154,020 | 153,997 |
| Release 6 control: `exact_after_shift` | 50 | 66 | 95 |
| Release 6 control: `intron_elsewhere_in_gene` | 37 | 32 | 32 |
| Release 6 control: `uninformative` | 0 | 0 | 0 |
| Release 6 control: `no_intron_at_gene` | 147 | 138 | 139 |
| Release 6 control: `other_gap_at_gene` | 159 | 143 | 153 |
| Release 6 control: `no_row_at_gene` | 353 | 344 | 327 |
| Release 6 control: `also_without_intron_at_gene` | 7 | 6 | 13 |
| `ref`: candidate rows | 1,183 | 1,812 | 2,345 |
| `ref`: candidate junctions | 563 | 748 | 1,129 |
| `ref`: genes with a candidate | 129 | 180 | 254 |
| `ref`: candidate stretches | 482 | 727 | 885 |
| `ref`: stretches, best alignment identity `0.99_and_above` | 130 | 91 | 57 |
| `ref`: stretches, best alignment identity `0.95_and_above` | 130 | 207 | 234 |
| `ref`: stretches, best alignment identity `0.90_and_above` | 69 | 133 | 150 |
| `ref`: stretches, best alignment identity `0.85_and_above` | 49 | 93 | 140 |
| `ref`: stretches, best alignment identity `0.80_and_above` | 44 | 95 | 120 |
| `ref`: stretches, best alignment identity `0.75_and_above` | 57 | 100 | 154 |
| `ref`: stretches, best alignment identity `under_0.75` | 3 | 8 | 30 |
| `ref`: places | 552 | 793 | 953 |
| `iso1`: candidate rows | 2,214 | 3,807 | 4,294 |
| `iso1`: candidate junctions | 718 | 907 | 1,285 |
| `iso1`: genes with a candidate | 203 | 250 | 329 |
| `iso1`: candidate stretches | 1,210 | 1,573 | 1,693 |
| `iso1`: stretches, best alignment identity `0.99_and_above` | 396 | 396 | 325 |
| `iso1`: stretches, best alignment identity `0.95_and_above` | 399 | 469 | 501 |
| `iso1`: stretches, best alignment identity `0.90_and_above` | 186 | 193 | 215 |
| `iso1`: stretches, best alignment identity `0.85_and_above` | 121 | 131 | 162 |
| `iso1`: stretches, best alignment identity `0.80_and_above` | 49 | 276 | 307 |
| `iso1`: stretches, best alignment identity `0.75_and_above` | 56 | 100 | 156 |
| `iso1`: stretches, best alignment identity `under_0.75` | 3 | 8 | 27 |
| `iso1`: places | 1,210 | 1,573 | 1,693 |
| `a4`: candidate rows | 2,423 | 3,939 | 4,388 |
| `a4`: candidate junctions | 770 | 987 | 1,351 |
| `a4`: genes with a candidate | 238 | 288 | 360 |
| `a4`: candidate stretches | 1,304 | 1,571 | 1,680 |
| `a4`: stretches, best alignment identity `0.99_and_above` | 466 | 425 | 350 |
| `a4`: stretches, best alignment identity `0.95_and_above` | 414 | 415 | 444 |
| `a4`: stretches, best alignment identity `0.90_and_above` | 192 | 202 | 214 |
| `a4`: stretches, best alignment identity `0.85_and_above` | 119 | 137 | 176 |
| `a4`: stretches, best alignment identity `0.80_and_above` | 46 | 273 | 306 |
| `a4`: stretches, best alignment identity `0.75_and_above` | 64 | 108 | 164 |
| `a4`: stretches, best alignment identity `under_0.75` | 3 | 11 | 26 |
| `a4`: places | 1,304 | 1,571 | 1,680 |
| `a4old`: candidate rows | 1,987 | 3,542 | 4,104 |
| `a4old`: candidate junctions | 763 | 974 | 1,339 |
| `a4old`: genes with a candidate | 234 | 282 | 353 |
| `a4old`: candidate stretches | 948 | 1,251 | 1,369 |
| `a4old`: stretches, best alignment identity `0.99_and_above` | 362 | 330 | 267 |
| `a4old`: stretches, best alignment identity `0.95_and_above` | 261 | 285 | 310 |
| `a4old`: stretches, best alignment identity `0.90_and_above` | 117 | 128 | 139 |
| `a4old`: stretches, best alignment identity `0.85_and_above` | 93 | 108 | 144 |
| `a4old`: stretches, best alignment identity `0.80_and_above` | 48 | 281 | 310 |
| `a4old`: stretches, best alignment identity `0.75_and_above` | 64 | 108 | 176 |
| `a4old`: stretches, best alignment identity `under_0.75` | 3 | 11 | 23 |
| `a4old`: places | 948 | 1,251 | 1,369 |
| `ref`: minimap2 wall time, CPU time, maximum resident set size, threads | 0:02:05, 0.26 CPU hours, 11.4 GiB, 8 threads | 0:04:32, 0.57 CPU hours, 16.0 GiB, 8 threads | 5:07:48, 160.64 CPU hours, 76.2 GiB, 32 threads |
| `iso1`: minimap2 wall time, CPU time, maximum resident set size, threads | 0:08:17, 1.04 CPU hours, 17.4 GiB, 8 threads | 0:12:06, 1.57 CPU hours, 19.7 GiB, 8 threads | 6:54:36, 217.33 CPU hours, 82.3 GiB, 32 threads |
| `a4`: minimap2 wall time, CPU time, maximum resident set size, threads | 0:06:50, 0.84 CPU hours, 15.9 GiB, 8 threads | 0:13:02, 1.69 CPU hours, 21.1 GiB, 8 threads | 7:51:46, 247.51 CPU hours, 73.1 GiB, 32 threads |
| `a4old`: minimap2 wall time, CPU time, maximum resident set size, threads | 0:03:48, 0.47 CPU hours, 16.5 GiB, 8 threads | 0:13:02, 1.68 CPU hours, 19.8 GiB, 8 threads | 5:03:23, 158.20 CPU hours, 78.2 GiB, 32 threads |

- **Cost.** `k13_w5` needs 0.6 to 1.7 CPU hours and 16 to 21 GiB for one assembly, `k15_w5` 0.3 to 1.0 CPU hours and 11 to 17 GiB, and `k11_w3` 158 to 248 CPU hours and 73 to 82 GiB. **[ran]** The thread counts differ (8 and 32), so compare CPU hours and not wall times. Memory may depend on the number of threads. **[inferred]**
- **Control.** The three settings are within 0.03 percentage points of each other (99.550%, 99.575%, 99.579%). **[ran]**
- **Candidates and places.** `k13_w5` finds 83% to 94% as many places as `k11_w3`, and `k15_w5` 58% to 78%. **[ran]**
- **`k15_w5` finds no place of the histone group** on any assembly, where the other two find 47 on `ref` and 222 to 240 on the others. **[ran]**
- **In the simulation** of step 0 (seeds 11 to 15, the three shares of insertions and deletions together), `k13_w5` finds 87 of 90 junctions of copies at 90% identity, 180 of 189 at 85%, 141 of 162 at 80%, and 153 of 162 at 75%. `k11_w3` finds 90, 189, 159, and 162, and `k15_w5` 87, 180, 129, and 123. All three find every junction at 95% and above. **[ran]** (totals of `step0/truth_alignment_settings.junctions.tsv`, which is byte for byte the committed table.)

The control of the two extra settings, with examples:

#### Control at the annotated genes, Release 6, `k13_w5`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 154,020 | 99.533% | 59,848 | 99.354% |
| `exact_after_shift` | 66 | 0.043% | 40 | 0.066% |
| `intron_elsewhere_in_gene` | 32 | 0.021% | 21 | 0.035% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 138 | 0.089% | 65 | 0.108% |
| `other_gap_at_gene` | 143 | 0.092% | 78 | 0.129% |
| `no_row_at_gene` | 344 | 0.222% | 185 | 0.307% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,086 of 154,743 junctions (99.575%) and 59,888 of 60,237 distinct introns (99.421%). `also_without_intron_at_gene`: 6. Rows at the gene by state: `intron_like` 154,414, `no_intron` 216, `other_gap` 218. **[ran]**

All 154,743 junctions, for comparison: intron length minimum / quartile 1 / median / quartile 3 / maximum 20 / 63 / 104 / 756 / 268107; the shorter of the two exons 1 / 106 / 155 / 239 / 6799; junctions with an exon under 20 bases next to them: 664. **[ran]**

##### `exact_after_shift`, `k13_w5`: 66 junctions

- 42 distinct introns, 65 transcripts, 41 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 23 / 90 / 181 / 7563 / 158159. **[ran]**
- The shorter of the two exons: 26 / 111 / 220.5 / 305 / 715. With an exon under 20 bases: 0 (0.000%); under 30 bases: 1. **[ran]**
- Genes with the most such junctions: `Dmel_CG15792` 9, `Dmel_CG3019` 4, `Dmel_CG9695` 4, `Dmel_CG9492` 4, `Dmel_CG34355` 4, `Dmel_CG42275` 2, `Dmel_CG13109` 2, `Dmel_CG18177` 2. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 18 / 35,886, `NT_033778.4` 15 / 32,419, `NC_004354.4` 14 / 28,798, `NT_033779.5` 9 / 26,540, `NT_037436.4` 7 / 28,204, `NC_024512.1` 2 / 86, `NW_007931121.1` 1 / 2. **[ran]**
- Rows at the gene, by state: `intron_like` 66. **[ran]**
- `gap_shift` of the rows with the intron: -10: 1, -8: 1, -6: 1, -5: 5, -4: 3, -3: 3, -2: 3, -1: 8, 1: 4, 2: 4, 3: 2, 4: 13, 5: 13, 6: 3, 7: 1, 8: 1. **[ran]**

##### `no_intron_at_gene`, `k13_w5`: 138 junctions

- 75 distinct introns, 138 transcripts, 70 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 42 / 103 / 392.5 / 1859 / 69363. **[ran]**
- The shorter of the two exons: 2 / 6 / 12.5 / 18 / 6547. With an exon under 20 bases: 117 (84.783%); under 30 bases: 129. **[ran]**
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CG11052` 4. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 49 / 35,886, `NC_004354.4` 33 / 28,798, `NT_037436.4` 23 / 28,204, `NT_033779.5` 17 / 26,540, `NT_033778.4` 12 / 32,419, `NC_004353.4` 4 / 2,791. **[ran]**
- Rows at the gene, by state: `no_intron` 155, `other_gap` 1. **[ran]**

20 examples, spread evenly over the 138 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 2 of 7 | `NC_004354.4` | + | 2018005-2018079 | 75 | 3,663 | 7 | no_intron:2018004-2018007:gap=2:shift=0 |
| `Dmel_CG3869` | `NM_132092.3` | 5 of 8 | `NC_004354.4` | + | 6368344-6368525 | 182 | 12 | 927 | no_intron:6368525-6368526:gap=0:shift=0 |
| `Dmel_CG11727` | `NM_167285.4` | 4 of 8 | `NC_004354.4` | - | 11436793-11437022 | 230 | 115 | 18 | no_intron:11437023-11437022:gap=0:shift=0 |
| `Dmel_CG12047` | `NM_001272616.1` | 6 of 11 | `NC_004354.4` | + | 14252876-14253061 | 186 | 3,231 | 1,227 | no_intron:14253061-14253062:gap=0:shift=0; no_intron:14252875-14252876:gap=0:shift=0; no_intron:14253187-14253188:gap=0:shift=0 |
| `Dmel_CG32521` | `NM_167734.2` | 1 of 4 | `NC_004354.4` | - | 21279187-21281045 | 1,859 | 126 | 5 | no_intron:21281046-21281045:gap=0:shift=0 |
| `Dmel_CG34381` | `NM_001103622.2` | 7 of 9 | `NT_033779.5` | + | 5852899-5852992 | 94 | 15 | 266 | no_intron:5852992-5852993:gap=0:shift=0 |
| `Dmel_CG34161` | `NM_001169471.3` | 2 of 3 | `NT_033779.5` | - | 10581356-10581423 | 68 | 17 | 95 | no_intron:10581356-10581355:gap=0:shift=0 |
| `Dmel_CG1399` | `NM_001273859.1` | 15 of 21 | `NT_033778.4` | - | 7680313-7680924 | 612 | 75 | 21 | no_intron:7680925-7680924:gap=0:shift=0 |
| `Dmel_CG42708` | `NM_001169659.1` | 5 of 5 | `NT_033778.4` | - | 12671487-12671534 | 48 | 1,053 | 412 | no_intron:12671535-12671534:gap=0:shift=0 |
| `Dmel_CG42543` | `NM_001169887.2` | 20 of 23 | `NT_037436.4` | + | 7050188-7050564 | 377 | 15 | 131 | no_intron:7050564-7050565:gap=0:shift=0 |
| `Dmel_CG8110` | `NM_001274622.1` | 7 of 14 | `NT_037436.4` | - | 7930746-7931231 | 486 | 18 | 58 | no_intron:7930746-7930745:gap=0:shift=0 |
| `Dmel_CG43749` | `NM_001144475.3` | 11 of 14 | `NT_037436.4` | - | 13874009-13877623 | 3,615 | 6 | 87 | no_intron:13874009-13874008:gap=0:shift=0 |
| `Dmel_CG34357` | `NM_001104211.2` | 13 of 14 | `NT_033777.3` | - | 4494621-4494934 | 314 | 178 | 12 | no_intron:4494935-4494931:gap=3:shift=0 |
| `Dmel_CG2082` | `NM_141327.4` | 6 of 9 | `NT_033777.3` | - | 5761447-5761645 | 199 | 72 | 9 | no_intron:5761646-5761645:gap=0:shift=0 |
| `Dmel_CG2943` | `NM_141490.2` | 5 of 12 | `NT_033777.3` | - | 7905386-7905690 | 305 | 21 | 335 | no_intron:7905386-7905385:gap=0:shift=0 |
| `Dmel_CG2747` | `NM_001275435.1` | 6 of 7 | `NT_033777.3` | - | 8017461-8018207 | 747 | 3,742 | 21 | no_intron:8018208-8018207:gap=0:shift=0 |
| `Dmel_CR43261` | `NR_074018.1` | 3 of 6 | `NT_033777.3` | - | 16859149-16874308 | 15,160 | 6 | 38 | no_intron:16859149-16859148:gap=0:shift=0 |
| `Dmel_CG42668` | `NM_169892.5` | 6 of 9 | `NT_033777.3` | + | 20321637-20321701 | 65 | 161 | 12 | no_intron:20321636-20321637:gap=0:shift=0 |
| `Dmel_CG33203` | `NM_001170294.2` | 5 of 7 | `NT_033777.3` | - | 28872436-28872519 | 84 | 138 | 9 | no_intron:28872520-28872519:gap=0:shift=0 |
| `Dmel_CG34403` | `NM_001258476.2` | 1 of 13 | `NC_004353.4` | + | 69982-72320 | 2,339 | 656 | 15 | no_intron:69981-69982:gap=0:shift=0 |

##### `intron_elsewhere_in_gene`, `k13_w5`: 32 junctions

- 22 distinct introns, 32 transcripts, 19 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 56 / 903 / 1770 / 10952.2 / 67382. **[ran]**
- The shorter of the two exons: 5 / 10 / 54 / 162 / 1107. With an exon under 20 bases: 12 (37.500%); under 30 bases: 13. **[ran]**
- Genes with the most such junctions: `Dmel_CG1354` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CR46037` 2, `Dmel_CG12787` 2, `Dmel_CG34381` 2, `Dmel_CG5014` 1, `Dmel_CG4944` 1. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NC_004354.4` 20 / 28,798, `NT_033779.5` 7 / 26,540, `NT_033777.3` 2 / 35,886, `NT_033778.4` 1 / 32,419, `NC_004353.4` 1 / 2,791, `NC_024512.1` 1 / 86. **[ran]**
- Rows at the gene, by state: `intron_like` 50. **[ran]**

20 examples, spread evenly over the 32 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001297869.1` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001201602.2` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4944` | `NM_001297923.1` | 1 of 4 | `NC_004354.4` | + | 4106274-4109494 | 3,221 | 161 | 15 | intron_like:4106273-4109674:gap=3400:shift=0 |
| `Dmel_CG1354` | `NM_001369969.1` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_132352.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_167202.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_001272460.1` | 1 of 3 | `NC_004354.4` | + | 9779243-9780240 | 998 | 285 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG32580` | `NM_167482.4` | 9 of 13 | `NC_004354.4` | + | 16052390-16052465 | 76 | 2,977 | 969 | intron_like:16056096-16056173:gap=76:shift=0; intron_like:16054956-16055033:gap=76:shift=0; intron_like:16050963-16051040:gap=76:shift=0; intron_like:1605267... |
| `Dmel_CG32521` | `NM_167734.2` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CG32521` | `NM_167735.2` | 2 of 5 | `NC_004354.4` | - | 21223648-21279181 | 55,534 | 5 | 68 | intron_like:21281042-21223647:gap=57394:shift=0 |
| `Dmel_CR46037` | `NR_167801.1` | 1 of 1 | `NC_004354.4` | + | 21632262-21633958 | 1,697 | 371 | 657 | intron_like:21632264-21633959:gap=1694:shift=0 |
| `Dmel_CG15429` | `NM_001273092.1` | 1 of 2 | `NT_033779.5` | + | 4353194-4353249 | 56 | 219 | 366 | intron_like:4353195-4353250:gap=54:shift=0 |
| `Dmel_CG12787` | `NM_001273131.1` | 1 of 10 | `NT_033779.5` | - | 4926351-4928243 | 1,893 | 150 | 522 | intron_like:4928244-4926346:gap=1897:shift=0 |
| `Dmel_CG34381` | `NM_001273179.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG34381` | `NM_001103622.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG42238` | `NM_001316403.1` | 3 of 5 | `NT_033779.5` | - | 20993378-21028634 | 35,257 | 47 | 145 | intron_like:21028637-20993377:gap=35259:shift=0 |
| `Dmel_CG3143` | `NM_001316497.1` | 6 of 10 | `NT_033777.3` | + | 14080464-14080692 | 229 | 225 | 223 | intron_like:14080464-14080693:gap=228:shift=-1 |
| `Dmel_CG10618` | `NM_001104448.2` | 2 of 4 | `NT_033777.3` | - | 25324411-25328922 | 4,512 | 80 | 414 | intron_like:25328922-25324410:gap=4511:shift=3 |
| `Dmel_CG45786` | `NM_001015499.4` | 13 of 16 | `NC_024512.1` | - | 29393-83225 | 53,833 | 3,932 | 139 | intron_like:83228-29392:gap=53835:shift=0 |

##### `other_gap_at_gene`, `k13_w5`: 143 junctions

- 83 distinct introns, 140 transcripts, 72 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 54 / 151 / 505 / 4345.5 / 80361. **[ran]**
- The shorter of the two exons: 3 / 9 / 15 / 21 / 2977. With an exon under 20 bases: 102 (71.329%); under 30 bases: 113. **[ran]**
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG31000` 5, `Dmel_CG4587` 4, `Dmel_CG11052` 4. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 55 / 35,886, `NC_004354.4` 25 / 28,798, `NT_037436.4` 25 / 28,204, `NT_033779.5` 19 / 26,540, `NT_033778.4` 14 / 32,419, `NC_004353.4` 4 / 2,791, `NC_024512.1` 1 / 86. **[ran]**
- Rows at the gene, by state: `other_gap` 159. **[ran]**

20 examples, spread evenly over the 143 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4376` | `NM_001272235.1` | 9 of 10 | `NC_004354.4` | - | 2026910-2027183 | 274 | 6 | 1,135 | other_gap:2027280-2026909:gap=370:shift=0 |
| `Dmel_CG34408` | `NM_001298147.1` | 11 of 15 | `NC_004354.4` | + | 10226656-10226971 | 316 | 141 | 18 | other_gap:10226655-10227377:gap=721:shift=0 |
| `Dmel_CG7107` | `NM_001272593.2` | 4 of 10 | `NC_004354.4` | - | 13597405-13598173 | 769 | 3 | 24 | other_gap:13599412-13597404:gap=2007:shift=0 |
| `Dmel_CG1338` | `NM_001258852.1` | 1 of 3 | `NC_004354.4` | - | 20672377-20673937 | 1,561 | 106 | 257 | other_gap:20672884-20672376:gap=507:shift=0 |
| `Dmel_CG43756` | `NM_058001.3` | 9 of 11 | `NT_033779.5` | - | 7649084-7649188 | 105 | 12 | 126 | other_gap:7649295-7649083:gap=211:shift=0 |
| `Dmel_CG4587` | `NM_001103693.3` | 5 of 16 | `NT_033779.5` | - | 15652821-15698580 | 45,760 | 111 | 474 | other_gap:15663584-15652820:gap=10763:shift=0 |
| `Dmel_CG42595` | `NM_001301215.1` | 1 of 9 | `NT_033778.4` | - | 3943336-3947599 | 4,264 | 116 | 140 | other_gap:3943429-3943335:gap=93:shift=0 |
| `Dmel_CG17835` | `NM_165839.3` | 3 of 4 | `NT_033778.4` | + | 11504935-11506068 | 1,134 | 6 | 161 | other_gap:11477273-11506069:gap=28795:shift=0 |
| `Dmel_CG42543` | `NM_001169887.2` | 19 of 23 | `NT_037436.4` | + | 7048965-7050172 | 1,208 | 123 | 15 | other_gap:7048964-7050551:gap=1586:shift=0 |
| `Dmel_CG8110` | `NM_001274622.1` | 6 of 14 | `NT_037436.4` | - | 7931250-7931754 | 505 | 36 | 18 | other_gap:7931755-7930763:gap=991:shift=0 |
| `Dmel_CG43749` | `NM_001274881.2` | 12 of 16 | `NT_037436.4` | - | 13877630-13883263 | 5,634 | 72 | 6 | other_gap:13883264-13874014:gap=9249:shift=0 |
| `Dmel_CG40160` | `NM_001276236.1` | 1 of 1 | `NT_037436.4` | + | 26215899-26224648 | 8,750 | 84 | 4,785 | other_gap:26222031-26224649:gap=2617:shift=0 |
| `Dmel_CG1347` | `NM_141316.2` | 2 of 5 | `NT_033777.3` | + | 5672734-5673489 | 756 | 21 | 3,071 | other_gap:5670587-5673490:gap=2902:shift=0 |
| `Dmel_CG31481` | `NM_206441.2` | 3 of 8 | `NT_033777.3` | - | 6711936-6727217 | 15,282 | 15 | 143 | other_gap:6739538-6711935:gap=27602:shift=0 |
| `Dmel_CG2747` | `NM_001275434.1` | 6 of 6 | `NT_033777.3` | - | 8017006-8017439 | 434 | 21 | 796 | other_gap:8018194-8017005:gap=1188:shift=0 |
| `Dmel_CR43261` | `NR_074019.1` | 2 of 6 | `NT_033777.3` | - | 16874315-16890071 | 15,757 | 56 | 6 | other_gap:16890072-16859155:gap=30916:shift=0 |
| `Dmel_CG3937` | `NM_001275730.1` | 5 of 18 | `NT_033777.3` | - | 17109723-17110213 | 491 | 336 | 15 | other_gap:17110214-17108849:gap=1364:shift=0 |
| `Dmel_CG31048` | `NM_001276119.1` | 9 of 12 | `NT_033777.3` | + | 28866171-28866316 | 146 | 18 | 207 | other_gap:28866072-28866317:gap=244:shift=0 |
| `Dmel_CG31000` | `NM_001260470.1` | 1 of 16 | `NT_033777.3` | - | 31979620-31981020 | 1,401 | 149 | 97 | other_gap:31980455-31979619:gap=835:shift=0 |
| `Dmel_CG40440` | `NM_001015502.3` | 5 of 5 | `NC_024512.1` | + | 1804359-1884719 | 80,361 | 335 | 127 | other_gap:1804358-1903959:gap=99600:shift=0 |

##### `no_row_at_gene`, `k13_w5`: 344 junctions

- 204 distinct introns, 186 transcripts, 111 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 20 / 124 / 719 / 2970.5 / 268107. **[ran]**
- The shorter of the two exons: 1 / 5 / 9 / 15 / 1580. With an exon under 20 bases: 317 (92.151%); under 30 bases: 323. **[ran]**
- Genes with the most such junctions: `Dmel_CG43368` 25, `Dmel_CG10632` 24, `Dmel_CG44099` 22, `Dmel_CG8502` 10, `Dmel_CG42667` 8, `Dmel_CG5627` 8, `Dmel_CG3151` 8, `Dmel_CG7100` 8. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_037436.4` 86 / 28,204, `NT_033777.3` 74 / 35,886, `NC_004354.4` 73 / 28,798, `NT_033778.4` 48 / 32,419, `NT_033779.5` 37 / 26,540, `NC_004353.4` 24 / 2,791, `NC_024512.1` 1 / 86, `NW_001846712.1` 1 / 1. **[ran]**
- Rows at the gene, by state: `no row` 344. **[ran]**

20 examples, spread evenly over the 344 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG12598` | `NM_001258541.2` | 1 of 7 | `NC_004354.4` | + | 1774196-1775735 | 1,540 | 471 | 3 | . |
| `Dmel_CG32677` | `NM_167239.4` | 12 of 14 | `NC_004354.4` | + | 10707823-10708066 | 244 | 6 | 768 | . |
| `Dmel_CG43368` | `NM_001014735.4` | 21 of 31 | `NC_004354.4` | - | 11954282-11956921 | 2,640 | 3 | 183 | . |
| `Dmel_CG5627` | `NM_001347811.1` | 20 of 22 | `NC_004354.4` | + | 15106450-15109696 | 3,247 | 9 | 73 | . |
| `Dmel_CG1693` | `NM_080712.7` | 6 of 7 | `NC_004354.4` | - | 21333958-21334038 | 81 | 12 | 937 | . |
| `Dmel_CG33114` | `NM_176013.2` | 8 of 22 | `NT_033779.5` | - | 11142648-11142775 | 128 | 109 | 1 | . |
| `Dmel_CG42238` | `NM_001273724.1` | 4 of 6 | `NT_033779.5` | - | 20993378-21019775 | 26,398 | 2 | 145 | . |
| `Dmel_CG8502` | `NM_001299415.1` | 4 of 5 | `NT_033778.4` | + | 12388534-12388922 | 389 | 16 | 164 | . |
| `Dmel_CG8938` | `NM_001274111.1` | 1 of 4 | `NT_033778.4` | - | 17095061-17099491 | 4,431 | 10 | 296 | . |
| `Dmel_CG13936` | `NM_001202092.1` | 3 of 4 | `NT_037436.4` | - | 1851497-1851661 | 165 | 310 | 12 | . |
| `Dmel_CG6502` | `NM_001274753.1` | 3 of 7 | `NT_037436.4` | - | 10636441-10636623 | 183 | 161 | 15 | . |
| `Dmel_CG10632` | `NM_001144471.3` | 8 of 11 | `NT_037436.4` | - | 12540463-12541181 | 719 | 6 | 73 | . |
| `Dmel_CG44099` | `NM_001038934.4` | 12 of 14 | `NT_037436.4` | - | 15852698-15859811 | 7,114 | 215 | 3 | . |
| `Dmel_CG9674` | `NM_001259875.2` | 4 of 15 | `NT_037436.4` | - | 16794840-16795250 | 411 | 1,087 | 3 | . |
| `Dmel_CG17816` | `NM_001104235.2` | 5 of 15 | `NT_033777.3` | - | 7868373-7870231 | 1,859 | 117 | 4 | . |
| `Dmel_CG11963` | `NM_001170088.2` | 7 of 9 | `NT_033777.3` | + | 8941317-8941407 | 91 | 3 | 425 | . |
| `Dmel_CG9593` | `NM_142236.2` | 1 of 2 | `NT_033777.3` | + | 15802288-15802339 | 52 | 13 | 430 | . |
| `Dmel_CG43095` | `NM_001260321.2` | 1 of 1 | `NT_033777.3` | - | 22771698-22771758 | 61 | 12 | 542 | . |
| `Dmel_CG42314` | `NM_001201587.2` | 17 of 17 | `NC_004353.4` | - | 329429-337535 | 8,107 | 12 | 1,236 | . |
| `Dmel_CG40635` | `NM_001110696.2` | 1 of 1 | `NW_001846712.1` | - | 815-868 | 54 | 11 | 253 | . |

#### Control at the annotated genes, Release 6, `k15_w5`

| Outcome | Junctions | Share | Distinct introns | Share |
|---|---:|---:|---:|---:|
| `exact` | 153,997 | 99.518% | 59,821 | 99.309% |
| `exact_after_shift` | 50 | 0.032% | 37 | 0.061% |
| `intron_elsewhere_in_gene` | 37 | 0.024% | 23 | 0.038% |
| `uninformative` | 0 | 0.000% | 0 | 0.000% |
| `no_intron_at_gene` | 147 | 0.095% | 72 | 0.120% |
| `other_gap_at_gene` | 159 | 0.103% | 89 | 0.148% |
| `no_row_at_gene` | 353 | 0.228% | 195 | 0.324% |
| all | 154,743 | 100% | 60,237 | 100% |

`exact`, `exact_after_shift`, or `uninformative`: 154,047 of 154,743 junctions (99.550%) and 59,858 of 60,237 distinct introns (99.371%). `also_without_intron_at_gene`: 7. Rows at the gene by state: `intron_like` 154,403, `no_intron` 214, `other_gap` 246. **[ran]**

All 154,743 junctions, for comparison: intron length minimum / quartile 1 / median / quartile 3 / maximum 20 / 63 / 104 / 756 / 268107; the shorter of the two exons 1 / 106 / 155 / 239 / 6799; junctions with an exon under 20 bases next to them: 664. **[ran]**

##### `exact_after_shift`, `k15_w5`: 50 junctions

- 37 distinct introns, 49 transcripts, 36 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 23 / 73.25 / 1518 / 7605.5 / 158159. **[ran]**
- The shorter of the two exons: 26 / 101.75 / 159.5 / 343 / 715. With an exon under 20 bases: 0 (0.000%); under 30 bases: 1. **[ran]**
- Genes with the most such junctions: `Dmel_CG3019` 4, `Dmel_CG9492` 4, `Dmel_CG34355` 4, `Dmel_CG42275` 2, `Dmel_CG9035` 2, `Dmel_CG18177` 2, `Dmel_CG14865` 2, `Dmel_CG45930` 2. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 16 / 35,886, `NC_004354.4` 13 / 28,798, `NT_033778.4` 8 / 32,419, `NT_033779.5` 7 / 26,540, `NT_037436.4` 3 / 28,204, `NC_024512.1` 2 / 86, `NW_007931121.1` 1 / 2. **[ran]**
- Rows at the gene, by state: `intron_like` 50. **[ran]**
- `gap_shift` of the rows with the intron: -8: 1, -6: 1, -5: 1, -4: 3, -3: 3, -2: 2, -1: 6, 1: 4, 2: 3, 3: 2, 4: 13, 5: 4, 6: 5, 7: 1, 8: 1. **[ran]**

##### `no_intron_at_gene`, `k15_w5`: 147 junctions

- 82 distinct introns, 147 transcripts, 76 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 48 / 111.5 / 460 / 2114 / 69363. **[ran]**
- The shorter of the two exons: 2 / 6 / 12 / 18 / 6547. With an exon under 20 bases: 126 (85.714%); under 30 bases: 138. **[ran]**
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG4399` 4, `Dmel_CG18102` 4, `Dmel_CG32521` 4. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 51 / 35,886, `NC_004354.4` 38 / 28,798, `NT_037436.4` 23 / 28,204, `NT_033779.5` 18 / 26,540, `NT_033778.4` 13 / 32,419, `NC_004353.4` 4 / 2,791. **[ran]**
- Rows at the gene, by state: `no_intron` 164, `other_gap` 2. **[ran]**

20 examples, spread evenly over the 147 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 2 of 7 | `NC_004354.4` | + | 2018005-2018079 | 75 | 3,663 | 7 | no_intron:2018004-2018007:gap=2:shift=0 |
| `Dmel_CG33181` | `NM_001103440.2` | 2 of 10 | `NC_004354.4` | + | 8509467-8510569 | 1,103 | 11 | 135 | no_intron:8510569-8510570:gap=0:shift=0 |
| `Dmel_CG11727` | `NM_132488.5` | 4 of 8 | `NC_004354.4` | - | 11436793-11437022 | 230 | 115 | 18 | no_intron:11437023-11437022:gap=0:shift=0 |
| `Dmel_CR46473` | `NR_167854.1` | 1 of 1 | `NC_004354.4` | - | 14252816-14253253 | 438 | 5,983 | 36 | no_intron:14252816-14252815:gap=0:shift=0; no_intron:14253002-14253001:gap=0:shift=0 |
| `Dmel_CG9579` | `NM_001169333.2` | 3 of 4 | `NC_004354.4` | - | 20171932-20172040 | 109 | 182 | 3 | no_intron:20172041-20172040:gap=0:shift=0 |
| `Dmel_CG9171` | `NM_001169420.3` | 2 of 7 | `NT_033779.5` | - | 5787985-5799117 | 11,133 | 160 | 20 | no_intron:5799118-5799116:gap=1:shift=0 |
| `Dmel_CG43756` | `NM_164757.2` | 9 of 12 | `NT_033779.5` | - | 7649201-7649303 | 103 | 211 | 12 | no_intron:7649304-7649303:gap=0:shift=0 |
| `Dmel_CG15825` | `NM_001273641.1` | 2 of 4 | `NT_033779.5` | - | 19385706-19385779 | 74 | 13 | 36 | no_intron:19385706-19385705:gap=0:shift=0 |
| `Dmel_CG11895` | `NM_001299362.1` | 6 of 7 | `NT_033778.4` | + | 10718316-10718835 | 520 | 7 | 65 | no_intron:10718835-10718836:gap=0:shift=0 |
| `Dmel_CG13895` | `NM_001274291.1` | 2 of 3 | `NT_037436.4` | - | 707700-707889 | 190 | 114 | 21 | no_intron:707890-707889:gap=0:shift=0 |
| `Dmel_CG8110` | `NM_168245.3` | 8 of 14 | `NT_037436.4` | - | 7930746-7931231 | 486 | 18 | 58 | no_intron:7930746-7930745:gap=0:shift=0 |
| `Dmel_CG10738` | `NM_168547.2` | 8 of 15 | `NT_037436.4` | + | 13462108-13462202 | 95 | 6 | 91 | no_intron:13462202-13462203:gap=0:shift=0 |
| `Dmel_CG32490` | `NM_001170029.2` | 4 of 6 | `NT_033777.3` | + | 4288084-4295128 | 7,045 | 12 | 158 | no_intron:4295128-4295129:gap=0:shift=0 |
| `Dmel_CG2082` | `NM_001170047.1` | 6 of 9 | `NT_033777.3` | - | 5761243-5761645 | 403 | 72 | 6 | no_intron:5761646-5761643:gap=2:shift=0 |
| `Dmel_CG2943` | `NM_141490.2` | 5 of 12 | `NT_033777.3` | - | 7905386-7905690 | 305 | 21 | 335 | no_intron:7905386-7905385:gap=0:shift=0 |
| `Dmel_CG2747` | `NM_001275435.1` | 6 of 7 | `NT_033777.3` | - | 8017461-8018207 | 747 | 3,742 | 21 | no_intron:8018208-8018207:gap=0:shift=0 |
| `Dmel_CR43261` | `NR_048412.2` | 4 of 7 | `NT_033777.3` | - | 16859149-16874308 | 15,160 | 6 | 38 | no_intron:16859149-16859148:gap=0:shift=0 |
| `Dmel_CG5685` | `NM_001300505.1` | 4 of 9 | `NT_033777.3` | + | 21008737-21011266 | 2,530 | 15 | 149 | no_intron:21011264-21011267:gap=2:shift=0 |
| `Dmel_CG33203` | `NM_001144647.3` | 5 of 7 | `NT_033777.3` | - | 28872436-28872519 | 84 | 138 | 9 | no_intron:28872520-28872519:gap=0:shift=0 |
| `Dmel_CG34403` | `NM_001258476.2` | 1 of 13 | `NC_004353.4` | + | 69982-72320 | 2,339 | 656 | 15 | no_intron:69981-69982:gap=0:shift=0 |

##### `intron_elsewhere_in_gene`, `k15_w5`: 37 junctions

- 25 distinct introns, 37 transcripts, 22 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 56 / 618 / 1697 / 8123 / 80361. **[ran]**
- The shorter of the two exons: 5 / 15 / 61 / 200 / 1444. With an exon under 20 bases: 13 (35.135%); under 30 bases: 14. **[ran]**
- Genes with the most such junctions: `Dmel_CG1354` 5, `Dmel_CG4399` 4, `Dmel_CG32521` 4, `Dmel_CG33196` 3, `Dmel_CR46037` 2, `Dmel_CG12787` 2, `Dmel_CG34381` 2, `Dmel_CG5014` 1. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NC_004354.4` 20 / 28,798, `NT_033779.5` 10 / 26,540, `NT_033778.4` 2 / 32,419, `NT_033777.3` 2 / 35,886, `NC_024512.1` 2 / 86, `NC_004353.4` 1 / 2,791. **[ran]**
- Rows at the gene, by state: `intron_like` 83. **[ran]**

20 examples, spread evenly over the 37 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4399` | `NM_080125.5` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG4399` | `NM_001297869.1` | 3 of 7 | `NC_004354.4` | + | 2018087-2018704 | 618 | 7 | 234 | intron_like:2018012-2018705:gap=692:shift=0 |
| `Dmel_CG5014` | `NM_206625.2` | 5 of 7 | `NC_004354.4` | + | 3951901-3952002 | 102 | 72 | 39 | intron_like:3951901-3952003:gap=101:shift=-7 |
| `Dmel_CG33181` | `NM_001103440.2` | 1 of 10 | `NC_004354.4` | + | 8490016-8509455 | 19,440 | 201 | 11 | intron_like:8490015-8510556:gap=20540:shift=0 |
| `Dmel_CG1354` | `NM_132352.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_167201.4` | 3 of 5 | `NC_004354.4` | + | 9779243-9780240 | 998 | 191 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG1354` | `NM_001272460.1` | 1 of 3 | `NC_004354.4` | + | 9779243-9780240 | 998 | 285 | 61 | intron_like:9779246-9780241:gap=994:shift=0 |
| `Dmel_CG32580` | `NM_167482.4` | 9 of 13 | `NC_004354.4` | + | 16052390-16052465 | 76 | 2,977 | 969 | intron_like:16054671-16054748:gap=76:shift=0; intron_like:16055526-16055603:gap=76:shift=0; intron_like:16056096-16056173:gap=76:shift=0; intron_like:1605638... |
| `Dmel_CG32521` | `NM_167734.2` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CG32521` | `NM_167736.3` | 2 of 4 | `NC_004354.4` | - | 21211800-21279181 | 67,382 | 5 | 113 | intron_like:21281042-21211799:gap=69242:shift=0 |
| `Dmel_CR46037` | `NR_167803.1` | 2 of 2 | `NC_004354.4` | + | 21640865-21681408 | 40,544 | 6,500 | 198 | intron_like:21640865-21681409:gap=40543:shift=0 |
| `Dmel_CG33196` | `NM_001273103.1` | 14 of 81 | `NT_033779.5` | - | 4538828-4538912 | 85 | 1,444 | 3,584 | intron_like:4539832-4539746:gap=85:shift=0; intron_like:4537692-4537606:gap=85:shift=0; intron_like:4542272-4542186:gap=85:shift=0; intron_like:4539220-45391... |
| `Dmel_CG33196` | `NM_001258946.1` | 14 of 46 | `NT_033779.5` | - | 4538828-4538912 | 85 | 1,444 | 3,584 | intron_like:4541666-4541580:gap=85:shift=0; intron_like:4539220-4539134:gap=85:shift=0; intron_like:4537692-4537606:gap=85:shift=0; intron_like:4541054-45409... |
| `Dmel_CG12787` | `NM_175967.2` | 1 of 10 | `NT_033779.5` | - | 4926351-4928193 | 1,843 | 200 | 522 | intron_like:4928194-4926346:gap=1847:shift=0 |
| `Dmel_CG34381` | `NM_001103622.2` | 6 of 9 | `NT_033779.5` | + | 5851827-5852883 | 1,057 | 351 | 15 | intron_like:5851826-5852977:gap=1150:shift=0 |
| `Dmel_CG2637` | `NM_001259179.2` | 7 of 8 | `NT_033779.5` | + | 20740299-20748119 | 7,821 | 1,107 | 1,269 | intron_like:20740300-20748120:gap=7819:shift=9 |
| `Dmel_CG1358` | `NM_136457.6` | 1 of 10 | `NT_033778.4` | - | 7608459-7613608 | 5,150 | 927 | 37 | intron_like:7613609-7608457:gap=5151:shift=0 |
| `Dmel_CG3143` | `NM_001316497.1` | 6 of 10 | `NT_033777.3` | + | 14080464-14080692 | 229 | 225 | 223 | intron_like:14080464-14080693:gap=228:shift=-1 |
| `Dmel_CG32850` | `NM_001272124.1` | 3 of 3 | `NC_004353.4` | + | 320040-328162 | 8,123 | 588 | 3,225 | intron_like:320040-328163:gap=8122:shift=4 |
| `Dmel_CG40440` | `NM_001015502.3` | 5 of 5 | `NC_024512.1` | + | 1804359-1884719 | 80,361 | 335 | 127 | intron_like:1804358-1899640:gap=95281:shift=0 |

##### `other_gap_at_gene`, `k15_w5`: 159 junctions

- 93 distinct introns, 157 transcripts, 79 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 54 / 174 / 521 / 4225 / 69471. **[ran]**
- The shorter of the two exons: 3 / 9 / 15 / 21 / 2977. With an exon under 20 bases: 111 (69.811%); under 30 bases: 122. **[ran]**
- Genes with the most such junctions: `Dmel_CR43261` 9, `Dmel_CG43756` 6, `Dmel_CG8110` 6, `Dmel_CG1338` 5, `Dmel_CG42543` 5, `Dmel_CG2082` 5, `Dmel_CG31000` 5, `Dmel_CG18102` 4. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_033777.3` 59 / 35,886, `NC_004354.4` 32 / 28,798, `NT_037436.4` 26 / 28,204, `NT_033779.5` 21 / 26,540, `NT_033778.4` 16 / 32,419, `NC_004353.4` 4 / 2,791, `NC_024512.1` 1 / 86. **[ran]**
- Rows at the gene, by state: `other_gap` 174. **[ran]**

20 examples, spread evenly over the 159 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG4376` | `NM_001272235.1` | 9 of 10 | `NC_004354.4` | - | 2026910-2027183 | 274 | 6 | 1,135 | other_gap:2027280-2026909:gap=370:shift=0 |
| `Dmel_CG34408` | `NM_001298147.1` | 11 of 15 | `NC_004354.4` | + | 10226656-10226971 | 316 | 141 | 18 | other_gap:10226655-10227377:gap=721:shift=0 |
| `Dmel_CG18102` | `NM_001169297.2` | 10 of 16 | `NC_004354.4` | + | 15899075-15899443 | 369 | 120 | 12 | other_gap:15899074-15901531:gap=2456:shift=0 |
| `Dmel_CG18000` | `NM_057729.4` | 4 of 7 | `NC_004354.4` | - | 20233444-20234774 | 1,331 | 128 | 21 | other_gap:20234775-20230621:gap=4153:shift=4 |
| `Dmel_CG9171` | `NM_001169420.3` | 3 of 7 | `NT_033779.5` | - | 5771210-5787964 | 16,755 | 20 | 259 | other_gap:5799095-5771209:gap=27885:shift=0 |
| `Dmel_CG6686` | `NM_164977.3` | 1 of 6 | `NT_033779.5` | - | 11987513-11987695 | 183 | 344 | 18 | other_gap:11987696-11987415:gap=280:shift=2 |
| `Dmel_CG15825` | `NM_001169542.2` | 1 of 4 | `NT_033779.5` | - | 19385793-19386086 | 294 | 119 | 13 | other_gap:19386087-19385716:gap=370:shift=3 |
| `Dmel_CR45139` | `NR_125411.1` | 1 of 1 | `NT_033778.4` | + | 3943883-3949321 | 5,439 | 170 | 436 | other_gap:3948053-3949322:gap=1268:shift=0; other_gap:3943882-3945151:gap=1268:shift=0 |
| `Dmel_CG30187` | `NM_166570.4` | 4 of 6 | `NT_033778.4` | - | 22917550-22917633 | 84 | 564 | 16 | other_gap:22917634-22917480:gap=153:shift=0 |
| `Dmel_CG42543` | `NM_001300032.1` | 19 of 23 | `NT_037436.4` | + | 7049577-7050172 | 596 | 27 | 15 | other_gap:7049576-7050551:gap=974:shift=0 |
| `Dmel_CG42268` | `NM_168366.4` | 11 of 12 | `NT_037436.4` | - | 9735681-9735970 | 290 | 22 | 9 | other_gap:9735971-9735298:gap=672:shift=0 |
| `Dmel_CG42637` | `NM_001007095.3` | 4 of 18 | `NT_037436.4` | - | 19726874-19780039 | 53,166 | 240 | 226 | other_gap:19780040-19758288:gap=21751:shift=0 |
| `Dmel_CG14670` | `NM_001275355.1` | 3 of 11 | `NT_033777.3` | + | 5476319-5476540 | 222 | 13 | 1,007 | other_gap:5475816-5476541:gap=724:shift=0 |
| `Dmel_CG31481` | `NM_057321.5` | 3 of 8 | `NT_033777.3` | - | 6711951-6727217 | 15,267 | 15 | 158 | other_gap:6739538-6711950:gap=27587:shift=0 |
| `Dmel_CG11052` | `NM_001260049.1` | 3 of 4 | `NT_033777.3` | - | 8008662-8008775 | 114 | 17 | 110 | other_gap:8008829-8008661:gap=167:shift=0 |
| `Dmel_CR43261` | `NR_074020.1` | 2 of 6 | `NT_033777.3` | - | 16874315-16890071 | 15,757 | 56 | 6 | other_gap:16890072-16859155:gap=30916:shift=0 |
| `Dmel_CR43261` | `NR_074025.1` | 3 of 5 | `NT_033777.3` | - | 16874315-16890071 | 15,757 | 56 | 6 | other_gap:16890072-16859155:gap=30916:shift=0 |
| `Dmel_CG1842` | `NM_079817.3` | 1 of 46 | `NT_033777.3` | + | 28488066-28488192 | 127 | 1,113 | 21 | other_gap:28488065-28488732:gap=666:shift=0 |
| `Dmel_CG31000` | `NM_176603.3` | 2 of 15 | `NT_033777.3` | - | 31979620-31981866 | 2,247 | 60 | 97 | other_gap:31984126-31979619:gap=4506:shift=0 |
| `Dmel_CG45785` | `NM_001111012.3` | 1 of 15 | `NC_024512.1` | + | 337507-350630 | 13,124 | 1,126 | 104 | other_gap:348740-350631:gap=1890:shift=0 |

##### `no_row_at_gene`, `k15_w5`: 353 junctions

- 215 distinct introns, 197 transcripts, 121 genes. **[ran]**
- Intron length, minimum / quartile 1 / median / quartile 3 / maximum: 20 / 113 / 641 / 2941 / 268107. **[ran]**
- The shorter of the two exons: 1 / 6 / 10 / 15 / 1580. With an exon under 20 bases: 325 (92.068%); under 30 bases: 332. **[ran]**
- Genes with the most such junctions: `Dmel_CG43368` 25, `Dmel_CG10632` 24, `Dmel_CG44099` 22, `Dmel_CG8502` 10, `Dmel_CG42667` 8, `Dmel_CG5627` 8, `Dmel_CG3151` 8, `Dmel_CG7100` 8. **[ran]**
- By sequence (junctions of this outcome / all junctions annotated on it): `NT_037436.4` 90 / 28,204, `NT_033777.3` 77 / 35,886, `NC_004354.4` 71 / 28,798, `NT_033778.4` 49 / 32,419, `NT_033779.5` 40 / 26,540, `NC_004353.4` 24 / 2,791, `NC_024512.1` 1 / 86, `NW_001846712.1` 1 / 1. **[ran]**
- Rows at the gene, by state: `no row` 353. **[ran]**

20 examples, spread evenly over the 353 lines of this outcome in the order of `control.tsv` **[ran]**:

| Gene | Transcript | Junction of | Sequence | Strand | Intron | Intron length | Exon before | Exon after | Rows at the gene |
|---|---|---:|---|---|---|---:|---:|---:|---|
| `Dmel_CG12598` | `NM_001258541.2` | 1 of 7 | `NC_004354.4` | + | 1774196-1775735 | 1,540 | 471 | 3 | . |
| `Dmel_CR32665` | `NR_047795.2` | 1 of 3 | `NC_004354.4` | + | 11579125-11579385 | 261 | 60 | 14 | . |
| `Dmel_CG43368` | `NM_001258707.2` | 20 of 33 | `NC_004354.4` | - | 11960081-11962019 | 1,939 | 84 | 6 | . |
| `Dmel_CG5627` | `NM_001347809.1` | 19 of 21 | `NC_004354.4` | + | 15106450-15109696 | 3,247 | 9 | 73 | . |
| `Dmel_CG3151` | `NM_057589.3` | 5 of 7 | `NT_033779.5` | + | 2962287-2962585 | 299 | 15 | 280 | . |
| `Dmel_CG4551` | `NM_001038818.1` | 2 of 10 | `NT_033779.5` | - | 14222082-14229531 | 7,450 | 5 | 65 | . |
| `Dmel_CG34212` | `NM_001201937.2` | 1 of 1 | `NT_033778.4` | - | 6050220-6050274 | 55 | 12 | 346 | . |
| `Dmel_CG8502` | `NM_001299416.1` | 4 of 5 | `NT_033778.4` | + | 12388534-12388922 | 389 | 16 | 164 | . |
| `Dmel_CG17818` | `NM_137404.5` | 3 of 6 | `NT_033778.4` | - | 17696937-17697831 | 895 | 89 | 8 | . |
| `Dmel_CG13936` | `NM_139412.2` | 4 of 4 | `NT_037436.4` | - | 1851419-1851484 | 66 | 12 | 147 | . |
| `Dmel_CG18815` | `NM_001274789.1` | 4 of 5 | `NT_037436.4` | + | 11629505-11629580 | 76 | 544 | 18 | . |
| `Dmel_CG10632` | `NM_168503.5` | 5 of 11 | `NT_037436.4` | - | 12544322-12545402 | 1,081 | 3 | 3 | . |
| `Dmel_CG44099` | `NM_001038935.3` | 14 of 16 | `NT_037436.4` | - | 15852698-15858100 | 5,403 | 51 | 3 | . |
| `Dmel_CG9674` | `NM_001275044.1` | 5 of 15 | `NT_037436.4` | - | 16794666-16794836 | 171 | 3 | 167 | . |
| `Dmel_CG2336` | `NM_169148.5` | 2 of 2 | `NT_033777.3` | + | 6581011-6581072 | 62 | 15 | 1,199 | . |
| `Dmel_CG11963` | `NM_001170088.2` | 7 of 9 | `NT_033777.3` | + | 8941317-8941407 | 91 | 3 | 425 | . |
| `Dmel_CG9593` | `NM_142236.2` | 1 of 2 | `NT_033777.3` | + | 15802288-15802339 | 52 | 13 | 430 | . |
| `Dmel_CG43093` | `NM_001260319.1` | 1 of 1 | `NT_033777.3` | - | 22770236-22770292 | 57 | 15 | 461 | . |
| `Dmel_CG42314` | `NM_001201587.2` | 16 of 17 | `NC_004353.4` | - | 337548-342921 | 5,374 | 139 | 12 | . |
| `Dmel_CG40635` | `NM_001110696.2` | 1 of 1 | `NW_001846712.1` | - | 815-868 | 54 | 11 | 253 | . |

Candidates of the two extra settings:

#### Candidates, `k13_w5`

| | `ref` | `iso1` | `a4` | `a4old` |
|---|---:|---:|---:|---:|
| Records read by the junction script | 73,958 | 105,847 | 109,000 | 97,331 |
| Alignments covering no junction | 34,311 | 60,766 | 65,256 | 54,466 |
| Rows of the junction table | 164,646 | 171,042 | 169,625 | 169,010 |
| Rows in state `intron_like` | 161,118 | 164,786 | 161,679 | 161,647 |
| Rows in state `no_intron` | 2,028 | 3,807 | 3,939 | 3,542 |
| Rows in state `other_gap` | 1,500 | 2,449 | 4,007 | 3,821 |
| Rows in state `uninformative` | 0 | 0 | 0 | 0 |
| Junctions without a row | 340 | 389 | 474 | 547 |
| Junctions with a place without the intron | 879 | 907 | 987 | 974 |
| Places left out for the identity of a flank | 1,043 | 1,116 | 1,273 | 1,161 |
| **Candidate rows** | 1,812 | 3,807 | 3,939 | 3,542 |
| of them with a shifted gap | 0 | 0 | 0 | 0 |
| Junctions they belong to | 748 | 907 | 987 | 974 |
| Transcripts | 428 | 584 | 649 | 640 |
| Genes | 180 | 250 | 288 | 282 |
| **Stretches of the assembly** | 727 | 1,573 | 1,571 | 1,251 |
| Stretches, best alignment identity `0.99_and_above` | 91 | 396 | 425 | 330 |
| Stretches, best alignment identity `0.95_and_above` | 207 | 469 | 415 | 285 |
| Stretches, best alignment identity `0.90_and_above` | 133 | 193 | 202 | 128 |
| Stretches, best alignment identity `0.85_and_above` | 93 | 131 | 137 | 108 |
| Stretches, best alignment identity `0.80_and_above` | 95 | 276 | 273 | 281 |
| Stretches, best alignment identity `0.75_and_above` | 100 | 100 | 108 | 108 |
| Stretches, best alignment identity `under_0.75` | 8 | 8 | 11 | 11 |
| Stretches with 1 rows | 510 | 1,020 | 990 | 730 |
| Stretches with 2 rows | 62 | 197 | 216 | 154 |
| Stretches with 3 rows | 21 | 32 | 35 | 34 |
| Stretches with 4 rows | 54 | 146 | 152 | 152 |
| Stretches with 5 or more rows | 80 | 178 | 178 | 181 |
| Rows, weaker flank identity 0.6 to under 0.7 | 658 | 1,440 | 1,458 | 1,375 |
| Rows, weaker flank identity 0.7 to under 0.8 | 496 | 938 | 1,039 | 1,017 |
| Rows, weaker flank identity 0.8 to under 0.9 | 251 | 349 | 346 | 338 |
| Rows, weaker flank identity 0.9 to under 1.0 | 199 | 776 | 755 | 516 |
| Rows, weaker flank identity 1.0 | 208 | 304 | 341 | 296 |
| Rows in state `intron_like` that are not candidates (for `ref`: not at the annotated gene) | 6,704 | 164,786 | 161,679 | 161,647 |
| Rows in state `other_gap` that are not candidates (for `ref`: not at the annotated gene) | 1,282 | 2,449 | 4,007 | 3,821 |

- `ref`: rows without the intron that do not lie at the annotated gene. **[read]** (the summary script)
- `iso1`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)
- `a4`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)
- `a4old`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)

#### Candidates, `k15_w5`

| | `ref` | `iso1` | `a4` | `a4old` |
|---|---:|---:|---:|---:|
| Records read by the junction script | 69,131 | 91,165 | 98,528 | 84,127 |
| Alignments covering no junction | 30,418 | 51,522 | 56,604 | 43,037 |
| Rows of the junction table | 163,302 | 164,003 | 167,674 | 166,355 |
| Rows in state `intron_like` | 160,487 | 160,053 | 161,299 | 160,510 |
| Rows in state `no_intron` | 1,397 | 2,214 | 2,423 | 1,987 |
| Rows in state `other_gap` | 1,418 | 1,736 | 3,952 | 3,858 |
| Rows in state `uninformative` | 0 | 0 | 0 | 0 |
| Junctions without a row | 347 | 395 | 492 | 565 |
| Junctions with a place without the intron | 704 | 718 | 770 | 763 |
| Places left out for the identity of a flank | 856 | 887 | 1,074 | 981 |
| **Candidate rows** | 1,183 | 2,214 | 2,423 | 1,987 |
| of them with a shifted gap | 0 | 0 | 0 | 0 |
| Junctions they belong to | 563 | 718 | 770 | 763 |
| Transcripts | 298 | 453 | 510 | 503 |
| Genes | 129 | 203 | 238 | 234 |
| **Stretches of the assembly** | 482 | 1,210 | 1,304 | 948 |
| Stretches, best alignment identity `0.99_and_above` | 130 | 396 | 466 | 362 |
| Stretches, best alignment identity `0.95_and_above` | 130 | 399 | 414 | 261 |
| Stretches, best alignment identity `0.90_and_above` | 69 | 186 | 192 | 117 |
| Stretches, best alignment identity `0.85_and_above` | 49 | 121 | 119 | 93 |
| Stretches, best alignment identity `0.80_and_above` | 44 | 49 | 46 | 48 |
| Stretches, best alignment identity `0.75_and_above` | 57 | 56 | 64 | 64 |
| Stretches, best alignment identity `under_0.75` | 3 | 3 | 3 | 3 |
| Stretches with 1 rows | 354 | 934 | 990 | 701 |
| Stretches with 2 rows | 43 | 167 | 200 | 137 |
| Stretches with 3 rows | 14 | 23 | 26 | 23 |
| Stretches with 4 rows | 28 | 37 | 36 | 35 |
| Stretches with 5 or more rows | 43 | 49 | 52 | 52 |
| Rows, weaker flank identity 0.6 to under 0.7 | 297 | 508 | 524 | 422 |
| Rows, weaker flank identity 0.7 to under 0.8 | 298 | 382 | 442 | 436 |
| Rows, weaker flank identity 0.8 to under 0.9 | 240 | 333 | 349 | 334 |
| Rows, weaker flank identity 0.9 to under 1.0 | 190 | 659 | 742 | 497 |
| Rows, weaker flank identity 1.0 | 158 | 332 | 366 | 298 |
| Rows in state `intron_like` that are not candidates (for `ref`: not at the annotated gene) | 6,084 | 160,053 | 161,299 | 160,510 |
| Rows in state `other_gap` that are not candidates (for `ref`: not at the annotated gene) | 1,172 | 1,736 | 3,952 | 3,858 |

- `ref`: rows without the intron that do not lie at the annotated gene. **[read]** (the summary script)
- `iso1`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)
- `a4`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)
- `a4old`: rows without the intron (the assembly has no annotation). **[read]** (the summary script)

Places of the two extra settings:

#### Places, `k13_w5`

| | `ref` | `iso1` | `a4` | `a4old` |
|---|---:|---:|---:|---:|
| Places | 793 | 1,573 | 1,571 | 1,251 |
| `left_flank` is `contig_end` | 27 | 6 | 5 | 8 |
| `left_flank` is `gap` | 3 | 0 | 0 | 3 |
| `left_flank` is `ok` | 763 | 1,567 | 1,566 | 1,240 |
| `right_flank` is `contig_end` | 13 | 5 | 7 | 10 |
| `right_flank` is `gap` | 6 | 0 | 0 | 0 |
| `right_flank` is `ok` | 774 | 1,568 | 1,564 | 1,241 |
| Flanks written (records in `flanks.fa`) | 1,537 | 3,135 | 3,130 | 2,481 |
| Places with both flanks written | 745 | 1,562 | 1,559 | 1,230 |
| Length of a place, minimum / quartile 1 / median / quartile 3 / maximum | 44 / 330 / 557 / 875 / 23717 | 44 / 379 / 632 / 2051 / 24362 | 44 / 378 / 608 / 1800.5 / 26656 | 44 / 356 / 563 / 1373 / 25614 |
| Junctions of a place, minimum / quartile 1 / median / quartile 3 / maximum | 1 / 1 / 1 / 1 / 8 | 1 / 1 / 1 / 1 / 8 | 1 / 1 / 1 / 1 / 8 | 1 / 1 / 1 / 1 / 8 |

Places per sequence of `ref`, the ten with the most (73 of 1,870 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `NT_033777.3` | 32,079,331 | 171 | 5.3 |
| `NT_037436.4` | 28,110,227 | 146 | 5.2 |
| `NC_004354.4` | 23,542,271 | 131 | 5.6 |
| `NT_033779.5` | 23,513,712 | 128 | 5.4 |
| `NT_033778.4` | 25,286,936 | 109 | 4.3 |
| `NC_024512.1` | 3,667,352 | 26 | 7.1 |
| `NC_004353.4` | 1,348,131 | 7 | 5.2 |
| `NW_007931121.1` | 76,973 | 6 | 77.9 |
| `NW_007931076.1` | 76,224 | 4 | 52.5 |
| `NW_007931115.1` | 31,460 | 2 | 63.6 |
| everything else (1,860 sequences) | 5,993,385 | 63 | 10.5 |

Places per sequence of `iso1`, the ten with the most (64 of 211 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM090846.1` | 24,266,334 | 311 | 12.8 |
| `CM090845.1` | 27,447,821 | 226 | 8.2 |
| `CM090849.1` | 34,070,894 | 196 | 5.8 |
| `CM090848.1` | 28,948,966 | 167 | 5.8 |
| `CM090847.1` | 25,878,355 | 147 | 5.7 |
| `JBEUIO010000187.1` | 2,582,040 | 90 | 34.9 |
| `JBEUIO010000051.1` | 697,092 | 42 | 60.3 |
| `JBEUIO010000022.1` | 802,127 | 36 | 44.9 |
| `JBEUIO010000198.1` | 476,290 | 33 | 69.3 |
| `JBEUIO010000145.1` | 478,838 | 29 | 60.6 |
| everything else (201 sequences) | 22,908,383 | 296 | 12.9 |

Places per sequence of `a4`, the ten with the most (90 of 258 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM090840.1` | 24,085,515 | 332 | 13.8 |
| `CM090839.1` | 27,727,683 | 230 | 8.3 |
| `CM090843.1` | 34,418,861 | 208 | 6.0 |
| `CM090842.1` | 28,897,970 | 157 | 5.4 |
| `CM090841.1` | 25,269,289 | 140 | 5.5 |
| `JBEUIN010000017.1` | 452,650 | 32 | 70.7 |
| `JBEUIN010000015.1` | 465,067 | 29 | 62.4 |
| `JBEUIN010000010.1` | 1,093,549 | 26 | 23.8 |
| `JBEUIN010000024.1` | 313,807 | 24 | 76.5 |
| `JBEUIN010000021.1` | 368,029 | 23 | 62.5 |
| everything else (248 sequences) | 27,146,811 | 370 | 13.6 |

Places per sequence of `a4old`, the ten with the most (115 of 160 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM008269.1` | 23,785,505 | 216 | 9.1 |
| `CM008272.1` | 31,815,305 | 181 | 5.7 |
| `CM008271.1` | 29,305,389 | 151 | 5.2 |
| `CM008268.1` | 23,611,144 | 147 | 6.2 |
| `CM008270.1` | 25,479,258 | 145 | 5.7 |
| `NDWT01000073.1` | 75,848 | 28 | 369.2 |
| `NDWT01000123.1` | 67,079 | 23 | 342.9 |
| `NDWT01000126.1` | 61,680 | 20 | 324.3 |
| `NDWT01000125.1` | 46,251 | 19 | 410.8 |
| `NDWT01000124.1` | 36,220 | 15 | 414.1 |
| everything else (150 sequences) | 9,841,683 | 306 | 31.1 |

#### Places, `k15_w5`

| | `ref` | `iso1` | `a4` | `a4old` |
|---|---:|---:|---:|---:|
| Places | 552 | 1,210 | 1,304 | 948 |
| `left_flank` is `contig_end` | 18 | 6 | 5 | 9 |
| `left_flank` is `gap` | 2 | 0 | 0 | 0 |
| `left_flank` is `ok` | 532 | 1,204 | 1,299 | 939 |
| `right_flank` is `contig_end` | 7 | 4 | 7 | 9 |
| `right_flank` is `gap` | 4 | 0 | 0 | 0 |
| `right_flank` is `ok` | 541 | 1,206 | 1,297 | 939 |
| Flanks written (records in `flanks.fa`) | 1,073 | 2,410 | 2,596 | 1,878 |
| Places with both flanks written | 522 | 1,200 | 1,292 | 930 |
| Length of a place, minimum / quartile 1 / median / quartile 3 / maximum | 44 / 354.75 / 673.5 / 1521.25 / 22259 | 44 / 405.25 / 684 / 2701 / 23631 | 44 / 405 / 696 / 2698.25 / 26687 | 44 / 401.25 / 696 / 2422 / 25246 |
| Junctions of a place, minimum / quartile 1 / median / quartile 3 / maximum | 1 / 1 / 1 / 1 / 8 | 1 / 1 / 1 / 1 / 8 | 1 / 1 / 1 / 1 / 8 | 1 / 1 / 1 / 1 / 8 |

Places per sequence of `ref`, the ten with the most (47 of 1,870 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `NT_033777.3` | 32,079,331 | 138 | 4.3 |
| `NT_037436.4` | 28,110,227 | 113 | 4.0 |
| `NC_004354.4` | 23,542,271 | 104 | 4.4 |
| `NT_033778.4` | 25,286,936 | 76 | 3.0 |
| `NT_033779.5` | 23,513,712 | 55 | 2.3 |
| `NC_024512.1` | 3,667,352 | 14 | 3.8 |
| `NW_007931121.1` | 76,973 | 6 | 77.9 |
| `NC_004353.4` | 1,348,131 | 5 | 3.7 |
| `NW_007931076.1` | 76,224 | 3 | 39.4 |
| `NW_001844958.1` | 12,848 | 1 | 77.8 |
| everything else (1,860 sequences) | 6,011,997 | 37 | 6.2 |

Places per sequence of `iso1`, the ten with the most (61 of 211 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM090845.1` | 27,447,821 | 204 | 7.4 |
| `CM090849.1` | 34,070,894 | 191 | 5.6 |
| `CM090848.1` | 28,948,966 | 156 | 5.4 |
| `CM090847.1` | 25,878,355 | 139 | 5.4 |
| `CM090846.1` | 24,266,334 | 83 | 3.4 |
| `JBEUIO010000187.1` | 2,582,040 | 79 | 30.6 |
| `JBEUIO010000022.1` | 802,127 | 30 | 37.4 |
| `JBEUIO010000051.1` | 697,092 | 30 | 43.0 |
| `JBEUIO010000198.1` | 476,290 | 24 | 50.4 |
| `JBEUIO010000077.1` | 392,731 | 18 | 45.8 |
| everything else (201 sequences) | 22,994,490 | 256 | 11.1 |

Places per sequence of `a4`, the ten with the most (89 of 258 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM090839.1` | 27,727,683 | 223 | 8.0 |
| `CM090843.1` | 34,418,861 | 197 | 5.7 |
| `CM090842.1` | 28,897,970 | 144 | 5.0 |
| `CM090841.1` | 25,269,289 | 132 | 5.2 |
| `CM090840.1` | 24,085,515 | 105 | 4.4 |
| `JBEUIN010000017.1` | 452,650 | 32 | 70.7 |
| `JBEUIN010000015.1` | 465,067 | 31 | 66.7 |
| `JBEUIN010000010.1` | 1,093,549 | 25 | 22.9 |
| `JBEUIN010000024.1` | 313,807 | 24 | 76.5 |
| `JBEUIN010000008.1` | 1,393,433 | 23 | 16.5 |
| everything else (248 sequences) | 26,121,407 | 368 | 14.1 |

Places per sequence of `a4old`, the ten with the most (109 of 160 sequences hold a place) **[ran]**:

| Sequence | Length | Places | Places per million bases |
|---|---:|---:|---:|
| `CM008272.1` | 31,815,305 | 163 | 5.1 |
| `CM008271.1` | 29,305,389 | 134 | 4.6 |
| `CM008268.1` | 23,611,144 | 131 | 5.5 |
| `CM008270.1` | 25,479,258 | 131 | 5.1 |
| `CM008269.1` | 23,785,505 | 100 | 4.2 |
| `NDWT01000010.1` | 52,557 | 7 | 133.2 |
| `NDWT01000045.1` | 97,711 | 7 | 71.6 |
| `NDWT01000098.1` | 74,983 | 7 | 93.4 |
| `NDWT01000023.1` | 177,548 | 6 | 33.8 |
| `NDWT01000112.1` | 88,298 | 6 | 68.0 |
| everything else (150 sequences) | 9,637,664 | 256 | 26.6 |

Places of two settings against each other (`compare_places.py`, the script of step F), and the same by gene group:

#### Places of two seed settings against each other (`compare_places.py`)

A place is shared when it overlaps a place of the other table on the same sequence. **[read]** (`compare_places.py`)

| First | Second | Assembly | Places, first | Shared | Only first | Junctions in places only first | Places, second | Shared | Only second | Junctions in places only second |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `k13_w5` | `ref` | 953 | 746 | 207 | 242 | 793 | 745 | 48 | 51 |
| `k11_w3` | `k13_w5` | `iso1` | 1,693 | 1,515 | 178 | 207 | 1,573 | 1,517 | 56 | 59 |
| `k11_w3` | `k13_w5` | `a4` | 1,680 | 1,518 | 162 | 191 | 1,571 | 1,518 | 53 | 57 |
| `k11_w3` | `k13_w5` | `a4old` | 1,369 | 1,201 | 168 | 201 | 1,251 | 1,201 | 50 | 54 |
| `k11_w3` | `k15_w5` | `ref` | 953 | 509 | 444 | 508 | 552 | 507 | 45 | 47 |
| `k11_w3` | `k15_w5` | `iso1` | 1,693 | 1,148 | 545 | 600 | 1,210 | 1,152 | 58 | 60 |
| `k11_w3` | `k15_w5` | `a4` | 1,680 | 1,241 | 439 | 490 | 1,304 | 1,244 | 60 | 62 |
| `k11_w3` | `k15_w5` | `a4old` | 1,369 | 893 | 476 | 531 | 948 | 896 | 52 | 54 |
| `k13_w5` | `k15_w5` | `ref` | 793 | 503 | 290 | 312 | 552 | 503 | 49 | 50 |
| `k13_w5` | `k15_w5` | `iso1` | 1,573 | 1,143 | 430 | 453 | 1,210 | 1,145 | 65 | 66 |
| `k13_w5` | `k15_w5` | `a4` | 1,571 | 1,239 | 332 | 355 | 1,304 | 1,242 | 62 | 63 |
| `k13_w5` | `k15_w5` | `a4old` | 1,251 | 896 | 355 | 378 | 948 | 899 | 49 | 50 |

#### Places that only one of two settings finds, by gene group

| Places only of | and not of | Assembly | Places | `lncRNA:CR46482` | `lncRNA:flam` | 28S rRNA pseudogenes `CR40596`, `CR45851` | `His3.3A`, `His3.3B`, `His4r` | `Hsc70-1`, `Hsc70-2`, `Hsc70-3` | all other genes |
|---|---|---|---:|---:|---:|---:|---:|---:|---:|
| `k11_w3` | `k13_w5` | `ref` | 207 | 61 | 37 | 0 | 0 | 0 | 109 |
| `k11_w3` | `k13_w5` | `iso1` | 178 | 37 | 24 | 1 | 1 | 0 | 115 |
| `k11_w3` | `k13_w5` | `a4` | 162 | 28 | 23 | 0 | 1 | 0 | 110 |
| `k11_w3` | `k13_w5` | `a4old` | 168 | 26 | 22 | 0 | 10 | 0 | 110 |
| `k13_w5` | `k11_w3` | `ref` | 48 | 28 | 4 | 0 | 0 | 0 | 16 |
| `k13_w5` | `k11_w3` | `iso1` | 56 | 25 | 17 | 0 | 0 | 0 | 14 |
| `k13_w5` | `k11_w3` | `a4` | 53 | 22 | 11 | 0 | 0 | 0 | 20 |
| `k13_w5` | `k11_w3` | `a4old` | 50 | 25 | 5 | 0 | 0 | 0 | 20 |
| `k11_w3` | `k15_w5` | `ref` | 444 | 112 | 123 | 0 | 47 | 0 | 162 |
| `k11_w3` | `k15_w5` | `iso1` | 545 | 19 | 26 | 107 | 225 | 0 | 168 |
| `k11_w3` | `k15_w5` | `a4` | 439 | 20 | 29 | 4 | 223 | 0 | 163 |
| `k11_w3` | `k15_w5` | `a4old` | 476 | 41 | 33 | 1 | 240 | 0 | 161 |
| `k15_w5` | `k11_w3` | `ref` | 45 | 27 | 4 | 0 | 0 | 0 | 14 |
| `k15_w5` | `k11_w3` | `iso1` | 58 | 29 | 13 | 1 | 0 | 0 | 15 |
| `k15_w5` | `k11_w3` | `a4` | 60 | 37 | 9 | 0 | 0 | 0 | 14 |
| `k15_w5` | `k11_w3` | `a4old` | 52 | 31 | 6 | 0 | 0 | 0 | 15 |
| `k13_w5` | `k15_w5` | `ref` | 290 | 82 | 93 | 0 | 47 | 0 | 68 |
| `k13_w5` | `k15_w5` | `iso1` | 430 | 19 | 15 | 106 | 224 | 0 | 66 |
| `k13_w5` | `k15_w5` | `a4` | 332 | 17 | 18 | 4 | 222 | 0 | 71 |
| `k13_w5` | `k15_w5` | `a4old` | 355 | 38 | 18 | 1 | 230 | 0 | 68 |
| `k15_w5` | `k13_w5` | `ref` | 49 | 29 | 7 | 0 | 0 | 0 | 13 |
| `k15_w5` | `k13_w5` | `iso1` | 65 | 41 | 9 | 1 | 0 | 0 | 14 |
| `k15_w5` | `k13_w5` | `a4` | 62 | 40 | 10 | 0 | 0 | 0 | 12 |
| `k15_w5` | `k13_w5` | `a4old` | 49 | 29 | 8 | 0 | 0 | 0 | 12 |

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

#### Places of `ref` that lie at the annotated gene (`at_annotated_locus` is `yes`), `k11_w3`

77 of 953 places of `ref` lie at the annotated gene of one of their junctions. On the annotated assembly such a junction has its intron, so each of these places is one of the errors that the control counts. **[ran]** for the count, **[inferred]** for the second sentence

| Looked up in | `occupied` | `empty` | `with_introns` | `unresolved` | `unknown` |
|---|---:|---:|---:|---:|---:|
| `iso1` | 62 | 0 | 0 | 2 | 13 |
| `a4` | 59 | 0 | 0 | 2 | 16 |
| `a4old` | 58 | 0 | 0 | 2 | 17 |

`k15_w5`: 78 of 552 places of `ref` lie at the annotated gene. **[ran]**

`k13_w5`: 75 of 793 places of `ref` lie at the annotated gene. **[ran]**

`k11_w3`: 77 of 953 places of `ref` lie at the annotated gene. **[ran]**

The same 77 places by the control outcomes of their member junctions, and by whether a member junction lies next to an exon under 20 bases **[ran]**:

| Places at the annotated gene | Places | `occupied` in `iso1` | `occupied` in `a4` | `occupied` in `a4old` |
|---|---:|---:|---:|---:|
| a member junction with the control outcome `no_intron_at_gene` | 74 | 62 | 59 | 58 |
| only member junctions with the control outcome `exact` | 2 | 0 | 0 | 0 |
| other control outcomes: `exact`, `no_row_at_gene`, `other_gap_at_gene` | 1 | 0 | 0 | 0 |
| a member junction next to an exon under 20 bases | 55 | 53 | 49 | 48 |
| no member junction next to an exon under 20 bases | 22 | 9 | 10 | 10 |
| all | 77 | 62 | 59 | 58 |

The places without a `no_intron_at_gene` member **[ran]**:

| Place | Gene | Members and their control outcomes | State in `iso1` |
|---|---|---|---|
| `ref:NC_004354.4:14278204-14287905` | `Dmel_CG32602` | `NM_001382061.1:1` `exact`; `NM_001382061.1:2` `exact`; `NM_001382061.1:3` `exact` | `unresolved` |
| `ref:NC_004354.4:16015692-16036421` | `Dmel_CG32580` | `NM_167482.4:3` `no_row_at_gene`; `NM_167482.4:4` `exact`; `NM_167482.4:7` `exact`; `NM_167482.4:8` `other_gap_at_gene` | `unknown` |
| `ref:NT_033779.5:4538605-4543460` | `Dmel_CG33196` | `NM_001258946.1:13` `exact`; `NM_001258947.3:15` `exact`; `NM_001273101.1:14` `exact`; `NM_001273103.1:13` `exact`; `NM_001273106.1:13` `exact`; `NM_001273107.1:13` `exact`; `NM_001273108.1:11` `exact` | `unknown` |

   So agreement between assemblies does not protect against this error. **[inferred]** For the places with a short exon, I take the cause to be the one of section 10.2: the aligner makes the same choice at the same short exon in each assembly. **[inferred]** For the 9 or 10 `occupied` places without a short exon I did not look for the cause. **[proposed]**: look at them one by one. On the assemblies without annotation such a place cannot be told from an intron lost at the gene by these tables alone. **[inferred]** Among all `occupied` places, 48 to 56 per comparison have a member junction next to an exon under 20 bases:

#### `occupied` places with a member junction next to an exon under 20 bases, `k11_w3`

| Places of | Looked up in | `occupied` | of them with such a member junction |
|---|---|---:|---:|
| `ref` | `iso1` | 336 | 54 |
| `ref` | `a4` | 296 | 50 |
| `ref` | `a4old` | 299 | 49 |
| `iso1` | `ref` | 336 | 54 |
| `iso1` | `a4` | 306 | 50 |
| `iso1` | `a4old` | 300 | 49 |
| `a4` | `ref` | 293 | 49 |
| `a4` | `iso1` | 302 | 49 |
| `a4` | `a4old` | 373 | 56 |
| `a4old` | `ref` | 295 | 48 |
| `a4old` | `iso1` | 295 | 48 |
| `a4old` | `a4` | 373 | 56 |

Of the 31 places of `a4` that are `with_introns` in `ref`, 0 have such a member junction. **[ran]**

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

Everything is under `/scratch/rranallo-benavidez/retrodetector-work/run004/work/`. `left-on-cluster.tsv` lists 99 files with their sizes, line counts, and SHA-256 checksums (job 41627062). **[ran]** By kind:

| Kind | Files | Bytes together | |
|---|---:|---:|---:|
| The four FASTA files (`fa/`) | 4 | 634,677,596 | 634.68 MB |
| The three downloads from NCBI (`downloads/*/*_genomic.fna.gz`) | 3 | 138,186,023 | 138.19 MB |
| Annotation tables and transcript FASTA of step B (`ann/fly/`) | 5 | 108,050,662 | 108.05 MB |
| BAM files of the transcript alignments (`aln/`, `pilot/`, `extra/`) | 18 | 146,070,611 | 146.07 MB |
| Pilot transcripts (`pilot/tx.fa`) | 1 | 861,271 | 861.27 kB |
| Junction row tables (`rows/`, `pilot/`, `extra/`) | 18 | 471,486,204 | 471.49 MB |
| Per-junction tables (`rows/`, `pilot/`, `extra/`) | 18 | 123,010,510 | 123.01 MB |
| Pilot control tables (`pilot/summary.NAME.control.tsv`, 12 MB each, over the limit of 5 MB) | 4 | 49,189,932 | 49.19 MB |
| Flank FASTA files (`places/*.flanks.fa`) | 12 | 15,964,073 | 15.96 MB |
| Flank alignments (`flanks/*.sam`) | 16 | 445,781,247 | 445.78 MB |
| all | 99 | 2,133,278,129 | 2.13 GB |

### 17.3 Every file left on cluster storage

Paths are under `/scratch/rranallo-benavidez/retrodetector-work/run004/work/`. **[ran]**

| Path | Bytes | Lines | SHA-256 |
|---|---:|---:|---|
| `fa/a4.fa` | 172,393,178 | 2,128,374 | `e2eda9c91c02b765190d066ba24fd68e761003df2991324cff6e936f97c27a38` |
| `fa/a4old.fa` | 145,940,863 | 1,801,806 | `34e801a5d6e7eb8f111f38d755350f832fed56fbe4d0275d3615e53c564d417a` |
| `fa/iso1.fa` | 170,685,809 | 2,107,283 | `082d0fd6b2b8304c38a1e9d13b0edde2b637a4c97c2baf78d1da95252fc0e8c1` |
| `fa/ref.fa` | 145,657,746 | 1,799,366 | `4e14dbd8ea213a19ebf27057ab62a57ca83951e79ae0c2501ae4c460b7c3d415` |
| `downloads/a4/GCA_042606465.1_ASM4260646v1_genomic.fna.gz` | 47,352,266 | . | `9211ac6f14963d380f57e69c2103d1f943e6811f8b483d8ae9191a82c8940a64` |
| `downloads/a4old/GCA_002300595.1_Dmel_A4_1.0_genomic.fna.gz` | 43,458,826 | . | `d4bb9218be9ecc3c27626dfc328a11adb4369875c3d6b42b81b97a254c5eb8cd` |
| `downloads/iso1/GCA_042606445.1_ASM4260644v1_genomic.fna.gz` | 47,374,931 | . | `8a49f5631f61e3f4e069e99784cb4796b3dca803fa05062fdde00be4cc25df3a` |
| `ann/fly/fly.junctions.tsv` | 10,500,253 | 154,744 | `0a5100c8c0de966d2235444974fe0d15745cdd3ab29b7e8f0056b55afbb14da0` |
| `ann/fly/fly.multiexon.fa` | 90,610,944 | 1,132,475 | `a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c` |
| `ann/fly/fly.skipped.tsv` | 362 | 10 | `be596743aaf67e61445ed33bfd08bff675884875d574d8869e560e4f192eed90` |
| `ann/fly/fly.summary.json` | 1,063 | 38 | `275815876e12f73f32000d6dd957d13df3ad1fc640f9aa6631d49b61201c18ca` |
| `ann/fly/fly.transcripts.tsv` | 6,938,040 | 35,358 | `d0e0308cb33fa28cef3c883c6659362462799c7e07c6ed8efbf848254d44f6dc` |
| `aln/k11_w3.a4.bam` | 17,797,298 | . | `eb06c42c2297ed8d03a882a421ff66d528ffc8f4cde41c2172dd65d68f622298` |
| `aln/k11_w3.a4old.bam` | 14,621,394 | . | `2682144fcc9b1d28c62c992240675d0c942b626d2922da100a6790f87cbf1601` |
| `aln/k11_w3.iso1.bam` | 16,771,278 | . | `501c69bdbf91016a8f06259502cd2ca8330c06a6bbc95856f48aac5784a6bf07` |
| `aln/k11_w3.ref.bam` | 13,786,528 | . | `7d4f852ca201b51a97e677b11f6d46bb97a9c94a8b03dbfda57c6a5dfedcb3a6` |
| `aln/k13_w5.a4.bam` | 10,806,383 | . | `9db96c913398a3b20381d068b7cb0684fc2ec367d68f2c2ad5a2175b6c362c75` |
| `aln/k13_w5.a4old.bam` | 9,736,109 | . | `f6149017defba02bb4b21defe4e8d056f78ac62c4fb603615761ec81b9e3c69c` |
| `aln/k13_w5.iso1.bam` | 9,822,278 | . | `426ec502ff650cdae6273c54122b5d66f611972b7e160ef514855367a5d73af3` |
| `aln/k13_w5.ref.bam` | 6,765,444 | . | `d6a1def9a2606411937decb1df7d44d4f82847b663b179e8838bd72cd532cf20` |
| `aln/k15_w5.a4.bam` | 9,452,908 | . | `6896cbfb925eacc189620f6d4d632f675202ac677ee91c76bd12d6b99de983d4` |
| `aln/k15_w5.a4old.bam` | 8,344,715 | . | `e7337eb67a98867beba225e841ce65662629998dc76fb56cad0694e63d735afc` |
| `aln/k15_w5.iso1.bam` | 8,297,982 | . | `b436750d8ec707bfcfab0423dbceb050a63525c6abd8e861efd0b736d1b720e8` |
| `aln/k15_w5.ref.bam` | 6,051,009 | . | `c607918799814d48e355ce6cc863ba57c8a0a444ea59563c95931518e19bd984` |
| `pilot/k11_w3.bam` | 79,710 | . | `c6bc75962a96fcae0f8a62191246242c22791e1e3791155a9c22abc20dd796b6` |
| `pilot/k13_w5.bam` | 52,518 | . | `f429a405da659851625b45588d0747f0fe66292945e1b7c38ec7ab2349846701` |
| `pilot/k15_w5.bam` | 51,614 | . | `94b440d832f66b38fece16fa11651c412f6fc529f74d06af5d31e6e0b9f2cfb8` |
| `pilot/k9_w3.bam` | 102,536 | . | `70a74a8d949e1bd67075c62c62d62d446b9dde6615e21f0087026d9366ca3186` |
| `pilot/tx.fa` | 861,271 | 10,773 | `5e1e3b361c14e4de477b09c57a1eb04307870e11bc4a37096fd8e988f411dcbd` |
| `pilot/rows.k11_w3.junctions.tsv` | 339,469 | 1,704 | `94c0d23695b9ee7c9433c37d573e7d234555fca874125f6916ae2340c1ef82d8` |
| `pilot/rows.k13_w5.junctions.tsv` | 336,922 | 1,693 | `74d5895e607425c699e56d77c9ec66d63309eeca0fae0b47c8c9e5bd02675d89` |
| `pilot/rows.k15_w5.junctions.tsv` | 338,474 | 1,701 | `a53a0f12d96beb89eb269130435785f24023b48a003815384acbeafcb197e5a1` |
| `pilot/rows.k9_w3.junctions.tsv` | 341,005 | 1,712 | `0923ff3e6907ca8330aea9900b494faca7bcd9cad2e4f790b7b844e1e1807a40` |
| `pilot/rows.k11_w3.per_junction.tsv` | 6,833,774 | 154,744 | `2e42584d257fae6a17a747f52fbdd10b54c4395763ad6f591fbcbd6ed3b5c1c4` |
| `pilot/rows.k13_w5.per_junction.tsv` | 6,833,774 | 154,744 | `08eb8452a103ffb76779e896c3518620ecd02cc1b79931cf89178786f191334c` |
| `pilot/rows.k15_w5.per_junction.tsv` | 6,833,774 | 154,744 | `b4001ba62c26b3f28b62cfe9600f73f96c4865d5ebee936e3da4cdfcf4347e2c` |
| `pilot/rows.k9_w3.per_junction.tsv` | 6,833,774 | 154,744 | `581c845902032cdca45b734af0f80775cae8d78e15255682a24861670ea462c8` |
| `pilot/summary.k11_w3.control.tsv` | 12,297,399 | 153,159 | `9d57706073283f25136608f8f4bd493332e4260557d3888b0c3f5a622c8b1eb9` |
| `pilot/summary.k13_w5.control.tsv` | 12,297,356 | 153,159 | `3e1995d986ebfe11e31d928d32b9567bc37062ae2aa6200733fa504a6e9c0b55` |
| `pilot/summary.k15_w5.control.tsv` | 12,297,404 | 153,159 | `93a23ce9feaced3f3c94f9425eb95cd2f9f870ceac0161ba274531acf20b6634` |
| `pilot/summary.k9_w3.control.tsv` | 12,297,773 | 153,163 | `82071f7280023ea3569e3b0d509c399a0ee29043b8f3d5a64f409e998da359d3` |
| `rows/k11_w3.a4.junctions.tsv` | 36,174,480 | 182,650 | `b6da89ee530b6def2e732ecf43dd2ddcb7564edcdbb622f3866cc7af2e4e8542` |
| `rows/k11_w3.a4old.junctions.tsv` | 33,694,609 | 170,401 | `c409f7a01dad4b9c82f77a134f072b1c5f328db062fcf3b3d089604d667c8fbe` |
| `rows/k11_w3.iso1.junctions.tsv` | 35,189,268 | 177,168 | `4d1337203c998b8d8c309fa457552593b2999bff50e1461fae85ef4bf5ac7a73` |
| `rows/k11_w3.ref.junctions.tsv` | 33,486,864 | 166,473 | `32b2b16842e3b7b5bef5dc369363d11b4268d148797b3ffcbf66ad3edf1a729e` |
| `rows/k13_w5.a4.junctions.tsv` | 33,622,719 | 169,626 | `81b11708b14c2f78d7a3e417feaa93bbb28ed9f393c5e7042ffaabdfc459669c` |
| `rows/k13_w5.a4old.junctions.tsv` | 33,374,568 | 169,011 | `138c39b94fdb63565b86eddc06b35bc40ce9743f20ed2321530d6ce5bba3cfd9` |
| `rows/k13_w5.iso1.junctions.tsv` | 33,907,993 | 171,043 | `f207a2a1bdb31874534e474687d60588d0898857595792b6af50a0706d45809e` |
| `rows/k13_w5.ref.junctions.tsv` | 33,079,279 | 164,647 | `ef4758af12b1c3f6437e6a7e6d9b4ce3ca3e3cedd6f7bec92da170ecbad13a8f` |
| `rows/k15_w5.a4.junctions.tsv` | 33,220,622 | 167,675 | `e65d15e45a8afa867c1719cab8155430d7de4a643b1fb71f0f804f3ff8d8cb1b` |
| `rows/k15_w5.a4old.junctions.tsv` | 32,873,433 | 166,356 | `c8b9c50cf7c845347766e1111623a618011bf701dcd9bc9914bff8cb5f8eb5de` |
| `rows/k15_w5.iso1.junctions.tsv` | 32,528,161 | 164,004 | `0a5568a3285d9b1e292840b4783c32d85ff8fffbe7b07eb9f64e8c4cfaef9a9a` |
| `rows/k15_w5.ref.junctions.tsv` | 32,819,780 | 163,303 | `a319710415bf555d6ffba2252951ead64a4ee92ccc97f14af4ba42471c8d8a48` |
| `rows/k11_w3.a4.per_junction.tsv` | 6,834,005 | 154,744 | `350ace1b4e6507b845140382143d87658d5e037a82580ec6267dd37872092435` |
| `rows/k11_w3.a4old.per_junction.tsv` | 6,833,964 | 154,744 | `c294d7cac68f3dd36b8ab5eb6c2a88b1a7bae26fe7d2f6391214d27fae2334dd` |
| `rows/k11_w3.iso1.per_junction.tsv` | 6,834,012 | 154,744 | `4563ffcc491064f0eb4b9826a761c8a35cf917289214341f8f13f92068552849` |
| `rows/k11_w3.ref.per_junction.tsv` | 6,833,945 | 154,744 | `4d741752d950e18ede48aba64395b452c5d8d865c969ef8a39e4bd483a618042` |
| `rows/k13_w5.a4.per_junction.tsv` | 6,833,972 | 154,744 | `9d3b749ae3671443aeed660a06e6f4845275b505082acc8af03ad5d2b3cf91c7` |
| `rows/k13_w5.a4old.per_junction.tsv` | 6,833,956 | 154,744 | `6463e09861da7c9d226dc696f41c703e9ca8c347d91cfaef74ca936e902e552a` |
| `rows/k13_w5.iso1.per_junction.tsv` | 6,834,003 | 154,744 | `cfd6a3edbdd3979b973443502cdeb8c88811be9d81f9875afbbf6ceaa9f89e4d` |
| `rows/k13_w5.ref.per_junction.tsv` | 6,833,935 | 154,744 | `50ced5b51f25a5266bfdc9870b42aca560077a405ee4430475797b27c3657c4e` |
| `rows/k15_w5.a4.per_junction.tsv` | 6,833,948 | 154,744 | `4b93d581ba551217beef28c5dd5ba4fee0ce484c14dd8d27e9df74ae9e1f4e2e` |
| `rows/k15_w5.a4old.per_junction.tsv` | 6,833,941 | 154,744 | `3675be84ff62017f74c4a25a5b4db339f0f07264a0c71b19c164d8b529e49404` |
| `rows/k15_w5.iso1.per_junction.tsv` | 6,833,936 | 154,744 | `ed7a7d2f43151729f8d99d04a8c5e54d2203876a6134a59100c1a517210cd8c3` |
| `rows/k15_w5.ref.per_junction.tsv` | 6,833,927 | 154,744 | `6f9156a5b01e93460d388e6cb590d900cceb4b4507dccbfae41255099e302b6f` |
| `places/k11_w3.a4.flanks.fa` | 1,806,627 | 6,696 | `d91c82ba094eda21fa0a562bb9ac43c7669aa92786f484986853f34d1f336886` |
| `places/k11_w3.a4old.flanks.fa` | 1,469,364 | 5,432 | `d11d30c1a44617553f40de8201e3de06aa0be6c7bd56f1ba9828b5738e18fe6d` |
| `places/k11_w3.iso1.flanks.fa` | 1,828,327 | 6,750 | `5af44a912f52cd491cfa589332d5ed3f28c170ff51278e46157c2948a6fdd37a` |
| `places/k11_w3.ref.flanks.fa` | 999,955 | 3,708 | `ce59b1aba2558a29aac63c81c3992f80ed789079c6df1670dfc73bd368b2143f` |
| `places/k13_w5.a4.flanks.fa` | 1,689,082 | 6,260 | `fdff6bfa67e99c13ec5072ede3335c51ceb34b66e62280915e2cfc69e0456a46` |
| `places/k13_w5.a4old.flanks.fa` | 1,342,021 | 4,962 | `9fa1abea9017eaa966aa337f5e939474c04c923fb067b4a02db76277b764e3dd` |
| `places/k13_w5.iso1.flanks.fa` | 1,698,505 | 6,270 | `bebfe8b6d9db37792a51ee3a9d569c045c6f7dfdd08ded9030bb353ac363e179` |
| `places/k13_w5.ref.flanks.fa` | 828,843 | 3,074 | `7ee23cff7f20366f7915c2264c8adf980f479159922cf15de0a2cca234f520c9` |
| `places/k15_w5.a4.flanks.fa` | 1,401,107 | 5,192 | `fe5339de2115dc22e756f7ffbce12fa9737ea33d002d4c469350e1f7d6dce587` |
| `places/k15_w5.a4old.flanks.fa` | 1,015,972 | 3,756 | `d27593a58bbfe3cb1cdc015000a9ba84bb834a9f5add3907bcffb3bdc393dcf6` |
| `places/k15_w5.iso1.flanks.fa` | 1,305,633 | 4,820 | `c7d6befb495f7ee459652202f236aa329f738ef43db8865e79154902d3a6685e` |
| `places/k15_w5.ref.flanks.fa` | 578,637 | 2,146 | `27b0e1a52b872ff11e01330b86e540980a6ba8dc464ce7e25625d7c1b49d6464` |
| `flanks/a4.on_a4.sam` | 43,145,560 | 231,243 | `60098fabc9ea7c5027ccdae43723bdcf07f0a92c1fd30387c22dd67e5b87412b` |
| `flanks/a4.on_a4old.sam` | 30,840,539 | 168,373 | `a5adcf7c781d6add72621e880a89ad209cad59e00538416df7bef98d896684f4` |
| `flanks/a4.on_iso1.sam` | 41,544,604 | 219,744 | `8ee873003b50560dbca342fb940d73cd72c75a88cc0e9a3f2e64f87502ede104` |
| `flanks/a4.on_ref.sam` | 21,462,075 | 108,436 | `693cbab12aed7d0d3763c44887b2a8ed1b4901f64640613f7f27912ee4890f3f` |
| `flanks/a4old.on_a4.sam` | 34,213,422 | 185,419 | `53050061189399f97cd2cfafc8c96809517e65d8c9006cd0018b2400db5fa300` |
| `flanks/a4old.on_a4old.sam` | 26,095,599 | 143,810 | `79f96bac1af5eabf7f5e8674320dad2b1e6072a802111a832ee93e4000ab8f73` |
| `flanks/a4old.on_iso1.sam` | 33,007,639 | 176,244 | `b679fb450e0ded42b399f98f5bc5ff68ab36a302637e1722f313575397095852` |
| `flanks/a4old.on_ref.sam` | 14,113,157 | 71,656 | `d14796b3e807f356ca6a6d8124f018fdcd3b25c717d7a3ed350dde2e469fdf37` |
| `flanks/iso1.on_a4.sam` | 40,856,068 | 214,256 | `c3f8827cae16c9d0cdf37303599e588b1ba2027afdecb0e2979fc3705ed4a770` |
| `flanks/iso1.on_a4old.sam` | 31,888,758 | 171,646 | `a463065c0155b6a0213b96daf554338c2a67cee63c7acaf154f3b15318c6162a` |
| `flanks/iso1.on_iso1.sam` | 42,511,507 | 224,241 | `b3c7038fa2e227d55d8944e1290464f6cbb6f7fac95546e3c17ee93d8d8705ea` |
| `flanks/iso1.on_ref.sam` | 22,668,000 | 112,898 | `b4d9e825d11608573b54808d98e29c2cf08c761e95dcba8e0071c690bedc3bf2` |
| `flanks/ref.on_a4.sam` | 20,358,924 | 103,333 | `a855a8e8d4810f28fe5ba09d066f9326909798d883f2821d3931b5cd92a4c99b` |
| `flanks/ref.on_a4old.sam` | 14,820,498 | 77,964 | `593cd849f7b1e251c2321ef73d77f89eb5234d22a93fbc14d6dfbee608225137` |
| `flanks/ref.on_iso1.sam` | 20,563,329 | 104,381 | `b192ac1b2f28047a411e0a88f2d8da9f89fffc4818b2c08248a1155efd8ebaa8` |
| `flanks/ref.on_ref.sam` | 7,691,568 | 38,674 | `c8228af9c840b3141194bde5ed40f9adb5d541e44e81dec676274da780031fa1` |
| `extra/k13_w5_K20M.ref.bam` | 6,765,454 | . | `c4f77a0eb0550ba24b70180622047d9203dcf9a1ece202d5ec70605aa67acabe` |
| `extra/k13_w5_K2M.ref.bam` | 6,765,453 | . | `bdb573997e9add472cea8242ec248f4a7b8219d5dbd0b5636fa6ed4aa6ee6a5d` |
| `extra/k13_w5_K20M.ref.junctions.tsv` | 33,079,279 | 164,647 | `ef4758af12b1c3f6437e6a7e6d9b4ce3ca3e3cedd6f7bec92da170ecbad13a8f` |
| `extra/k13_w5_K2M.ref.junctions.tsv` | 33,079,279 | 164,647 | `ef4758af12b1c3f6437e6a7e6d9b4ce3ca3e3cedd6f7bec92da170ecbad13a8f` |
| `extra/k13_w5_K20M.ref.per_junction.tsv` | 6,833,935 | 154,744 | `50ced5b51f25a5266bfdc9870b42aca560077a405ee4430475797b27c3657c4e` |
| `extra/k13_w5_K2M.ref.per_junction.tsv` | 6,833,935 | 154,744 | `50ced5b51f25a5266bfdc9870b42aca560077a405ee4430475797b27c3657c4e` |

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
