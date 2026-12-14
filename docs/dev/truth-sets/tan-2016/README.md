# The PCR-confirmed retrocopies of Tan et al. 2016

Ten retrocopies that Tan et al. confirmed by PCR, each in one line of the DGRP, with the public paired reads of those nine lines. Rhyker decided on 10 December 2026 that this is the held-out test for short reads: the rule for scoring it is fixed and reviewed before any result is looked at (`scoring-rule.md`).

**Nothing of RetroDetector has been run on these lines, and no read of them has been looked at.** Everything in this folder comes from the paper's supplemental tables, the run table of the archive, and the annotation.

## Sources

| What | Where | SHA-256 |
|---|---|---|
| Supplemental tables of Tan et al. 2016 (Genome Research 26:1663, doi:10.1101/gr.204925.116) | not in the repository. Rhyker's copy is `Claude outputs/tan-2016/supp_gr.204925.116_Supplemental_Tables.xlsx` | `eb710cb1ccfbf31051aaaa56c0defaaa6708f1def6dc45c60d25caf1afeb7202` |
| ENA run table of study SRP000694, 481 runs | not in the repository. `Claude outputs/tan-2016/SRP000694.ena_filereport.tsv` | `7d2c027841b721ac91d3f8341b95fdf5628f8cb2275b11bdb858852a14df68f2` |
| Junction table of the fly annotation, as run 005 made it (Release 6, GCF_000001215.4, NCBI annotation) | on the cluster, `run005/work/ann/fly/fly.junctions.tsv` | `cc8efddcb548394855e527e2da79f14e94cc76d2b48df7178ee5b8ffbd4e90d1` |
| Spliced transcripts of the same annotation | on the cluster, `run005/work/ann/fly/fly.multiexon.fa` | `a305d50913c533000e35732a846e0b3f216497719cc9efc7cfde89c0dff8c19c` |

## Files

- `events.tsv`: the ten events, copied by hand from Table S4 (rows 9 to 28): line, gene, the two primers, and the two product lengths. The gene identifiers are those of the annotation, `Dmel_` and the CG number.
- `runs.tsv`: the paired Illumina runs of the nine lines as the archive holds them now, from the ENA run table, with the runs of Table S1 that each stands for. Made by script from the two source files (ran).
- `assay_junctions.py`: finds the two primers of each event in the spliced transcripts of its parent gene, lists the annotated junctions between them as candidates, and says which of them are eligible for scoring.
- `assay_events.tsv` and `assay_junctions.tsv`: what that script wrote for the annotation above (ran, on copies of the two cluster files, with the checksums above).
- `scoring-rule.md`: the rule, version 1. It is frozen when the freeze record says so.
- `freeze-record.md`: what is frozen before the one run: the primary result and what is reported beside it, the reads, the checksums, the code, every setting of the path, and what happens when a job fails. **A draft until its first line says `Status: frozen`,** which a pull request of its own writes after review.
- `freeze_files.py` and `freeze-files.sha256`: the files that the freeze binds, with their SHA-256, and the script that lists and checks them. `--check` sets the files against the manifest, and `--signed` also sets them against the reviewed commit that the signed record names. A test fails when one of them is changed (`tests/test_tan_2016_freeze.py`).
- `score.py`: the scoring script. It reads the events, the lines table of the preflight, the table of `genome-evidence` for the introns of each line, the molecules of the same introns under the conditions at the junction, which `docs/dev/benchmarks/aligned_at_junction.py` counts from the same rows, and the shared support of `docs/dev/benchmarks/between_genes.py`. It counts nothing itself. It checks every input of all nine lines before it scores an event, and a file that is empty, cut off, or of another run gives an error and no result. It writes its five files together or not at all, into a folder that is not there yet. Until the freeze it is run on made-up tables only (`tests/test_tan_2016_score.py`).
- The one run is run specification 019 (`docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md`).

## The runs

Twelve runs. For eight lines the bases of the current runs equal the paired Illumina rows of Table S1 to the base (ran). Line 380 has a third run, SRR018591, that Table S1 gives as single reads of 148 bases and the archive gives as paired, with 148 bases a record. Both archives list it as paired, with mates for all 10,046,350 spots (read, ENA table and NCBI's run information). The review agent reports from NCBI's run record that the mates have 75 and 73 bases. It is used if a preflight on the cluster confirms that (`scoring-rule.md`). With it line 380 has 27.1x, and five lines and not six have about 16x to 19x.

| Line | Runs | Bases | Depth at 168 Mb | Read lengths in Table S1 |
|---|---|---:|---:|---|
| 303 | SRR835228 | 29,486,219,138 | 175.5x | 45, 64, 100, 125 |
| 306 | SRR835242 | 11,817,901,026 | 70.3x | 45, 64, 75, 125 |
| 335 | SRR018521, SRR018522 | 2,723,327,910 | 16.2x | 45 |
| 380 | SRR018592, SRR018593 | 3,073,972,200 | 18.3x | 75 |
| 380 | with SRR018591 | 4,560,832,000 | 27.1x | and one run of 148 a record |
| 399 | SRR933575 | 2,945,422,290 | 17.5x | 45, 75 |
| 427 | SRR933577 | 2,884,812,120 | 17.2x | 45 |
| 437 | SRR835333 | 8,257,172,380 | 49.1x | 45, 125 |
| 714 | SRR933588 | 3,156,819,150 | 18.8x | 75 |
| 859 | SRR933600 | 2,768,961,600 | 16.5x | 75 |

The run table that I have gives no BioSample. The review agent reports one for each line, and the preflight records them.

## The junctions that each assay spans

A product from the retrocopy that is shorter than the product from the gene shows that introns between the two primers are absent from the copy. Table S4 gives expected sizes of bands and no sequence. So the annotated junctions between the primers are **candidates**: where the assay can speak. A candidate is **eligible** for scoring when the annotated transcript gives the product that Table S4 gives for the retrocopy, within two bases, so that the annotation and the table agree on what the copy holds between the primers. `assay_junctions.py` found the candidates and made that decision (ran):

| Event | Line | Gene | Candidate introns on Release 6 | Intron lengths | Product on the transcript, and in Table S4 | Product on the genome, and in Table S4 | Eligible |
|---|---|---|---|---|---|---|---|
| T01 | 303 | CG17604 | 3R (NT_033777.3) 15790185-15790239 and 15790315-15790379 | 55, 65 | 425, **272** | 545, 545 | no |
| T02 | 399 | CG32082 | 3L (NT_037436.4) 11158827-11158919 and 11158986-11159296 | 93, 311 | 376, 376 | 780, 780 | yes |
| T03 | 303 | CG5119 | 2R (NT_033778.4) 18144898-18144966 | 69 | 71, 70 | 140, 141 | yes |
| T04 | 714 | CG33957 | 3L (NT_037436.4) 15069834-15069931 | 98 | 262, 262 | 360, 361 | yes |
| T05 | 380 | CG14796 | X (NC_004354.4) 1554564-1554667 | 104 | 100, 100 | 204, 200 | yes |
| T06 | 859 | CG31605 | 2L (NT_033779.5) 8107174-8107237 | 64 | 191, 191 | 255, **225** | yes |
| T07 | 306 | CG2662 | X (NC_004354.4) 2698979-2699043 | 65 | 111, 111 | 176, 176 | yes |
| T08 | 437 | CG5020 | 2L (NT_033779.5) 17405423-17405484 | 62 | 269, 269 | 331, 331 | yes |
| T09 | 335 | CG3631 | 3R (NT_033777.3) 14880795-14880957 | 163 | 281, 281 | 444, 443 | yes |
| T10 | 427 | CG4799 and CG11924 | none | | no transcript holds both primers | no parental product | no |

Eleven candidate introns for nine events, of which nine introns of eight events are eligible. Every transcript of a gene that holds both primers gives the same introns and the same two lengths. The names of the chromosome arms are added by me for reading and are not in the tables.

What does not fit, written down and not resolved:

- **T01, CG17604.** The product on the annotated transcript is 425 bases, and Table S4 gives 272 for the retrocopy, 153 fewer. The parental product fits exactly. So the copy differs from the annotated transcript between the primers, by a deletion or by another splice form. Whether either annotated junction is in the copy is not known, and the event is not eligible. It stays one of the ten events. The published assemblies of the paper could show the sequence of the copy, and nobody has looked yet.
- **T06, CG31605.** The parental product is 255 by the annotation and 225 in Table S4. The retrocopy's product fits. A misprint in the table would explain it, and I have no way to tell.
- **T05, T03, T04, and T09** differ in the parental product by 4 bases and by 1 base. T03 differs by 1 in both products. T03 is eligible under the tolerance of two bases: its copy's product is 71 by the annotation and 70 in the table. One base could be a difference between the line and the reference, or the way a length was counted, and the review agent is asked whether that is acceptable.
- **T08, CG5020.** The first primer lies in the transcripts with one base that differs, its first. That base is the last of the exon before an intron of 515 bases, so the primer was designed on the genome and starts with the last base of that intron. The junction it lies across is `inside_a_primer` and is no assay junction. With that reading both products fit exactly. The script does not check where a primer lies in the genome, so it marks the genomic product of this event as conditional. The review agent checked the 31 bases of Release 6 there: all 21 bases of the primer match, from the last base of that intron on.
- **T10, the chimera.** One primer lies in the one transcript of CG4799 (from base 152) and the other in the transcripts of CG11924, so that the assay spans the fusion and no junction of either gene is shown by it. Table S2 gives truncations for the two parts. Read in the order of the gene names they do not fit the transcript of CG4799 (1,095 and 1,519 bases off a transcript of 2,577). Read in the other order they do, and the copied part of CG4799 would be bases 73 to 321, which holds its first junction (inferred, and not used).

None of the eleven candidate introns is 10 bases or shorter, and no exon beside them is short by the rule of 22 and 20, so no assay junction is set aside by the package's own rules.
