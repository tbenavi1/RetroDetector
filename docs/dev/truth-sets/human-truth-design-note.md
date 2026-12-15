# A truth set for human: design note

Written by Claude on 15 December 2026, at Rhyker's request. **Version 0, for the review agent and for Rhyker's decisions. Nothing has been downloaded, and nothing here is decided.**

## Why

The held-out test on the fly lines of Tan et al. measured recovery in a panel of positives and nothing on precision. The panel of Bai et al. is a list of positives too, and it is development data. **A number for precision on real data needs evidence, from the same individual and not from the caller, for every prediction that is sampled:** a predicted pair that is on no list is not thereby wrong. An individual with a complete assembly of both haplotypes gives that, and the project already has the method to read an assembly (`assembly_junctions.py`, used on the fly assemblies in runs 004, 005, and 007).

## The sample that I propose: HG002

What follows was **read on 15 December 2026** in the sources at the end. None of it is measured, and the points marked as open are not verified.

- **The assembly.** T2T-HG002 version 1.1 (`marbl/HG002`) is a reconstruction of all 46 chromosomes, telomere to telomere but for gaps at nine rDNA arrays, with nearly perfect phasing of the two haplotypes. It was assembled with Verkko from HiFi reads of the HPRC and ONT reads of the HPRC and of GIAB, and then polished and patched. The preprint of the Q100 project (September 2025) describes it as a genome benchmark with no detectable error across 99.4% of the diploid genome. GIAB lists a benchmark for HG002 that is based on it.
- **Public reads of the same individual.** GIAB has Illumina pairs of 148 bases at about 300x (SRX847862 to SRX848005) and PacBio HiFi reads from 2019 at about 30x (SRX5327410), among others.
- **A published list for the same individual.** Feng and Li 2021 called processed pseudogenes from the assemblies of 22 people against GRCh38: 40 that are absent from GRCh38, and 17 that are in GRCh38 and absent from some people. NA24385, which is HG002, is among the 22, with an assembly of each haplotype.
  - **Open:** whether their supplementary tables say, for each event, which people carry it. Without that there is no list for HG002 alone.
  - Their survey is of insertions and deletions against GRCh38 with strict criteria (two exons or more, a polyA tail, and target site duplications). It is narrower than every parent gene that a caller can detect.

## Two kinds of truth, kept apart

### A. Adjudication of sampled predictions, for precision

This is the review agent's design of 14 December, with the assembly as the evidence.

1. **The caller is frozen first:** the commit, the settings, the cutoff, and the unit of a claim.
2. **All its predictions on reads of HG002** are written down, with nothing looked up.
3. **A probability sample** of the predictions is drawn with a fixed seed, in strata of support that are fixed beforehand, so that every prediction has a known chance of being drawn.
4. **Each drawn prediction is adjudicated against both haplotypes of the assembly,** by a rule that is written beforehand and blind to the strength of support: `confirmed` (the assembly has a junction of that parent without its intron, at a place that is not the parent gene), `refuted` (both haplotypes were assessed at every junction that the caller counted, and none is joined anywhere), or `unresolved`.
5. **Reported:** the three counts with their weights, and precision with bounds that count the unresolved each way. Parents that cannot be told apart and places that cannot be assessed stay visible.

**The claim must be said before the run, because most confirmed calls in a human will be old copies.** The human reference has thousands of processed pseudogenes, and nearly all of them are in every person. "This parent gene has a retrocopy in this individual" is then true for thousands of genes, and precision for that claim says little about new copies. So I propose two claims, reported apart:

- **Parent detection:** the parent has a copy somewhere in the individual. Adjudicated against the assembly of the individual alone.
- **Not in the reference:** the copy is absent from GRCh38. Adjudicated by also reading GRCh38 (and T2T-CHM13 beside it) with the same method. This is the claim that the short-read literature makes, and the one that the list of Feng and Li bears on.

### B. A panel of positives from the assembly, for recall

The same method, run over the whole assembly before any read is mapped, gives every place where a junction of a transcript is joined outside its parent gene. Frozen with checksums, it is the denominator for recall, by the same two claims and, as in fly, by how far a copy has diverged. Where the tables of Feng and Li name the carriers, their events in NA24385 are an outside check on this panel, and no part of it.

## What has to hold for the evidence to be independent

- **The reads of the caller are not the reads of the assembly.** The assembly was built from HiFi and ONT reads. The Illumina pairs are another technology and another library, so short reads come first. **Open:** which reads were used for polishing and for validating the assembly, and whether the HiFi reads of 2019 are among those of the assembly. A long-read test needs a set of reads that had no part in it, and the claim is worded by what the check finds.
- **The truth method shares the annotation with the caller,** and the same people wrote both. What speaks for it: it reads no read, it was controlled on annotated introns in fly (99.58% of 154,743 junctions came out right in run 004), and its settings were chosen without a panel. What I propose beside it: a control on GRCh38 itself before HG002 is read, a sample of adjudications that the review agent reads independently, and the events of Feng and Li as an outside check.
- **HG002 is seen once.** It is the test of a frozen caller. If anything of HG002 informs a setting, HG002 becomes development data, and another individual with an assembly of both haplotypes is the test. Whatever is needed to make the caller run on human data at all (the annotation, the size, short exons) is worked out on simulated data and on another individual.

## What it takes, in order

1. **Review of this note, and Rhyker's decisions** (below).
2. **A preflight that downloads only small things:** the supplementary tables of Feng and Li, the data lists of the assembly and of GIAB, and the sizes of what would be downloaded. It settles the open points above. A run specification of its own, as run 008 was for the lines of Tan et al.
3. **The annotation for human** and its junction table, and the control of the truth method on GRCh38.
4. **The truth method on the two haplotypes of HG002,** and the panel of positives, frozen.
5. **The scoring rule and the freeze of the caller,** reviewed before a read of HG002 is mapped.
6. **The scored run** on a fixed part of the reads (about 30x of the 300x, chosen beforehand), then the draw and the adjudication.

## Decisions for Rhyker

1. **HG002 as the held-out individual for human,** or another.
2. **Short reads first, long reads first, or both.** I propose short reads first, since their independence from the assembly is the clearest.
3. **The annotation:** RefSeq, as in fly, or GENCODE, which Feng and Li used.
4. **The claims:** the two above, or another unit.
5. **Beside the fly work or after it.** The preflight of step 2 reads no read and can run beside run 018.

## Not verified

- Whether the tables of Feng and Li give the carriers of each event.
- Which reads the assembly and its polishing used, in full.
- The sizes, the accessions, and the read lengths of the read sets beyond what the sources below say.
- Which other individuals have both an assembly of both haplotypes and public reads that had no part in it.
- How long the truth method takes on a human assembly, and how many places it finds.

## Sources, read on 15 December 2026

- Feng X, Li H. Higher rates of processed pseudogene acquisition in humans and three great apes revealed by long-read assemblies. Mol Biol Evol 2021. `https://pmc.ncbi.nlm.nih.gov/articles/PMC8661421/`. Assemblies: `https://zenodo.org/record/4420402`.
- The T2T-HG002 assembly: `https://github.com/marbl/HG002`.
- A complete diploid human genome benchmark for personalized genomics (preprint, September 2025): `https://pmc.ncbi.nlm.nih.gov/articles/PMC12458380`.
- Genome in a Bottle at NIST: `https://www.nist.gov/programs-projects/genome-bottle`.
- The table of read sets of HG002 in a GIAB preprint of December 2024: `https://pmc.ncbi.nlm.nih.gov/articles/PMC11642750/table/T1`.
