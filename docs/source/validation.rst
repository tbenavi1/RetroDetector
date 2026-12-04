Publication and public-data validation plan
===========================================

The first release should answer two questions in *D. melanogaster*. Can genomic
reads identify the parent of a processed copy? When long reads are available,
how often can RetroDetector place that copy at the correct locus? Evaluate
reference-present and non-reference copies separately. Population frequency,
expression and function need separate experiments.

Findings from the initial code review
-------------------------------------

RetroDetector maps whole-genome DNA reads to the genome and to spliced
transcripts. Short reads that cross or bracket an exon junction provide
evidence for a candidate parent gene. For long reads, the workflow follows
the same reads back to the genome, clusters their alignments and builds a
consensus sequence at each retained locus. See :doc:`pipeline` and :doc:`results`.

The original example grouped Illumina run ``SRR10728584`` (ISO1) with HiFi run
``SRR10238607`` (A4 × ISO1 F1 females). A call seen only in the F1 could
reflect inheritance from A4. The revised configuration gives each run its own
sample, and short-only samples can now produce a junction summary on their
own. The archive records are linked in :doc:`example`.

The review corrected the long-read junction overhang boundary, short-read
fragment lengths that depended on which mate appeared first, and parent-read
filtering for names containing underscores. Genomic anchors now use the named
SAM alignment-score tag and preserve cluster extent across nested alignments.
The exported short-read evidence BAM now contains junction-supporting alignments.

Seven serial regression tests in ``tests/test_evidence.py`` passed on small
handwritten cases. A separate case reproduced the loss of a non-reference
insertion during clustering, described in step 1. End-to-end execution and
accuracy on public biological samples are still pending.

1. Establish a reproducible baseline
------------------------------------

Run short-only, long-only and matched-sample workflows on small fixtures under
Slurm with the implementation agent. Include an intron-bearing parent alone,
a copy at a known second locus, a reverse-strand copy, two copies of the same
parent, and a no-call case. Check exact parent, interval, strand, supporting
read names and exported BAM contents. A second run should request no work.
Deleting an intermediate and resuming should reproduce the same call set.

Before the first full-genome run:

* Test the annotated FASTA parser on single-base exons, missing qualifiers and
  both strands. The present parser can emit a transcript into the FASTA and
  coordinate table before discovering that its exon list failed to parse.
* Decide how much aligned query sequence a direct junction requires. Exercise
  deletions, skips, insertions, clips and exact threshold boundaries. Audit how
  multimapping, reconstructed mate alignments and shared isoforms affect unique
  molecule counts. Record the effect of each decision on the fixtures.
* Include an insertion absent from the reference. When its transcript-aligned
  sequence lies entirely in a genomic CIGAR insertion, both endpoints project
  to one base and the current clustering code discards the anchor. Track this
  case from junction signal to final output. Evaluate a separate breakpoint
  call using uniquely mapped flanks before claiming non-reference localization.
* Make failed consensus and needle commands fail their rules. Track their
  per-candidate files as workflow products and parse identity by field name.
  Exercise empty and single-value plot inputs and declare Python/R plotting
  dependencies. Pin a tested Snakemake environment and dependency builds.

2. Run the public example
-------------------------

Use the two accessions in :doc:`example` as independent installation and
runtime checks. Save the reference and annotation checksums, run and BioSample
IDs, tool versions, configuration, code revision and exact Slurm invocation.
Record wall time, peak memory and scratch space by rule. Inspect several
candidates from the TSV through the supporting reads. Check one successful
rerun before increasing sample count. These runs establish reproducibility;
they provide no matched short/long accuracy estimate.

3. Build an independent, line-specific benchmark
------------------------------------------------

* Begin with the Drosophila Genetic Reference Panel (DGRP). Tan et al. report
  15 assembled polymorphic retrocopies, 10 with PCR confirmation. Their Table 2
  distinguishes validated insertion sites from rejected placements. CG32082
  has a validated placement and CG17604 has multiple sites, making them
  informative tests of localization. Recover carrier lines and evidence from
  the supplements. An assay for the parent and an assay for an insertion
  flank answer different questions. Their Table 3 also supplies candidates
  for the reference-present set. Verify each against the chosen assembly and
  annotation release before scoring.
  `Tan et al., Genome Research <https://doi.org/10.1101/gr.204925.116>`_.
* Match those lines to public paired-end WGS. Rech et al. also generated
  long-read assemblies for eight Raleigh DGRP strains. Cross-reference their
  Supplementary Data 1–2, sequencing runs and assemblies with the carrier
  list. Record the exact line, stock, sex, BioSample and technology for every
  comparison. Use only verified overlaps. A same-line assembly made from the
  evaluation reads counts as corroboration and shares their potential errors.
  `DGRP resource <https://www.nature.com/articles/nature10811>`_ and
  `Rech et al., Nature Communications <https://www.nature.com/articles/s41467-022-29518-8>`_.
* Freeze a truth table keyed by line, parent and insertion site, with assay,
  reference build, coordinate conversion, evidence status and callable region.
  Use confirmed presence, independently supported absence and unknown labels.
  An unlisted candidate, an assembly gap or a missing junction read is
  insufficient evidence of absence. Hold out whole lines before tuning.

4. Measure performance at the resolution each branch reports
-------------------------------------------------------------

Score short reads by line and parent gene. Score long reads by line, parent
and insertion locus using one-to-one matching. Predefine a coordinate tolerance
for a non-reference breakpoint and an interval-overlap criterion for a
reference-present copy. Report site recovery, distance to validated flanks and
orientation for evaluable sites. A parent hit with an incorrect placement
counts as a parent success and a locus miss.

Report recovery of known positives with denominators and uncertainty. Estimate
precision from an independently adjudicated sample of calls and show the
unresolved fraction. On Slurm, supplement sparse truth with simulated positive
and negative genomes at known depths and allele fractions. Compare against a
published junction-based method or a reproducible direct-junction baseline on
the same reads. Stratify by depth, library insert size, paralogy, repeat
context and reference presence. Keep the existing short/long agreement table
as a descriptive result.

5. Package the paper and release together
-----------------------------------------

Publish the versioned workflow, small fixture, expected outputs, accession and
checksum manifest, locked environments, Slurm profile and benchmark scripts.
Document evidence classes, output units, coordinate conventions and failure
cases. Archive a tagged release with a DOI and citation metadata. A second
user should be able to regenerate the example tables and manuscript accuracy
figure from public inputs. Restrict the initial claims to the technologies,
species and event classes represented in the held-out evaluation.
