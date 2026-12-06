Simulated data with known truth
===============================

``retrodetector simulate`` writes a small genome, a diploid sample that carries
known retrocopies, and reads from that sample. Because every event is known,
each stage of the caller can be scored exactly.

::

   retrodetector simulate --outdir simulation --seed 1

The same options always give byte-identical files. The output directory must
be new or empty, and it appears only when the simulation is complete.

What is simulated
-----------------

**Reference.** Random sequence with multi-exon genes on both strands, written
as ``reference.fa`` and ``annotation.gtf``. Every intron has standard GT-AG
ends, so the reference passes the check described in :doc:`annotation`.

**Events.** One of each kind below, each on its own parent gene unless noted.
A retrocopy is the spliced transcript, or part of it, followed by a poly-A
tail when its 3' end is present, and flanked by a target-site duplication.

.. list-table::
   :header-rows: 1

   * - Label
     - What it is
   * - ``ref_full_forward``, ``ref_full_reverse``
     - Full-length copy present in the reference and on both haplotypes, in
       each orientation.
   * - ``nonref_hom_full``
     - Full-length copy absent from the reference, on both haplotypes.
   * - ``nonref_het_full``
     - The same on one haplotype.
   * - ``nonref_het_5prime_truncated``, ``nonref_het_3prime_truncated``
     - Copies that keep some junctions of the parent and lose others.
   * - ``nonref_het_near_parent``
     - A copy inserted 1,500 bp from its parent gene.
   * - ``two_copies_ref``, ``two_copies_nonref``
     - Two copies of one parent, one in the reference and one not.
   * - ``control_dna_duplication``
     - Negative control: the parent gene duplicated with its introns.
   * - ``control_intron_deletion``
     - Negative control: one intron of the parent deleted in place on one
       haplotype.

Genes without an event are parent-only controls. ``--cdna-fraction`` adds
reads from spliced transcripts, as contamination of the genomic library.

**Reads.** Long reads and read pairs sampled from both haplotypes, with
substitutions, insertions, and deletions at a chosen rate. The read model is
simple and is meant for testing logic. Realistic error profiles need an
external read simulator.

Not simulated yet: insertions flanked by repeats, paralogs, chimeric copies,
and genes with several isoforms.

Files
-----

.. list-table::
   :header-rows: 1

   * - File
     - Contents
   * - ``reference.fa``, ``annotation.gtf``
     - The reference and its genes.
   * - ``sample.haplotype1.fa``, ``sample.haplotype2.fa``
     - The two haplotypes the reads come from.
   * - ``reads.long.fastq.gz``
     - Long reads.
   * - ``reads.short_R1.fastq.gz``, ``reads.short_R2.fastq.gz``
     - Read pairs.
   * - ``truth.events.tsv``, ``truth.json``
     - Every event: parent, kind, location on the reference and on each
       haplotype, the part of the transcript copied, and the junctions it
       retains. The JSON file also records the options used.
   * - ``truth.reads.long.tsv.gz``, ``truth.reads.short.tsv.gz``
     - Where each read came from, and which events it overlaps.

Coordinates are 1-based and inclusive. A non-reference insertion at
``position`` lies between reference bases ``position`` and ``position + 1``.

What the first tests show
-------------------------

The test suite simulates long reads, aligns them to the spliced transcripts
with minimap2, and runs the long-read junction stage with its default
thresholds (10 bases of overhang, at most 10 inserted bases). These are
results on simulated random sequence with one read model. They show how the
logic behaves, and they are not accuracy estimates for real data.

* Every retained junction of every retrocopy in the panel is supported:
  present in the reference or not, either orientation, full or truncated,
  near the parent or far.
* Junctions outside a truncated copy, parent-only genes, and the intron-bearing
  duplication get no support in a simulation where the defect below does not
  occur.
* An intron deleted in place at the parent is supported like a retrocopy
  junction. The junction signal shows that an intron is missing, not where.
* Spliced contamination gives junction support to genes that have no
  retrocopy.
* **A defect in the overhang rule.** A read from the parent gene still
  contains the intron. minimap2 aligns the exon on one side and can extend
  that alignment about ten bases past the junction, with a small insertion or
  deletion, when the start of the intron happens to resemble the next exon.
  The alignment then satisfies the rule, every parent read does the same, and
  the junction passes any read-support threshold with no retrocopy present.
  In five simulations of 24 genes each, reads from the parent supported a
  junction in three: one junction with 26 reads, two junctions with 11 and 35
  reads, and one junction with 2 reads. A test marks this as a known defect
  until the rule is tightened.
