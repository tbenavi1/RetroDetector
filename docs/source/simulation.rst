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

``--diverged-copies`` adds copies that have diverged from their parent, one
for each value given. ``--diverged-copies 0.95 0.85 0.8`` adds three
full-length copies, labeled ``ref_diverged_95``, ``ref_diverged_85``, and
``ref_diverged_80``, in which about 5%, 15%, and 20% of the copied bases are
substituted. Each is in the reference and on both haplotypes, as an old copy
would be, and each has a parent gene of its own. The share of bases actually
left unchanged is in the ``identity`` column of the event table. The events
of the panel stay exactly where they are without the option.

By default the copies differ by substitutions only. ``--diverged-indels 0.2``
makes a fifth of the changes short insertions or deletions, of one to three
bases, half of each. The share counts changes, each once whatever its
length. An insertion or deletion is 1.67 bases long on average, so with 0.2
about 29% of the differing bases are inserted or deleted, and with 0.4 about
53%. The identity asked for counts every inserted or deleted base as a
difference, and the event table gives the numbers of substituted, inserted,
and deleted bases. The share is a setting to vary. It is not an estimate for
any organism.

``--paralog LABEL:IDENTITY`` adds a second gene to the reference and to both
haplotypes, on a contig of its own (``chrP``): the exons of another gene with
that share of their bases unchanged, and introns of the same lengths and of
other sequence. ``LABEL`` names an event of the panel, whose parent gene gets
the paralog, or ``none`` for a gene that has no event. So
``--paralog nonref_hom_full:0.95`` gives the parent of a copy that the
reference lacks a close relative with its introns, and ``--paralog none:0.95``
gives two related genes of which neither has a copy. The paralog is annotated
as a gene (``genep01``) with one transcript (``txp01``), and the manifest lists
which gene it was made from and the identity that came out. The option may be
given more than once, and no gene gets two paralogs.
``--paralog-intron-shift 14`` puts every intron of a paralog 14 transcript
bases after the place of the intron in the gene it was made from, as related
genes often have it. The other contigs and the events stay exactly as they
are without the option.

**Reads.** Long reads and read pairs sampled from both haplotypes, with
substitutions, insertions, and deletions at a chosen rate. A molecule that
runs past a contig end is cut there, so that contig ends are covered almost
as deeply as the rest. Almost, because what is left of a cut molecule is
dropped when it is shorter than the shortest read allowed (500 bases for long
reads, one read length for pairs). For long molecules of exactly 3,000 bases,
2,501 start positions give a read that covers the first base of a contig,
against 3,000 for a base in the middle. The read model is simple and is meant
for testing logic. Realistic error profiles need an external read simulator.

Not simulated yet: insertions flanked by repeats, chimeric copies, and genes
with several isoforms. A paralog is simulated with ``--paralog`` (above), as a
second gene on a contig of its own. A family of several related genes, or a
paralog next to its gene, is not.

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
   * - ``truth.events.tsv``
     - One row per event: parent, kind, the haplotypes that carry it, its
       interval on each haplotype, its location on the reference, the part of
       the transcript copied, and the indexes of the junctions it retains.
   * - ``truth.copy_edits.tsv``
     - One row per difference of a diverged copy from the part of the
       transcript that it copies: the event, the operation, where it is on the
       transcript and on the copy, its length, and the bases. Only its header
       when no copy has diverged, which is the usual case.
   * - ``truth.json``
     - The same events with the flanks of each retained junction, the
       differences of each copy as ``copy_edits`` (an empty list for a copy
       that has not diverged), and the options used.
   * - ``truth.reads.long.tsv.gz``
     - One row per long read.
   * - ``truth.reads.short.tsv.gz``
     - One row per mate, so two rows per pair.

Conventions shared by every file:

* Coordinates are 1-based and inclusive.
* Haplotypes are numbered 1 and 2. The number is the one in the FASTA file
  name, in the ``haplotypes`` and ``haplotype`` columns, in the
  ``haplotype1_interval`` and ``haplotype2_interval`` columns, and in the keys
  of ``haplotype_intervals`` in the JSON file. A read from cDNA contamination
  comes from no haplotype and has a dot there.
* A dot marks a value that does not apply.
* A non-reference insertion at ``position`` lies between reference bases
  ``position`` and ``position + 1``.
* The haplotype interval of a copy is the copy itself, with its poly-A tail
  and without the target-site duplication. For the deleted intron it is the
  two bases on either side of the deletion.

The differences of a diverged copy (``truth.copy_edits.tsv``, and
``copy_edits`` in the JSON file) have positions in two coordinate systems of
their own:

* ``transcript_position`` is on the spliced transcript of the parent: the base
  that a substitution replaces, the first base that a deletion removes, and
  the base that inserted bases follow.
* ``copy_position`` is on the copy as the transcript reads, before the poly-A
  tail and before a copy in the other orientation is turned over: the new base
  of a substitution, the first inserted base, and for a deletion the last base
  of the copy before the bases that are gone. **It is 0 for a deletion that
  begins at the first copied base,** which is the exception to the 1-based
  coordinates above.
* ``operation`` is ``substitution``, ``insertion``, or ``deletion``.
  ``transcript_bases`` and ``copy_bases`` are the bases before and after, with
  a dot where there are none.
* A junction is named by the last transcript base before it. Inserted bases
  whose ``transcript_position`` is that base lie between the two bases that
  meet at the junction. No difference is moved to another place that would
  give the same sequence: the place is the one that was drawn.
* The parent, the kind of event, and its orientation are in
  ``truth.events.tsv``, by ``event_id``.

Columns of the read tables:

.. list-table::
   :header-rows: 1

   * - Column
     - Meaning
   * - ``read_name``, ``mate``
     - The mate is 1 or 2 for read pairs, and a dot for long reads.
   * - ``source``
     - ``genome`` or ``cdna``.
   * - ``haplotype``, ``contig``
     - Where the read came from. For cDNA, ``contig`` is the transcript.
   * - ``start``, ``end``, ``strand``
     - The bases of this read itself, on its haplotype (or transcript).
   * - ``fragment_start``, ``fragment_end``
     - The whole fragment of a pair. The middle of a fragment that is longer
       than its two reads is sequenced by neither mate.
   * - ``events``
     - Events this read touches: at least one base of an inserted copy, or
       the bases on both sides of the deleted intron.
   * - ``junctions``
     - Junctions this read spans, as ``origin:transcript:index:left:right``.
       The origin is an event, or ``cdna``. ``left`` and ``right`` count the
       transcript bases next to the junction that the read covers, before and
       after it in transcript order. They are counted on the molecule the
       read was copied from, before sequencing errors. A deletion or
       insertion in the read changes how many of those bases appear in the
       FASTQ record.

``events`` and ``junctions`` answer different questions. A read can touch a
copy and end before any of its junctions. To score junction evidence, use
``junctions``, and require as many bases on each side as the caller does.
Both columns describe one read or one mate, never the fragment.

What the first tests show
-------------------------

The test suite simulates long reads, aligns them to the spliced transcripts
with minimap2, and runs the long-read junction stage with its default
thresholds: 10 bases of overhang, at most 10 inserted bases, and 10 supporting
reads to call a junction.

These are results on simulated random sequence with one read model. They show
how the logic behaves, and they are not accuracy estimates for real data. They
were measured with minimap2 2.31 (through mappy 2.31), seeds 11 to 15, 30x
long-read depth, 3 kb reads, and a 0.2% error rate. Another minimap2 version
can move the numbers.

Below, a read *spans* a junction when its own bases cover at least 10
transcript bases on each side of it in a copy, on the haplotype it came from.
A *supporting read* is a read the stage reports for a junction.

* **Retrocopies.** In all five simulations and for every retained junction of
  every copy, the supporting reads were exactly the reads that span the
  junction, apart from the parent reads described in the last point. That
  holds for copies in the reference or not, in either orientation, full or
  truncated, near the parent or far.
* **Support is not a call.** A junction of a copy on both haplotypes had 15
  to 45 spanning reads. A junction of a copy on one haplotype had 8 to 25, so
  at 30x some of them fall below the threshold of 10.
* **No support where there should be none.** Junctions outside a truncated
  copy, parent-only genes, and the intron-bearing duplication got no support
  in the simulations where the last point does not occur.
* **An intron deleted in place at the parent** is supported like a retrocopy
  junction. The junction signal shows that an intron is missing, not where.
  Between half and all of the spanning reads were reported (7 of 14, 7 of 9,
  12 of 12, 18 of 18, and 13 of 16).
* **Spliced contamination** gives junction support to genes that have no
  retrocopy. With 2% cDNA reads, at least five such genes gained support.
* **A defect in the overhang rule.** A read from the parent gene still
  contains the intron. minimap2 aligns the exon on one side and can extend
  that alignment about ten bases past the junction, with a small insertion or
  deletion, when the end of the intron happens to resemble the neighboring
  exon. The alignment then satisfies the rule. Where this happens it happens
  for many reads of the parent, so the junction can be called with no
  retrocopy there.

  .. list-table::
     :header-rows: 1

     * - Seed
       - Junction
       - Supporting reads that do not span it
     * - 11, 12
       - none
       - 0
     * - 13
       - ``tx002`` junction 1
       - 40 (called)
     * - 13
       - ``tx004`` junction 4, ``tx020`` junction 5
       - 1 each
     * - 14
       - ``tx017`` junction 4, a gene with no event
       - 23 (called)
     * - 14
       - ``tx009`` junction 3
       - 10, next to 34 reads that span it in a copy
     * - 15
       - ``tx012`` junction 6
       - 3

  The table is for the ``map-ont`` preset of minimap2, which the original
  workflow used for every long-read technology. With ``map-hifi`` on the same
  reads there was no such read in any of the five simulations: ``map-hifi``
  charges more for mismatches and gaps, so a gapped extension of ten bases
  does not pay. Of 3,693 spanning reads, 32 were not reported with
  ``map-hifi`` and 12 with ``map-ont``.

  The simulated copies are identical to their parents, so these simulations
  cannot show what a stricter preset costs. On real fly HiFi reads,
  ``map-hifi`` removed the artifact and also most of the other calls. It does
  not align reads that match the transcript at about 80% of aligned bases to
  the transcript at all, and such reads may come from old, diverged copies
  (see :doc:`parameters`). The workflow therefore maps to the transcripts
  with ``map-ont``. The junction rule is left as it is, and the reads are
  told apart by their alignments to the genome (:doc:`genome_evidence`).

  For seed 14, every one of the 33 reads contains the exon end at the parent
  gene with its intron, on the haplotype the read came from. The other seeds
  were not checked read by read. The 23 reads of ``tx017`` are saved with
  their alignments to the transcript and to the genome in
  ``tests/data/parent_read_artifact``. ``genome-evidence`` puts all 23 in the
  category ``parent_with_intron``, and the junction is no longer called. The
  test of the original workflow script on the same reads stays marked as a
  known defect, since that script is kept as it was.

What a stricter preset costs
----------------------------

The simulations above use copies that are identical to their parents, so they
show what ``map-hifi`` removes and not what it loses. On real fly HiFi reads
it lost most calls (see :doc:`parameters`). With diverged copies the
simulation shows the same thing. Measured with minimap2 2.31 on seeds 11 to
15 at 30x, with one copy at each identity per simulation, as spanning reads
that are reported:

.. list-table::
   :header-rows: 1

   * - Identity of the copy
     - ``map-ont``
     - ``map-hifi``
   * - 100% (the two reference copies of the panel)
     - 1,448 of 1,448
     - 1,447 of 1,448
   * - 99%
     - 411 of 411
     - 411 of 411
   * - 95%
     - 461 of 461
     - 435 of 461
   * - 90%
     - 320 of 323
     - 257 of 323
   * - 85%
     - 629 of 658
     - 383 of 658
   * - 80%
     - 436 of 577
     - 0 of 577
   * - 75%
     - 192 of 525
     - 0 of 525

With ``map-hifi`` no junction of a copy at 80% or 75% is called. With
``map-ont``, 14 of the 18 junctions at 80% and 9 of 18 at 75% are called. So
``map-ont`` also loses reads of the most diverged copies, only later.

The rows per seed and copy are in
``docs/dev/benchmarks/diverged_copies/copies.tsv``, and this command writes
them again in about a minute::

    python docs/dev/benchmarks/diverged_copies.py \
        --seeds 11 12 13 14 15 --out docs/dev/benchmarks/diverged_copies/copies.tsv

The test suite reruns seed 11 and compares it with that table.

These copies differ by substitutions only, and each identity is one copy per
simulation, so the table shows the shape of the loss and not the identity at
which a real copy disappears. In the real reads of HPC run 003, the 370
junctions with a distant read cluster that lost all support under
``map-hifi`` had a median identity of 0.82 at aligned bases, and the 146 that
stayed called 0.92. Insertions and deletions are not counted in those
figures, and the junctions are candidates, not confirmed copies.

Other settings for mapping to the transcripts
---------------------------------------------

The two presets differ in their seeds and in their scores, and the two can be
set apart. The table shows ``map-ont`` with smaller seeds and with higher
penalties, on seeds 11 to 15 at 30x, with minimap2 2.31. Here a fifth of the
changes in each diverged copy are insertions or deletions. "Kept" is
spanning reads that are reported. "Let through" is reads reported for a
junction they do not span, which in these simulations are reads of a parent
gene.

.. list-table::
   :header-rows: 1

   * - minimap2 options
     - Kept, copies at 85%
     - Kept, 80%
     - Kept, 75%
     - Let through
   * - ``-x map-ont`` (``-k 15 -w 10 -B 4 -O 4,24``)
     - 625 of 628
     - 399 of 577
     - 185 of 496
     - 78
   * - ``-x map-ont -k 13 -w 7``
     - 628 of 628
     - 540 of 577
     - 358 of 496
     - 78
   * - ``-x map-ont -k 11 -w 3``
     - 628 of 628
     - 573 of 577
     - 473 of 496
     - 97
   * - ``-x map-ont -k 11 -w 3 -B 6``
     - 627 of 628
     - 571 of 577
     - 427 of 496
     - 10
   * - ``-x map-ont -k 11 -w 3 -B 8``
     - 627 of 628
     - 532 of 577
     - 375 of 496
     - 1
   * - ``-x map-ont -k 11 -w 3 -O 6,24``
     - 628 of 628
     - 573 of 577
     - 471 of 496
     - 1
   * - ``-x map-ont -k 11 -w 3 -B 5 -O 6,24``
     - 628 of 628
     - 573 of 577
     - 427 of 496
     - 0
   * - ``-x map-hifi``
     - 512 of 628
     - 0 of 577
     - 0 of 496
     - 0
   * - ``-x map-hifi -k 11 -w 3``
     - 519 of 628
     - 0 of 577
     - 0 of 496
     - 0

* **Smaller seeds keep the diverged copies.** With ``-k 11 -w 3``, nearly all
  spanning reads of the copies at 80% and 75% are reported. All 3,624
  spanning reads of the exact copies are reported at every ``map-ont``
  setting.
* **Smaller seeds do not rescue** ``map-hifi``. Its scores, not its seeds,
  lose the copies at 80% and below.
* **A higher gap-open penalty keeps the parent reads out and costs little.**
  In these simulations the reads that are let through get past the junction
  by a short stretch with an insertion or deletion in it, which a higher
  gap-open penalty makes too costly. A diverged copy pays the same penalty
  for each of its own insertions and deletions, in the middle of a long
  alignment that can afford it. With two fifths of the changes as
  insertions or deletions, ``-O 6,24`` still reports 529 of 541 spanning
  reads at 75%.
* **A higher mismatch penalty also works, and costs more** at 75% identity.
  Combining the two penalties cost more than the gap-open penalty alone
  here (427 against 471 of 496).

These are simulations of random sequence, with one copy per identity and
sample. In the real reads of HPC run 003, the typical read at 146 of the 598
suspect junctions got past the junction with mismatches only, with a median
of no inserted or deleted base in the stretch. So a gap penalty alone will
not remove all of them there. No setting in this table has been run on real
reads. The whole table, with insertions and deletions at
none, a fifth, and two fifths of the changes, is
``docs/dev/benchmarks/transcript_mapping_settings/reads.tsv``, and this
command writes it again in about five minutes::

    python docs/dev/benchmarks/transcript_mapping_settings.py --seeds 11 12 13 14 15 \
        --out docs/dev/benchmarks/transcript_mapping_settings/reads.tsv

What the short-read tests show
------------------------------

The test suite also simulates read pairs and takes them through the
workflow's short-read stage as the workflow runs it. The pairs are mapped
with bwa mem to the spliced transcripts, with the workflow's options, and to
the genome, with the defaults. Then come the table of reads that map to each
parent gene, the junction script, and the summary script, all unmodified and
with the default thresholds. These tests need ``bwa`` and ``samtools`` on the
``PATH`` and are skipped without them.

The stage counts a pair for a junction in two ways. An *overlapping* pair has
one mate whose alignment covers 10 transcript bases on each side of the
junction. A *non-overlapping* pair maps as a proper pair, 215 to 485 bases
apart on the transcript, with the junction between the mates. A
non-overlapping pair is *strong* when its mates would be at least 1,000 bases
apart on the genome, counting the introns of the junctions it spans. An
overlapping pair is always strong. A junction is called with 10 supporting
pairs, at least one of them strong.

Before any of that, the *parent filter* drops every read whose name has any
genome alignment inside the span of the gene.

The numbers below were measured with bwa 0.7.17 and samtools 1.16.1, the
versions the workflow pins, on seeds 11 to 15 at 30x, with 150-base reads,
fragments of 350 bases, and a 0.1% error rate. bwa 0.7.19 gave the same
counts. The same caution applies as for long reads: this is random sequence
with no repeats and no gene families, so the numbers show how the logic
behaves and are not accuracy estimates.

Units. A *junction* is one junction of one annotated transcript. A pair
*spans* a junction when its fragment holds at least 10 transcript bases of a
copy on each side of it. Bases of the fragment outside the copy do not count.
Pairs are counted per junction, so a pair that spans two junctions counts
twice. Each simulation has 24 genes, with one transcript each.

The junctions are in five groups, by what the sample and the reference hold
for the parent gene:

* a copy that is absent from the reference, of a parent with no copy in the
  reference (five events per simulation: on both haplotypes, on one, cut
  short at either end, and near the parent)
* a copy that is in the reference, of a parent with no other copy (two events)
* a parent with one copy in the reference and a second copy that is absent
  from it (one such parent)
* the intron deleted in place at the parent (one control)
* every other junction, where no copy lacks the intron

.. list-table::
   :header-rows: 1

   * -
     - With the parent filter (the workflow)
     - Without it
   * - **Copy absent, no copy in the reference:** junctions called
     - 0 of 74
     - 72 of 74
   * - Spanning pairs reported
     - 0 of 1,576
     - 1,567 of 1,576
   * - **Copy in the reference:** junctions called
     - 43 of 43
     - 43 of 43
   * - Spanning pairs reported
     - 1,311 of 1,313
     - 1,311 of 1,313
   * - **Parent with a copy in the reference and a copy absent from it:**
       junctions called
     - 20 of 20
     - 20 of 20
   * - Spanning pairs of the copy in the reference, reported
     - 727 of 730
     - 727 of 730
   * - Spanning pairs of the absent copy, reported
     - 296 of 304
     - 303 of 304
   * - **Intron deleted at the parent:** junctions called
     - 0 of 5
     - 5 of 5
   * - **Every other junction:** called
     - 0 of 285
     - 1 of 285
   * - Reported pairs that do not span their junction, all groups
     - 3
     - 349

The two tables behind these numbers are in
``docs/dev/benchmarks/short_read_simulation/``, with one row per seed and a
total. This command writes them again, in about a minute and a half::

    python docs/dev/benchmarks/short_read_simulation.py \
        --seeds 11 12 13 14 15 --outdir docs/dev/benchmarks/short_read_simulation

The test suite reruns seeds 11 and 13 and compares them with those tables.

The same pairs were taken through the two evidence stages of the package,
with pairs of 150, 76, and 45 bases
(``docs/dev/benchmarks/short_read_genome_evidence/``). ``junction-evidence``
has no parent filter. It counted every pair in which a mate spans a junction
of a copy, apart from one pair of 2,158 at 45 bases, and no pair for a
junction that no mate of it spans. It does not count a pair whose fragment
spans a junction while neither mate has 10 bases on each side of it, which
the legacy stage does, so with short reads it calls fewer junctions: of the
74 junctions of copies that the reference lacks, 69 with pairs of 150 bases,
57 with 76, and 45 with 45, where the legacy stage without its filter calls
72, 74, and 74. No pair of an intact gene passed the junction stage in this
panel, so the comparison says what true support is kept, and not what false
support would be removed.

* **The parent filter removes a copy when the reference has no copy of that
  parent.** The reference then has no place for the pairs of the copy except
  the exons of the parent gene, so they map there, and the filter drops them
  by name. This holds for copies on one haplotype or both, full or truncated,
  near the parent or far. All 1,576 spanning pairs were in the filter's
  table. This is the usual case for a copy that is absent from the reference,
  and those are the copies a short-read caller is asked to find.
* **Copies in the reference are found.** Their pairs map to the copy, which
  lies outside the gene.
* **A copy that is absent from the reference gets through when the reference
  has another copy of the same parent.** Its pairs map to the copy the
  reference has, so the filter does not see them: 296 of 304 were reported.
  The junctions are called, and they would be called from the reference copy
  alone. A junction call names the parent and cannot tell the two copies
  apart or say that there are two.
* **Without the filter the copies are found, and parent pairs add to the
  counts.** The 349 pairs that do not span are all reported for junctions
  with an intron of 67 to 213 bases. 348 of them come from the parent gene
  with that intron inside the fragment, and 1 comes in the same way from the
  intron-bearing duplication of the control. With so short an intron the
  mates still lie in the accepted range on the transcript, and the script
  reports the pair as non-overlapping support. No pair that does not span
  was reported as overlapping.
* **A mate clipped at a junction still counts as a pair that spans it.** In
  344 of those 349 pairs one mate reads into the intron, and bwa clips it
  within 4 bases of the junction (in 300 of them exactly at it). The clip
  shows that the mate does not continue into the next exon. The script looks
  only at where the two alignments start and end, finds the junction between
  them, and counts the pair. In 4 pairs no mate is clipped, and in 1 the
  clip is far from the junction. That one was not looked at further.
* **Strength can come from a neighboring junction.** 343 of the 349 pairs
  are not strong, so on their own they cannot get a junction called. The
  other 6 are behind the one wrong call. It is the junction next to the
  deleted intron of the control, with an intron of 67 bases that every copy
  keeps. Each of the 6 pairs has one mate across the deleted intron and the
  other mate clipped at the short one. The expected distance on the genome
  adds the introns of every junction the pair spans, so the deleted intron
  makes the pair strong for the short junction too.
* **Three pairs get past the filter.** Both mates lie in exons of a parent
  gene, with an intron of 69 bases mostly in the part between them. Such a
  pair fits the copy in the reference as well as the parent. bwa placed
  these three at the copy, so the filter did not see them.
* **An intron deleted in place at the parent** is hidden by the filter and
  called without it.

Not covered by these simulations: alternative alignments (bwa's ``XA`` and
``SA`` tags, which the junction script turns into extra records), since
random sequence has no second place for a read to map, and cDNA
contamination.
