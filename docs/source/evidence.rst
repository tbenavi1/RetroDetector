Junction evidence
=================

``retrodetector junction-evidence`` reads alignments of genomic DNA reads to
the spliced transcripts from :doc:`annotation`, and reports every alignment
that crosses an exon junction without its intron.

::

   samtools view -h reads.transcriptome.bam | \
       retrodetector junction-evidence \
           --junctions reference/dmel.junctions.tsv \
           --outdir evidence --prefix sample1

Alignments are read as SAM text from standard input, or from a file given
with ``--sam``. Reading BAM and CRAM directly is planned.

This command currently handles reads that align across a junction themselves,
which is the long-read case. Paired short reads whose mates sit on either
side of a junction are not handled yet.

When an alignment supports a junction
-------------------------------------

Take a junction at transcript position *j*, the last base of the upstream
exon. An alignment record supports it when both of these hold:

* its reference span covers ``--junction-overhang`` bases on each side, from
  *j* − overhang + 1 to *j* + overhang (default 10)
* at most ``--max-insertions`` read bases are inserted between reference
  positions inside that window (default 10)

A read from the parent gene still carries the intron, which appears as a long
insertion at the junction, so it fails the second test.

These are the rules of the original workflow script, reproduced exactly. One
known weakness is kept for now: deleted or skipped reference bases cover the
window without any read base being aligned there. The evidence table records
how many bases are aligned on each side, so that the rule can be tightened
and its effect measured.

Outputs
-------

The three files share a prefix and form one output set, as described in
:doc:`annotation`.

``<prefix>.junction_evidence.tsv`` has one row for each alignment record and
junction it supports:

.. list-table::
   :header-rows: 1

   * - Column
     - Meaning
   * - ``read_group``
     - Value of the ``RG`` tag, or empty.
   * - ``read_name``
     - Read name. Read group and read name together identify a molecule.
   * - ``mate``
     - 1 or 2 for paired reads, 0 otherwise.
   * - ``origin``
     - ``primary``, ``secondary``, or ``supplementary``, from the SAM flag.
   * - ``gene_id``, ``transcript_id``
     - As in the junction table.
   * - ``junction_index``, ``junction_position``
     - The junction, as in the junction table.
   * - ``evidence_class``
     - ``direct``: the read itself aligns across the junction.
   * - ``strand``
     - ``-`` when the read aligns to the reverse strand of the transcript.
   * - ``mapq``
     - Mapping quality of the record.
   * - ``alignment_start``, ``alignment_end``
     - First and last transcript base covered by the alignment.
   * - ``read_length``
     - Length of the whole read, including hard-clipped bases.
   * - ``left_clip``, ``right_clip``
     - Clipped bases at the start and end of the alignment, soft plus hard.
   * - ``window_inserted``
     - Read bases inserted inside the overhang window.
   * - ``window_aligned_left``, ``window_aligned_right``
     - Read bases aligned to the overhang on each side of the junction. Less
       than the overhang when the alignment has deletions there.

``<prefix>.junction_support.tsv`` has one row for each junction with any
support: the number of distinct molecules, and whether that reaches
``--min-support`` (default 10).

``<prefix>.junction_evidence.summary.json`` records the parameters, the
schema version, and counts.

Coordinates are 1-based and inclusive.
