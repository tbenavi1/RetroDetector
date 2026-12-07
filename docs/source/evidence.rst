Junction evidence
=================

``retrodetector junction-evidence`` reads alignments of genomic DNA reads to
the spliced transcripts from :doc:`annotation`, and reports every alignment
that crosses an exon junction without its intron.

::

   samtools view -h reads.transcriptome.bam | \
       retrodetector junction-evidence \
           --junctions reference/dmel/dmel.junctions.tsv \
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

A read from the parent gene still carries the intron. When the alignment
shows the whole intron as an insertion at the junction, and the intron is
longer than ``--max-insertions``, the read fails the second test. That is the
usual case, and it is not the only one:

* An intron no longer than ``--max-insertions`` passes. Annotations contain
  such introns, often as a device to mark a frameshift.
* The aligner can leave the intron out of the alignment. It aligns the exon on
  one side and extends a few bases past the junction, with a small insertion
  or deletion. If that reaches ``--junction-overhang`` bases, the read passes
  with its intron intact. :doc:`simulation` describes this case, and
  ``tests/data/parent_read_artifact`` in the repository holds 23 such reads
  with their alignments.

So a supporting read is evidence that should be weighed with the columns of
the evidence table, and not proof that an intron is missing.

These are the rules of the original workflow script, reproduced exactly. One
known weakness is kept for now: deleted or skipped reference bases cover the
window without any read base being aligned there. The evidence table records
how many bases are aligned on each side, so that the rule can be tightened
and its effect measured.

Outputs
-------

The three files are written to the new directory ``<outdir>/<prefix>/``, as
described in :doc:`outputs`.

``<prefix>.junction_evidence.tsv`` has one row for each alignment record and
junction it supports:

.. list-table::
   :header-rows: 1

   * - Column
     - Meaning
   * - ``record_number``
     - Position of the alignment record in the input, counted from 1 and not
       counting header lines. Rows from the same record share it.
   * - ``read_group``
     - Value of the ``RG`` tag, or empty.
   * - ``read_name``
     - Read name. Read group and read name together identify a molecule.
   * - ``mate``
     - 1 or 2 for paired reads, 0 otherwise.
   * - ``flag``
     - The SAM flag of the record, unchanged.
   * - ``origin``
     - ``primary``, ``secondary``, or ``supplementary``, from the SAM flag. A
       record with both the supplementary and secondary bits is labeled
       ``supplementary``.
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

A record whose read name is ``*``, the SAM value for a missing name, cannot be
matched to other records of the same molecule. Such records are written to the
evidence table and counted in the summary, but they do not add to the
molecule count.

``<prefix>.junction_evidence.summary.json`` records the parameters, the
schema version, and counts.

Coordinates are 1-based and inclusive.

Matching the alignments to the junction table
---------------------------------------------

The reads must have been aligned to the spliced transcripts that the junction
table describes, with the same sequence names. If the names do not match,
every read would be ignored and the result would look like a sample with no
evidence. The command therefore stops with an error, and writes nothing, when
the SAM header lists reference sequences and none of them is in the junction
table, or when there are mapped records and none of them is on a transcript
in the table. An input with no records, or with reads that simply cross no
junction, is not an error.

The junction table must list each junction of a transcript once, with
positions that increase with the junction index. A table that breaks this,
for example two tables joined together, is rejected.
