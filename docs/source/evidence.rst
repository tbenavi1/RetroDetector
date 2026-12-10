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
  such introns. The command sets their junctions aside, as described in the
  next section.
* The aligner can leave the intron out of the alignment. It aligns the exon on
  one side and extends a few bases past the junction, with a small insertion
  or deletion. If that reaches ``--junction-overhang`` bases, the read passes
  with its intron intact. :doc:`simulation` describes this case, and
  ``tests/data/parent_read_artifact`` in the repository holds 23 such reads
  with their alignments.

So a supporting read is evidence that should be weighed with the columns of
the evidence table, and not proof that an intron is missing.

For the second case there is a separate command. :doc:`genome_evidence` looks
up each supporting read in its alignment to the genome, and leaves out the
reads that hold the intron there. No rule on the transcript alignment alone
was found that does this on real reads. Asking for a longer reach past the
junction removed most of these reads and many reads of copies with them.

These are the rules of the original workflow script, reproduced exactly. One
known weakness is kept for now: deleted or skipped reference bases cover the
window without any read base being aligned there. The evidence table records
how many bases are aligned on each side, so that the rule can be tightened
and its effect measured.

Junctions that cannot show a missing intron
-------------------------------------------

Some annotated introns are only a few bases long. A read that still holds
such an intron shows it as a few inserted bases at the junction. When the
intron is no longer than ``--max-insertions``, that read passes the test
above, exactly like a read from a spliced copy. Support for the junction then
says nothing about whether a copy exists.

The command therefore gives every junction a class, from the
``intron_length`` column of the junction table:

.. list-table::
   :header-rows: 1

   * - ``junction_informative``
     - When
     - Effect
   * - ``yes``
     - The intron is longer than ``--max-insertions``.
     - Counted and called as usual.
   * - ``no``
     - The intron is ``--max-insertions`` bases or shorter.
     - Evidence rows and molecule counts are written as usual. The junction
       does not meet the minimum support, whatever its count.
   * - ``unknown``
     - The junction table gives no intron length.
     - Treated like ``yes``. The summary counts these junctions, and the
       command prints a warning.

With the default allowance of 10, an intron of 10 bases is set aside and an
intron of 11 bases is not. Changing ``--max-insertions`` moves that boundary.

Nothing is removed. The annotation step keeps these junctions and their
coordinates, the evidence table keeps every record, and a gene is still
called through its other junctions. ``--count-uninformative-junctions`` lets
junctions of class ``no`` meet the minimum support as well, for comparison
with the original workflow.

The summary says how many junctions of the table are in each class, how many
uninformative ones had support, and how many of those reached the minimum.
These numbers count rows of the junction table, so one junction of one
transcript each. An intron that several transcripts share is counted once for
each of them.

How common are such introns? HPC run 002 counted each distinct combination of
contig, start, end, and strand once. At the same length threshold, that count
equals the row count above when no such intron is shared by transcripts, and
is lower when any is shared. Distinct introns of 10 bases or fewer numbered
37 in GENCODE v50, 243 in the NCBI human annotation,
28 in the Ensembl Plants *Arabidopsis* annotation, 2 in the NCBI fly GFF3,
and none in the NCBI fly GTF. In the human annotations nearly all are 1 or 2
bases. In *Arabidopsis* most are exactly 10. RefSeq annotations use very
short introns on purpose in one situation: where the coding region of the
genome has an insertion or deletion relative to the RefSeq product, a
"micro-intron" splits the exon so that the reading frame is kept (see
`About NCBI GFF3 files
<https://www.ncbi.nlm.nih.gov/datasets/docs/v2/reference-docs/file-formats/annotation-files/about-ncbi-gff3/>`_).
The length alone does not say why a particular gap is there, and the command
does not try to.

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
   * - ``intron_length``
     - Annotated length of the intron, from the junction table. Empty when
       the table does not give it.
   * - ``junction_informative``
     - ``yes``, ``no``, or ``unknown``, as described above.
   * - ``left_exon_length``, ``right_exon_length``
     - Annotated lengths of the exon before and after the junction, in
       transcript orientation, from the junction table. Empty when the table
       does not give them. See below.
   * - ``read_base_before``, ``read_base_after``
     - Where the junction lies in the read: the positions, counted from 1 in
       the read as it was sequenced, of the read bases aligned to the
       transcript bases nearest the junction on each side. ``before`` is the
       side of ``junction_position``. For a read of the other strand it is
       the larger of the two. Empty when the alignment has no aligned base on
       that side. Nothing is decided from them here. :doc:`genome_evidence`
       uses them to find the same read bases in the genome alignment.

``<prefix>.junction_support.tsv`` has one row for each junction with any
support: the junction, its ``intron_length`` and ``junction_informative``
class, the two exon lengths, the number of distinct molecules
(``supporting_molecules``), and ``meets_min_support``. That last column is ``yes`` when the count reaches
``--min-support`` (default 10) and the junction is not of class ``no``. With
``--count-uninformative-junctions`` the class is not considered, so a row can
then have ``junction_informative`` ``no`` and ``meets_min_support`` ``yes``.
The summary records whether the option was used.

A record whose read name is ``*``, the SAM value for a missing name, cannot be
matched to other records of the same molecule. Such records are written to the
evidence table and counted in the summary, but they do not add to the
molecule count.

The exon lengths are there so that results can be looked at by exon length.
They change nothing: no row is left out and no junction is called or not
called because of them. The reason to carry them is a finding from whole
transcripts aligned to genome assemblies, which is a different measurement
from this one. There, a junction next to an exon of fewer than 20 bases was
often shown without its intron at the gene itself, because the aligner laid
the few bases beside a neighboring exon. Whether reads at such junctions
behave differently from reads at other junctions has not been measured yet.

``<prefix>.junction_evidence.summary.json`` records the parameters, the
schema version, and counts. The schema version is 2 since ``intron_length``
and ``junction_informative`` were added, and 3 since the two exon lengths
were.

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
