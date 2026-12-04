Preparing an annotation
=======================

``retrodetector prepare-annotation`` builds the transcript reference for any
organism from a genome FASTA and a GTF or GFF3 file. It replaces the need for
an annotated transcript FASTA from NCBI or FlyBase.

Install the package from the repository root::

   python -m pip install -e .

Then run::

   retrodetector prepare-annotation \
       --genome genome.fa.gz \
       --annotation genes.gtf.gz \
       --outdir reference \
       --prefix dmel

Both inputs may be plain or gzip-compressed, and the annotation format is
detected from the file. The genome and annotation must use the same contig
names.

Outputs
-------

.. list-table::
   :header-rows: 1

   * - File
     - Contents
   * - ``<prefix>.multiexon.fa``
     - Spliced sequence of every transcript with at least two exons, in
       transcript orientation.
   * - ``<prefix>.transcripts.tsv``
     - One row per usable transcript, including single-exon transcripts:
       gene, contig, strand, span, exon count, length, and exon coordinates.
   * - ``<prefix>.junctions.tsv``
     - One row per exon junction: its position on the transcript and the
       genomic interval and length of the intron it replaces.
   * - ``<prefix>.skipped.tsv``
     - Every record that was left out, with the reason.
   * - ``<prefix>.summary.json``
     - Inputs, tool version, and counts.

Coordinates are 1-based and inclusive. A junction position is the transcript
coordinate of the last base of the upstream exon, in transcript orientation.

How transcripts are built
-------------------------

* Only ``exon`` features are used. In GTF they are grouped by
  ``transcript_id`` and ``gene_id``. In GFF3 they are grouped by ``Parent``,
  and the gene is the parent of the transcript. Identifiers are kept exactly
  as written in the annotation.
* Exons that abut are merged, because they have no intron between them.
* A transcript is left out, and listed in ``<prefix>.skipped.tsv``, when its
  exons overlap, lie on more than one contig or strand, fall outside the
  genome sequence, or when its identifier cannot be used as a reference name
  in a SAM file.
* Single-exon transcripts are listed in the transcript table but have no
  junctions, so they cannot produce a junction signal.
* The command writes nothing if it fails, and it fails if no transcript is
  usable, for example when contig names differ between the two inputs.

A junction whose intron is shorter than the ``max_insertions`` threshold
cannot be told apart from a small insertion. The ``intron_length`` column is
there so that the caller can leave such junctions out.

Use with the current workflow
-----------------------------

Add ``--legacy-tables`` to also write the headerless ``coords``,
``junctions``, ``introns``, and ``intronlengths`` tables in the format the
Snakemake workflow reads today. The workflow does not call this command yet.
