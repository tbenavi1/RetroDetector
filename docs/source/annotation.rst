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

Both inputs may be plain or gzip-compressed. The genome and annotation must
use the same contig names. The annotation format is detected from the file: a
``##gff-version 3`` line means GFF3, and otherwise the first feature line that
has attributes decides. Use ``--format`` to set it yourself.

The files that share a prefix form one output set. The command refuses to run
if any file of that set already exists, so one prefix never mixes results
from two runs. Add ``--force`` to replace the whole previous set. If a
replacement fails partway, the previous set is put back.

While a run is working it holds its prefix with a hidden directory named
``.<prefix>.retrodetector-writing`` in the output directory, and a second run
with the same prefix is refused. The directory is removed when the run ends.
If a run is killed, a later run on the same computer takes over
automatically. From another computer, remove the directory or use
``--force``.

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
     - Inputs, tool version, counts, intron lengths, and splice-site ends.

Coordinates are 1-based and inclusive. A junction position is the transcript
coordinate of the last base of the upstream exon, in transcript orientation.

Identifiers are written exactly as they appear in the annotation. Free text
(the ``gene_name`` column and the ``record`` column of the skipped table) is
percent-encoded where needed so that it cannot break the table: ``%09`` for a
tab, ``%0A`` and ``%0D`` for line breaks, and ``%25`` for a percent sign. Any
URL-decoding function restores the original text.

Checking that the genome and annotation match
---------------------------------------------

The command reads the first and last two bases of every distinct intron from
the genome, in transcript orientation. In most organisms nearly all introns
end in GT-AG, GC-AG, or AT-AC. The counts are in the summary under
``splice_sites``, and the percentage is printed at the end of the run. A low
percentage usually means the annotation belongs to a different assembly, and
the command prints a warning when it is below 80%.

Introns that cannot be classified are counted apart from readable
non-standard pairs: ``shorter_than_4bp`` for introns too short to have two
separate ends, and ``ambiguous_bases`` when an end contains a base other than
A, C, G, or T.

The summary also gives the shortest, median, and longest intron, and the
number of introns of 10 bp or shorter.

What was left out
-----------------

The summary separates two kinds of omission. ``transcripts_left_out`` counts
transcript models that have exons but could not be used. The fraction lost is
that number divided by ``transcripts`` plus ``transcripts_left_out``.
``features_without_transcript`` counts features that could not be attached to
any transcript, such as a GFF3 exon with no ``Parent``. A transcript declared
in the file with no exon features at all is not a model and appears in
neither count.

How transcripts are built
-------------------------

* Only ``exon`` features are used. In GTF they are grouped by
  ``transcript_id`` and ``gene_id``.
* In GFF3, exons are grouped by ``Parent``, which is the transcript. An exon
  with several parents belongs to each of them. The gene is the top-level
  ancestor of the transcript, found by following ``Parent`` upwards. Exons
  attached directly to a top-level feature give a transcript that is its own
  gene.
* GFF3 relationships are resolved after the whole file has been read, so the
  order of lines, and of the IDs inside a ``Parent`` attribute, does not
  change the result. A transcript is left out when it or one of its ancestors
  has more than one parent, or refers to a feature the file does not declare.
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

These tables match the layout the workflow expects, but the workflow scripts
themselves split transcript locations on ``:`` and cut gene identifiers at
``-``. Identifiers such as ``transcript:ENST00000454360`` (Ensembl GFF3) or
``gene-Dmel_CG1234`` (NCBI GFF3) will therefore be mishandled downstream. The
command prints a warning and records the count in the summary when it writes
legacy tables for such identifiers. This has to be fixed in the workflow
scripts, and tested end to end, before the two are connected.
