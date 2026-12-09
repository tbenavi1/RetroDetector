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

The files are written to the new directory ``reference/dmel/``. That
directory appears only when the command has finished without error, and the
command refuses to run if it already exists and holds anything. See
:doc:`outputs` for the details, and for what a killed run leaves behind.

Outputs
-------

All in ``<outdir>/<prefix>/``:

.. list-table::
   :header-rows: 1

   * - File
     - Contents
   * - ``<prefix>.multiexon.fa``
     - Spliced sequence of every multi-exon model of the reference, in
       transcript orientation.
   * - ``<prefix>.transcripts.tsv``
     - The catalog: one row per usable model, including single-exon
       transcripts and models that are not in the reference. Gene, contig,
       strand, span, exon count, length, exon coordinates, and what the
       annotation says about the model (see below).
   * - ``<prefix>.junctions.tsv``
     - One row per exon junction: its position on the transcript, the
       genomic interval and length of the intron it replaces, and the
       lengths of the two exons that meet there (``left_exon_length`` before
       the junction and ``right_exon_length`` after it, in transcript
       orientation).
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

The catalog and the reference
-----------------------------

The transcript table is a catalog of every model the annotation gives. The
spliced FASTA and the junction table are the reference: the models that reads
are compared with, as possible sources of a retrocopy. Five columns of the
transcript table say what each model is and whether it is in the reference.

.. list-table::
   :header-rows: 1

   * - Column
     - Meaning
   * - ``gene_type``
     - The biotype of the gene: its ``gene_biotype`` or ``gene_type``
       attribute, or else the plain ``biotype`` attribute of the gene itself,
       or else the feature type of the gene in a GFF3 file. Empty when the
       annotation gives none, or when a GFF3 transcript has no gene above it
       and states no gene type.
   * - ``transcript_type``
     - The same for the transcript: ``transcript_biotype`` or
       ``transcript_type``, or else the plain ``biotype`` attribute of the
       transcript itself, or else its GFF3 feature type, such as ``mRNA``.
       Empty when the annotation has no transcript feature for the model.
   * - ``model``
     - ``transcript`` when the annotation has a transcript feature.
       ``gene_exons`` when the exons are attached to the gene itself. In
       GFF3 the feature type of the exons' parent decides. ``gene``, types
       ending in ``_gene``, and ``pseudogene`` with its named kinds, such as
       ``duplicated_pseudogene``, are genes. Anything else is a transcript.
       A GTF exon always names a transcript.
   * - ``pseudogene``
     - ``yes`` when the annotation marks the gene as a pseudogene, by its
       feature type, its biotype, or ``pseudo=true``.
   * - ``reference``
     - ``yes`` when the model is in the spliced FASTA and the junction table.
       Otherwise the reason: ``single_exon``, or ``gene_level_pseudogene``.

**Pseudogenes without a transcript.** RefSeq describes a pseudogene that is
not known to be transcribed with exons attached directly to the gene, and no
transcript feature. The exons give the inferred structure of the gene
remnant. No RNA is claimed to be made from it, so it is an unlikely source of
a retrocopy. Such a model has ``model`` ``gene_exons`` and ``pseudogene``
``yes``. It is listed in the catalog and left out of the reference.
``--include-gene-level-pseudogenes`` puts the multi-exon ones into the
reference.

A pseudogene that the annotation gives a transcript stays in the reference,
with ``pseudogene`` ``yes`` so that it can be told apart. Exons attached to a
gene that is not a pseudogene are kept in the reference as before.

This also removes a difference between file formats. The GTF file of a RefSeq
release has only a gene line for these pseudogenes, so it never produced a
model for them, while the GFF3 file did. In the NCBI *Drosophila
melanogaster* annotation (Release 6 plus ISO1 MT, files dated December 2023),
the GFF3 file has 311 such models, 139 of them with more than one exon. With
them left out, the GFF3 and the GTF file give the same number of multi-exon
transcripts, 29,234, and the same 60,237 distinct intron coordinates. The
summary counts these models under ``gene_level_pseudogene_models``.

The two files still name their transcripts differently, so a FASTA made from
one cannot stand in for a FASTA made from the other. The GFF3 identifiers
carry a prefix, such as ``rna-``. HPC run 002 also found 332 models, 16 of
them with more than one exon, that have the same gene and exons in both files
and an unrelated identifier in the GTF file, such as
``unassigned_transcript_1``.

Annotation sources differ in what they call a transcript. Ensembl gives
every pseudogene a transcript feature, so its pseudogenes are in the
reference. Compare references built from different sources with that in mind.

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
  attached directly to a top-level feature give a model that is its own
  gene. When that feature is a gene, the model has ``model`` ``gene_exons``
  in the transcript table. When it is a transcript without a gene, the model
  is a transcript like any other.
* In GTF, the types of a gene and of a transcript are looked up by their
  identifiers, so they are found whether the file states them on the ``gene``
  and ``transcript`` rows or repeats them on the exons, and in any row order.
  A plain ``biotype`` attribute is read from the ``gene`` and ``transcript``
  rows only, where it is clear which feature it describes.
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
  junctions, so they cannot produce a junction signal. They are not in the
  reference.
* The command writes nothing if it fails, and it fails if no transcript is
  usable, for example when contig names differ between the two inputs.

A junction whose intron is at most ``--max-insertions`` bases long cannot
show that the intron is missing, because a read that still holds the intron
passes the evidence test as well. This command keeps such junctions, with
their coordinates and their ``intron_length``. ``junction-evidence`` reads
that column and, by default, reports their evidence without calling them (see
:doc:`evidence`).

The two exon lengths are written for a different reason. An aligner cannot
place an exon of a few bases by itself, and a junction next to such an exon
is hard to judge when a whole transcript is aligned to a genome. Nothing is
decided from these columns. ``junction-evidence`` copies them into its
tables, so that results can be looked at by exon length.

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
