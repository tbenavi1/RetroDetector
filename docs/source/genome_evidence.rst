Genome evidence
===============

``retrodetector genome-evidence`` takes the reads that support a junction
(:doc:`evidence`) and asks what their alignments to the genome show there. A
read of the parent gene still holds the intron. It can support a junction all
the same, when the aligner extends one exon a few bases past the junction.
This command finds those reads and leaves them out of the count.

::

   samtools view -h reads.genome.bam | \
       retrodetector genome-evidence \
           --junctions reference/dmel/dmel.junctions.tsv \
           --evidence evidence/sample1/sample1.junction_evidence.tsv \
           --outdir evidence --prefix sample1.genome

The genome alignments are read as SAM text from standard input, or from a file
given with ``--sam``. They must be of the same reads as the evidence table:
same read names, read groups, and read lengths. Records of other reads are
passed over, so the whole alignment file can be given. Giving only the records
of the reads that the evidence table names is faster.

The junction table must be the one the evidence table was made with, written
by ``prepare-annotation``, which says where each intron lies in the genome. The
genome must be the one that table was made for. The command compares the two
tables: the position of each junction in its transcript, its gene, and the
length of its intron. If they differ, or the junction table lists a junction
twice with different values, it stops with an error.

What ties a run to its inputs
-----------------------------

A wrong input can look like a result: reads of a gene count as lying somewhere
else when the genome names its sequences otherwise than the junction table, or
when the junction table has the same junctions at other places. So the command
checks what it can, and its summary says what it could not check.

* **The junction table.** ``junction-evidence`` writes the SHA-256 of its
  junction table into its summary. This command stops when the table it is
  given has another digest. ``--unverified-junction-table`` takes a table that
  was derived from that one, with other columns or fewer lines, and the summary
  then has ``junction_table_check`` ``not_verified_another_table``. Without the
  summary of the evidence stage beside the evidence table, nothing can be
  compared, and it is ``not_verified``. Otherwise it is ``same_as_the_evidence``.
* **The evidence table.** ``junction-evidence`` also writes the SHA-256 and the
  number of rows of the evidence table that it wrote. This command stops when
  the table beside that summary has another digest or another number of rows:
  a table that was cut short, changed, or exchanged for the table of another
  run. ``evidence_table_check`` is then ``same_as_its_summary``. A table that
  was derived on purpose goes under a name of its own, with no summary beside
  it, and is ``not_verified``.
* **The reference.** Give the genome alignments with their header
  (``samtools view -h``). The command then stops when an intron with evidence
  lies on a sequence that the header does not have, or ends beyond the length
  that the header gives. It also stops when a genome record that it uses lies
  on a sequence that the header does not have, or beyond its length, and when
  the header names a sequence twice. ``reference_check`` is then
  ``contigs_and_lengths_in_the_header``. A header in which a sequence has no
  usable length gives ``not_verified_incomplete_header``. Alignments without
  ``@SQ`` lines are taken, for a file that was cut down to the records of some
  reads, and ``reference_check`` is then ``not_verified_no_header``. A header
  says which sequences a reference has and how long they are. It does not say
  that two references with the same names are the same assembly.
* **The reads.** A read is a read group, a read name, and a mate, and it has one
  length, counted with its clipped bases. The command stops when the evidence
  table has two lengths for one read: these are two reads under one name, and
  which genome record belongs to which could not be told. It also stops when a
  read group of the evidence has no record at all in the genome alignments,
  aligned or not, since every read of it would then count as not aligned.
  ``reads_by_read_group`` in the summary counts, for each read group, the reads
  with a genome record that was used, those with unmapped records only, and
  those without any record.

The summary also has the digests of the two tables
(``junction_table_sha256`` and ``evidence_table_sha256``), the window of the
evidence stage (``junction_overhang``, from its summary), and the digests of
the three tables that this run wrote (``rows_table_sha256``,
``support_table_sha256``, and ``intron_support_table_sha256``), so that a later
step can tell that it reads the tables of this run.

``--sample`` names the sample, for both commands. The summaries carry it, and
this command stops when it is given another name than the evidence was made
for. ``code_revision`` in both summaries is the commit of the checkout that the
package ran from, with ``+changes`` when tracked files differ from it, or the
value of the environment variable ``RETRODETECTOR_REVISION`` when that is set.
It is empty for an installed copy without its repository. The variable is
taken as it is, so whoever sets it must have checked the checkout or the build
that it names.

The summary of this command keeps what the summary of the evidence stage says
of its own run beside its own values: ``evidence_sample`` and
``evidence_code_revision``. They are not merged. Evidence that was made for no
named sample, or by another revision of the code, can be used and stays
visible as such. Both are ``null`` when there is no summary of the evidence
stage.

The question
------------

For each row of the evidence table the command asks one thing: **between the
read bases on the two sides of the junction, does a genome record of the read
hold the intron, skip it, or lie somewhere else?**

The evidence table says where in the read the junction lies
(``read_base_before`` and ``read_base_after``). The command takes two read
bases ``--probe`` bases further out on either side (default 50) and looks them
up in the genome records of the read. It goes further out because an aligner
adds a few bases past the point where an alignment should stop, in the genome
as on the transcript. Right at the junction, a read of a copy and a read of
the gene can look the same.

Which records explain a row
---------------------------

1. **One record.** A record that aligns both bases explains the row by itself.
   When a probe base is not aligned, because it is an inserted base for
   example, the next three distances are tried. The distance at which the two
   bases are found is the one that the categories go by. If the read has a record with
   both bases at any of the four, the nearest one is used, and records that
   align only one of the two bases are not looked at. A supplementary record
   somewhere else that happens to cover one of the bases changes nothing.
2. **Two records.** Otherwise the command looks at every pair of a record
   with the first base and a record with the second. Two records can be taken
   together only when they lie in the genome as the read does: on one contig,
   on the same strand, in the order of the read, and with no more of the read
   bases from one of the two to the other aligned in neither than ``--slack``.
   A base that a record inserts is not aligned. Where the two records meet in
   the read, the second must not lie back in the genome behind the end of the
   first by more than ``--slack``. Two records that each hold a
   base far from the junction, with the junction aligned in neither, say
   nothing about it. The nearest distance that has such a pair is used. A pair
   that cannot be taken together is no explanation, and does not stand against
   one that can. With no pair that can, the row is ``unclear``.

If several records, or several pairs that can be taken together, explain a row
and they do not give the same category, the row is ``unclear``. So is a row for
which more than eight records align one of the two bases. Neither depends on
the order of the records in the input.

What is asked of the records
----------------------------

Between the two read bases, the command reads the operations of the record or
records. ``intron_aligned`` is the number of bases of the annotated intron that
have one of those read bases aligned to them. ``intron_skipped`` is the number
that lie in a deletion or a skip between them. For two records each base of
the intron is counted once, also when the records overlap in the read and both
align it. ``extra`` is the distance between the two bases in the genome minus
their distance in the read.

What is asked of the intron goes by its length. The *allowance* is
``--slack``, and no more than a fifth of the intron: 10 bases for an intron of
50 bases or more, and 2 for an intron of 11. With ``--slack`` alone, a read
that keeps ten bases of an intron of eleven would lack "all of it but the
slack".

.. list-table::
   :header-rows: 1

   * - ``category``
     - What was found
     - What it means
   * - ``elsewhere``
     - The read runs straight on (``extra`` is within ``--slack``) at a place
       that does not touch the intron of the junction, and the read bases from
       one of the two to the other are aligned there, all but ``--slack``.
     - What a read of a copy at another place of the reference looks like. It
       says where the read aligned, away from this intron. By itself it does
       not establish a copy. The place is that of the stretch between the two
       read bases only. It can be another contig, and it can be the exon of
       the gene itself beside the intron, when both read bases lie in that
       exon while the record runs on into the intron further along.
   * - ``parent_without_intron``
     - The two bases lie on either side of the intron, at the gene. One record
       skips the intron (all of it but the allowance), or two records that can
       be taken together leave it out between them and align no more of it
       than the allowance. ``extra`` is the length of the intron, to within
       the allowance, and the read bases from one of the two to the other are
       aligned, all but ``--slack``.
     - The read lacks the intron and its exons were placed at the gene: a
       copy that the reference does not have, or an allele of the gene
       without the intron.
   * - ``unclear``
     - Both bases are aligned and no other category holds.
     - Not known. Two records that cannot be taken together, a jump that is
       not the intron, a junction of the read that lies in an insertion of
       more read bases than ``--slack``, an intron that is skipped while as
       many bases are inserted beside it, an intron of which the read holds a
       part and lacks a part, a single base of the intron at the far end of
       the stretch, read bases that were found nearer to the junction than
       five bases, or explanations that disagree. The row counts as support,
       since nothing is shown of it.
   * - ``not_aligned``
     - At no distance are both bases aligned in a genome record that is not
       secondary.
     - Not known. The read ends too soon, the base is clipped, the read is
       unmapped, or it has no genome record.
   * - ``parent_with_intron``
     - The read holds the intron where the junction is. If it does, one of
       the two read bases lies ``--probe`` bases into the intron, or beyond
       its other end. So the read can show that many bases of the intron
       between the two, or all of a shorter intron. All of them but a fifth
       must be aligned there: 8 of 10 at ``--probe 10``, and 40 of 50 at the
       default. No more of the intron than the allowance may be skipped
       there. One record must align the read from one of the two bases to the
       other, all but ``--slack``. For two records, the read must also run
       straight on from one to the other. An insertion that holds the
       junction of the read does not by itself prevent this: a record with
       eight of ten intron bases aligned beyond an insertion of ten read bases
       still holds the intron. A distance below five bases cannot establish
       a held intron. With ``--probe 0`` or ``1`` no read is in this category,
       and with 2 to 4 only a read whose bases were found at five or more.
       Such a row is ``unclear``, unless it is ``elsewhere`` or
       ``parent_without_intron`` in its own right. The floor leaves those two
       alone.
     - A read of the gene itself. Its support for the junction comes from the
       alignment.

The two parent categories go by what the operations of a record cover, and not
by the distance between the two ends alone. A record that deletes 60 bases of
an exon and aligns a whole intron of 60 bases holds the intron. A record that
skips the intron and inserts as many bases beside it has the distance of a
read that runs straight on, and it does not hold the intron. It is
``unclear``.

What counts
-----------

**Only** ``parent_with_intron`` **is left out.** Every other category counts
as support (``supporting_molecules``), so a read about which nothing is known
stays in.

Beside that count, the support table says how many molecules are *resolved*:
``elsewhere`` or ``parent_without_intron``, which are the two categories that
show the read without the intron at this place. ``unresolved_molecules`` are
those that are ``unclear`` or ``not_aligned``. ``resolved_meets_min_support``
says whether the resolved molecules alone meet the minimum. A junction that
meets the minimum only with its unresolved molecules has not been shown to
have that much support.

A molecule can have several evidence rows for one junction: different parts
of one read, or the two mates of a pair. It takes the first category of the
table above that any of its rows has. One row that counts is enough. A read
that holds a copy and also the gene the copy came from is therefore counted:
each row is judged by the part of the read that gives the evidence.

``--slack`` (default 10) is how far ``extra`` may be from zero, how many of
the read bases from one of the two to the other may be aligned in no record
(ten such bases pass and eleven do not), and the most that the allowance can
be.

Outputs
-------

Three files are written to the new directory ``<outdir>/<prefix>/``, as
described in :doc:`outputs`.

``<prefix>.genome_evidence.tsv`` has one row for each row of the evidence
table that has a read name. It repeats the columns that identify the row
(``record_number``, ``read_group``, ``read_name``, ``mate``, ``gene_id``,
``transcript_id``, ``junction_index``, ``junction_position``,
``read_base_before``, ``read_base_after``) and adds:

.. list-table::
   :header-rows: 1

   * - Column
     - Meaning
   * - ``contig``, ``intron_start``, ``intron_end``
     - Where the intron of the junction lies, from the junction table.
   * - ``probe_before``, ``probe_after``
     - The two read bases that were looked up, as positions in the read as it
       was sequenced. A dot when none could be.
   * - ``genome_before``, ``genome_after``
     - Where they lie in the genome, as ``contig:position``.
   * - ``extra``
     - Their distance in the genome minus their distance in the read. A dot
       when they lie on two contigs.
   * - ``records``
     - ``1`` when one record explains the row, ``2`` when two do.
   * - ``record_before``, ``record_after``
     - The numbers of those records in the input, counted from 1 over the
       alignment records. The same number twice for one record.
   * - ``taken_together``
     - For two records: ``yes`` when they explain the row together, and ``no``
       when they are shown and cannot be taken together, so that the row is
       ``unclear``. A dot for one record.
   * - ``intron_aligned``, ``intron_skipped``
     - As above, summed over the two records when there are two.
   * - ``explanations``
     - How many records, or pairs of records that can be taken together, were
       looked at for the row. When there are several, the columns before this
       one show the first of them in the order of the input. When no pair can
       be taken together, it is the number of pairs, and the row is
       ``unclear``.
   * - ``category``
     - As above.

``<prefix>.genome_support.tsv`` has one row for each junction with any
support: the junction, its ``intron_length`` and ``junction_informative``
class, ``molecules`` (all of them), the number in each category,
``supporting_molecules`` (all but ``parent_with_intron``),
``resolved_molecules``, ``unresolved_molecules``, ``meets_min_support``,
``resolved_meets_min_support``, and ``met_min_support_before``, which says
whether the junction met the minimum when every molecule counted.

``<prefix>.genome_intron_support.tsv`` has one row for each intron of a gene
with any support, over every transcript of the gene that has the intron.
**This row is the unit for saying that a parent gene has a copy.** The rows
for junctions of transcripts are the detail behind it. A
gene with twelve transcripts that share an intron has twelve rows in the
table above and one row here. A molecule counts once for the intron, with the
first of the categories that its rows have there, in the order ``elsewhere``,
``parent_without_intron``, ``unclear``, ``not_aligned``,
``parent_with_intron``, whichever mate and whichever transcript the row is
of. So a molecule is left out only when every one of its rows at the intron
is ``parent_with_intron``. The columns are those of the table above, with the
place of the intron (``contig``, ``intron_start``, ``intron_end``) for the
transcript and the junction, ``junctions`` for the junctions of transcripts
that were added up, ``junctions_in_the_junction_table`` for how many junctions
the junction table has for the intron in this gene, with or without a read,
and ``a_junction_meets_min_support``, which says whether any junction meets the
minimum in its own row of the table above.

``junction_informative`` is asked of the annotation, of every transcript of
the gene that has the intron, also of one that no read supports. The length of
the intron is known when the junction table or the evidence gives it for any of
them, and the intron is then informative or not by the insertion allowance
that the evidence was made with. It is ``unknown`` only when no transcript
gives its length. So the result depends neither on the names or the order of
the transcripts nor on which of them has a read. The molecules are those of
the evidence, as before.

The insertion allowance is read from the summary that ``junction-evidence``
wrote beside the evidence table. ``--max-insertions`` gives it when that file
is elsewhere, and without either it is 10, the default of that stage. The
summary of this stage says which it was (``max_insertions`` and
``max_insertions_from``). Evidence rows that say otherwise than the allowance
gives, rows that say ``yes`` and ``no`` of one intron, and an intron that the
junction table has on both strands for one gene, in transcripts with or
without a read, are errors.

A junction can meet the minimum where its intron does not: its own row may
not know the length of an intron that another transcript shows to be too
short to judge. The summary counts such introns
(``introns_not_meeting_min_support_with_a_junction_that_does``), and the row
for the intron is the one to go by.

The two tables can differ. An aligner that writes one record for a read and
names its other places in a tag, as ``bwa mem`` does with its defaults in
``XA``, puts each read on one transcript, and the package reads records only.
The molecules of an intron are then divided among the transcripts, and no
junction may reach the minimum where the intron does. The workflow's options
for ``bwa mem`` write the other place as a supplementary record, and then the
two tables agree (``docs/dev/benchmarks/shared_introns`` in the repository,
on simulated pairs). The same intron under another gene is another row, and
nothing is added up across genes.

``<prefix>.genome_evidence.summary.json`` has the settings, how many genome
records were read and used, the rows and the molecules in each category, how
many rows one record explains and how many two, how many rows have two records
that cannot be taken together (these are not counted as explained), how many
rows have explanations that disagree or too many records, and how many junctions and
genes meet the minimum support before and after, and with the resolved
molecules alone. It has the same counts for the introns of genes, how many
introns more than one transcript has, and how many introns meet the minimum
while no junction of a transcript does.

What it does not do
-------------------

* **It has been run on simulated reads and on twenty real ones.** On ten
  simulated samples it left out every read of a parent gene and kept every
  read of a copy. On twenty reads of a fly that had been looked at by hand, it
  agreed with that reading for all twenty
  (``docs/dev/benchmarks/parent_reads`` in the repository). A run on a whole
  real sample is planned.
* **Short reads.** A read needs ``--probe`` bases on both sides of the
  junction, so the default of 50 needs a read of 102 bases. A shorter read is
  ``not_aligned`` and counts. What is known for paired short reads comes from
  one simulation (``docs/dev/benchmarks/short_read_genome_evidence`` in the
  repository), and it covers one side of the question. On simulated pairs of
  150, 76, and 45 bases the command left out no pair of a copy at a probe of
  5, 10, 20, or 50. A distance below five bases shows nothing of the intron,
  so with a probe of 0 or 1 the command leaves out no read at all, of a copy
  or of a gene. Small values stay available for looking at a sample, and are
  of no use for removing reads of a gene. That no read is left out says
  nothing on whether reads of a gene were there. No pair of an intact gene
  passed ``junction-evidence`` in that simulation, so it does not show how
  well a probe of 5 to 20 bases removes pairs of a gene. Few short pairs of a
  copy that the reference lacks are resolved, since a mate mostly aligns to
  one exon of the gene and is clipped at the junction: with ten resolved
  molecules asked for, 39, 1, and 0 of 74 such junctions were called at the
  three read lengths. Report resolved support as a count of its own. Real
  short reads have not been tried.
* **Secondary genome records are not used.**
* **It reads the operations of a record and not its sequence.** A base that is
  aligned to the intron counts as a base of the intron, also when it does not
  match.
* **A read that is unmapped** in the genome alignments is ``not_aligned`` and
  counts.
* **A copy inside the intron of its own parent** would be taken for the gene.
* **A junction with an intron no longer than** ``--slack`` cannot be judged,
  and its rows are ``unclear``. Such a junction is uninformative for
  ``junction-evidence`` as well.
* The workflow of :doc:`pipeline` does not call this command yet.
