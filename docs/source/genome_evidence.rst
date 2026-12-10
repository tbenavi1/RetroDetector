Genome evidence
===============

``retrodetector genome-evidence`` takes the reads that support a junction
(:doc:`evidence`) and asks what their alignments to the genome show there. A
read of the parent gene still holds the intron. It can support a junction all
the same, when the aligner extends one exon a few bases past the junction.
This command finds those reads and leaves them out of the count.

::

   samtools view reads.genome.bam | \
       retrodetector genome-evidence \
           --junctions reference/dmel/dmel.junctions.tsv \
           --evidence evidence/sample1/sample1.junction_evidence.tsv \
           --outdir evidence --prefix sample1.genome

The genome alignments are read as SAM text from standard input, or from a file
given with ``--sam``. They must be of the same reads as the evidence table:
same read names, read groups, and read lengths. Records of other reads are
passed over, so the whole alignment file can be given. Giving only the records
of the reads that the evidence table names is faster.

The junction table must be the one written by ``prepare-annotation``, which
says where each intron lies in the genome. The genome must be the one that
table was made for.

The question
------------

For each row of the evidence table the command asks one thing: **does the read
run straight on in the genome where the transcript alignment has the junction,
or does it jump?**

The evidence table says where in the read the junction lies
(``read_base_before`` and ``read_base_after``). The command takes two read
bases ``--probe`` bases further out on either side (default 50) and looks them
up in the genome records of the read. It goes further out because an aligner
adds a few bases past the point where an alignment should stop, in the genome
as on the transcript. Right at the junction, a read of a copy and a read of
the gene can look the same.

It then compares how far apart the two bases are in the genome with how far
apart they are in the read. The difference is ``extra``.

.. list-table::
   :header-rows: 1

   * - ``category``
     - What was found
     - What it means
   * - ``elsewhere``
     - The read runs straight on (``extra`` is within ``--slack``), away from
       the intron of the junction.
     - A read of a copy that the reference has at another place.
   * - ``parent_without_intron``
     - The two bases lie on either side of the intron of the junction, and
       ``extra`` is the length of the intron, in one record that skips the
       intron or in two.
     - The read lacks the intron and its exons were placed at the gene: a
       copy that the reference does not have, or an allele of the gene that
       lost the intron.
   * - ``unclear``
     - Both bases are aligned and no other category holds.
     - Not known. For example, a neighboring exon is shorter than the probe
       distance, and the jump holds two introns.
   * - ``not_aligned``
     - At no distance are both bases aligned in a genome record that is not
       secondary.
     - Not known. The read ends too soon, the base is clipped, or the read has
       no genome record.
   * - ``parent_with_intron``
     - The read runs straight on, and the stretch between the two bases
       overlaps the intron of the junction.
     - A read of the gene itself. Its support for the junction comes from the
       alignment.

**Only** ``parent_with_intron`` **is left out.** Every other category counts
as support, so a read about which nothing is known stays in.

A molecule can have several evidence rows for one junction. It takes the
first category of the table above that any of its rows has. One row that
counts is enough. A read that holds a copy and also the gene the copy came
from is therefore counted: each row is judged by the part of the read that
gives the evidence.

When a probe base is not aligned, because it is an inserted base for example,
the next three distances are tried. ``--slack`` (default 10) is how far
``extra`` may be from zero, or from the length of the intron.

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
   * - ``category``
     - As above.

``<prefix>.genome_support.tsv`` has one row for each junction with any
support: the junction, its ``intron_length`` and ``junction_informative``
class, ``molecules`` (all of them), the number in each category,
``supporting_molecules`` (all but ``parent_with_intron``),
``meets_min_support``, and ``met_min_support_before``, which says whether the
junction met the minimum when every molecule counted.

``<prefix>.genome_evidence.summary.json`` has the settings, how many genome
records were read and used, the rows and the molecules in each category, and
how many junctions and genes meet the minimum support before and after.

What it does not do
-------------------

* **It has been run on simulated reads and on twenty real ones.** On ten
  simulated samples it left out every read of a parent gene and kept every
  read of a copy. On twenty reads of a fly that had been looked at by hand, it
  agreed with that reading for all twenty
  (``docs/dev/benchmarks/parent_reads`` in the repository). A run on a whole
  real sample is planned.
* **Short reads.** A read needs ``--probe`` bases on both sides of the
  junction. A shorter read is ``not_aligned`` and counts. With paired short
  reads the command changes little unless ``--probe`` is made smaller, and no
  smaller value has been tested.
* **Secondary genome records are not used.**
* **A copy inside the intron of its own parent** would be taken for the gene.
* **A junction with an intron no longer than** ``--slack`` cannot be judged,
  and its rows are ``unclear``. Such a junction is uninformative for
  ``junction-evidence`` as well.
* The workflow of :doc:`pipeline` does not call this command yet.
