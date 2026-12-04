Public Drosophila example
=========================

The two runs in the example exercise different branches. They were sequenced
from different genetic material and have separate entries in the configuration.

* ``ISO1`` uses Illumina paired-end whole-genome data, run ``SRR10728584``,
  BioSample ``SAMN13624064`` (mel_iso1_gDNA).
  `Short-read archive record <https://www.ebi.ac.uk/ena/browser/view/SRR10728584>`_.
* ``A4xISO1_F1`` uses PacBio HiFi data from F1 females, run ``SRR10238607``,
  BioSample ``SAMN12476704``.
  `Long-read archive record <https://www.ebi.ac.uk/ena/browser/view/SRR10238607>`_.

Use the genome and matching RNA-from-genomic FASTA for `Release 6 plus ISO1 MT
(GCF_000001215.4) <https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001215.4/>`_.
On cluster storage, stage the following files from the
`NCBI reference directory <https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/001/215/GCF_000001215.4_Release_6_plus_ISO1_MT/>`_
and the archive records above. Record the annotation release, download URLs and
checksums alongside the inputs.

.. list-table::
   :header-rows: 1

   * - Source
     - Path used in the example configuration
   * - Assembly file ending in ``_genomic.fna.gz``
     - ``Downloads/ncbi_dmel.genome.fna.gz``
   * - Matching file ending in ``_rna_from_genomic.fna.gz``
     - ``Downloads/ncbi_dmel.transcriptome.fna.gz``
   * - SRR10728584, mates 1 and 2
     - ``Downloads/SRR10728584_1.fastq.gz`` and ``Downloads/SRR10728584_2.fastq.gz``
   * - SRR10238607, HiFi reads
     - ``Downloads/SRR10238607.fastq.gz``

Follow :doc:`start` once the inputs are staged. Look for an ISO1 short-read
junction summary and an A4xISO1_F1 long-read candidate table. Cross-platform
concordance requires matched samples. See :doc:`validation` for an independent
benchmark design.
