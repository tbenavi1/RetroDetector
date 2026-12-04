Configuration
=============

The workflow reads ``config/config.yaml`` from the repository root. The
following is the configuration shipped with this checkout.

.. literalinclude:: ../../config/config.yaml
   :language: yaml

Each ``ref`` entry supplies a gzip-compressed genome FASTA and an annotated
transcript FASTA from the same assembly. For NCBI, use the
``*_rna_from_genomic.fna.gz`` file. The parser reads exon coordinates and
parent identifiers from the FASTA headers. It also has a FlyBase-specific
parser. A plain cDNA FASTA with only transcript IDs lacks those coordinates.
The workflow obtains its exon annotations directly from these headers.

Under ``fastqs``, keys identify biological samples, then technologies, then
integer library numbers. For ``short``, each library has integer mate keys
``1`` and ``2``. Each long-read library takes a single FASTQ path.
The workflow analyzes every configured sample against each reference.

The optional ``chroms`` mapping supplies display names in the long-read
results. The main-chromosome subset requires both parent and candidate contigs
to appear in the mapping. Omitting it retains all contigs in that subset.
