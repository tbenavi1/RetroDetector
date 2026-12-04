Reading the outputs
===================

Paths below start at the repository root. Intermediate names encode the
reference, sample and analysis thresholds.

Short reads
-----------

* ``results/Spanned/<ref>/<sample>/short/*spannedjunctions.tsv`` records parent
  ID, transcript ID, junction, read name, evidence class and expected genomic
  template length (a dot for a directly overlapping read). The junction is the
  1-based last base of the upstream exon in transcript orientation.
* ``results/Summary/<ref>/<sample>/short/*shortreads.numspannedjunctions.tsv``
  lists parent ID, transcript ID, total junctions and junctions meeting support
  thresholds. A transcript appears when at least one junction qualifies.
* The short-read transcriptome BAM in ``results/final_outputs/<ref>/<sample>/``
  contains alignments contributing junction evidence before the per-junction
  support threshold, including reconstructed alternative alignments.

Long reads
----------

The headerless ``results/retrogenes/<ref>/<sample>/long/*retrogenes.final.results.tsv``
has one retained candidate per row. Its columns, in order, are:

#. Parent gene ID.
#. Genomic interval of the selected parent transcript.
#. Candidate interval on the reference genome.
#. Transcript ID and span covered on that transcript.
#. Orientation of the candidate relative to the transcript (forward or reverse).
#. Consensus length in bases.
#. Percent of the full parent transcript spanned.
#. Percent identity from the consensus-to-transcript-segment global alignment.
#. Supporting read-name count for the cluster.

Intervals use 1-based, inclusive endpoints. The ``*mainchrom.results.tsv``
file applies the configured contig filter. The ``*duplicate.results.tsv`` and
``*lowconfidence.results.tsv`` files retain candidates removed during overlap
resolution or confidence filtering. The final consensus FASTA uses the
main-chromosome subset. The indexed genome and transcriptome BAMs in
``results/final_outputs/<ref>/<sample>/`` allow inspection of the underlying
long-read evidence.

Matched samples
---------------

For a sample with both technologies, ``results/Summary/<ref>/<sample>/*results.txt``
compares sets of parent genes. Its historical TP, FP and FN labels mean,
respectively, shared by both branches, short-read only and long-read only.
These counts measure agreement between two predictions. Biological accuracy
requires independent evidence.
