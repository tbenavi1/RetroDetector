Analysis parameters
===================

The example sets three user-configurable thresholds.

* ``read_support`` (10) is the minimum number of supporting read names for a
  transcript junction. Long-read locus selection also applies it to the reads
  remaining for a cluster after assignment to higher-scoring clusters.
* ``junction_overhang`` (10 bp) is the required reference span on each side
  of a directly overlapped transcript junction.
* ``max_insertions`` (10 bp) is the maximum total inserted length inside
  that window.

Long reads are mapped to the genome and to the spliced transcripts with the
minimap2 preset of their sequencing technology: ``map-hifi`` for
``pacbio_hifi``, ``map-pb`` for ``pacbio_clr``, and ``map-ont`` for ``ont``.
The original workflow mapped every long-read technology to the transcripts
with the more permissive ``map-ont``. In simulations that preset let reads of
the parent gene count as junction support, and ``map-hifi`` did not (see
:doc:`simulation`). To use ``map-ont`` for the transcripts regardless of the
technology, set ``transcriptome_minimap_preset: map-ont`` in the config.

The paired-end branch also uses a transcriptomic fragment range of 215–485 bp
and at least 30 CIGAR ``M`` bases per mate for between-mate evidence.
At least one strong read name must support a qualifying junction. A read that
overlaps the junction directly, or a spanning fragment with expected genomic
length of at least 1,000 bp, counts as strong. These constants are in
``workflow/rules/common.smk``. Libraries with different fragment sizes need
calibration.

Long-read anchors use a 1,000 bp clustering distance. Final candidates must
pass the parent-distance rule and have a consensus no longer than the full
parent transcript with at least 50% alignment identity. These are working
thresholds awaiting public-data evaluation.
