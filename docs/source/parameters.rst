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

Long reads are mapped to the genome with the minimap2 preset of their
sequencing technology: ``map-hifi`` for ``pacbio_hifi``, ``map-pb`` for
``pacbio_clr``, and ``map-ont`` for ``ont``. They are mapped to the spliced
transcripts with ``map-ont``, whatever the technology.

``map-ont`` is the more permissive preset, and both choices have a measured
cost on the public fly HiFi example (run reports 001 and 003 under
``docs/dev/run-reports/``):

* With ``map-ont``, reads of the parent gene, which still hold the intron,
  can count as junction support, because the alignment runs a few bases past
  the junction. 598 of 1,501 called junctions looked like this. The later
  steps of the workflow discard them, because their reads cluster at the
  parent gene.
* With ``map-hifi``, nearly all of those are gone, and so are most real
  calls: 20 of the 96 genes in the final table kept a called junction.
  ``map-hifi`` does not align most reads of copies that have diverged from
  their parent to the transcript at all.

To map to the transcripts with another preset, set
``transcriptome_minimap_preset`` in the config to its name, or to
``technology`` for the preset of the sequencing technology. The mapping
settings will be chosen again once a truth set is in place.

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
