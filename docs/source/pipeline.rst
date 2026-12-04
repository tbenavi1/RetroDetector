Detection logic
===============

#. The workflow extracts multi-exon transcripts, their parent intervals and
   exon junctions from annotated FASTA headers. It maps genomic DNA reads to
   both the genome and the multi-exon transcriptome with BWA-MEM (short reads)
   or minimap2 (long reads).
#. On a transcript alignment, a read that covers a junction can support loss
   of the corresponding intron. The direct-overlap filter checks the reference
   span on both sides and limits inserted bases in its CIGAR window. Deletions
   and reference skips consume reference positions, so this filter alone can
   overstate aligned query support.
#. For short reads, the workflow excludes read names with genomic alignments
   overlapping the parent transcript's interval. It can also count a properly
   paired fragment whose mates bracket the junction. It reports direct and
   between-mate evidence separately and counts support per transcript junction.
#. For long reads, it selects junctions meeting the read-support threshold,
   follows the supporting reads into their genome alignments and projects the
   transcript-aligned portion onto the genome. It clusters by transcript,
   chromosome, orientation and distance, ranks clusters by summed alignment
   score, and assigns distinct read names within each parent gene.
#. Candidates on another chromosome or more than 10 kb from the parent proceed
   to a SAMtools consensus and global alignment to the parental transcript
   segment with EMBOSS needle. The workflow filters by consensus length and
   identity, and resolves overlapping candidate intervals. This distance rule
   limits sensitivity to copies inserted near the parent.

A short-read parent signal can arise from more than one copy. A long-read
interval is a placement on the supplied reference. If the entire
transcript-aligned segment falls inside an insertion in the genomic alignment,
both ends can project to the same reference base. The clustering step drops
such anchors. A sample can therefore have strong junction evidence for a
non-reference copy and still have no reported locus. Exact breakpoints,
genotype and biological function each require additional evidence.
