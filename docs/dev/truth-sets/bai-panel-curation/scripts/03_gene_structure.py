#!/usr/bin/env python
"""Step 3. Where the genes are and how they are built.

Reads resolved_names.tsv, the GTF and the protein FASTA.
Writes genes.tsv        one line per entry and role (retrogene, parent)
       transcripts.tsv  one line per resolved gene and transcript, with exons, coding segments and introns
       protein_check.txt  the check of section 3: every protein_id of a CDS line must be in the protein FASTA
Coordinates are 1-based and inclusive, as in the GTF. Lists are in the order of the transcript.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib


def main():
    _, names = lib.read_tsv(os.path.join(lib.OUT, "resolved_names.tsv"))
    genes, tx, prot2tx = lib.load_gtf()
    prots = lib.read_fasta(lib.FAA_GZ)

    missing = sorted(p for p in prot2tx if p not in prots)
    extra = sorted(p for p in prots if p not in prot2tx)
    badlen = []
    for p, tid in prot2tx.items():
        if p in prots and tx[tid].cds_len() != 3 * len(prots[p]):
            badlen.append((p, tid, tx[tid].cds_len(), len(prots[p])))
    with open(os.path.join(lib.OUT, "protein_check.txt"), "w") as fh:
        fh.write("protein_id values on CDS lines of the GTF\t%d\n" % len(prot2tx))
        fh.write("sequences in the protein FASTA\t%d\n" % len(prots))
        fh.write("protein_id of the GTF that are not in the FASTA\t%d\t%s\n" % (len(missing), ",".join(missing) or "."))
        fh.write("sequences of the FASTA that are on no CDS line\t%d\t%s\n" % (len(extra), ",".join(extra) or "."))
        fh.write("proteins whose coding segments do not add up to 3 x protein length\t%d\n" % len(badlen))
        for b in badlen:
            fh.write("  %s\t%s\tcoding_bases=%d\tprotein_length=%d\n" % b)
    sys.stdout.write(open(os.path.join(lib.OUT, "protein_check.txt")).read())
    bad = set(b[0] for b in badlen)

    grow, trow, seen = [], [], set()
    for n in names:
        r = {"entry": n["entry"], "role": n["role"], "published_name": n["published_name"],
             "gene_id": n.get("gene_id", lib.DOT)}
        g = genes.get(n.get("gene_id", ""))
        if g is None:
            grow.append(r)
            continue
        coding = [t for t in g.transcripts.values() if t.protein_id]
        cds_introns, exon_introns = set(), set()
        for t in g.transcripts.values():
            exon_introns.update(t.introns(t.exons))
        for t in coding:
            cds_introns.update(t.introns([(s, e) for s, e, _ in t.cds]))
        r.update({"FBgn": g.fbgn, "symbol": g.symbol, "gene_biotype": g.biotype, "contig": g.contig,
                  "arm": lib.ARMS.get(g.contig, "other_sequence"), "strand": g.strand, "start": g.start, "end": g.end,
                  "n_transcripts": len(g.transcripts), "n_protein_coding_transcripts": len(coding),
                  "protein_ids": [t.protein_id for t in coding],
                  "n_introns_between_coding_segments": len(cds_introns),
                  "n_introns_between_exons": len(exon_introns),
                  "introns_between_coding_segments": lib.fmt_segs(sorted(cds_introns)),
                  "introns_between_exons": lib.fmt_segs(sorted(exon_introns))})
        grow.append(r)
        if g.gene_id in seen:
            continue
        seen.add(g.gene_id)
        for t in g.transcripts.values():
            cds = [(s, e) for s, e, _ in t.cds]
            ci = t.introns(cds)
            trow.append({"gene_id": g.gene_id, "symbol": g.symbol, "transcript_id": t.transcript_id,
                         "transcript_biotype": t.biotype, "protein_id": t.protein_id or lib.DOT,
                         "contig": t.contig, "strand": t.strand,
                         "n_exons": len(t.exons), "exons": lib.fmt_segs(t.exons),
                         "n_coding_segments": len(cds), "coding_segments": lib.fmt_segs(cds),
                         "frame_of_first_coding_segment": t.cds[0][2] if t.cds else lib.DOT,
                         "coding_bases": t.cds_len() if cds else lib.DOT,
                         "protein_length": len(prots[t.protein_id]) if t.protein_id in prots else lib.DOT,
                         "coding_bases_equal_3x_protein_length": (lib.DOT if not t.protein_id else
                                                                 ("no" if t.protein_id in bad else "yes")),
                         "n_introns_between_coding_segments": len(ci),
                         "introns_between_coding_segments": lib.fmt_segs(ci),
                         "intron_lengths_between_coding_segments": [b - a + 1 for a, b in ci],
                         "n_introns_between_exons": len(t.exons) - 1,
                         "introns_between_exons": lib.fmt_segs(t.introns(t.exons)),
                         "intron_lengths_between_exons": [b - a + 1 for a, b in t.introns(t.exons)]})
    lib.write_tsv(os.path.join(lib.OUT, "genes.tsv"),
                  ["entry", "role", "published_name", "gene_id", "FBgn", "symbol", "gene_biotype", "contig", "arm",
                   "strand", "start", "end", "n_transcripts", "n_protein_coding_transcripts", "protein_ids",
                   "n_introns_between_coding_segments", "n_introns_between_exons",
                   "introns_between_coding_segments", "introns_between_exons"], grow)
    lib.write_tsv(os.path.join(lib.OUT, "transcripts.tsv"),
                  ["gene_id", "symbol", "transcript_id", "transcript_biotype", "protein_id", "contig", "strand",
                   "n_exons", "exons", "n_coding_segments", "coding_segments", "frame_of_first_coding_segment",
                   "coding_bases", "protein_length", "coding_bases_equal_3x_protein_length",
                   "n_introns_between_coding_segments", "introns_between_coding_segments",
                   "intron_lengths_between_coding_segments", "n_introns_between_exons", "introns_between_exons",
                   "intron_lengths_between_exons"], trow)


if __name__ == "__main__":
    main()
