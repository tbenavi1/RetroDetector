#!/usr/bin/env python
"""A check of the scripts, not a step of the protocol. It decides nothing and changes no table.
For every line of junctions.tsv it reads the genome again and tests
  (a) that the codons given as expected_before / expected_after translate to the amino acids of the retrogene's
      protein at pair_retrogene_before / pair_retrogene_after,
  (b) that the parent's annotated intron begins GT (or GC) and ends AG on its strand,
  (c) that the parent's protein has, at the two anchors, the amino acids that the codons next to the
      annotated intron encode (so that the position of the intron in the protein is right),
  (d) that expected_between is three times the number of retrogene amino acids between the pair.
Writes selfcheck.txt.
"""
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib


def seq_of(genome, contig, segs, strand):
    s = "".join(genome[contig][a - 1:b] for a, b in sorted(segs))
    return lib.revcomp(s).upper() if strand == "-" else s.upper()


def main():
    genes, tx, prot2tx = lib.load_gtf()
    prots = lib.read_fasta(lib.FAA_GZ)
    genome = lib.load_genome()
    _, js = lib.read_tsv(os.path.join(lib.OUT, "junctions.tsv"))
    n = a_ok = b_ok = c_ok = d_ok = 0
    bad = []
    for j in js:
        n += 1
        tr, tp = tx[prot2tx[j["retrogene_protein_id"]]], tx[prot2tx[j["parent_protein_id"]]]
        rp, pp = prots[tr.protein_id], prots[tp.protein_id]
        ok = True
        for col, pos in (("expected_before", "pair_retrogene_before"), ("expected_after", "pair_retrogene_after")):
            segs = [tuple(int(x) for x in s.split("-")) for s in j[col].split(";")]
            ok &= lib.translate(seq_of(genome, tr.contig, segs, tr.strand)) == rp[int(j[pos]) - 1]
        a_ok += ok
        intr = seq_of(genome, tp.contig, [(int(j["intron_first"]), int(j["intron_last"]))], tp.strand)
        okb = intr[:2] in ("GT", "GC") and intr[-2:] == "AG"
        b_ok += okb
        # (c) rebuild the coding sequence of the parent and cut it at the intron
        cds = "".join(seq_of(genome, tp.contig, [(s, e)], tp.strand) for s, e, _ in tp.cds)
        okc = lib.translate(cds) == pp
        before = 0
        for s, e, _ in tp.cds:
            before += e - s + 1
            last_base_before = e if tp.strand == "+" else s
            if (tp.strand == "+" and e + 1 == int(j["intron_first"])) or (tp.strand == "-" and s - 1 == int(j["intron_last"])):
                break
        okc &= before // 3 == int(j["anchor_before"]) and before % 3 == int(j["phase"])
        okc &= int(j["anchor_after"]) == int(j["anchor_before"]) + (1 if before % 3 == 0 else 2)
        c_ok += okc
        okd = int(j["expected_between"]) == 3 * (int(j["pair_retrogene_after"]) - int(j["pair_retrogene_before"]) - 1)
        d_ok += okd
        if not (ok and okb and okc and okd):
            bad.append(j["junction"])
    with open(os.path.join(lib.OUT, "selfcheck.txt"), "w") as fh:
        fh.write("junctions checked\t%d\n" % n)
        fh.write("(a) expected codons translate to the retrogene's amino acids of the pair\t%d\n" % a_ok)
        fh.write("(b) annotated parent intron begins GT or GC and ends AG\t%d\n" % b_ok)
        fh.write("(c) parent coding sequence translates to the protein, and anchors and phase follow from the coding bases before the intron\t%d\n" % c_ok)
        fh.write("(d) expected_between is 3 x the retrogene amino acids between the pair\t%d\n" % d_ok)
        fh.write("junctions that fail a check\t%s\n" % (",".join(bad) or "none"))
    sys.stdout.write(open(os.path.join(lib.OUT, "selfcheck.txt")).read())


if __name__ == "__main__":
    main()
