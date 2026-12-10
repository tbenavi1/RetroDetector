#!/usr/bin/env python
"""Step 8. What lies around the gene, and the flanks.

Writes alignments/step8_blastn_flanks.tsv.gz        the search result as blastn wrote it
       alignments/step8_flank_alignments_100.tsv    every alignment of 100 bases or more, with entry and flank
       step8_entries.tsv                            one line per entry
Flank coordinates (judgment, see the log): left flank start-649..start-150, right flank end+150..end+649,
clipped at the ends of the contig, forward strand.
"""
import gzip
import os
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib

FLANK, AWAY = 500, 150
MIN_LEFT = 300
FIELDS = "qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen sstrand".split()
RAW = os.path.join(lib.ALN, "step8_blastn_flanks.tsv.gz")


def main():
    genes, tx, prot2tx = lib.load_gtf()
    genome = lib.load_genome()
    _, grows = lib.read_tsv(os.path.join(lib.OUT, "genes.tsv"))
    retro = [(r["entry"], genes.get(r["gene_id"])) for r in grows if r["role"] == "retrogene"]
    flanks = {}
    rows = {}
    for e, g in retro:
        r = rows[e] = {"entry": e}
        if g is None:
            continue
        clen = len(genome[g.contig])
        others = set()
        for og in genes.values():
            if og.gene_id == g.gene_id or og.contig != g.contig or og.end < g.start or og.start > g.end:
                continue
            for t in og.transcripts.values():
                if any(s <= g.end and en >= g.start for s, en in t.exons):
                    others.add("%s(%s)" % (og.gene_id, og.strand))
        r.update({"retrogene_gene_id": g.gene_id, "contig": g.contig, "arm": lib.ARMS.get(g.contig, "other_sequence"),
                  "contig_length": clen, "genes_with_exons_overlapping_retrogene": sorted(others)})
        for side, (a, b) in (("left", (g.start - AWAY - FLANK + 1, g.start - AWAY)),
                             ("right", (g.end + AWAY, g.end + AWAY + FLANK - 1))):
            ca, cb = max(1, a), min(clen, b)
            n = max(0, cb - ca + 1)
            seq = genome[g.contig][ca - 1:cb] if n else ""
            flanks[(e, side)] = {"contig": g.contig, "start": ca, "end": cb, "length": n, "seq": seq}
            r["flank_%s_start" % side], r["flank_%s_end" % side], r["flank_%s_length" % side] = ca, cb, n
    if "--reuse" not in sys.argv or not os.path.exists(RAW):
        os.makedirs(os.path.join(lib.WORK, "blastdb"), exist_ok=True)
        gfa = os.path.join(lib.WORK, "genome.fna")
        with open(gfa, "w") as fh:
            for k, v in genome.items():
                fh.write(">%s\n" % k)
                for i in range(0, len(v), 80):
                    fh.write(v[i:i + 80] + "\n")
        qf = os.path.join(lib.WORK, "flanks.fa")
        with open(qf, "w") as fh:
            for (e, side), f in flanks.items():
                if f["length"] > 0:
                    fh.write(">entry_%s_%s\n%s\n" % (e, side, f["seq"]))
        db = os.path.join(lib.WORK, "blastdb", "genome")
        cmds = [[os.path.join(lib.ENVBIN, "makeblastdb"), "-in", gfa, "-dbtype", "nucl", "-out", db],
                [os.path.join(lib.ENVBIN, "blastn"), "-task", "blastn", "-dust", "no", "-soft_masking", "false",
                 "-query", qf, "-db", db, "-evalue", "10", "-max_target_seqs", "5000", "-num_threads", "1",
                 "-outfmt", "6 " + " ".join(FIELDS), "-out", RAW[:-3]]]
        with open(os.path.join(lib.WORK, "step8_commands.txt"), "w") as fh:
            for c in cmds:
                fh.write(" ".join('"%s"' % x if " " in x else x for x in c) + "\n")
                subprocess.run(c, check=True, stdout=subprocess.DEVNULL)
        subprocess.run(["gzip", "-f", "-n", RAW[:-3]], check=True)

    hits = {}
    kept = []
    with gzip.open(RAW, "rt") as fh:
        for line in fh:
            d = dict(zip(FIELDS, line.rstrip("\n").split("\t")))
            if int(d["length"]) < 100:
                continue
            _, e, side = d["qaccver"].split("_")
            f = flanks[(e, side)]
            qs, qe, ss, se = int(d["qstart"]), int(d["qend"]), int(d["sstart"]), int(d["send"])
            own = (d["saccver"] == f["contig"] and d["sstrand"] == "plus"
                   and ss == f["start"] + qs - 1 and se == f["start"] + qe - 1)
            d.update({"entry": e, "flank": side, "own_place": "yes" if own else "no",
                      "flank_bases_covered": qe - qs + 1,
                      "share_of_flank": "%.3f" % ((qe - qs + 1) / f["length"])})
            hits.setdefault((e, side), []).append(d)
            kept.append(d)
    lib.write_tsv(os.path.join(lib.ALN, "step8_flank_alignments_100.tsv"),
                  ["entry", "flank", "own_place", "flank_bases_covered", "share_of_flank"] + FIELDS[1:], kept)

    for (e, side), f in flanks.items():
        r = rows[e]
        hs = hits.get((e, side), [])
        own = [h for h in hs if h["own_place"] == "yes"]
        other = [h for h in hs if h["own_place"] == "no"]
        self_ok = any(int(h["length"]) >= 200 and float(h["pident"]) >= 99.0 for h in own)
        oth80 = [h for h in other if float(h["pident"]) >= 80.0]
        best = max(oth80, key=lambda h: h["flank_bases_covered"]) if oth80 else None
        covered = set()
        for h in oth80:
            covered.update(range(int(h["qstart"]), int(h["qend"]) + 1))
        if "N" in f["seq"].upper():
            state = "gap"
        elif f["length"] < MIN_LEFT:
            state = "contig_end"
        elif not self_ok:
            state = "self_hit_missing"
        elif best is not None and best["flank_bases_covered"] >= 0.5 * f["length"]:
            state = "not_unique"
        else:
            state = "unique"
        p = "flank_%s_" % side
        r[p + "state"] = state
        r[p + "N_bases"] = f["seq"].upper().count("N")
        r[p + "self_hit"] = ("%s|%s" % (max(own, key=lambda h: int(h["length"]))["length"],
                                         max(own, key=lambda h: int(h["length"]))["pident"])) if own else lib.DOT
        r[p + "other_alignments_100"] = len(other)
        r[p + "other_alignments_100_at_80"] = len(oth80)
        r[p + "largest_share_covered_by_one_other"] = ("%.3f" % (best["flank_bases_covered"] / f["length"])) if best else "0"
        r[p + "share_covered_by_all_others"] = ("%.3f" % (len(covered) / f["length"])) if f["length"] else lib.DOT
        r[p + "where_other"] = ("%s:%s-%s(%s)|len=%s|id=%s" % (best["saccver"], best["sstart"], best["send"],
                                                             best["sstrand"], best["length"], best["pident"])) if best else lib.DOT
    hdr = ["entry", "retrogene_gene_id", "contig", "arm", "contig_length", "genes_with_exons_overlapping_retrogene"]
    for side in ("left", "right"):
        p = "flank_%s_" % side
        hdr += [p + x for x in ("start", "end", "length", "state", "N_bases", "self_hit", "other_alignments_100",
                                "other_alignments_100_at_80", "largest_share_covered_by_one_other",
                                "share_covered_by_all_others", "where_other")]
    lib.write_tsv(os.path.join(lib.OUT, "step8_entries.tsv"), hdr, [rows[e] for e, _ in retro])


if __name__ == "__main__":
    main()
