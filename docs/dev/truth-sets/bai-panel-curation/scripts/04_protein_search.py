#!/usr/bin/env python
"""Step 4. Does the published pair still hold, and which other genes come close.

Runs blastp (options fixed in the log before this step) with every protein of every retrogene as query
against all proteins of the annotation, and measures every pair by its best-scoring single alignment.

Writes alignments/step4_blastp.tsv.gz   the search result as blastp wrote it
       pairs.tsv            every pair of a retrogene protein with a protein of another gene that qualifies,
                            and for the stated parent every pair that was found, qualifying or not
       family_members.tsv   one line per entry and qualifying gene
       step4_entries.tsv    one line per entry
"""
import gzip
import os
import subprocess
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib

MIN_IDENTITY = 50.0
MIN_COVERAGE = 0.70
TANDEM_DISTANCE = 20000
FIELDS = "qaccver saccver pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen nident positive gaps qseq sseq".split()
RAW = os.path.join(lib.ALN, "step4_blastp.tsv.gz")


def run_blast(queries, prots):
    os.makedirs(os.path.join(lib.WORK, "blastdb"), exist_ok=True)
    faa = os.path.join(lib.WORK, "proteins.faa")
    with open(faa, "w") as fh:
        for k, v in prots.items():
            fh.write(">%s\n%s\n" % (k, v))
    qf = os.path.join(lib.WORK, "retrogene_proteins.faa")
    with open(qf, "w") as fh:
        for k in queries:
            fh.write(">%s\n%s\n" % (k, prots[k]))
    db = os.path.join(lib.WORK, "blastdb", "proteins")
    cmds = [[os.path.join(lib.ENVBIN, "makeblastdb"), "-in", faa, "-dbtype", "prot", "-out", db],
            [os.path.join(lib.ENVBIN, "blastp"), "-task", "blastp", "-query", qf, "-db", db, "-evalue", "10",
             "-max_target_seqs", str(len(prots)), "-num_threads", "1",
             "-outfmt", "6 " + " ".join(FIELDS), "-out", RAW[:-3]]]
    with open(os.path.join(lib.WORK, "step4_commands.txt"), "w") as fh:
        for c in cmds:
            fh.write(" ".join('"%s"' % x if " " in x else x for x in c) + "\n")
            subprocess.run(c, check=True, stdout=subprocess.DEVNULL)
    subprocess.run(["gzip", "-f", "-n", RAW[:-3]], check=True)


def gene_gap(a, b):
    if a.contig != b.contig:
        return None
    return max(0, max(a.start, b.start) - min(a.end, b.end) - 1)


def main():
    genes, tx, prot2tx = lib.load_gtf()
    prots = lib.read_fasta(lib.FAA_GZ)
    _, grows = lib.read_tsv(os.path.join(lib.OUT, "genes.tsv"))
    retro = {r["entry"]: r for r in grows if r["role"] == "retrogene"}
    parent = {r["entry"]: r for r in grows if r["role"] == "parent"}
    entries = sorted(retro, key=int)
    queries = []
    for e in entries:
        g = genes.get(retro[e]["gene_id"])
        if g:
            for t in g.transcripts.values():
                if t.protein_id and t.protein_id not in queries:
                    queries.append(t.protein_id)
    if "--reuse" not in sys.argv or not os.path.exists(RAW):
        run_blast(queries, prots)

    # best-scoring single alignment of every pair
    best = {}
    nhsp = defaultdict(int)
    with gzip.open(RAW, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            d = dict(zip(FIELDS, f))
            k = (d["qaccver"], d["saccver"])
            nhsp[k] += 1
            b = best.get(k)
            if b is None or float(d["bitscore"]) > float(b["bitscore"]):
                best[k] = d          # on equal bit score the alignment that blastp wrote first is kept
    pairs = {}
    for k, d in best.items():
        qlen, slen = int(d["qlen"]), int(d["slen"])
        p = {"retrogene_protein": k[0], "protein": k[1], "gene_id": tx[prot2tx[k[1]]].gene_id,
             "identity": float(d["pident"]), "alignment_length": int(d["length"]),
             "bit_score": float(d["bitscore"]), "evalue": d["evalue"],
             "qstart": int(d["qstart"]), "qend": int(d["qend"]), "qlen": qlen,
             "sstart": int(d["sstart"]), "send": int(d["send"]), "slen": slen,
             "coverage_query": (int(d["qend"]) - int(d["qstart"]) + 1) / qlen,
             "coverage_subject": (int(d["send"]) - int(d["sstart"]) + 1) / slen,
             "further_alignments": nhsp[k] - 1, "qseq": d["qseq"], "sseq": d["sseq"]}
        p["qualifies"] = (p["identity"] >= MIN_IDENTITY and p["coverage_query"] >= MIN_COVERAGE
                          and p["coverage_subject"] >= MIN_COVERAGE)
        pairs[k] = p

    def rep_key(p):
        # highest identity, then bit score, then alignment length, then the protein_ids that sort first
        return (-p["identity"], -p["bit_score"], -p["alignment_length"], p["retrogene_protein"], p["protein"])

    pair_rows, fam_rows, ent_rows = [], [], []
    members = {}
    for e in entries:
        rg = genes.get(retro[e]["gene_id"])
        pg = genes.get(parent[e]["gene_id"])
        row = {"entry": e, "retrogene_gene_id": retro[e]["gene_id"], "parent_gene_id": parent[e]["gene_id"]}
        members[e] = set(x for x in (retro[e]["gene_id"], parent[e]["gene_id"]) if x != lib.DOT)
        if rg is None:
            ent_rows.append(row)
            continue
        rprots = [t.protein_id for t in rg.transcripts.values() if t.protein_id]
        row["n_retrogene_proteins"] = len(rprots)
        by_gene = defaultdict(list)
        for q in rprots:
            for (qq, s), p in pairs.items():
                if qq == q and p["gene_id"] != rg.gene_id:
                    by_gene[p["gene_id"]].append(p)
        tandem = []
        for gid, plist in sorted(by_gene.items()):
            qual = [p for p in plist if p["qualifies"]]
            is_parent = pg is not None and gid == pg.gene_id
            if is_parent or qual:
                for p in sorted(plist, key=rep_key):
                    if p["qualifies"] or is_parent:
                        pr = dict(p)
                        pr.update({"entry": e, "is_stated_parent": "yes" if is_parent else "no",
                                   "qualifies": "yes" if p["qualifies"] else "no",
                                   "identity": "%.3f" % p["identity"], "coverage_query": "%.4f" % p["coverage_query"],
                                   "coverage_subject": "%.4f" % p["coverage_subject"]})
                        pair_rows.append(pr)
            if not qual:
                continue
            rep = sorted(qual, key=rep_key)[0]
            g = genes[gid]
            gap = gene_gap(rg, g)
            # introns of that gene between its coding segments inside the aligned stretch
            t = tx[prot2tx[rep["protein"]]]
            inside, c = [], 0
            for (s, en, _), intr in zip(t.cds[:-1], t.introns([(a, b) for a, b, _ in t.cds])):
                c += en - s + 1
                if 3 * (rep["sstart"] - 1) < c < 3 * rep["send"]:
                    inside.append(intr)
            is_tandem = (gap is not None and gap <= TANDEM_DISTANCE and not inside and not is_parent)
            # the stated parent is never listed as a tandem copy of its own retrogene; whether it fits the
            # description is recorded in parent_fits_tandem_description
            fits = gap is not None and gap <= TANDEM_DISTANCE and not inside
            if is_tandem:
                tandem.append(gid)
            members[e].add(gid)
            fam_rows.append({"entry": e, "retrogene_gene_id": rg.gene_id, "gene_id": gid, "symbol": g.symbol,
                             "FBgn": g.fbgn, "is_stated_parent": "yes" if is_parent else "no",
                             "is_tandem_copy": "yes" if is_tandem else "no",
                             "fits_tandem_description": "yes" if fits else "no",
                             "contig": g.contig, "strand": g.strand, "start": g.start, "end": g.end,
                             "distance_to_retrogene": gap if gap is not None else "other_contig",
                             "introns_of_gene_inside_aligned_stretch": len(inside),
                             "retrogene_protein": rep["retrogene_protein"], "protein": rep["protein"],
                             "transcript_id": t.transcript_id,
                             "identity": "%.3f" % rep["identity"], "coverage_query": "%.4f" % rep["coverage_query"],
                             "coverage_subject": "%.4f" % rep["coverage_subject"], "bit_score": rep["bit_score"],
                             "alignment_length": rep["alignment_length"],
                             "qstart": rep["qstart"], "qend": rep["qend"], "sstart": rep["sstart"], "send": rep["send"],
                             "further_alignments": rep["further_alignments"],
                             "n_qualifying_pairs": len(qual)})
        row["n_qualifying_genes"] = len([g for g in by_gene if any(p["qualifies"] for p in by_gene[g])])
        row["tandem_copies"] = tandem
        if pg is None:
            ent_rows.append(row)
            continue
        if pg.gene_id == rg.gene_id:
            row["published_pair_reproduced"] = "no"
            row["note"] = "retrogene_and_parent_are_one_gene"
            ent_rows.append(row)
            continue
        plist = by_gene.get(pg.gene_id, [])
        qual = [p for p in plist if p["qualifies"]]
        if qual:
            rep = sorted(qual, key=rep_key)[0]
            row["published_pair_reproduced"] = "yes"
        elif plist:
            rep = sorted(plist, key=lambda p: (-p["bit_score"], p["retrogene_protein"], p["protein"]))[0]
            row["published_pair_reproduced"] = "no"
            row["note"] = "best pair by bit score; it does not qualify"
        else:
            rep = None
            row["published_pair_reproduced"] = "no"
            row["note"] = "blastp reports no alignment between any protein of the retrogene and any of the parent"
        if rep:
            row.update({"pair_retrogene_protein": rep["retrogene_protein"], "pair_parent_protein": rep["protein"],
                        "pair_parent_transcript": prot2tx[rep["protein"]],
                        "identity": "%.3f" % rep["identity"], "coverage_query": "%.4f" % rep["coverage_query"],
                        "coverage_subject": "%.4f" % rep["coverage_subject"], "bit_score": rep["bit_score"],
                        "alignment_length": rep["alignment_length"], "evalue": rep["evalue"],
                        "qstart": rep["qstart"], "qend": rep["qend"], "qlen": rep["qlen"],
                        "sstart": rep["sstart"], "send": rep["send"], "slen": rep["slen"],
                        "further_alignments": rep["further_alignments"]})
        ent_rows.append(row)

    # families: entries that share a gene among retrogene, stated parent, tandem copies, family members
    fam_of = {}
    nfam = 0
    for e in entries:
        if e in fam_of:
            continue
        nfam += 1
        stack, fam_of[e] = [e], nfam
        while stack:
            x = stack.pop()
            for y in entries:
                if y not in fam_of and members[x] & members[y]:
                    fam_of[y] = nfam
                    stack.append(y)
    # the loop above grows a family through shared genes of any of its entries; numbering follows the first entry
    for r in ent_rows:
        r["family"] = fam_of[r["entry"]]
    for r in fam_rows:
        r["family"] = fam_of[r["entry"]]

    lib.write_tsv(os.path.join(lib.OUT, "pairs.tsv"),
                  ["entry", "is_stated_parent", "gene_id", "retrogene_protein", "protein", "qualifies", "identity",
                   "coverage_query", "coverage_subject", "bit_score", "alignment_length", "evalue", "qstart", "qend",
                   "qlen", "sstart", "send", "slen", "further_alignments", "qseq", "sseq"], pair_rows)
    lib.write_tsv(os.path.join(lib.OUT, "family_members.tsv"),
                  ["entry", "family", "retrogene_gene_id", "gene_id", "symbol", "FBgn", "is_stated_parent",
                   "is_tandem_copy", "fits_tandem_description", "contig", "strand", "start", "end",
                   "distance_to_retrogene", "introns_of_gene_inside_aligned_stretch", "retrogene_protein", "protein",
                   "transcript_id", "identity", "coverage_query", "coverage_subject", "bit_score", "alignment_length",
                   "qstart", "qend", "sstart", "send", "further_alignments", "n_qualifying_pairs"], fam_rows)
    lib.write_tsv(os.path.join(lib.OUT, "step4_entries.tsv"),
                  ["entry", "family", "retrogene_gene_id", "parent_gene_id", "n_retrogene_proteins",
                   "published_pair_reproduced", "note", "pair_retrogene_protein", "pair_parent_protein",
                   "pair_parent_transcript", "identity", "coverage_query", "coverage_subject", "bit_score",
                   "alignment_length", "evalue", "qstart", "qend", "qlen", "sstart", "send", "slen",
                   "further_alignments", "n_qualifying_genes", "tandem_copies"], ent_rows)
    # was any query cut off by the cap on the number of subject sequences?
    per_q = defaultdict(set)
    for q, s in best:
        per_q[q].add(s)
    print("queries: %d; most subject proteins hit by one query: %d of %d (cap)" %
          (len(queries), max(len(v) for v in per_q.values()), len(prots)))
    print("queries without any hit: %s" % ([q for q in queries if q not in per_q] or "none"))


if __name__ == "__main__":
    main()
