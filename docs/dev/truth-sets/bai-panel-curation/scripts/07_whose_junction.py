#!/usr/bin/env python
"""Step 7. Whose junction is it.

For every qualifying gene of an entry other than the stated parent and the tandem copies, step 5 is applied
to that gene's own representative pair, and each of its spanned introns is compared, on the retrogene, with
each spanned junction of the stated parent.

Writes family_junctions.tsv   one line per entry, qualifying gene and spanned intron of that gene; the
                              columns from `parent_junctions` on are lists with one value per junction of the
                              stated parent, in the order of `parent_junctions`
       step7_junctions.tsv    one line per spanned junction of the stated parent, with margin and parent_here
                              (filled only for junctions that show `retrocopy`)
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib
import junc

FAR = 30
COMPETITOR = 9
CLEAR_MARGIN = 10.0


def main():
    genes, tx, prot2tx = lib.load_gtf()
    prots = lib.read_fasta(lib.FAA_GZ)
    _, ents = lib.read_tsv(os.path.join(lib.OUT, "step4_entries.tsv"))
    _, pairs = lib.read_tsv(os.path.join(lib.OUT, "pairs.tsv"))
    _, fam = lib.read_tsv(os.path.join(lib.OUT, "family_members.tsv"))
    _, j6 = lib.read_tsv(os.path.join(lib.OUT, "step6_junctions.tsv"))
    shows = {r["junction"]: r["junction_shows"] for r in j6}
    pidx = {(p["entry"], p["retrogene_protein"], p["protein"]): p for p in pairs}
    fam_by_entry = {}
    for f in fam:
        fam_by_entry.setdefault(f["entry"], []).append(f)

    frows, jrows = [], []
    for e in ents:
        if e["published_pair_reproduced"] != "yes":
            continue
        en = e["entry"]
        rg = genes[e["retrogene_gene_id"]]
        ppair = pidx[(en, e["pair_retrogene_protein"], e["pair_parent_protein"])]
        t_par, t_ret = tx[prot2tx[ppair["protein"]]], tx[prot2tx[ppair["retrogene_protein"]]]
        J = [d for d in junc.project(ppair, t_par, t_ret, int(ppair["slen"])) if d["spanned"]]
        if not J:
            continue
        jid = ["%s.%d" % (en, d["intron_index"]) for d in J]
        rivals = {j: [] for j in jid}
        unexamined = []
        for f in fam_by_entry.get(en, []):
            if f["is_stated_parent"] == "yes" or f["is_tandem_copy"] == "yes":
                continue
            t_g = tx.get(prot2tx.get(f["protein"], ""), None)
            t_r = tx[prot2tx[f["retrogene_protein"]]]
            if t_g is None or not t_g.cds or t_g.cds_len() != 3 * len(prots[f["protein"]]) or t_g.cds[0][2] != "0":
                unexamined.append(f["gene_id"])
                continue
            pair = pidx[(en, f["retrogene_protein"], f["protein"])]
            for K in junc.project(pair, t_g, t_r, int(pair["slen"])):
                if not K["spanned"]:
                    continue
                row = {"entry": en, "gene_id": f["gene_id"], "symbol": f["symbol"], "identity": f["identity"],
                       "retrogene_protein": f["retrogene_protein"], "protein": f["protein"],
                       "transcript_id": t_g.transcript_id, "intron_contig": t_g.contig, "intron_first": K["first"],
                       "intron_last": K["last"], "phase": K["phase"],
                       "anchor_before": K["anchor_before"], "anchor_after": K["anchor_after"],
                       "fallback_before": K["fallback_before"], "fallback_after": K["fallback_after"],
                       "has_pair": "yes" if K["has_pair"] else "no", "parent_junctions": jid}
                if K["has_pair"]:
                    row.update({"expected_before": lib.fmt_segs(lib.bases_to_segs(K["codon_before"])),
                                "expected_after": lib.fmt_segs(lib.bases_to_segs(K["codon_after"])),
                                "junction_interval": K["junction_interval"],
                                "junction_interval_length": K["interval_length"],
                                "expected_between": K["expected_between"],
                                "projection_uncertain": "yes" if K["uncertain_projection"] else "no",
                                "why_uncertain": K["why_uncertain"]})
                cd, cp, cr, go, kinds = [], [], [], [], []
                for j, d in zip(jid, J):
                    if not (K["has_pair"] and d["has_pair"]):
                        cd.append(lib.DOT); cp.append(lib.DOT); cr.append(lib.DOT); go.append(lib.DOT)
                        kinds.append("no_interval")
                        rivals[j].append({"gene": f["gene_id"], "identity": float(f["identity"]), "phase": K["phase"],
                                          "dist": None, "offset": None, "kind": "no_interval"})
                        continue
                    c = junc.compare_intervals(d, K, rg, rg.strand, t_ret.protein_id)
                    if c["coding_distance"] > FAR:
                        kind = "far"
                    elif K["uncertain_projection"] or c["coding_path"] == "no_common_path" or c["crosses_retrogene_intron"]:
                        kind = "uncertain_rival"
                    elif c["coding_distance"] <= COMPETITOR:
                        kind = "competitor"
                    else:
                        kind = "near"
                    cd.append(c["coding_distance"]); cp.append(c["coding_path"])
                    cr.append({True: "yes", False: "no", None: lib.DOT}[c["crosses_retrogene_intron"]])
                    go.append(c["genome_offset"]); kinds.append(kind)
                    if kind != "far":
                        rivals[j].append({"gene": f["gene_id"], "identity": float(f["identity"]), "phase": K["phase"],
                                          "dist": c["coding_distance"], "offset": c["genome_offset"], "kind": kind})
                row.update({"coding_distance": cd, "coding_path": cp, "crosses_retrogene_intron": cr,
                            "genome_offset": go, "kind": kinds})
                frows.append(row)
        for j, d in zip(jid, J):
            r = {"entry": en, "junction": j, "junction_shows": shows.get(j, lib.DOT),
                 "parent_identity": e["identity"],
                 "parent_projection_uncertain": ("yes" if d.get("uncertain_projection") else "no") if d["has_pair"] else lib.DOT,
                 "genes_not_examined": unexamined,
                 "other_introns_not_far": ["%s|%.3f|%d|%s|%s|%s" % (x["gene"], x["identity"], x["phase"],
                                                                   x["dist"] if x["dist"] is not None else lib.DOT,
                                                                   x["offset"] if x["offset"] is not None else lib.DOT,
                                                                   x["kind"]) for x in rivals[j]]}
            comp = [x for x in rivals[j] if x["kind"] == "competitor"]
            if shows.get(j) == "retrocopy":
                margin = None
                if comp:
                    margin = float(e["identity"]) - max(x["identity"] for x in comp)
                r["margin"] = ("%.3f" % margin) if margin is not None else lib.DOT
                if unexamined:
                    ph = "not_assessable"
                elif d["uncertain_projection"] or any(x["kind"] in ("uncertain_rival", "no_interval") for x in rivals[j]):
                    ph = "uncertain"
                elif not comp:
                    ph = "only_candidate"
                elif margin > CLEAR_MARGIN:
                    ph = "clear"
                else:
                    ph = "family"
                r["parent_here"] = ph
            jrows.append(r)
    lib.write_tsv(os.path.join(lib.OUT, "family_junctions.tsv"),
                  ["entry", "gene_id", "symbol", "identity", "retrogene_protein", "protein", "transcript_id",
                   "intron_contig", "intron_first", "intron_last", "phase", "anchor_before", "anchor_after",
                   "fallback_before", "fallback_after", "has_pair", "expected_before", "expected_after",
                   "junction_interval", "junction_interval_length", "expected_between", "projection_uncertain",
                   "why_uncertain", "parent_junctions", "coding_distance", "coding_path", "crosses_retrogene_intron",
                   "genome_offset", "kind"], frows)
    lib.write_tsv(os.path.join(lib.OUT, "step7_junctions.tsv"),
                  ["entry", "junction", "junction_shows", "parent_identity", "parent_projection_uncertain",
                   "genes_not_examined", "other_introns_not_far", "margin", "parent_here"], jrows)


if __name__ == "__main__":
    main()
