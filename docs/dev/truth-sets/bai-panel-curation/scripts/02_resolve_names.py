#!/usr/bin/env python
"""Step 2. Which genes are meant today.

Reads original_entries.tsv, the FlyBase tables (FB2026_03) and the RefSeq GTF.
Writes resolved_names.tsv: two lines per entry (retrogene, parent).

Order of the tests, as in the protocol:
  CG identifier:  current annotation ID of exactly one gene        -> current
                  earlier (secondary) annotation ID of one gene     -> renamed
                  earlier annotation ID of more than one gene       -> split
                  in no table                                       -> not_found
  symbol:         current symbol of exactly one gene                -> current_symbol
                  earlier symbol or synonym of exactly one gene     -> earlier_symbol
                  fits more than one gene                           -> ambiguous_symbol
                  in no table                                       -> not_found
A line of judgments.tsv with the question "which_gene:<role>" can single out one gene for an
ambiguous symbol, or name the gene where the automatic tests leave the name open; the script
then records `status` as it was found and `resolved_by` as "judgment".

The column `merged` is filled whatever the status: it lists the other annotation IDs and FBgn IDs
that FlyBase gives as earlier IDs of the resolved gene, which is what the table shows when a gene
"also took in another gene".
"""
import gzip
import os
import re
import sys
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib

GREEK = {"α": "alpha", "β": "beta", "γ": "gamma", "δ": "delta", "ε": "epsilon"}


def degreek(s):
    return "".join(GREEK.get(c, c) for c in s)


def load_flybase():
    genes = {}          # FBgn -> dict
    by_annot = defaultdict(set)
    by_sec_annot = defaultdict(set)
    by_symbol = defaultdict(set)
    with gzip.open(lib.FB_ANNOT, "rt", encoding="utf-8") as fh:
        for line in fh:
            if line.startswith("#") or not line.strip():
                continue
            f = line.rstrip("\n").split("\t")
            f += [""] * (6 - len(f))
            if f[1] != "Dmel":
                continue
            sym, fbgn, sec_fbgn, annot, sec_annot = f[0], f[2], f[3], f[4], f[5]
            genes[fbgn] = {"symbol": sym, "fbgn": fbgn, "annot": annot,
                           "sec_fbgn": [x for x in sec_fbgn.split(",") if x],
                           "sec_annot": [x for x in sec_annot.split(",") if x]}
            by_annot[annot].add(fbgn)
            for x in genes[fbgn]["sec_annot"]:
                by_sec_annot[x].add(fbgn)
            by_symbol[sym].add(fbgn)
    by_syn = defaultdict(set)       # symbol synonym -> FBgn
    by_name = defaultdict(set)      # full name and full-name synonym -> FBgn
    with gzip.open(lib.FB_SYN, "rt", encoding="utf-8") as fh:
        for line in fh:
            if not line.startswith("FBgn"):
                continue
            f = line.rstrip("\n").split("\t")
            f += [""] * (6 - len(f))
            if f[1] != "Dmel" or f[0] not in genes:
                continue
            for x in f[5].split("|"):
                if x:
                    by_syn[x].add(f[0])
            for x in [f[3]] + f[4].split("|"):
                if x:
                    by_name[x].add(f[0])
    return genes, by_annot, by_sec_annot, by_symbol, by_syn, by_name


def main():
    _, entries = lib.read_tsv(os.path.join(lib.OUT, "original_entries.tsv"))
    fb, by_annot, by_sec_annot, by_symbol, by_syn, by_name = load_flybase()
    gtf_genes, _, _ = lib.load_gtf()
    gtf_by_fbgn = defaultdict(list)
    for g in gtf_genes.values():
        gtf_by_fbgn[g.fbgn].append(g)

    judg = {}
    jpath = os.path.join(lib.OUT, "judgments.tsv")
    if os.path.exists(jpath):
        for j in lib.read_tsv(jpath)[1]:
            if j["question"].startswith("which_gene:"):
                judg[(j["entry"], j["question"].split(":", 1)[1])] = j["answer"]

    out = []
    for e in entries:
        for role, col in (("retrogene", "Retrogene"), ("parent", "Parental gene")):
            name = e[col]
            r = {"entry": e["entry"], "role": role, "published_name": name}
            cands = set()
            status = "not_found"
            how = DOT = lib.DOT
            if re.match(r"^C[GR]\d+$", name):
                r["kind_of_name"] = "CG_identifier"
                if len(by_annot.get(name, ())) == 1:
                    cands, status, how = set(by_annot[name]), "current", "current annotation ID"
                elif len(by_annot.get(name, ())) > 1:
                    cands, status, how = set(by_annot[name]), "split", "current annotation ID of several genes"
                elif len(by_sec_annot.get(name, ())) == 1:
                    cands, status, how = set(by_sec_annot[name]), "renamed", "earlier annotation ID"
                elif len(by_sec_annot.get(name, ())) > 1:
                    cands, status, how = set(by_sec_annot[name]), "split", "earlier annotation ID of several genes"
                r["also_earlier_ID_of"] = sorted(by_sec_annot.get(name, set()) - cands)
            else:
                r["kind_of_name"] = "symbol"
                tiers = [
                    ("current_symbol", "current symbol, exact", by_symbol.get(name, set())),
                    ("current_symbol", "current symbol, Greek letter written out as FlyBase's table does",
                     by_symbol.get(degreek(name), set()) if degreek(name) != name else set()),
                    ("earlier_symbol", "symbol synonym, exact", by_syn.get(name, set())),
                    ("earlier_symbol", "symbol synonym, Greek letter written out",
                     by_syn.get(degreek(name), set()) if degreek(name) != name else set()),
                    ("earlier_symbol", "full name or full-name synonym, exact", by_name.get(name, set())),
                ]
                for st, h, c in tiers:
                    if len(c) == 1:
                        cands, status, how = set(c), st, h
                        break
                    if len(c) > 1:
                        cands, status, how = set(c), "ambiguous_symbol", h + " of several genes"
                        break
                r["also_earlier_ID_of"] = sorted((by_syn.get(name, set()) | by_syn.get(degreek(name), set())) - cands)
            r["status"] = status
            r["how_matched"] = how
            r["candidates"] = sorted("%s|%s|%s" % (x, fb[x]["annot"], fb[x]["symbol"]) for x in cands)
            resolved = None
            r["resolved_by"] = "rule"
            if status in ("current", "renamed", "current_symbol", "earlier_symbol"):
                resolved = next(iter(cands))
            key = (e["entry"], role)
            if key in judg:
                if judg[key] not in fb:
                    raise SystemExit("judgment names an unknown FBgn: %s" % judg[key])
                if resolved is not None and resolved != judg[key]:
                    raise SystemExit("judgment contradicts a rule for entry %s %s" % key)
                if resolved is None:
                    resolved = judg[key]
                    r["resolved_by"] = "judgment"
            if resolved is None:
                r["resolved_by"] = DOT
                r["resolved"] = "no"
                out.append(r)
                continue
            g = fb[resolved]
            r["resolved"] = "yes"
            r["FBgn"] = resolved
            r["annotation_ID_FlyBase"] = g["annot"]
            r["symbol_FlyBase"] = g["symbol"]
            other_annot = [x for x in g["sec_annot"] if x != name]
            r["merged"] = ("merged:" + "|".join(other_annot + g["sec_fbgn"])) if (other_annot or g["sec_fbgn"]) else "no"
            r["earlier_annotation_IDs"] = g["sec_annot"]
            r["earlier_FBgn"] = g["sec_fbgn"]
            hits = gtf_by_fbgn.get(resolved, [])
            if len(hits) == 1:
                gg = hits[0]
                r["in_gtf"] = "yes"
                r["gene_id"] = gg.gene_id
                r["symbol_GTF"] = gg.symbol
                r["gene_biotype"] = gg.biotype
                r["gene_id_agrees_with_FlyBase_annotation_ID"] = "yes" if gg.gene_id == "Dmel_" + g["annot"] else "no"
            else:
                # second way in: the gene_id built from the annotation ID
                gg = gtf_genes.get("Dmel_" + g["annot"])
                r["in_gtf"] = "not_in_this_annotation" if (not hits and gg is None) else "check"
                if gg is not None:
                    r["gene_id"] = gg.gene_id
                    r["symbol_GTF"] = gg.symbol
                    r["gene_biotype"] = gg.biotype
                    r["gene_id_agrees_with_FlyBase_annotation_ID"] = "FBgn_differs:%s" % gg.fbgn
            out.append(r)
    header = ["entry", "role", "published_name", "kind_of_name", "status", "how_matched", "candidates",
              "also_earlier_ID_of", "resolved", "resolved_by", "FBgn", "annotation_ID_FlyBase", "symbol_FlyBase",
              "merged", "earlier_annotation_IDs", "earlier_FBgn", "in_gtf", "gene_id", "symbol_GTF",
              "gene_biotype", "gene_id_agrees_with_FlyBase_annotation_ID"]
    lib.write_tsv(os.path.join(lib.OUT, "resolved_names.tsv"), header, out)


if __name__ == "__main__":
    main()
