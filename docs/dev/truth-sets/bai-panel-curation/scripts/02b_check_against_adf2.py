#!/usr/bin/env python
"""Step 2, cross-check. Additional data file 2 of Bai et al. 2007 gives a CG identifier for the retrogene
(sheet index_pair_R_branch) and for the parental gene (sheet index_pair_P_branch) of every pair, linked by
the pair index (nR, nP). This script lays those identifiers beside resolved_names.tsv.
It decides nothing: it writes adf2_crosscheck.tsv, which is the source named in judgments.tsv for the
symbols that the FlyBase tables left ambiguous or did not hold. For the 8 parents with parent_resolved_by =
judgment the agreement with this file is by construction (the judgment was taken from it); for the other 89
it is an independent check.
"""
import os
import sys
import xlrd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib

XLS = os.path.join(lib.INPUTS, "bai2007", "13059_2006_1493_MOESM2_ESM.xls")


def sheet_pairs(sh):
    d = {}
    for i in range(1, sh.nrows):
        idx, cg = str(sh.cell_value(i, 0)).strip(), str(sh.cell_value(i, 1)).strip()
        if idx and cg:
            d[int(idx[:-1])] = cg
    return d


def main():
    wb = xlrd.open_workbook(XLS)
    R = sheet_pairs(wb.sheet_by_name("index_pair_R_branch"))
    P = sheet_pairs(wb.sheet_by_name("index_pair_P_branch"))
    _, names = lib.read_tsv(os.path.join(lib.OUT, "resolved_names.tsv"))
    retro = {r["entry"]: r for r in names if r["role"] == "retrogene"}
    parent = {r["entry"]: r for r in names if r["role"] == "parent"}
    by_retro_cg = {}
    for idx, cg in R.items():
        by_retro_cg.setdefault(cg, []).append(idx)
    out = []
    for e in sorted(retro, key=int):
        r, p = retro[e], parent[e]
        ids = set([r.get("annotation_ID_FlyBase", "."), r["published_name"]] +
                  r.get("earlier_annotation_IDs", ".").split(","))
        idxs = sorted(i for cg, ii in by_retro_cg.items() if cg in ids for i in ii)
        row = {"entry": e, "retrogene_published": r["published_name"],
               "retrogene_resolved_annotation_ID": r.get("annotation_ID_FlyBase", "."),
               "parent_published": p["published_name"], "parent_status": p["status"],
               "parent_resolved_by": p["resolved_by"],
               "parent_resolved_annotation_ID": p.get("annotation_ID_FlyBase", "."),
               "adf2_pair_index": idxs,
               "adf2_retrogene_CG": [R[i] for i in idxs], "adf2_parent_CG": [P.get(i, ".") for i in idxs]}
        if len(idxs) == 1:
            pcg = P.get(idxs[0], ".")
            pids = set([p.get("annotation_ID_FlyBase", "."), p["published_name"]] +
                       p.get("earlier_annotation_IDs", ".").split(","))
            if p["resolved"] != "yes":
                row["parent_agrees_with_adf2"] = "parent_not_resolved_by_rule"
            elif pcg == p.get("annotation_ID_FlyBase"):
                row["parent_agrees_with_adf2"] = "yes"
            elif pcg in pids:
                row["parent_agrees_with_adf2"] = "yes_as_earlier_ID"
            else:
                row["parent_agrees_with_adf2"] = "no"
        else:
            row["parent_agrees_with_adf2"] = "no_single_pair_index"
        out.append(row)
    hdr = ["entry", "retrogene_published", "retrogene_resolved_annotation_ID", "adf2_pair_index",
           "adf2_retrogene_CG", "parent_published", "parent_status", "parent_resolved_by",
           "parent_resolved_annotation_ID",
           "adf2_parent_CG", "parent_agrees_with_adf2"]
    lib.write_tsv(os.path.join(lib.OUT, "adf2_crosscheck.tsv"), hdr, out)
    print("ADF2: %d retrogene rows, %d parent rows" % (len(R), len(P)))


if __name__ == "__main__":
    main()
