#!/usr/bin/env python
"""Step 9. The outcome of each entry. Assembles entries.tsv and junctions.tsv from the tables of steps 1 to 8,
and writes summary.txt with the counts that the report quotes. No threshold is applied here that an earlier
step has not applied already; this script only applies the tables of step 9 of the protocol.
"""
import os
import sys
from collections import Counter, OrderedDict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib

D = lib.DOT


def t(name):
    return lib.read_tsv(os.path.join(lib.OUT, name))[1]


def main():
    orig = t("original_entries.tsv")
    names = t("resolved_names.tsv")
    genes = t("genes.tsv")
    s4 = {r["entry"]: r for r in t("step4_entries.tsv")}
    j5 = [r for r in t("step5_junctions.tsv") if r["spanned"] == "yes"]
    j6 = {r["junction"]: r for r in t("step6_junctions.tsv")}
    j7 = {r["junction"]: r for r in t("step7_junctions.tsv")}
    s8 = {r["entry"]: r for r in t("step8_entries.tsv")}
    nm = {(r["entry"], r["role"]): r for r in names}
    gn = {(r["entry"], r["role"]): r for r in genes}

    # ---- junctions.tsv
    jrows = []
    by_entry = {}
    for r in j5:
        a, b = j6[r["junction"]], j7[r["junction"]]
        o = OrderedDict()
        for k in ("entry", "junction", "parent_gene_id", "parent_transcript_id", "parent_protein_id",
                  "retrogene_protein_id", "intron_contig", "intron_strand", "intron_first", "intron_last",
                  "intron_length", "exon_length_before", "exon_length_after", "coding_segment_length_before",
                  "coding_segment_length_after", "position_in_protein", "phase", "anchor_before", "anchor_after",
                  "aligned_before", "aligned_after", "pair_parent_before", "pair_parent_after",
                  "pair_retrogene_before", "pair_retrogene_after", "fallback_before", "fallback_after",
                  "expected_before", "expected_after", "junction_interval", "junction_interval_length",
                  "expected_between", "projection_uncertain", "why_uncertain"):
            o[k] = r[k]
        for k in ("control", "control_shift_first", "control_shift_last", "state_at_retrogene",
                  "n_alignments_retrogene_window", "n_candidate_alignments", "n_on_target", "found_before",
                  "found_after", "distance_before", "distance_after", "between_found", "extra_bases",
                  "intron_operation", "off_target_alignments", "junction_shows", "why_nothing"):
            o[k] = a[k]
        o["margin"], o["parent_here"] = b["margin"], b["parent_here"]
        o["other_genes_introns_not_far"] = b["other_introns_not_far"]
        o["genes_not_examined"] = b["genes_not_examined"]
        jrows.append(o)
        by_entry.setdefault(r["entry"], []).append(o)
    lib.write_tsv(os.path.join(lib.OUT, "junctions.tsv"), list(jrows[0].keys()), jrows)

    # ---- entries.tsv
    erows = []
    for oe in orig:
        e = oe["entry"]
        rn, pn = nm[(e, "retrogene")], nm[(e, "parent")]
        rg, pg = gn[(e, "retrogene")], gn[(e, "parent")]
        a, f = s4[e], s8[e]
        js = by_entry.get(e, [])
        o = OrderedDict()
        o["entry"] = e
        o["retrogene_published"], o["retrogene_kind_of_name"] = rn["published_name"], rn["kind_of_name"]
        o["retrogene_gene_id"], o["retrogene_FBgn"], o["retrogene_symbol"] = rn["gene_id"], rn["FBgn"], rn["symbol_GTF"]
        o["retrogene_resolved"] = rn["status"] + ("(judgment)" if rn["resolved_by"] == "judgment" else "")
        o["parent_published"], o["parent_kind_of_name"] = pn["published_name"], pn["kind_of_name"]
        o["parent_gene_id"], o["parent_FBgn"], o["parent_symbol"] = pn["gene_id"], pn["FBgn"], pn["symbol_GTF"]
        o["parent_resolved"] = pn["status"] + ("(judgment)" if pn["resolved_by"] == "judgment" else "")
        o["family"] = a["family"]
        o["retrogene_contig"], o["retrogene_arm"], o["retrogene_strand"] = rg["contig"], rg["arm"], rg["strand"]
        o["retrogene_start"], o["retrogene_end"] = rg["start"], rg["end"]
        o["retrogene_introns_between_coding_segments"] = rg["n_introns_between_coding_segments"]
        o["retrogene_introns_between_exons"] = rg["n_introns_between_exons"]
        o["published_pair_reproduced"] = a["published_pair_reproduced"]
        o["identity"], o["coverage_query"], o["coverage_subject"] = a["identity"], a["coverage_query"], a["coverage_subject"]
        o["pair_retrogene_protein"], o["pair_parent_protein"] = a["pair_retrogene_protein"], a["pair_parent_protein"]
        o["is_representative_pair"] = "yes" if a["published_pair_reproduced"] == "yes" else ("no" if a["identity"] != D else D)
        o["further_alignments"] = a["further_alignments"]
        o["n_qualifying_genes"] = a["n_qualifying_genes"]
        o["tandem_copies"] = a["tandem_copies"]
        o["junctions_spanned"] = len(js)
        o["junctions_pass_control"] = sum(1 for j in js if j["control"] in ("exact", "shifted"))
        o["junctions_show_retrocopy"] = sum(1 for j in js if j["junction_shows"] == "retrocopy")
        o["junctions_show_intron"] = sum(1 for j in js if j["junction_shows"] == "intron")
        o["junctions_show_nothing"] = sum(1 for j in js if j["junction_shows"] == "nothing")
        o["genes_with_exons_overlapping_retrogene"] = f["genes_with_exons_overlapping_retrogene"]
        for side in ("left", "right"):
            for k in ("start", "end", "length", "state", "largest_share_covered_by_one_other", "where_other"):
                o["flank_%s_%s" % (side, k)] = f["flank_%s_%s" % (side, k)]

        # junction_evidence, the first line that fits
        reason, more = D, sorted(set(j["why_nothing"] for j in js if j["why_nothing"] != D))
        no_protein = (rg.get("n_protein_coding_transcripts", "0") in ("0", D)) or (pg.get("n_protein_coding_transcripts", "0") in ("0", D))
        passing = [j for j in js if j["control"] in ("exact", "shifted")]
        if rn["resolved"] != "yes" or rn["in_gtf"] != "yes":
            je, reason = "not_assessable", "retrogene_not_resolved"
        elif pn["resolved"] != "yes" or pn["in_gtf"] != "yes":
            je, reason = "not_assessable", "parent_not_resolved"
        elif no_protein:
            je, reason = "not_assessable", "no_protein"
        elif a["published_pair_reproduced"] != "yes":
            je, reason = "not_assessable", "published_pair_not_reproduced"
        elif not js:
            je, reason = "not_assessable", "no_spanned_junction"
        elif o["junctions_show_retrocopy"] >= 1:
            je = "joined"
        elif o["junctions_show_intron"] >= 1 and all(j["junction_shows"] == "intron" for j in passing):
            je = "intron_present"
        elif o["junctions_show_intron"] >= 1:
            je, reason = "not_assessable", "passing_junctions_do_not_agree"
        else:
            je, reason = "not_assessable", "no_junction_shows_anything"
        o["junction_evidence"] = je

        if je == "joined":
            ph = [j["parent_here"] for j in js if j["junction_shows"] == "retrocopy"]
            if "only_candidate" in ph or "clear" in ph:
                par = "clear"
            elif "family" in ph:
                par = "family"
            elif "uncertain" in ph:
                par = "uncertain"
            else:
                par = "not_assessable"
            states = (f["flank_left_state"], f["flank_right_state"])
            if any(s in ("gap", "contig_end", "self_hit_missing") for s in states):
                pl = "not_assessable"
            elif a["tandem_copies"] != D:
                pl = "tandem_copies"
            elif "not_unique" in states:
                pl = "flank_not_unique"
            else:
                pl = "unique"
            out = "verified" if (par == "clear" and pl == "unique") else "ambiguous"
        else:
            par = pl = D
            out = "intron_present" if je == "intron_present" else "not_assessable"
        o["parent"], o["placement"], o["outcome"] = par, pl, out
        o["reason"], o["more_reasons"] = reason, more
        erows.append(o)
    lib.write_tsv(os.path.join(lib.OUT, "entries.tsv"), list(erows[0].keys()), erows)

    # ---- step 10.1 and the counts for the report
    assert [r["entry"] for r in erows] == [r["entry"] for r in orig], "entries.tsv is not in the order of original_entries.tsv"
    assert all(r[k] not in ("", None) for r in erows for k in ("junction_evidence", "parent", "placement", "outcome"))
    ctl = Counter(j["control"] for j in jrows)
    n = len(jrows)
    rate = (ctl["exact"] + ctl["shifted"]) / n
    L = []
    L.append("entries\t%d (original_entries.tsv: %d; same order: yes; all four columns of step 9 filled: yes)" % (len(erows), len(orig)))
    L.append("spanned junctions\t%d" % n)
    L.append("controls\texact %d, shifted %d, missing %d; exact or shifted %.1f%%; check on the method %s" %
             (ctl["exact"], ctl["shifted"], ctl["missing"], 100 * rate,
              "passed" if rate >= 0.90 else "FAILED: control_rate_below_90_percent"))
    for role in ("retrogene", "parent"):
        c = Counter((r["kind_of_name"], r["status"], r["resolved_by"]) for r in names if r["role"] == role)
        L.append("names, %s\t%s" % (role, "; ".join("%s/%s/%s: %d" % (k + (v,)) for k, v in sorted(c.items()))))
        c = Counter("earlier IDs listed" if r["merged"] != "no" else "none" for r in names if r["role"] == role)
        L.append("earlier IDs of the resolved gene (column merged), %s\t%s" % (role, dict(c)))
    L.append("published_pair_reproduced\t%s" % dict(Counter(r["published_pair_reproduced"] for r in erows)))
    c = Counter((r["junction_evidence"], r["reason"]) for r in erows)
    L.append("junction_evidence (of %d)\t%s" % (len(erows), "; ".join("%s/%s: %d" % (k + (v,)) for k, v in sorted(c.items()))))
    jn = [r for r in erows if r["junction_evidence"] == "joined"]
    L.append("parent (of %d joined)\t%s" % (len(jn), dict(Counter(r["parent"] for r in jn))))
    L.append("placement (of %d joined)\t%s" % (len(jn), dict(Counter(r["placement"] for r in jn))))
    L.append("outcome (of %d)\t%s" % (len(erows), dict(Counter(r["outcome"] for r in erows))))
    L.append("junction_shows\t%s" % dict(Counter(j["junction_shows"] for j in jrows)))
    L.append("why_nothing\t%s" % dict(Counter(j["why_nothing"] for j in jrows if j["why_nothing"] != D)))
    L.append("state_at_retrogene\t%s" % dict(Counter(j["state_at_retrogene"] for j in jrows)))
    L.append("parent_here (junctions that show retrocopy)\t%s" % dict(Counter(j["parent_here"] for j in jrows if j["junction_shows"] == "retrocopy")))
    L.append("families\t%d; with more than one entry: %s" % (len(set(r["family"] for r in erows)),
             "; ".join("family %s: entries %s" % (k, ",".join(v)) for k, v in sorted(
                 ((fam, [r["entry"] for r in erows if r["family"] == fam]) for fam in set(r["family"] for r in erows)),
                 key=lambda x: int(x[0])) if len(v) > 1)))
    with open(os.path.join(lib.OUT, "summary.txt"), "w") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
