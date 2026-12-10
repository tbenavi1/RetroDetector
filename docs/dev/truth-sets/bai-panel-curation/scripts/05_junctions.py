#!/usr/bin/env python
"""Step 5. Which junctions of the parent the retrogene's protein spans.

Reads step4_entries.tsv and pairs.tsv (the blastp alignment of the representative pair, as blastp wrote it)
and the GTF. Writes step5_junctions.tsv: one line per entry and intron of the stated parent's protein,
with `spanned` yes or no. Only the spanned ones go on to step 6 and into junctions.tsv.
"""
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib
import junc

HEADER = ["entry", "junction", "parent_gene_id", "parent_transcript_id", "parent_protein_id", "retrogene_protein_id",
          "intron_contig", "intron_strand", "intron_first", "intron_last", "intron_length",
          "exon_length_before", "exon_length_after", "coding_segment_length_before", "coding_segment_length_after",
          "position_in_protein", "phase", "anchor_before", "anchor_after", "aligned_before", "aligned_after",
          "spanned", "pair_parent_before", "pair_parent_after", "pair_retrogene_before", "pair_retrogene_after",
          "fallback_before", "fallback_after", "has_pair", "expected_before", "expected_after", "junction_interval",
          "junction_interval_length", "expected_between", "retrogene_introns_inside_interval",
          "projection_uncertain", "why_uncertain"]


def row_from(e, n, d, t_par, t_ret):
    r = {"entry": e, "junction": "%s.%d" % (e, d["intron_index"]), "parent_gene_id": t_par.gene_id,
         "parent_transcript_id": t_par.transcript_id, "parent_protein_id": t_par.protein_id,
         "retrogene_protein_id": t_ret.protein_id,
         "intron_contig": t_par.contig, "intron_strand": t_par.strand, "intron_first": d["first"],
         "intron_last": d["last"], "intron_length": d["length"],
         "exon_length_before": d["exon_len_before"], "exon_length_after": d["exon_len_after"],
         "coding_segment_length_before": d["cds_len_before"], "coding_segment_length_after": d["cds_len_after"],
         "position_in_protein": ("after_%d" % d["p"]) if d["phase"] == 0 else ("in_codon_%d" % (d["p"] + 1)),
         "phase": d["phase"], "anchor_before": d["anchor_before"], "anchor_after": d["anchor_after"],
         "aligned_before": "%d/%d" % (d["aligned_before"], d["window_before"]),
         "aligned_after": "%d/%d" % (d["aligned_after"], d["window_after"]),
         "spanned": "yes" if d["spanned"] else "no"}
    if d["spanned"]:
        r.update({"pair_parent_before": d["pair_parent_before"], "pair_parent_after": d["pair_parent_after"],
                  "pair_retrogene_before": d["pair_retro_before"], "pair_retrogene_after": d["pair_retro_after"],
                  "fallback_before": d["fallback_before"], "fallback_after": d["fallback_after"],
                  "has_pair": "yes" if d["has_pair"] else "no"})
        if d["has_pair"]:
            r.update({"expected_before": lib.fmt_segs(lib.bases_to_segs(d["codon_before"])),
                      "expected_after": lib.fmt_segs(lib.bases_to_segs(d["codon_after"])),
                      "junction_interval": d["junction_interval"], "junction_interval_length": d["interval_length"],
                      "expected_between": d["expected_between"],
                      "retrogene_introns_inside_interval": lib.fmt_segs(d["retro_introns_inside_interval"]),
                      "projection_uncertain": "yes" if d["uncertain_projection"] else "no",
                      "why_uncertain": d["why_uncertain"]})
    return r


def main():
    genes, tx, prot2tx = lib.load_gtf()
    _, ents = lib.read_tsv(os.path.join(lib.OUT, "step4_entries.tsv"))
    _, pairs = lib.read_tsv(os.path.join(lib.OUT, "pairs.tsv"))
    pidx = {(p["entry"], p["retrogene_protein"], p["protein"]): p for p in pairs}
    rows = []
    for e in ents:
        if e["published_pair_reproduced"] != "yes":
            continue
        pair = pidx[(e["entry"], e["pair_retrogene_protein"], e["pair_parent_protein"])]
        t_par, t_ret = tx[prot2tx[pair["protein"]]], tx[prot2tx[pair["retrogene_protein"]]]
        for d in junc.project(pair, t_par, t_ret, int(pair["slen"])):
            rows.append(row_from(e["entry"], None, d, t_par, t_ret))
    lib.write_tsv(os.path.join(lib.OUT, "step5_junctions.tsv"), HEADER, rows)


if __name__ == "__main__":
    main()
