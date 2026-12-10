#!/usr/bin/env python
"""Step 6. Is the genome continuous there.

For every entry with a spanned junction: the parent's protein of the representative pair is aligned with
miniprot (options fixed in the log before step 4) to the parent gene with 2,000 bases on each side (part 1,
the control) and to the retrogene with 2,000 bases on each side (part 2), each cut out as its own target.

Writes alignments/step6_miniprot/entry_<n>.parent.paf and entry_<n>.retrogene.paf, as miniprot wrote them,
       step6_windows.tsv     the windows
       step6_junctions.tsv   one line per spanned junction
       step6_parse_check.txt checks that this script reads miniprot's alignments correctly
"""
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib
import junc

PAD = 2000
MAX_SHIFT = 3
MAX_CODON_DISTANCE = 30
MAX_EXTRA = 10
MINIPROT = [os.path.join(lib.ENVBIN, "miniprot"), "-t", "1", "-p", "0", "--outs=0"]
OUTDIR = os.path.join(lib.ALN, "step6_miniprot")
CG = re.compile(r"(\d+)([MIDFGNUV])")


def parse_paf(line, win_start):
    """One PAF line -> alignment. win_start: genome coordinate (1-based) of the first base of the window."""
    f = line.rstrip("\n").split("\t")
    cg = [x[5:] for x in f[12:] if x.startswith("cg:Z:")][0]
    strand = f[4]
    tstart, tend = int(f[7]), int(f[8])
    step = 1 if strand == "+" else -1
    g = win_start + tstart if strand == "+" else win_start + tend - 1
    aa = int(f[2])
    codons, introns, kinds = {}, [], {}
    for n, op in CG.findall(cg):
        n = int(n)
        if op == "M":
            for _ in range(n):
                aa += 1
                codons[aa] = [g, g + step, g + 2 * step]
                kinds[aa] = "M"
                g += 3 * step
        elif op == "I":
            aa += n
        elif op == "D":
            g += 3 * n * step
        elif op == "F":
            g += n * step
        elif op == "G":
            aa += 1
            kinds[aa] = "G"
            g += n * step
        elif op == "N":
            a, b = g, g + (n - 1) * step
            introns.append({"first": min(a, b), "last": max(a, b), "after_aa": aa, "split_aa": None, "op": "N"})
            g += n * step
        elif op in "UV":
            aa += 1
            k = 1 if op == "U" else 2          # bases of the split codon before the intron
            a, b = g + k * step, g + (n - 3 + k - 1) * step
            introns.append({"first": min(a, b), "last": max(a, b), "after_aa": aa - 1, "split_aa": aa, "op": op})
            cod = [g + i * step for i in range(k)] + [g + (n - 3 + k + i) * step for i in range(3 - k)]
            codons[aa] = cod
            kinds[aa] = op
            g += n * step
    end = g - step
    span = (min(win_start + tstart, end), max(win_start + tend - 1, end))
    return {"qstart": int(f[2]), "qend": int(f[3]), "strand": strand, "start": win_start + tstart,
            "end": win_start + tend - 1, "consumed_ok": (g == (win_start + tend if strand == "+" else win_start + tstart - 1)),
            "codons": codons, "kinds": kinds, "introns": introns, "cg": cg,
            "score": [x[5:] for x in f[12:] if x.startswith("AS:i:")][0], "span": span}


def run_miniprot(tag, contig, seq, start, end, pid, pseq):
    os.makedirs(os.path.join(lib.WORK, "step6"), exist_ok=True)
    fa = os.path.join(lib.WORK, "step6", tag + ".fa")
    with open(fa, "w") as fh:
        fh.write(">%s:%d-%d\n%s\n" % (contig, start, end, seq[start - 1:end]))
    pf = os.path.join(lib.WORK, "step6", tag + ".faa")
    with open(pf, "w") as fh:
        fh.write(">%s\n%s\n" % (pid, pseq))
    out = os.path.join(OUTDIR, tag + ".paf")
    with open(out, "w") as fh:
        subprocess.run(MINIPROT + [fa, pf], check=True, stdout=fh, stderr=subprocess.DEVNULL)
    return [parse_paf(l, start) for l in open(out) if l.strip() and not l.startswith("#")]


def aligned_count(a, positions):
    return sum(1 for x in positions if a["kinds"].get(x) in ("M", "U", "V"))


def main():
    genes, tx, prot2tx = lib.load_gtf()
    prots = lib.read_fasta(lib.FAA_GZ)
    genome = lib.load_genome()
    _, j5 = lib.read_tsv(os.path.join(lib.OUT, "step5_junctions.tsv"))
    _, grows = lib.read_tsv(os.path.join(lib.OUT, "genes.tsv"))
    retro = {r["entry"]: genes[r["gene_id"]] for r in grows if r["role"] == "retrogene"}
    os.makedirs(OUTDIR, exist_ok=True)
    by_entry = {}
    for r in j5:
        if r["spanned"] == "yes":
            by_entry.setdefault(r["entry"], []).append(r)

    out, wins = [], []
    chk = {"alignments": 0, "consumed_ok": 0, "M_codons": 0, "M_identical": 0, "introns": 0, "GT_AG": 0, "GC_AG": 0}
    for e in sorted(by_entry, key=int):
        js = by_entry[e]
        ppid = js[0]["parent_protein_id"]
        t_par = tx[prot2tx[ppid]]
        t_ret = tx[prot2tx[js[0]["retrogene_protein_id"]]]
        pg, rg = genes[t_par.gene_id], retro[e]
        alns = {}
        for role, g in (("parent", pg), ("retrogene", rg)):
            seq = genome[g.contig]
            ws, we = max(1, g.start - PAD), min(len(seq), g.end + PAD)
            alns[role] = run_miniprot("entry_%s.%s" % (e, role), g.contig, seq, ws, we, ppid, prots[ppid])
            wins.append({"entry": e, "role": role, "gene_id": g.gene_id, "contig": g.contig, "window_start": ws,
                         "window_end": we, "protein": ppid, "n_alignments": len(alns[role]),
                         "file": "alignments/step6_miniprot/entry_%s.%s.paf" % (e, role)})
            # checks of the parsing: codons of M operations translate to the protein; introns begin GT and end AG
            for a in alns[role]:
                chk["alignments"] += 1
                chk["consumed_ok"] += a["consumed_ok"]
                for aa, cod in a["codons"].items():
                    if a["kinds"][aa] != "M":
                        continue
                    nt = "".join(seq[x - 1] for x in cod)
                    if a["strand"] == "-":
                        nt = "".join({"A": "T", "C": "G", "G": "C", "T": "A"}.get(c, "N") for c in nt.upper())
                    chk["M_codons"] += 1
                    chk["M_identical"] += lib.translate(nt) == prots[ppid][aa - 1]
                for it in a["introns"]:
                    s = seq[it["first"] - 1:it["last"]].upper()
                    if a["strand"] == "-":
                        s = lib.revcomp(s)
                    chk["introns"] += 1
                    chk["GT_AG"] += s[:2] == "GT" and s[-2:] == "AG"
                    chk["GC_AG"] += s[:2] == "GC" and s[-2:] == "AG"
        rcds = set(t_ret.cds_bases())
        sign = 1 if rg.strand == "+" else -1
        slen = len(prots[ppid])
        for r in js:
            o = {"entry": e, "junction": r["junction"]}
            # ---- part 1, the control at the parent
            af, al = int(r["intron_first"]), int(r["intron_last"])
            control, shift = "missing", None
            for a in alns["parent"]:
                if a["strand"] != pg.strand:
                    continue
                for it in a["introns"]:
                    d1, d2 = it["first"] - af, it["last"] - al
                    if d1 == 0 and d2 == 0:
                        control, shift = "exact", (0, 0)
                    elif abs(d1) <= MAX_SHIFT and abs(d2) <= MAX_SHIFT and control != "exact":
                        control, shift = "shifted", (d1, d2)
            o["control"] = control
            o["control_shift_first"], o["control_shift_last"] = shift if shift else (lib.DOT, lib.DOT)
            o["n_alignments_parent_window"] = len(alns["parent"])
            o["n_alignments_retrogene_window"] = len(alns["retrogene"])
            # ---- part 2, at the retrogene
            a1, a2 = int(r["anchor_before"]), int(r["anchor_after"])
            before = [x for x in range(a1 - junc.WINDOW + 1, a1 + 1) if 1 <= x <= slen]
            after = [x for x in range(a2, a2 + junc.WINDOW) if 1 <= x <= slen]
            state = None
            if r["has_pair"] != "yes":
                state = "not_aligned"
                o["note"] = "no pair of amino acids within 5 of an anchor (step 5)"
                cands = []
            else:
                pb, pa = int(r["pair_parent_before"]), int(r["pair_parent_after"])
                eb = [int(x) for x in re.split("[-;]", r["expected_before"])]
                ea = [int(x) for x in re.split("[-;]", r["expected_after"])]
                exp_b_first = min(eb) if sign == 1 else max(eb)
                exp_a_first = min(ea) if sign == 1 else max(ea)
                cands = [a for a in alns["retrogene"]
                         if aligned_count(a, before) >= junc.MIN_ALIGNED and aligned_count(a, after) >= junc.MIN_ALIGNED
                         and a["kinds"].get(pb) in ("M", "U", "V") and a["kinds"].get(pa) in ("M", "U", "V")]
            o["n_candidate_alignments"] = len(cands)
            res = []
            for a in cands:
                cb, ca = a["codons"][pb], a["codons"][pa]
                db, da = sign * (cb[0] - exp_b_first), sign * (ca[0] - exp_a_first)
                on = (a["strand"] == rg.strand and set(cb) <= rcds and set(ca) <= rcds
                      and abs(db) <= MAX_CODON_DISTANCE and abs(da) <= MAX_CODON_DISTANCE)
                between = sign * (ca[0] - cb[-1]) - 1
                # an intron operation between the two codons; one that splits one of the two codons counts as well
                lo, hi = sorted((cb[0], ca[-1]))
                ops = [it for it in a["introns"] if it["first"] > lo and it["last"] < hi]
                inside_codon = [it for it in ops if it["split_aa"] in (pb, pa)]
                extra = between - int(r["expected_between"])
                if not ops and -MAX_EXTRA <= extra <= MAX_EXTRA:
                    ans = "joined"
                elif ops and extra > MAX_EXTRA:
                    ans = "intron_there"
                else:
                    ans = "unclear_between_anchors"
                res.append({"a": a, "on": on, "db": db, "da": da, "between": between, "extra": extra,
                            "ops": ops, "inside_codon": inside_codon, "ans": ans, "cb": cb, "ca": ca})
            ont = [x for x in res if x["on"]]
            o["n_on_target"] = len(ont)
            if state is None:
                if not cands:
                    state = "not_aligned"
                elif not ont:
                    state = "off_target"
                    where = []
                    for x in res:
                        a = x["a"]
                        gs = sorted(g.gene_id for g in genes.values() if g.contig == rg.contig
                                    and g.start <= a["span"][1] and g.end >= a["span"][0])
                        why = []
                        if a["strand"] != rg.strand:
                            why.append("other_strand")
                        if not (set(x["cb"]) <= rcds and set(x["ca"]) <= rcds):
                            why.append("codon_outside_coding_segments")
                        if abs(x["db"]) > MAX_CODON_DISTANCE or abs(x["da"]) > MAX_CODON_DISTANCE:
                            why.append("codon_more_than_30_from_expected")
                        where.append("%s:%d-%d(%s)[%s]{%s}{d=%d|%d}" % (rg.contig, a["span"][0], a["span"][1], a["strand"],
                                                                "|".join(gs) or "no_gene", "|".join(why), x["db"], x["da"]))
                    o["off_target_alignments"] = ";".join(where)
                elif len(set(x["ans"] for x in ont)) > 1:
                    state = "conflicting_chains"
                else:
                    state = ont[0]["ans"]
            o["state_at_retrogene"] = state
            if ont:
                o["found_before"] = ",".join(lib.fmt_segs(lib.bases_to_segs(x["cb"])) for x in ont)
                o["found_after"] = ",".join(lib.fmt_segs(lib.bases_to_segs(x["ca"])) for x in ont)
                o["distance_before"] = [x["db"] for x in ont]
                o["distance_after"] = [x["da"] for x in ont]
                o["between_found"] = [x["between"] for x in ont]
                o["extra_bases"] = [x["extra"] for x in ont]
                o["intron_operation"] = [("yes:" + "|".join("%s%d-%d" % (i["op"], i["first"], i["last"]) for i in x["ops"]))
                                         if x["ops"] else "no" for x in ont]
                o["intron_operation_inside_a_pair_codon"] = ["yes" if x["inside_codon"] else "no" for x in ont]
                o["answers_of_on_target_alignments"] = [x["ans"] for x in ont]
            if control != "missing" and state == "joined":
                o["junction_shows"] = "retrocopy"
            elif control != "missing" and state == "intron_there":
                o["junction_shows"] = "intron"
            else:
                o["junction_shows"] = "nothing"
                o["why_nothing"] = "control_missing" if control == "missing" else state
            out.append(o)
    lib.write_tsv(os.path.join(lib.OUT, "step6_windows.tsv"),
                  ["entry", "role", "gene_id", "contig", "window_start", "window_end", "protein", "n_alignments", "file"], wins)
    lib.write_tsv(os.path.join(lib.OUT, "step6_junctions.tsv"),
                  ["entry", "junction", "control", "control_shift_first", "control_shift_last",
                   "n_alignments_parent_window", "n_alignments_retrogene_window", "n_candidate_alignments",
                   "n_on_target", "state_at_retrogene", "found_before", "found_after", "distance_before",
                   "distance_after", "between_found", "extra_bases", "intron_operation",
                   "intron_operation_inside_a_pair_codon", "answers_of_on_target_alignments",
                   "off_target_alignments", "note", "junction_shows", "why_nothing"], out)
    with open(os.path.join(lib.OUT, "step6_parse_check.txt"), "w") as fh:
        fh.write("miniprot command\t%s <window.fa> <protein.faa>\n" % " ".join(MINIPROT))
        fh.write("alignments read (both windows, all entries)\t%d\n" % chk["alignments"])
        fh.write("alignments whose operations add up to the end coordinate miniprot gives\t%d\n" % chk["consumed_ok"])
        fh.write("codons of M operations\t%d\n" % chk["M_codons"])
        fh.write("of which translate to the amino acid of the protein\t%d\n" % chk["M_identical"])
        fh.write("intron operations (N, U, V)\t%d\n" % chk["introns"])
        fh.write("of which begin GT and end AG\t%d\n" % chk["GT_AG"])
        fh.write("of which begin GC and end AG\t%d\n" % chk["GC_AG"])
    sys.stdout.write(open(os.path.join(lib.OUT, "step6_parse_check.txt")).read())


if __name__ == "__main__":
    main()
