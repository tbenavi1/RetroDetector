"""Step 5 as a function, used for the stated parent (step 5) and for the other qualifying genes (step 7).

Nothing here looks at a genome sequence. The inputs are a blastp alignment (as blastp wrote it) and the
coding segments of the two proteins in the GTF.
"""
import lib

WINDOW = 15          # amino acids looked at on each side of a junction
MIN_ALIGNED = 10     # of which at least this many must be aligned
MAX_FALLBACK = 5     # how far from an anchor the compared amino acid may be


def protein_introns(t):
    """Introns between the coding segments of transcript t, in the order of the transcript.
    c = coding bases before the intron; p = c // 3; phase = c % 3.
    Anchors (1-based amino acids): p and p + 1 for phase 0, p and p + 2 for phase 1 or 2."""
    cds = [(s, e) for s, e, _ in t.cds]
    introns = t.introns(cds)
    out = []
    c = 0
    for i, ((s, e), intr) in enumerate(zip(cds[:-1], introns)):
        c += e - s + 1
        p, phase = c // 3, c % 3
        nxt = cds[i + 1]
        # the exons of the transcript that hold the two coding segments
        ex_b = [x for x in t.exons if x[0] <= s and e <= x[1]]
        ex_a = [x for x in t.exons if x[0] <= nxt[0] and nxt[1] <= x[1]]
        out.append({"intron_index": i + 1, "first": intr[0], "last": intr[1], "length": intr[1] - intr[0] + 1,
                    "coding_bases_before": c, "p": p, "phase": phase,
                    "anchor_before": p, "anchor_after": p + 1 if phase == 0 else p + 2,
                    "cds_len_before": e - s + 1, "cds_len_after": nxt[1] - nxt[0] + 1,
                    "exon_len_before": (ex_b[0][1] - ex_b[0][0] + 1) if len(ex_b) == 1 else None,
                    "exon_len_after": (ex_a[0][1] - ex_a[0][0] + 1) if len(ex_a) == 1 else None})
    return out


def subject_to_query(qseq, sseq, qstart, sstart):
    """Map: subject amino acid (1-based) -> query amino acid it is paired with, for alignment columns
    that hold an amino acid on both sides."""
    m = {}
    q, s = qstart - 1, sstart - 1
    for a, b in zip(qseq, sseq):
        if a != "-":
            q += 1
        if b != "-":
            s += 1
        if a != "-" and b != "-":
            m[s] = q
    return m


def codon(bases, aa):
    """Genome positions of the three bases of amino acid aa (1-based), in transcript order."""
    return bases[3 * (aa - 1):3 * aa]


def project(pair, t_subj, t_retro, slen):
    """Apply step 5 to one pair. pair: dict with qseq, sseq, qstart, sstart (retrogene protein is the query).
    Returns one dict per intron of the subject protein; 'spanned' says whether it is spanned."""
    s2q = subject_to_query(pair["qseq"], pair["sseq"], int(pair["qstart"]), int(pair["sstart"]))
    rb = t_retro.cds_bases()
    sign = 1 if t_retro.strand == "+" else -1
    rintrons = t_retro.introns([(s, e) for s, e, _ in t_retro.cds])
    out = []
    for it in protein_introns(t_subj):
        a1, a2 = it["anchor_before"], it["anchor_after"]
        before = [x for x in range(a1 - WINDOW + 1, a1 + 1) if 1 <= x <= slen]
        after = [x for x in range(a2, a2 + WINDOW) if 1 <= x <= slen]
        nb = sum(1 for x in before if x in s2q)
        na = sum(1 for x in after if x in s2q)
        d = dict(it)
        d.update({"aligned_before": nb, "aligned_after": na, "window_before": len(before), "window_after": len(after),
                  "spanned": nb >= MIN_ALIGNED and na >= MIN_ALIGNED})
        if not d["spanned"]:
            out.append(d)
            continue
        # the pair of amino acids that is compared, with fallbacks away from the intron
        pb = fb = pa = fa = None
        for k in range(0, MAX_FALLBACK + 1):
            if a1 - k >= 1 and (a1 - k) in s2q:
                pb, fb = a1 - k, k
                break
        for k in range(0, MAX_FALLBACK + 1):
            if a2 + k <= slen and (a2 + k) in s2q:
                pa, fa = a2 + k, k
                break
        d.update({"pair_parent_before": pb, "pair_parent_after": pa, "fallback_before": fb, "fallback_after": fa,
                  "pair_retro_before": s2q.get(pb) if pb else None, "pair_retro_after": s2q.get(pa) if pa else None})
        d["has_pair"] = pb is not None and pa is not None
        if d["has_pair"]:
            qb, qa = d["pair_retro_before"], d["pair_retro_after"]
            cb, ca = codon(rb, qb), codon(rb, qa)
            d["codon_before"], d["codon_after"] = cb, ca
            lo, hi = cb[-1], ca[0]                  # last base of the codon before, first base of the codon after
            d["lo"], d["hi"] = lo, hi
            n = sign * (hi - lo) - 1                # genome bases between the two codons
            d["interval_length"] = n
            if n > 0:
                first, last = (lo + 1, hi - 1) if sign == 1 else (hi + 1, lo - 1)
                d["interval_first"], d["interval_last"] = first, last
                d["junction_interval"] = "%d-%d" % (first, last)
            else:
                d["interval_first"] = d["interval_last"] = None
                d["junction_interval"] = "between:%d|%d" % (min(lo, hi), max(lo, hi))
            d["expected_between"] = 3 * (qa - qb - 1)
            inside = [x for x in rintrons if n > 0 and x[0] <= d["interval_last"] and x[1] >= d["interval_first"]]
            d["retro_introns_inside_interval"] = inside
            d["uncertain_projection"] = (d["expected_between"] > 30 or fb > 0 or fa > 0 or bool(inside))
            why = []
            if d["expected_between"] > 30:
                why.append("more_than_30_coding_bases")
            if fb > 0 or fa > 0:
                why.append("fallback")
            if inside:
                why.append("retrogene_intron_inside")
            d["why_uncertain"] = why
        out.append(d)
    return out


def tpos(strand, x):
    """Coordinate that grows in the direction of the transcript."""
    return x if strand == "+" else -x


def compare_intervals(J, K, retro_gene, strand, path_first):
    """Distance between two junction intervals on the retrogene (step 7).
    J, K: projections with codon_before, codon_after, lo, hi. path_first: protein_id tried first.
    Returns dict with coding_distance, coding_path, crosses_retrogene_intron, genome_offset."""
    need = set(J["codon_before"] + J["codon_after"] + K["codon_before"] + K["codon_after"])
    coding = [t for t in retro_gene.transcripts.values() if t.protein_id]
    order = sorted(coding, key=lambda t: (t.protein_id != path_first, t.protein_id))
    tJ = (tpos(strand, J["lo"]), tpos(strand, J["hi"]))
    tK = (tpos(strand, K["lo"]), tpos(strand, K["hi"]))
    # genome offset, signed in the direction of the transcript, 0 when the intervals overlap
    if tK[0] < tJ[1] and tJ[0] < tK[1]:
        offset = 0
    elif tK[0] >= tJ[1]:
        offset = tK[0] - tJ[1] + 1
    else:
        offset = -(tJ[0] - tK[1] + 1)
    res = {"genome_offset": offset}
    for t in order:
        bases = t.cds_bases()
        idx = {b: i for i, b in enumerate(bases)}
        if not need <= set(idx):
            continue
        sJ, eJ = idx[J["lo"]] + 1, idx[J["hi"]]
        sK, eK = idx[K["lo"]] + 1, idx[K["hi"]]
        dist = max(0, max(sJ, sK) - min(eJ, eK))
        # introns of this path, as the coding index at which they fall
        cuts, c = [], 0
        for s, e, _ in t.cds[:-1]:
            c += e - s + 1
            cuts.append(c)
        lo_i, hi_i = min(eJ, eK), max(sJ, sK)
        crosses = any(lo_i <= x <= hi_i for x in cuts) if lo_i <= hi_i else False
        res.update({"coding_distance": dist, "coding_path": t.protein_id, "crosses_retrogene_intron": crosses})
        return res
    # no protein of the retrogene holds the codons of both intervals
    union = set()
    for t in coding:
        union.update(t.cds_bases())
    if offset == 0:
        dist = 0
    else:
        a, b = (tJ[1], tK[0]) if offset > 0 else (tK[1], tJ[0])
        dist = sum(1 for x in range(a, b + 1) if abs(x) in union)
    res.update({"coding_distance": dist, "coding_path": "no_common_path", "crosses_retrogene_intron": None})
    return res
