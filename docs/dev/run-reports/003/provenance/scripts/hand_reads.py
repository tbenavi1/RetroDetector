#!/usr/bin/env python3
"""Run specification 003, step D: the 20 reads to look at by hand.

Written by the HPC agent for this run. It is not part of the specification's scripts.
Standard library only.

    hand_reads.py choose REACH.junctions.tsv INTRONS.junctions.tsv EVIDENCE.tsv OUTDIR
    samtools view TX.bam | hand_reads.py txrecords OUTDIR
    samtools view -N OUTDIR/read_names.txt GENOME.bam > OUTDIR/genome.sam
    hand_reads.py report OUTDIR

``choose`` takes 10 called junctions of group ``parent_only`` with a median reach of 15
or less, and 10 called junctions of group ``distant``. Each set is spread evenly over
the junctions in the order of REACH.junctions.tsv (positions round(i * (n - 1) / 9)).
For each junction it takes the first supporting read in name order, and of that read
the supporting record with the longest reach (the lower record number on a tie).

``txrecords`` copies the chosen transcript records from the SAM stream, by record number,
and checks read name, flag, transcript and start against the evidence table.

``report`` ties the two alignments of each read together in read coordinates. Read
positions are 1-based positions in the read as sequenced: clipped bases at the start
of an alignment are counted, and positions of reverse-strand alignments are turned
around.
"""

from __future__ import annotations

import csv
import json
import re
import sys
from collections import defaultdict
from pathlib import Path

OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def operations(cigar):
    return [(int(n), op) for n, op in OPERATION.findall(cigar)]


def read_length(cigar):
    return sum(n for n, op in operations(cigar) if op in "MIS=XH")


def reference_end(cigar, start):
    return start - 1 + sum(n for n, op in operations(cigar) if op in "MDN=X")


def aligned_pairs(cigar, start, reverse):
    """Yield (read position as sequenced, reference position) for every aligned base."""
    length = read_length(cigar)
    query, reference = 0, start
    for n, op in operations(cigar):
        if op in "M=X":
            for i in range(n):
                q = query + i
                yield (length - q if reverse else q + 1), reference + i
            query += n
            reference += n
        elif op in "ISH":
            query += n
        elif op in "DN":
            reference += n


def window_cigar(cigar, start, low, high, limit=14):
    """The operations that touch reference positions low to high, with dots for the rest."""
    position = start
    picked = []
    ops = operations(cigar)
    for index, (n, op) in enumerate(ops):
        if op in "M=XDN":
            if position <= high and position + n - 1 >= low:
                picked.append((index, f"{n}{op}"))
            position += n
        elif op == "I":
            if low <= position <= high + 1:
                picked.append((index, f"{n}{op}"))
    if not picked:
        return "(no operation in the window)"
    texts = [text for _, text in picked]
    if len(texts) > limit:
        half = limit // 2
        texts = texts[:half] + [f"...({len(texts) - 2 * half} operations)..."] + texts[-half:]
    head = "..." if picked[0][0] > 0 else ""
    tail = "..." if picked[-1][0] < len(ops) - 1 else ""
    return head + "".join(texts) + tail


def choose(reach_path, introns_path, evidence_path, outdir):
    outdir = Path(outdir)
    outdir.mkdir(parents=True, exist_ok=True)
    reach = [row for row in table(reach_path) if row["meets_min_support"] == "yes"]
    sets = {
        "parent_only, median reach 15 or less": [
            row for row in reach if row["group"] == "parent_only" and float(row["median_reach"]) <= 15
        ],
        "distant": [row for row in reach if row["group"] == "distant"],
    }
    picked = {}
    for name, rows in sets.items():
        n = len(rows)
        for i in range(10):
            row = rows[round(i * (n - 1) / 9)]
            picked[(row["transcript_id"], int(row["junction_index"]))] = (name, row)
    if len(picked) != 20:
        raise SystemExit(f"expected 20 distinct junctions, chose {len(picked)}")
    introns = {(r["transcript_id"], int(r["junction_index"])): r for r in table(introns_path)}
    records = defaultdict(list)
    with open(evidence_path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            key = (row["transcript_id"], int(row["junction_index"]))
            if key in picked and row["read_name"] != "*":
                records[key].append(row)
    chosen = []
    for key, (set_name, reach_row) in picked.items():
        rows = records[key]
        first = min(row["read_name"] for row in rows)

        def reach_of(row):
            junction = int(row["junction_position"])
            return min(junction - int(row["alignment_start"]) + 1, int(row["alignment_end"]) - junction)

        best = max(
            (row for row in rows if row["read_name"] == first),
            key=lambda row: (reach_of(row), -int(row["record_number"])),
        )
        intron = introns[key]
        chosen.append(
            {
                "set": set_name,
                "gene_id": best["gene_id"],
                "transcript_id": key[0],
                "junction_index": key[1],
                "junction_position": int(best["junction_position"]),
                "contig": intron["contig"],
                "intron_start": int(intron["intron_start"]),
                "intron_end": int(intron["intron_end"]),
                "junction_molecules": int(reach_row["molecules"]),
                "junction_median_reach": float(reach_row["median_reach"]),
                "junction_majority_class": intron["majority"],
                "read_name": first,
                "record_number": int(best["record_number"]),
                "flag": best["flag"],
                "alignment_start": int(best["alignment_start"]),
                "alignment_end": int(best["alignment_end"]),
                "reach": reach_of(best),
            }
        )
    (outdir / "chosen.json").write_text(json.dumps(chosen, indent=2) + "\n")
    (outdir / "read_names.txt").write_text(
        "".join(name + "\n" for name in sorted({c["read_name"] for c in chosen}))
    )
    print(f"{len(chosen)} reads chosen", file=sys.stderr)


def txrecords(outdir):
    outdir = Path(outdir)
    chosen = json.loads((outdir / "chosen.json").read_text())
    wanted = {c["record_number"]: c for c in chosen}
    found = {}
    number = 0
    for line in sys.stdin:
        if line.startswith("@") or not line.strip():
            continue
        number += 1
        if number in wanted:
            fields = line.rstrip("\n").split("\t")
            c = wanted[number]
            seen = (fields[0], fields[1], fields[2], int(fields[3]))
            expected = (c["read_name"], c["flag"], c["transcript_id"], c["alignment_start"])
            if seen != expected:
                raise SystemExit(f"record {number}: {seen} is not {expected}")
            found[number] = fields[:9]
    if len(found) != len(wanted):
        raise SystemExit(f"{len(wanted) - len(found)} chosen records are not in the SAM input")
    with open(outdir / "tx.records.tsv", "w") as out:
        for number in sorted(found):
            out.write(str(number) + "\t" + "\t".join(found[number]) + "\n")
    print(f"{len(found)} transcript records of {number} read", file=sys.stderr)


def report(outdir):
    outdir = Path(outdir)
    chosen = json.loads((outdir / "chosen.json").read_text())
    tx = {}
    with open(outdir / "tx.records.tsv") as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            tx[int(fields[0])] = fields[1:]
    genome = defaultdict(list)
    with open(outdir / "genome.sam") as handle:
        for line in handle:
            fields = line.split("\t", 6)
            if int(fields[1]) & 4 or fields[5] == "*":
                continue
            genome[fields[0]].append((int(fields[1]), fields[2], int(fields[3]), fields[5]))
    rows = []
    for c in chosen:
        _name, flag, _transcript, start, _mapq, cigar = tx[c["record_number"]][:6]
        flag, start = int(flag), int(start)
        junction, end = c["junction_position"], c["alignment_end"]
        left, right = junction - start + 1, end - junction
        # the shorter side of the junction, and the base next to the junction on the other side
        if left <= right:
            low, high, anchor_at, side = start, junction, junction + 1, "before"
        else:
            low, high, anchor_at, side = junction + 1, end, junction, "after"
        stretch, anchor = [], None
        for read_position, reference in aligned_pairs(cigar, start, bool(flag & 16)):
            if low <= reference <= high:
                stretch.append(read_position)
            if reference == anchor_at:
                anchor = read_position
        row = dict(c)
        row["tx_flag"] = flag
        row["tx_read_length"] = read_length(cigar)
        row["tx_cigar_at_junction"] = window_cigar(cigar, start, junction - 24, junction + 25)
        row["short_side"] = f"{side} the junction, transcript bases {low}-{high}"
        row["read_bases_of_short_side"] = f"{min(stretch)}-{max(stretch)} ({len(stretch)} aligned)"
        row["read_base_next_to_junction_on_long_side"] = (
            anchor if anchor is not None else "none (that transcript base is deleted in the alignment)"
        )
        wanted = set(stretch)
        intron_start, intron_end = c["intron_start"], c["intron_end"]
        described, verdicts = [], []
        for g_flag, contig, g_start, g_cigar in sorted(genome.get(c["read_name"], []), key=lambda g: g[0] & 0x900):
            g_end = reference_end(g_cigar, g_start)
            kind = "supplementary" if g_flag & 0x800 else ("secondary" if g_flag & 0x100 else "primary")
            over = contig == c["contig"] and g_start <= intron_end and g_end >= intron_start
            text = f"{kind}, flag {g_flag}, {contig}:{g_start}-{g_end}"
            if g_cigar != "*" and read_length(g_cigar) != row["tx_read_length"]:
                text += f" (read length {read_length(g_cigar)} by this CIGAR)"
            positions, anchor_genome = [], None
            for read_position, reference in aligned_pairs(g_cigar, g_start, bool(g_flag & 16)):
                if read_position in wanted:
                    positions.append(reference)
                if read_position == anchor:
                    anchor_genome = reference
            if over:
                text += ", CIGAR over the intron: " + window_cigar(
                    g_cigar, g_start, intron_start - 20, intron_end + 20
                )
            if positions:
                inside = sum(intron_start <= p <= intron_end for p in positions)
                where = f"{contig}:{min(positions)}-{max(positions)}"
                text += (
                    f"; {len(positions)} of the {len(stretch)} short-side read bases are aligned at "
                    f"{where} (CIGAR within 25 bases of them: "
                    f"{window_cigar(g_cigar, g_start, min(positions) - 25, max(positions) + 25)})"
                )
                if contig == c["contig"]:
                    text += f", {inside} of them inside the intron"
                    nearest = min(
                        (abs(p - e), name)
                        for p in positions
                        for e, name in ((intron_start, "start"), (intron_end, "end"))
                    )
                    anchor_text = "not aligned"
                    across = False
                    note = ""
                    if anchor_genome is not None:
                        outside = not intron_start <= anchor_genome <= intron_end
                        gap = min(abs(anchor_genome - intron_start), abs(anchor_genome - intron_end))
                        if outside:
                            anchor_text = f"{contig}:{anchor_genome}, the exon base {gap} from the intron"
                        else:
                            anchor_text = f"{contig}:{anchor_genome}, inside the intron, {gap} from its nearer end"
                            note = f"; the base next to the junction is itself {gap + 1} into the intron"
                        # across an end: the base next to the junction lies within 3 bases of that end
                        across = gap <= 3
                    text += f"; the read base next to the junction is at {anchor_text}"
                    if inside == len(positions) and nearest[0] <= 10 and across:
                        verdicts.append(
                            f"yes, across the intron's {nearest[1]} ({kind} alignment){note}"
                        )
                    elif inside:
                        verdicts.append(f"partly: {inside} of {len(positions)} bases inside the intron ({kind} alignment)")
                    else:
                        verdicts.append(f"at the parent locus, outside the intron ({kind} alignment)")
                else:
                    verdicts.append(f"no, on {contig} ({kind} alignment)")
            described.append(text)
        row["genome_alignments"] = described or ["none in the genome BAM"]
        row["same_read_bases_at_parent_across_intron_end"] = verdicts or [
            "the short-side read bases are not aligned in any genome record"
        ]
        rows.append(row)
    (outdir / "reads.json").write_text(json.dumps(rows, indent=2) + "\n")
    with open(outdir / "reads.md", "w") as out:
        for set_name in ("parent_only, median reach 15 or less", "distant"):
            out.write(f"#### Reads from `{set_name}` junctions\n\n")
            for number, row in enumerate([r for r in rows if r["set"] == set_name], 1):
                out.write(
                    f"{number}. `{row['read_name']}` ({row['tx_read_length']:,} bases), gene `{row['gene_id']}`, "
                    f"transcript `{row['transcript_id']}`, junction {row['junction_index']} after transcript base "
                    f"{row['junction_position']}; intron `{row['contig']}:{row['intron_start']}-{row['intron_end']}`. "
                    f"The junction has {row['junction_molecules']} molecules, median reach "
                    f"{row['junction_median_reach']:g}, majority class `{row['junction_majority_class']}`.\n"
                    f"   - Transcript alignment: record {row['record_number']}, flag {row['tx_flag']}, transcript bases "
                    f"{row['alignment_start']}-{row['alignment_end']}, reach {row['reach']}. CIGAR within 25 bases of the "
                    f"junction: `{row['tx_cigar_at_junction']}`.\n"
                    f"   - Shorter side: {row['short_side']}. Read bases there: {row['read_bases_of_short_side']}. "
                    f"Read base next to the junction on the longer side: {row['read_base_next_to_junction_on_long_side']}.\n"
                )
                for text in row["genome_alignments"]:
                    out.write(f"   - Genome alignment: {text}.\n")
                out.write(
                    "   - Same read bases at the parent gene, across an end of the intron: "
                    + "; ".join(row["same_read_bases_at_parent_across_intron_end"])
                    + ".\n"
                )
            out.write("\n")
    print(f"{len(rows)} reads described", file=sys.stderr)


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "choose" and len(sys.argv) == 6:
        choose(*sys.argv[2:])
    elif mode == "txrecords" and len(sys.argv) == 3:
        txrecords(sys.argv[2])
    elif mode == "report" and len(sys.argv) == 3:
        report(sys.argv[2])
    else:
        raise SystemExit(__doc__)
