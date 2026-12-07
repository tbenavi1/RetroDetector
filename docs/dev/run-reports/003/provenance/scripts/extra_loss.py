#!/usr/bin/env python3
"""Run specification 003, extra check: why does map-hifi lose junctions that map-ont calls?

Written by the HPC agent for this run. It is not part of the specification. Standard library only.

    samtools view tx.map-ont.eqx.bam  | extra_loss.py identity ONT_EVIDENCE.tsv OUT_PREFIX
    samtools view tx.map-hifi.eqx.bam | extra_loss.py hits ONT_EVIDENCE.tsv ONT_SUPPORT.tsv OUT_PREFIX
    extra_loss.py summarize ONT_REACH.junctions.tsv HIFI_REACH.junctions.tsv FINAL.tsv OUT_PREFIX

``identity``: for every supporting record of the map-ont run, the counts of matches,
mismatches, inserted and deleted bases of its whole alignment, from the ``=``/``X`` CIGAR
string. The ``identity`` column of that file is matches / (matches + mismatches + inserted
+ deleted). ``summarize`` uses matches / (matches + mismatches) instead, the identity at
aligned bases, because a read that holds an intron shows it as a long insertion. Records are matched by record number and checked by read name,
transcript and start.

``hits``: for every read and transcript pair that supports a called junction with map-ont,
whether the map-hifi alignments hold any record of that read on that transcript, and the
longest such record (aligned transcript bases) with its identity.

``summarize``: one row per junction called with map-ont, with its fate under map-hifi
(``called``, ``support_not_called``, ``no_support``), the median identity of its map-ont
supporting records, and the share of its supporting reads that have any map-hifi record on
the same transcript.
"""

from __future__ import annotations

import csv
import json
import re
import statistics
import sys
from collections import defaultdict

OPERATION = re.compile(r"(\d+)([MIDNSHP=X])")


def counts(cigar):
    c = dict.fromkeys("=XIDM", 0)
    for n, op in OPERATION.findall(cigar):
        if op in c:
            c[op] += int(n)
    return c


def rows(path):
    with open(path, newline="") as handle:
        yield from csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)


def identity(evidence, prefix):
    wanted = {}
    for row in rows(evidence):
        wanted.setdefault(int(row["record_number"]), (row["read_name"], row["transcript_id"], row["alignment_start"]))
    number = found = 0
    with open(prefix + ".record_identity.tsv", "w") as out:
        out.write("record_number\tread_name\ttranscript_id\tmatches\tmismatches\tinserted\tdeleted\tidentity\n")
        for line in sys.stdin:
            if line.startswith("@"):
                continue
            number += 1
            if number not in wanted:
                continue
            f = line.split("\t", 6)
            if (f[0], f[2], f[3]) != wanted[number]:
                raise SystemExit(f"record {number}: {(f[0], f[2], f[3])} is not {wanted[number]}")
            c = counts(f[5])
            if c["M"]:
                raise SystemExit(f"record {number} has M in its CIGAR string; --eqx alignments are needed")
            total = c["="] + c["X"] + c["I"] + c["D"]
            out.write(f"{number}\t{f[0]}\t{f[2]}\t{c['=']}\t{c['X']}\t{c['I']}\t{c['D']}\t{c['='] / total:.5f}\n")
            found += 1
    if found != len(wanted):
        raise SystemExit(f"{len(wanted) - found} supporting records are not in the SAM input")
    print(f"{found} supporting records of {number} read", file=sys.stderr)


def hits(evidence, support, prefix):
    called = {(r["transcript_id"], r["junction_index"]) for r in rows(support) if r["meets_min_support"] == "yes"}
    pairs = set()
    for row in rows(evidence):
        if (row["transcript_id"], row["junction_index"]) in called:
            pairs.add((row["read_name"], row["transcript_id"]))
    best = {}
    records = defaultdict(int)
    number = 0
    for line in sys.stdin:
        if line.startswith("@"):
            continue
        number += 1
        f = line.split("\t", 6)
        key = (f[0], f[2])
        if key not in pairs:
            continue
        records[key] += 1
        c = counts(f[5])
        aligned = c["="] + c["X"] + c["D"]
        total = c["="] + c["X"] + c["I"] + c["D"]
        if key not in best or aligned > best[key][0]:
            best[key] = (aligned, c["="] / total if total else 0.0)
    if not number:
        raise SystemExit("no SAM records on standard input")
    with open(prefix + ".hifi_hits.tsv", "w") as out:
        out.write("read_name\ttranscript_id\thifi_records\tlongest_aligned_transcript_bases\tidentity_of_longest\n")
        for key in sorted(pairs):
            if key in best:
                out.write(f"{key[0]}\t{key[1]}\t{records[key]}\t{best[key][0]}\t{best[key][1]:.5f}\n")
            else:
                out.write(f"{key[0]}\t{key[1]}\t0\t.\t.\n")
    print(f"{len(pairs)} read and transcript pairs, {len(best)} with a map-hifi record, {number} records read", file=sys.stderr)


def summarize(ont_reach, hifi_reach, final, prefix, evidence):
    # identity at aligned bases: matches / (matches + mismatches). Inserted and deleted bases are left
    # out, because a read that holds an intron shows it as a long insertion against the transcript.
    ident = {}
    for row in rows(prefix + ".record_identity.tsv"):
        ident[int(row["record_number"])] = int(row["matches"]) / (int(row["matches"]) + int(row["mismatches"]))
    hit = {}
    for row in rows(prefix + ".hifi_hits.tsv"):
        hit[(row["read_name"], row["transcript_id"])] = int(row["hifi_records"])
    hifi = {(r["transcript_id"], r["junction_index"]): r for r in rows(hifi_reach)}
    with open(final) as handle:
        final_genes = {line.split("\t", 1)[0] for line in handle if line.strip()}
    per_junction = defaultdict(lambda: ([], set()))
    for row in rows(evidence):
        key = (row["transcript_id"], row["junction_index"])
        per_junction[key][0].append(ident[int(row["record_number"])])
        per_junction[key][1].add(row["read_name"])
    table = []
    for r in rows(ont_reach):
        if r["meets_min_support"] != "yes":
            continue
        key = (r["transcript_id"], r["junction_index"])
        other = hifi.get(key)
        fate = "no_support" if other is None else ("called" if other["meets_min_support"] == "yes" else "support_not_called")
        identities, reads = per_junction[key]
        with_hit = sum(1 for name in reads if hit.get((name, key[0]), 0) > 0)
        table.append(
            {
                "gene_id": r["gene_id"],
                "transcript_id": key[0],
                "junction_index": key[1],
                "group": r["group"],
                "short_reach": float(r["median_reach"]) <= 15,
                "in_final_table": r["gene_id"] in final_genes,
                "ont_molecules": int(r["molecules"]),
                "ont_median_reach": float(r["median_reach"]),
                "hifi_fate": fate,
                "hifi_molecules": other["molecules"] if other else "0",
                "median_identity_at_aligned_bases_ont_records": statistics.median(identities),
                "supporting_reads": len(reads),
                "supporting_reads_with_a_hifi_record_on_the_transcript": with_hit,
            }
        )
    with open(prefix + ".junction_fates.tsv", "w") as out:
        out.write("\t".join(table[0]) + "\n")
        for row in table:
            out.write("\t".join(f"{v:.5f}" if isinstance(v, float) and k == "median_identity_at_aligned_bases_ont_records" else str(v) for k, v in row.items()) + "\n")

    def describe(members):
        values = sorted(m["median_identity_at_aligned_bases_ont_records"] for m in members)
        q = statistics.quantiles(values, n=4, method="inclusive") if len(values) > 1 else values * 3
        reads = sum(m["supporting_reads"] for m in members)
        with_hit = sum(m["supporting_reads_with_a_hifi_record_on_the_transcript"] for m in members)
        return {
            "junctions": len(members),
            "median_identity_minimum": round(values[0], 4),
            "median_identity_quartile_1": round(q[0], 4),
            "median_identity_median": round(q[1], 4),
            "median_identity_quartile_3": round(q[2], 4),
            "median_identity_maximum": round(values[-1], 4),
            "junctions_with_median_identity_under_0.97": sum(v < 0.97 for v in values),
            "junctions_with_median_identity_0.99_or_more": sum(v >= 0.99 for v in values),
            "supporting_read_junction_pairs": reads,
            "of_those_with_a_map_hifi_record_on_the_transcript": with_hit,
        }

    result = {"by_group_and_fate": {}, "final_table_genes": {}}
    for group in ("distant", "parent_only", "none"):
        for label, short in (("median reach over 15", False), ("median reach 15 or less", True)):
            for fate in ("called", "support_not_called", "no_support"):
                members = [m for m in table if m["group"] == group and m["short_reach"] == short and m["hifi_fate"] == fate]
                if members:
                    result["by_group_and_fate"][f"{group}, {label}, {fate}"] = describe(members)
    genes = defaultdict(list)
    for m in table:
        if m["in_final_table"]:
            genes[m["gene_id"]].append(m)
    kept = {g for g, ms in genes.items() if any(m["hifi_fate"] == "called" for m in ms)}
    for label, names in (("with_a_called_junction_in_hifi_eqx", kept), ("without", set(genes) - kept)):
        values = sorted(statistics.median(m["median_identity_at_aligned_bases_ont_records"] for m in genes[g]) for g in names)
        q = statistics.quantiles(values, n=4, method="inclusive")
        result["final_table_genes"][label] = {
            "genes": len(values),
            "gene_identity_minimum": round(values[0], 4),
            "gene_identity_quartile_1": round(q[0], 4),
            "gene_identity_median": round(q[1], 4),
            "gene_identity_quartile_3": round(q[2], 4),
            "gene_identity_maximum": round(values[-1], 4),
            "genes_with_identity_under_0.97": sum(v < 0.97 for v in values),
            "genes_with_identity_0.99_or_more": sum(v >= 0.99 for v in values),
        }
    with open(prefix + ".summary.json", "w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    mode = sys.argv[1] if len(sys.argv) > 1 else ""
    if mode == "identity" and len(sys.argv) == 4:
        identity(*sys.argv[2:])
    elif mode == "hits" and len(sys.argv) == 5:
        hits(*sys.argv[2:])
    elif mode == "summarize" and len(sys.argv) == 7:
        summarize(*sys.argv[2:])
    else:
        raise SystemExit(__doc__)
