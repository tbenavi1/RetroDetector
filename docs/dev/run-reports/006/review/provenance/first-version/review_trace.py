#!/usr/bin/env python3
"""Run 006, the review agent's draw: follow read bases through the records of each reading.

    review_trace.py DRAW.tsv JUNCTIONS.tsv GENOME.sam TRANSCRIPT.sam EVIDENCE.tsv SHOW_RECORDS.py OUT_PREFIX

Written by the HPC agent. It reads the CIGAR of each record with the function ``operations`` of
``show_records.py`` of the checkout, which it imports and does not change, so read bases are
counted as that script counts them: in the read as it was sequenced, hard clips included.

For each line of the draw it writes

- OUT_PREFIX.genome_records.tsv: every genome record of the read, with what it covers of the read
  and of the genome, and what it has at the intron of the junction
- OUT_PREFIX.read_bases.tsv: the four read bases of the line (the two central ones and the two
  probes) in every genome record of the read: the operation that holds each and its genome base
- OUT_PREFIX.transcript_records.tsv: the records of the read on the transcript of the line

Nothing is decided here, and no result of the stage is changed.
"""

from __future__ import annotations

import csv
import importlib.util
import sys

draw_path, junctions_path, genome_sam, transcript_sam, evidence_path, show_records, prefix = sys.argv[1:8]
spec = importlib.util.spec_from_file_location("show_records", show_records)
shown = importlib.util.module_from_spec(spec)
spec.loader.exec_module(shown)


def table(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


draw = table(draw_path)
names = {line["read_name"] for line in draw}
wanted = {(line["transcript_id"], line["junction_index"]) for line in draw}
introns = {}
with open(junctions_path, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
        if (row["transcript_id"], row["junction_index"]) in wanted:
            introns[(row["transcript_id"], row["junction_index"])] = row

genome = {name: [] for name in names}
with open(genome_sam) as handle:
    number = 0
    for text in handle:
        if text.startswith("@"):
            continue
        number += 1
        fields = text.split("\t", 6)
        if fields[0] in names:
            genome[fields[0]].append((number, fields[:6]))

transcript = {name: [] for name in names}
with open(transcript_sam) as handle:
    for text in handle:
        fields = text.split("\t", 6)
        transcript[fields[0]].append(fields[:6])

evidence = {}
numbers = {line["record_number"] for line in draw}
with open(evidence_path, newline="") as handle:
    for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
        if row["record_number"] in numbers and row["read_name"] in names:
            evidence[(row["record_number"], row["read_name"], row["transcript_id"], row["junction_index"])] = row


def kind(flag):
    return "secondary" if flag & 256 else "supplementary" if flag & 2048 else "primary"


def where(position, contig, intron):
    """A genome base against the intron of the junction."""
    start, end = int(intron["intron_start"]), int(intron["intron_end"])
    if contig != intron["contig"]:
        return "another contig"
    if position < start:
        return f"{start - position} before the first base of the intron"
    if position > end:
        return f"{position - end} after the last base of the intron"
    return f"in the intron, base {position - start + 1} of {end - start + 1}"


def base_of(span, on_reference, reverse, position):
    """The read base that is aligned to a reference base of an M, = or X operation."""
    return span[1] - (position - on_reference[0]) if reverse else span[0] + (position - on_reference[0])


records_out = open(prefix + ".genome_records.tsv", "x")
bases_out = open(prefix + ".read_bases.tsv", "x")
transcript_out = open(prefix + ".transcript_records.tsv", "x")
print("reading", "read_name", "record", "flag", "kind", "contig", "first", "last", "strand", "operations", "read_length_by_cigar",
      "read_first_aligned", "read_last_aligned", "is_record_before", "is_record_after", "on_the_contig_of_the_intron",
      "intron_bases_aligned", "read_bases_at_the_intron", "intron_bases_deleted", "intron_bases_skipped", "covers_the_whole_intron_span",
      sep="\t", file=records_out)
print("reading", "read_name", "which", "read_base", "record", "kind", "is_the_record_of_the_table", "operation", "operation_read_bases",
      "operation_reference", "contig", "genome_base", "against_the_intron", "genome_column_of_the_table", "same_as_the_table",
      sep="\t", file=bases_out)
print("reading", "read_name", "transcript_id", "flag", "kind", "strand", "position", "mapq", "cigar", "is_the_record_of_the_line",
      sep="\t", file=transcript_out)

for reading, line in enumerate(draw, 1):
    intron = introns[(line["transcript_id"], line["junction_index"])]
    start, end = int(intron["intron_start"]), int(intron["intron_end"])
    for number, fields in genome[line["read_name"]]:
        flag = int(fields[1])
        if flag & 4 or fields[5] == "*":
            print(reading, line["read_name"], number, flag, "unmapped", *["."] * 16, sep="\t", file=records_out)
            continue
        reverse = bool(flag & 16)
        found = list(shown.operations(fields[5], int(fields[3]), reverse))
        last = found[-1][2][0]
        found = found[:-1]
        whole = sum(length for length, code, *_ in found if code in "MIS=XH")
        aligned = [span for _l, code, _r, span, _b in found if code in "MI=X"]
        low, high = min(s[0] for s in aligned), max(s[1] for s in aligned)
        same_contig = fields[2] == intron["contig"]
        in_intron = deleted = skipped = 0
        at_intron = []
        if same_contig:
            for length, code, on_reference, span, _beside in found:
                if on_reference is None:
                    continue
                first, final = max(on_reference[0], start), min(on_reference[1], end)
                if first > final:
                    continue
                if code in "M=X":
                    in_intron += final - first + 1
                    pair = sorted((base_of(span, on_reference, reverse, first), base_of(span, on_reference, reverse, final)))
                    at_intron.append(f"{pair[0]}-{pair[1]}")
                elif code == "D":
                    deleted += final - first + 1
                elif code == "N":
                    skipped += final - first + 1
        covers = same_contig and int(fields[3]) <= start and last >= end
        print(reading, line["read_name"], number, flag, kind(flag), fields[2], fields[3], last, "-" if reverse else "+", len(found), whole,
              low, high, "yes" if str(number) == line["record_before"] else "no", "yes" if str(number) == line["record_after"] else "no",
              "yes" if same_contig else "no", in_intron, ",".join(at_intron) or ".", deleted, skipped, "yes" if covers else "no",
              sep="\t", file=records_out)
        for which, column, of_table in (("read_base_before", "record_before", None), ("read_base_after", "record_after", None),
                                        ("probe_before", "record_before", "genome_before"), ("probe_after", "record_after", "genome_after")):
            base = int(line[which])
            for length, code, on_reference, span, _beside in found:
                if span is None or not span[0] <= base <= span[1]:
                    continue
                position = "."
                against = "."
                if code in "M=X":
                    position = on_reference[0] + (span[1] - base if reverse else base - span[0])
                    against = where(position, fields[2], intron)
                reference = "." if on_reference is None else f"{on_reference[0]}-{on_reference[1]}"
                given = line[of_table] if of_table else "."
                the_record = str(number) == line[column]
                same = "."
                if of_table and the_record:
                    same = "yes" if given == f"{fields[2]}:{position}" else "no"
                print(reading, line["read_name"], which, base, number, kind(flag), "yes" if the_record else "no", f"{length}{code}",
                      f"{span[0]}-{span[1]}", reference, fields[2], position, against, given, same, sep="\t", file=bases_out)
    row = evidence.get((line["record_number"], line["read_name"], line["transcript_id"], line["junction_index"]))
    for fields in transcript[line["read_name"]]:
        if fields[2] != line["transcript_id"]:
            continue
        flag = int(fields[1])
        of_line = "."
        if row is not None:
            of_line = "yes" if (row["flag"], row["alignment_start"]) == (fields[1], fields[3]) else "no"
        print(reading, line["read_name"], fields[2], flag, kind(flag), "-" if flag & 16 else "+", fields[3], fields[4], fields[5], of_line,
              sep="\t", file=transcript_out)
    if row is None:
        print(f"reading {reading}: no line of the evidence table for record {line['record_number']}", file=sys.stderr)
for handle in (records_out, bases_out, transcript_out):
    handle.close()
print("readings", len(draw), "reads", len(names), "genome records", sum(len(v) for v in genome.values()),
      "transcript records", sum(len(v) for v in transcript.values()))
