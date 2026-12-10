#!/usr/bin/env python3
"""Run 005: one line per record of the FlyBase canonical set of transposable elements.

    flybase_records.py SET.fa SET.gff DMEL.fa OUT.tsv

The FASTA file names each record by its FlyBase identifier (FBte...). The GFF file of the same
set has one line per record with ``ID=``, ``name=``, ``source=``, ``type=``, and ``subtype=``.
The table joins the two: identifier, name, type, subtype, source, length. Some records have no
such line, and their four columns hold a dot. ``DMEL.fa`` is the file of the same repository with
the *D. melanogaster* records under their family names; ``dmel_file_header`` is the header of the
record there with the same sequence, or a dot. The script stops if a length differs between the
FASTA file and the GFF file. Run with ``python -I``.
"""
import sys

fasta, gff, dmel, out = sys.argv[1:5]


def sequences(path):
    found, name = {}, None
    with open(path) as handle:
        for line in handle:
            if line.startswith(">"):
                name = line[1:].strip()
                found[name] = []
            else:
                found[name].append(line.strip().upper())
    return {name: "".join(parts) for name, parts in found.items()}


by_sequence = {sequence: name for name, sequence in sequences(dmel).items()}
whole = sequences(fasta)
lengths, name = {}, None
with open(fasta) as handle:
    for line in handle:
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in lengths:
                sys.exit(f"{name} occurs twice")
            lengths[name] = 0
        else:
            lengths[name] += len(line.strip())
facts = {}
with open(gff) as handle:
    for line in handle:
        if line.startswith("#"):
            continue
        fields = line.rstrip("\n").split("\t")
        if len(fields) < 9 or not fields[8].startswith("ID="):
            continue
        tags = dict(part.split("=", 1) for part in fields[8].split(";") if "=" in part)
        if tags["ID"] != fields[0]:
            continue
        if fields[0] in facts:
            sys.exit(f"{fields[0]} has two lines with an ID")
        facts[fields[0]] = (tags.get("name", "."), tags.get("type", "."), tags.get("subtype", "."), tags.get("source", "."), int(fields[4]) - int(fields[3]) + 1)
with open(out, "w") as handle:
    handle.write("record\tname\ttype\tsubtype\tsource\tlength\tdmel_file_header\n")
    without = 0
    for record, length in lengths.items():
        if record in facts and facts[record][4] != length:
            sys.exit(f"{record}: {length} bases in the FASTA file and {facts[record][4]} in the GFF file")
        without += record not in facts
        four = facts[record][:4] if record in facts else (".", ".", ".", ".")
        handle.write("\t".join([record, *four, str(length), by_sequence.get(whole[record], ".")]) + "\n")
print(f"{len(lengths)} records, {sum(lengths.values())} bases, {without} without a line in the GFF file, "
      f"{sum(whole[r] in by_sequence for r in lengths)} with the same sequence in the D. melanogaster file")
