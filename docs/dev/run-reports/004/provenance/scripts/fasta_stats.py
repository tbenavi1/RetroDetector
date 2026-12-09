#!/usr/bin/env python3
"""Run 004, step A: sequences, bases, and N bases of a plain FASTA file. Written by the HPC agent.

    fasta_stats.py NAME FILE.fa  ->  one tab-separated line, and FILE.fa.sequences.tsv (name, length, N bases)
"""
import sys

name, path = sys.argv[1], sys.argv[2]
sequences = []
current = None
length = n_bases = 0
other = 0
with open(path, "rb") as handle:
    for line in handle:
        if line.startswith(b">"):
            if current is not None:
                sequences.append((current, length, n_bases))
            current = line[1:].split()[0].decode()
            length = n_bases = 0
        else:
            line = line.rstrip(b"\r\n")
            length += len(line)
            n_bases += line.count(b"N") + line.count(b"n")
            other += len(line) - sum(line.count(c) for c in b"ACGTNacgtn")
if current is not None:
    sequences.append((current, length, n_bases))
with open(path + ".sequences.tsv", "w") as out:
    out.write("sequence\tlength\tn_bases\n")
    for row in sequences:
        out.write("\t".join(map(str, row)) + "\n")
total = sum(row[1] for row in sequences)
print(
    name, len(sequences), total, sum(row[2] for row in sequences),
    sum(1 for row in sequences if row[2]), other, max(row[1] for row in sequences), sep="\t",
)
