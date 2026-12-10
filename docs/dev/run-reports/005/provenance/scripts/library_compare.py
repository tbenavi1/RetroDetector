#!/usr/bin/env python3
"""Run 005: describe FASTA libraries of elements and compare them record by record.

    library_compare.py NAME=FILE [NAME=FILE ...]

Files may be gzip-compressed. Prints, for each file, the records, the bases, and the longest
record, and for each pair how many records have the same name, the same sequence (case ignored),
or both. Run with ``python -I``: the files are downloads.
"""
import gzip
import hashlib
import sys


def records(path):
    opener = gzip.open if path.endswith(".gz") else open
    name, parts, out = None, [], {}
    with opener(path, "rt") as handle:
        for line in handle:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if name is not None:
                    out[name] = "".join(parts).upper()
                name, parts = line[1:], []
                if name in out:
                    sys.exit(f"{path}: the name {name} occurs twice")
            else:
                parts.append(line.strip())
    if name is not None:
        out[name] = "".join(parts).upper()
    return out


files = dict(arg.split("=", 1) for arg in sys.argv[1:])
data = {name: records(path) for name, path in files.items()}
for name, recs in data.items():
    letters = set("".join(recs.values()))
    print(f"{name}\trecords {len(recs)}\tbases {sum(map(len, recs.values()))}\tlongest {max(map(len, recs.values()))}\tshortest {min(map(len, recs.values()))}\tletters {''.join(sorted(letters))}")
    print(f"{name}\tfirst headers: " + " | ".join(list(recs)[:3]))
names = list(data)
for i, a in enumerate(names):
    for b in names[i + 1:]:
        ha = {hashlib.sha256(s.encode()).hexdigest(): n for n, s in data[a].items()}
        hb = {hashlib.sha256(s.encode()).hexdigest(): n for n, s in data[b].items()}
        ida = {n.split()[0].split("#")[0]: n for n in data[a]}
        idb = {n.split()[0].split("#")[0]: n for n in data[b]}
        both = set(ida) & set(idb)
        same = sum(data[a][ida[k]] == data[b][idb[k]] for k in both)
        print(f"{a} and {b}\tsame first word of the header {len(both)}\tof them same sequence {same}\tsequences of {a} found in {b} under any name {len(set(ha) & set(hb))}\tonly in {a} {len(set(ha) - set(hb))}\tonly in {b} {len(set(hb) - set(ha))}")
