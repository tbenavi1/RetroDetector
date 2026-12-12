#!/usr/bin/env python3
"""Run 008: what kind of bytes each copy has in the stretches where two copies differ.

    stretch_bytes.py STRETCHES.tsv FILE_A FILE_B OUT.tsv

Written by the HPC agent. For each stretch of compare_bytes.py it reads the bytes of the stretch
from each file and counts how many are zero and how many values of a byte there are. It prints
no byte, decompresses nothing, and reads nothing outside the stretches.
"""
import sys

stretches, a_path, b_path, out_path = sys.argv[1:5]
with open(out_path, "w") as out:
    out.write("first_byte\tbytes\tfile\tzero_bytes\tvalues_of_a_byte\tlongest_run_of_one_value\n")
    for line in open(stretches):
        if line.startswith(("#", "first")):
            continue
        first, last = (int(x) for x in line.split("\t")[:2])
        for path in (a_path, b_path):
            with open(path, "rb") as handle:
                handle.seek(first - 1)
                data = handle.read(last - first + 1)
            run = best = 1
            for x, y in zip(data, data[1:]):
                run = run + 1 if x == y else 1
                best = max(best, run)
            out.write(f"{first}\t{len(data)}\t{path}\t{data.count(0)}\t{len(set(data))}\t{best}\n")
