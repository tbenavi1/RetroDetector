#!/usr/bin/env python3
"""Run 008: where two files of the same size differ, as stretches of bytes.

    compare_bytes.py FILE_A FILE_B OUT.tsv

Written by the HPC agent. It reads the two files as bytes, 4,096 at a time, and writes one line
for each stretch of blocks that differ: the first and the last byte that differ (counted from 1,
as `cmp` counts), the bytes between them, and how many of those differ. It decompresses nothing
and does not know what the bytes are. It is `cmp` that does not stop at the first difference.
"""

from __future__ import annotations

import os
import sys

a_path, b_path, out_path = sys.argv[1:4]
BLOCK = 4096
CHUNK = BLOCK * 2048
size_a, size_b = os.path.getsize(a_path), os.path.getsize(b_path)
stretches = []  # [first byte, last byte, bytes that differ, blocks that differ]
with open(a_path, "rb") as a, open(b_path, "rb") as b:
    offset = 0
    while True:
        x, y = a.read(CHUNK), b.read(CHUNK)
        if not x and not y:
            break
        if x != y:
            for start in range(0, max(len(x), len(y)), BLOCK):
                p, q = x[start:start + BLOCK], y[start:start + BLOCK]
                if p == q:
                    continue
                where = [i for i, (c, d) in enumerate(zip(p, q)) if c != d]
                count = len(where) + abs(len(p) - len(q))
                first = offset + start + (where[0] if where else min(len(p), len(q))) + 1
                last = offset + start + max(where[-1] if where else 0, max(len(p), len(q)) - 1 if len(p) != len(q) else 0) + 1
                block = (offset + start) // BLOCK
                if stretches and stretches[-1][4] == block - 1:
                    stretches[-1][1] = last
                    stretches[-1][2] += count
                    stretches[-1][3] += 1
                    stretches[-1][4] = block
                else:
                    stretches.append([first, last, count, 1, block])
        offset += max(len(x), len(y))
with open(out_path, "w") as out:
    out.write(f"# {a_path}\t{size_a} bytes\n# {b_path}\t{size_b} bytes\n")
    out.write("first_byte_that_differs\tlast_byte_that_differs\tbytes_from_first_to_last\tbytes_that_differ\tblocks_of_4096_that_differ\n")
    for first, last, count, blocks, _block in stretches:
        out.write(f"{first}\t{last}\t{last - first + 1}\t{count}\t{blocks}\n")
print(f"{len(stretches)} stretches, {sum(s[2] for s in stretches)} bytes that differ, of {size_a} and {size_b} bytes", file=sys.stderr)
