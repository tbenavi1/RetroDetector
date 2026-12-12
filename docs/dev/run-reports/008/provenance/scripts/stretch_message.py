#!/usr/bin/env python3
"""Run 008: which copy of a file holds the error message of the archive's server in a stretch.

    stretch_message.py STRETCHES.tsv OUT.tsv LABEL=FILE [LABEL=FILE ...]

Written by the HPC agent. For each stretch of compare_bytes.py it reads the bytes of the stretch
from each copy, with 300 bytes before and after, and says whether they hold the text
"<Error><Code>ConnectionClosedException</Code>". For a copy that holds it, it writes the message
itself, from "<Error>" to "</Error>", which is text of the server and no byte of the file. It
writes no other byte of a file, and decompresses nothing.
"""
import sys

stretches, out_path, *copies = sys.argv[1:]
MESSAGE = b"<Error><Code>ConnectionClosedException</Code>"
with open(out_path, "w") as out:
    out.write("first_byte\tlast_byte\tcopy\tholds_the_message\tfirst_byte_of_the_message\tbytes_of_the_message\tmessage\n")
    for line in open(stretches):
        if line.startswith(("#", "first")):
            continue
        a, b = (int(x) for x in line.split("\t")[:2])
        for copy in copies:
            label, path = copy.split("=", 1)
            with open(path, "rb") as handle:
                start = max(a - 1 - 300, 0)
                handle.seek(start)
                around = handle.read(b - a + 1 + 600)
            at = around.find(MESSAGE)
            if at < 0:
                out.write(f"{a}\t{b}\t{label}\tno\t.\t.\t.\n")
                continue
            end = around.find(b"</Error>", at) + len(b"</Error>")
            text = around[at:end].decode("ascii")
            out.write(f"{a}\t{b}\t{label}\tyes\t{start + at + 1}\t{len(text)}\t{text}\n")
