#!/usr/bin/env python3
"""Run 013: put the report together from its template and the generated tables.

    build_report.py TEMPLATE TABLES_DIR RUN_DIR LEFT OUT

``<!--INCLUDE:name-->`` is replaced by ``TABLES_DIR/name.md``, which ``report_tables.py`` wrote.
``<!--FILE:path-->`` is replaced by the text of ``RUN_DIR/path`` in a code block.
``<!--LEFT_COUNT-->`` and ``<!--LEFT_TABLE-->`` are made from ``LEFT, a table of path, bytes, lines, and sha256``.
The script stops if a marker is left over, or if a line of prose of the template carries none of
the four labels.
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

template, tables, run, left_path, out = (Path(p) for p in sys.argv[1:6])
LABELS = ("**[ran]**", "**[read]**", "**[inferred]**", "**[proposed]**")


def rows_of(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def left_table():
    lines = ["| Path | Bytes | Lines | SHA-256 |", "|---|---:|---:|---|"]
    for row in rows_of(left_path):
        count = row["lines"] if row["lines"] == "." else f"{int(row['lines']):,}"
        lines.append(f"| `{row['path']}` | {int(row['bytes']):,} | {count} | `{row['sha256']}` |")
    return "\n".join(lines) + "\n"


def left_count():
    rows = rows_of(left_path)
    return f"{len(rows)} files, {sum(int(r['bytes']) for r in rows):,} bytes"


text = template.read_text()
check = []  # the template's own prose, to be checked for labels
in_code = False
for line in text.split("\n"):
    if line.startswith("```"):
        in_code = not in_code
        continue
    stripped = line.strip()
    if in_code or not stripped or stripped.startswith(("|", "#", "<!--", "For:", "Written by:", "Specification:")):
        continue
    if not any(label in line for label in LABELS):
        check.append(line)
if check:
    sys.exit("lines of the template without a label:\n" + "\n".join(check))

text = re.sub(r"<!--INCLUDE:([A-Za-z0-9_]+)-->", lambda m: (tables / f"{m[1]}.md").read_text().rstrip() + "\n", text)
text = re.sub(r"<!--FILE:([^>]+?)-->", lambda m: ("```sh\n" if m[1].endswith((".sh", ".sbatch")) else "```\n") + (run / m[1]).read_text().rstrip() + "\n```\n", text)
text = text.replace("<!--LEFT_TABLE-->", left_table()).replace("<!--LEFT_COUNT-->", left_count())
left = re.findall(r"<!--[A-Z_]+(?::[^>]*)?-->", text)
if left:
    sys.exit(f"markers left over: {left}")
out.write_text(text.rstrip() + "\n")
print(f"{out}: {len(text.splitlines()):,} lines, {len(text.encode()):,} bytes")
