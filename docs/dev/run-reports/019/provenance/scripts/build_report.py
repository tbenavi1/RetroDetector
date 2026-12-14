#!/usr/bin/env python3
"""Run 019: put the report together from its template and the generated fragments.

    build_report.py TEMPLATE TABLES_DIR RUN_DIR LEFT SEARCH OUT

``<!--INCLUDE:name-->`` is replaced by ``TABLES_DIR/name.md``, which ``report_tables.py`` or the
assembly script wrote. ``<!--FILE:path-->`` is replaced by the text of ``RUN_DIR/path`` in a code
block. ``<!--LEFT_COUNT-->`` and ``<!--LEFT_TABLE-->`` are made from ``LEFT``, the table of the
files that stay on the cluster. ``<!--SEARCH-->`` is replaced by the text of ``SEARCH`` in a code
block. The script stops if a marker is left over, or if a line of prose of the template carries
none of the four labels.
"""

from __future__ import annotations

import csv
import re
import sys
from collections import defaultdict
from pathlib import Path

template, tables, run, left_path, search, out = (Path(p) for p in sys.argv[1:7])
LABELS = ("**[ran]**", "**[read]**", "**[inferred]**", "**[proposed]**")


def rows_of(path):
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def left_table():
    by = defaultdict(lambda: [0, 0, 0])
    for row in rows_of(left_path):
        folder = row["path_under_work"].split("/")[0] + "/"
        by[folder][0] += 1
        by[folder][1] += int(row["bytes"])
        by[folder][2] += row["copy_on_project_storage"] != "."
    lines = ["| Folder of `work/` | Files | Bytes | Of them with a verified copy on project storage |", "|---|---:|---:|---:|"]
    for folder in sorted(by):
        files, size, copied = by[folder]
        lines.append(f"| `{folder}` | {files:,} | {size:,} | {copied:,} |")
    return "\n".join(lines) + "\n"


def left_count():
    rows = rows_of(left_path)
    return f"{len(rows):,} files, {sum(int(r['bytes']) for r in rows):,} bytes"


text = template.read_text()
check = []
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
text = text.replace("<!--SEARCH-->", "```\n" + search.read_text().rstrip() + "\n```\n")
left = re.findall(r"<!--[A-Z_]+(?::[^>]*)?-->", text)
if left:
    sys.exit(f"markers left over: {left}")
out.write_text(text.rstrip() + "\n")
print(f"{out}: {len(text.splitlines()):,} lines, {len(text.encode()):,} bytes")
