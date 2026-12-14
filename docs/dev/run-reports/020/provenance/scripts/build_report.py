#!/usr/bin/env python3
"""Run 020: put the report together from its template and the generated fragments.

    build_report.py TEMPLATE TABLES_DIR RUN_DIR LEFT SLURM_OUT OUT

``<!--INCLUDE:name-->`` is replaced by ``TABLES_DIR/name.md``. ``<!--FILE:path-->`` is replaced by
the text of ``RUN_DIR/path`` in a code block, and ``<!--FILE:SLURM_OUT-->`` by the text of
``SLURM_OUT``. ``<!--LEFT_TABLE-->`` is made from ``LEFT``. The script stops if a marker is left
over, or if a line of prose of the template carries none of the four labels.
"""
import csv
import re
import sys
from pathlib import Path

template, tables, run, left_path, slurm_out, out = (Path(p) for p in sys.argv[1:7])
LABELS = ("**[ran]**", "**[read]**", "**[inferred]**", "**[proposed]**")
text = template.read_text()
check, in_code = [], False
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


def left_table():
    lines = ["| Path | Bytes | Lines | SHA-256 |", "|---|---:|---:|---|"]
    with open(left_path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            lines.append(f"| `{row['path']}` | {int(row['bytes']):,} | {int(row['lines']):,} | `{row['sha256']}` |")
    return "\n".join(lines) + "\n"


def file_block(name):
    path = slurm_out if name == "SLURM_OUT" else run / name
    return ("```sh\n" if name.endswith((".sh", ".sbatch")) else "```\n") + path.read_text().rstrip() + "\n```\n"


text = re.sub(r"<!--INCLUDE:([A-Za-z0-9_]+)-->\n", lambda m: (tables / f"{m[1]}.md").read_text().rstrip() + "\n" if (tables / f"{m[1]}.md").read_text().strip() else "", text)
text = re.sub(r"<!--FILE:([^>]+?)-->", lambda m: file_block(m[1]), text)
text = text.replace("<!--LEFT_TABLE-->", left_table())
text = re.sub(r"\n{3,}", "\n\n", text)
left = re.findall(r"<!--[A-Z_]+(?::[^>]*)?-->", text)
if left:
    sys.exit(f"markers left over: {left}")
out.write_text(text.rstrip() + "\n")
print(f"{out}: {len(text.splitlines()):,} lines, {len(text.encode()):,} bytes")
