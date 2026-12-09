#!/usr/bin/env python3
"""Run 004: put the report together from its template and the generated tables.

    build_report.py TEMPLATE TABLES_DIR RUN_DIR OUT

``<!--INCLUDE:name-->`` is replaced by a generated table file of TABLES_DIR, or by the parts of
one that are named in INCLUDES below (a part is a ``####`` heading and what follows it).
Generated prose lines get the label **[ran]**, since each is a count or a measurement of a file
of the run; the few lines that state a definition get **[read]** (LABELS below).
Table rows carry no label: the report says at its top that tables are **[ran]**.
``<!--FILE:path-->`` is replaced by the text of ``RUN_DIR/path`` in a code block.
``<!--LEFT_COUNT-->``, ``<!--LEFT_TABLE-->`` and ``<!--LEFT_FULL-->`` are made from
``RUN_DIR/work/logs/left_on_cluster.tsv``.
"""

from __future__ import annotations

import csv
import re
import sys
from pathlib import Path

template, tables, run, out = (Path(p) for p in sys.argv[1:5])

# name in the template -> (file of TABLES_DIR, the starts of the headings to take)
INCLUDES = {
    "candidates_k11": ("candidates", ["Candidates, `k11_w3`"]),
    "candidates_extra": ("candidates", ["Candidates, `k13_w5`", "Candidates, `k15_w5`"]),
    "places_k11": ("places", ["Places, `k11_w3`"]),
    "places_extra": ("places", ["Places, `k13_w5`", "Places, `k15_w5`"]),
    "places_compare": ("places", ["Places of two seed settings"]),
    "x_groups_places": ("x_groups", ["Places by gene group"]),
    "x_groups_only": ("x_groups", ["Places that only one"]),
    "x_groups_states": ("x_groups", ["States by gene group", "Reasons for `unknown`"]),
    "alleles_g1g2": ("alleles", ["G1.", "G2."]),
    "alleles_g3": ("alleles", ["G3."]),
    "alleles_g4g5": ("alleles", ["G4.", "G5."]),
    "alleles_g6": ("alleles", ["G6."]),
}

# generated lines that are not a count: start of the line -> what to put at its end
LABELS = {
    "- `ref`: rows without the intron": "**[read]** (the summary script)",
    "- `iso1`: rows without the intron": "**[read]** (the summary script)",
    "- `a4`: rows without the intron": "**[read]** (the summary script)",
    "- `a4old`: rows without the intron": "**[read]** (the summary script)",
    "A place is shared when": "**[read]** (`compare_places.py`)",
    "A place belongs to the first group": "**[ran]** (the rule of `extra_tables.py`)",
    "A place that names several genes": "**[ran]** for the counting rule, **[read]** for the names",
    "77 of 953 places of `ref` lie at the annotated gene": "**[ran]** for the count, **[inferred]** for the second sentence",
}


def labelled(text: str) -> str:
    lines = []
    in_code = False
    for line in text.split("\n"):
        if line.startswith("```"):
            in_code = not in_code
            lines.append(line)
            continue
        stripped = line.strip()
        if in_code or not stripped or stripped.startswith(("|", "#", "<!--")):
            lines.append(line)
            continue
        override = next((label for start, label in LABELS.items() if stripped.startswith(start)), None)
        if override:
            line = line.rstrip() + " " + override
        elif stripped.endswith(":"):
            line = line.rstrip()[:-1] + " **[ran]**:"
        else:
            line = line.rstrip() + " **[ran]**"
        lines.append(line)
    return "\n".join(lines)


def parts(text: str, starts: list[str]) -> str:
    blocks = re.split(r"(?m)^(?=#### )", text)
    kept = [b for b in blocks if b.startswith("#### ") and any(b[5:].startswith(s) for s in starts)]
    if len(kept) != len(starts):
        raise SystemExit(f"headings not found: {starts}")
    return "".join(kept)


def include(match: re.Match) -> str:
    name = match.group(1)
    if name in INCLUDES:
        file, starts = INCLUDES[name]
        text = parts((tables / f"{file}.md").read_text(), starts)
    else:
        text = (tables / f"{name}.md").read_text()
    text = re.sub(r"<!-- section: [a-z_0-9]+ -->\n", "", text)
    return labelled(text).strip("\n")


def file_block(match: re.Match) -> str:
    return "```\n" + (run / match.group(1)).read_text().rstrip("\n") + "\n```"


def kind(path: str) -> str:
    if path.startswith("fa/"):
        return "The four FASTA files (`fa/`)"
    if path.startswith("downloads/"):
        return "The three downloads from NCBI (`downloads/*/*_genomic.fna.gz`)"
    if path.endswith(".bam"):
        return "BAM files of the transcript alignments (`aln/`, `pilot/`, `extra/`)"
    if path.startswith("ann/"):
        return "Annotation tables and transcript FASTA of step B (`ann/fly/`)"
    if path.endswith(".per_junction.tsv"):
        return "Per-junction tables (`rows/`, `pilot/`, `extra/`)"
    if path.endswith(".junctions.tsv"):
        return "Junction row tables (`rows/`, `pilot/`, `extra/`)"
    if path.endswith(".flanks.fa"):
        return "Flank FASTA files (`places/*.flanks.fa`)"
    if path.endswith(".sam"):
        return "Flank alignments (`flanks/*.sam`)"
    if path == "pilot/tx.fa":
        return "Pilot transcripts (`pilot/tx.fa`)"
    if path.startswith("pilot/summary.") and path.endswith(".control.tsv"):
        return "Pilot control tables (`pilot/summary.NAME.control.tsv`, 12 MB each, over the limit of 5 MB)"
    raise SystemExit(f"no kind for {path}")


def size(number: int) -> str:
    for unit, factor in (("GB", 1e9), ("MB", 1e6), ("kB", 1e3)):
        if number >= factor:
            return f"{number / factor:.2f} {unit}"
    return f"{number} bytes"


left = list(csv.DictReader((run / "work/logs/left_on_cluster.tsv").open(), delimiter="\t"))
prefix = str(run / "work") + "/"
for row in left:
    assert row["path"].startswith(prefix), row["path"]
    row["rel"] = row["path"][len(prefix):]
    row["kind"] = kind(row["rel"])
kinds: dict[str, list[dict]] = {}
for row in left:
    kinds.setdefault(row["kind"], []).append(row)
left_table = ["| Kind | Files | Bytes together | |", "|---|---:|---:|---:|"]
for name, rows in kinds.items():
    total = sum(int(r["bytes"]) for r in rows)
    left_table.append(f"| {name} | {len(rows)} | {total:,} | {size(total)} |")
total = sum(int(r["bytes"]) for r in left)
left_table.append(f"| all | {len(left)} | {total:,} | {size(total)} |")
left_full = ["| Path | Bytes | Lines | SHA-256 |", "|---|---:|---:|---|"]
for row in left:
    lines = f"{int(row['lines']):,}" if row["lines"].isdigit() else row["lines"]
    left_full.append(f"| `{row['rel']}` | {int(row['bytes']):,} | {lines} | `{row['sha256']}` |")

text = template.read_text()
text = re.sub(r"<!--INCLUDE:([A-Za-z0-9_]+)-->", include, text)
text = re.sub(r"<!--FILE:([A-Za-z0-9_./-]+)-->", file_block, text)
text = text.replace("<!--LEFT_COUNT-->", str(len(left)))
text = text.replace("<!--LEFT_TABLE-->", "\n".join(left_table))
text = text.replace("<!--LEFT_FULL-->", "\n".join(left_full))
rest = re.findall(r"<!--[A-Z_]+(?::[^>]*)?-->", text)
if rest:
    raise SystemExit(f"not replaced: {rest}")
out.write_text(text)
print(f"{out}: {len(text.splitlines())} lines, {len(text.encode())} bytes")
