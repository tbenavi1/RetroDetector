#!/usr/bin/env python3
"""Run specification 003: put the generated tables into the report text.

    build_report.py TEMPLATE.md REPORT_TABLES.md REPORT_DIR > 003-report.md

``<!--INCLUDE:name-->`` is replaced by the section ``### name`` of REPORT_TABLES.md, and
``<!--INCLUDE-FILE:path-->`` by a file of REPORT_DIR. Lines of generated text that state a
result get the label [ran], because every one of them is output of a script run on the
files of this run.
"""
import re
import sys

template, tables_path, report_dir = sys.argv[1:]
sections, name = {}, None
for line in open(tables_path).read().split("\n"):
    if line.startswith("### "):
        name = line[4:].strip()
        sections[name] = []
    elif name is not None:
        sections[name].append(line)


def labelled(lines):
    out, fenced = [], False
    for line in lines:
        if line.startswith("```"):
            fenced = not fenced
            out.append(line)
        elif fenced or not line.strip() or line.startswith("|"):
            out.append(line)
        elif re.fullmatch(r"`[a-z_]+`", line.strip()):
            out.append(f"Column {line.strip()}:")
        else:
            out.append("- **[ran]** " + line)
    while out and not out[0].strip():
        out.pop(0)
    while out and not out[-1].strip():
        out.pop()
    return out


result = []
for line in open(template).read().split("\n"):
    match = re.fullmatch(r"<!--INCLUDE:(.*)-->", line)
    file_match = re.fullmatch(r"<!--INCLUDE-FILE:(.*)-->", line)
    if match:
        result += labelled(sections[match.group(1)])
    elif file_match:
        for text in open(f"{report_dir}/{file_match.group(1)}").read().rstrip("\n").split("\n"):
            text = re.sub(r"^(\d+\. )", r"\1**[ran]** ", text)
            text = re.sub(r"^(   - )", r"\1**[ran]** ", text)
            result.append(text)
    else:
        result.append(line)
if "{{" in "\n".join(result):
    raise SystemExit("unfilled placeholder")
sys.stdout.write("\n".join(result))
