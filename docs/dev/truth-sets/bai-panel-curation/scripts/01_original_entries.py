#!/usr/bin/env python
"""Step 1. The entries as published.

Reads Additional data file 1 (PDF) with pdftotext, page by page, and writes original_entries.tsv:
one line per table row, in the order of the file, every column unchanged, as text.
A second extraction (pdftotext -raw) is compared with the first, token by token.
"""
import os
import re
import subprocess
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import lib

PDFTOTEXT = os.path.join(lib.ENVBIN, "pdftotext")
PDFINFO = os.path.join(lib.ENVBIN, "pdfinfo")

# Column names: the header of the published table. "Chr." and "Intron #" occur twice in it,
# once for the retrogene and once for the parental gene; the names below say which is which.
COLUMNS = ["Retrogene", "Exp.", "Chr. (retrogene)", "Intron # (retrogene)", "Parental gene",
           "Chr. (parental gene)", "Intron # (parental gene)", "KA", "KS", "Ka/Ks", "P-value"]

ROW = re.compile(r"^\s*(\S+)\s+([+-])\s+(2L|2R|3L|3R|X|Y|4)\s+(\d+)\s+(\S+)\s+(2L|2R|3L|3R|X|Y|4)\s+(\d+)"
                 r"\s+(\S+)\s+(\S+)\s+(\S+)\s+(\S+)\s*$")


def page_text(page, mode):
    return subprocess.run([PDFTOTEXT, mode, "-f", str(page), "-l", str(page), lib.PDF, "-"],
                          check=True, capture_output=True).stdout.decode("utf-8")


def main():
    info = subprocess.run([PDFINFO, lib.PDF], check=True, capture_output=True).stdout.decode()
    npages = int(re.search(r"Pages:\s+(\d+)", info).group(1))
    rows = []
    per_page = []
    raw_tokens = []
    for page in range(1, npages + 1):
        n = 0
        for line in page_text(page, "-layout").split("\n"):
            m = ROW.match(line)
            if not m:
                continue
            n += 1
            r = {"entry": len(rows) + 1, "page": page, "row_on_page": n}
            r.update(zip(COLUMNS, m.groups()))
            rows.append(r)
        per_page.append(n)
        # second extraction, in reading order of the content stream
        raw_tokens.extend(page_text(page, "-raw").split())
    lib.write_tsv(os.path.join(lib.OUT, "original_entries.tsv"), ["entry", "page", "row_on_page"] + COLUMNS, rows)

    # cross-check: the 11 tokens of each row must occur, in order and contiguous, in the raw token stream
    pos = 0
    missing = []
    for r in rows:
        toks = [r[c] for c in COLUMNS]
        found = False
        for i in range(pos, len(raw_tokens) - len(toks) + 1):
            if raw_tokens[i:i + len(toks)] == toks:
                pos = i + len(toks)
                found = True
                break
        if not found:
            missing.append(r["entry"])
    # lines of the layout text that look like table rows but did not parse (digits and a chromosome arm)
    odd = []
    for page in range(1, npages + 1):
        for line in page_text(page, "-layout").split("\n"):
            if ROW.match(line) or not line.strip():
                continue
            if re.search(r"\s(2L|2R|3L|3R|X|4)\s", line) and re.search(r"\d\.\d", line):
                odd.append((page, line))
    with open(os.path.join(lib.WORK, "step1_check.txt"), "w") as fh:
        fh.write("pages\t%d\n" % npages)
        fh.write("rows_per_page\t%s\n" % ",".join(map(str, per_page)))
        fh.write("rows_total\t%d\n" % len(rows))
        fh.write("rows_not_confirmed_by_raw_extraction\t%s\n" % (",".join(map(str, missing)) or "none"))
        fh.write("table-like_lines_not_parsed\t%d\n" % len(odd))
        for p, l in odd:
            fh.write("  page %d: %s\n" % (p, l))
    sys.stdout.write(open(os.path.join(lib.WORK, "step1_check.txt")).read())


if __name__ == "__main__":
    main()
