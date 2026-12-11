#!/usr/bin/env python3
"""The tags of two alignments side by side, each checked against a direct count.

    python tag_audit.py --alignment archive tags/archive.summary.json 0 52282575 \\
        --alignment new tags/new.summary.json 0 51000000 --out tags/audit.tsv

For each alignment: a name, the summary that ``docs/dev/benchmarks/tag_places.py`` wrote
for it, and the records with an ``XA`` tag and with an ``SA`` tag as ``samtools view -c
-d`` counted them in the file itself. ``tag_places.py`` reads the records grouped by
read, which for a sorted file means a copy in another order, so its counts of tagged
records are set against the direct ones. The table has one row for an alignment, with
both counts, the places of ``XA`` tags (those that a record has, those that were added,
and those named again), and the places of ``SA`` tags with and without a record.

The table is written whole, and then the script ends with an error when a summary and
a direct count differ: the grouped copy is then not the file.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

PLACES = ("XA_places", "XA_places_that_a_record_has", "XA_places_added", "XA_places_named_again")
PLACES += ("SA_places", "SA_places_that_a_record_has", "SA_places_without_a_record")
COLUMNS = ("alignment", "records", "records_with_XA", "records_with_XA_counted_directly")
COLUMNS += ("records_with_SA", "records_with_SA_counted_directly", "same", *PLACES)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--alignment",
        nargs=4,
        action="append",
        required=True,
        metavar=("NAME", "SUMMARY", "WITH_XA", "WITH_SA"),
    )
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    lines, differing = ["\t".join(COLUMNS)], []
    for name, path, with_xa, with_sa in options.alignment:
        if not (with_xa.isdigit() and with_sa.isdigit()):
            raise SystemExit(f"{name}: the direct counts are {with_xa!r} and {with_sa!r}")
        summary = json.loads(Path(path).read_text())
        missing = [key for key in ("records", "records_with_XA", "records_with_SA", *PLACES)]
        missing = [key for key in missing if key not in summary]
        if missing:
            raise SystemExit(f"{path}: no {', '.join(missing)}")
        same = (summary["records_with_XA"], summary["records_with_SA"]) == (
            int(with_xa),
            int(with_sa),
        )
        if not same:
            differing.append(name)
        values = [name, summary["records"], summary["records_with_XA"], with_xa]
        values += [summary["records_with_SA"], with_sa, "yes" if same else "no"]
        values += [summary[key] for key in PLACES]
        lines.append("\t".join(map(str, values)))
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    Path(options.out).write_text("\n".join(lines) + "\n")
    if differing:
        raise SystemExit(
            f"{', '.join(differing)}: the summary of tag_places.py and the direct count of "
            "tagged records differ. The grouped copy is not the file."
        )
    return 0


if __name__ == "__main__":
    sys.exit(main())
