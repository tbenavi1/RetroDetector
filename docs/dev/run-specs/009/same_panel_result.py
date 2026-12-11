#!/usr/bin/env python3
"""Is a result beside the Bai et al. panel the one that run 007 published?

    python same_panel_result.py --published REPORT007/panel/detector.run003 \\
        --made panel/evidence.w10 --support-sha256 SHA256 --out panel/evidence.w10.check.json

``--published`` and ``--made`` are the prefixes that ``bai_panel_match.py support``
wrote: ``.summary.json``, ``.entries.tsv``, and ``.junctions.tsv``. The support table
that run 007 scored and the one of this run are two files: this run's table has two
columns more. So their checksums differ, and everything else must be the same.

It checks, and ends with an error when one fails:

- the rule, its version, the mode, the tolerance, the digest of the panel, and the
  checksum of the junction table are those of the published summary,
- the checksum of the support table that was scored is ``--support-sha256``, which is
  taken from the manifest that lists that table,
- every other field of the two summaries is the same, whatever its name,
- the two tables of entries are the same file, and the two tables of junctions are,
  byte for byte. The scoring reads no column of a support table that the two tables
  do not share, so nothing in its tables may differ.

The checks are named in ``--out``. The rule and the counts that the report quotes are
checked by name as well as with the whole, so that a message says what differs.

It also counts the verified entries and their junctions that show the copy by grouping
the tables, and writes them to ``--out`` with the result of each check. For the
detector of run 003 they are 16 of 65 entries and 41 of 146 junctions. It looks into no
entry: it compares two tables line by line.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

SAME = ("rule", "rule_version", "mode", "tolerance", "panel_digest")
COUNTS = ("entries", "entries_by_outcome", "retrocopy_junctions", "parent_detected")


def table(path: Path, needed: tuple[str, ...]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return list(reader)


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--published", required=True)
    parser.add_argument("--made", required=True)
    parser.add_argument("--support-sha256", required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    published = json.loads(Path(f"{options.published}.summary.json").read_text())
    made = json.loads(Path(f"{options.made}.summary.json").read_text())
    checks = {name: published.get(name) == made.get(name) for name in (*SAME, *COUNTS)}
    checks["junction_table_sha256"] = (
        published["inputs_sha256"]["junction_table"] == made["inputs_sha256"]["junction_table"]
    )
    checks["support_sha256_is_the_one_given"] = (
        made["inputs_sha256"]["support"] == options.support_sha256.lower()
    )
    entry_columns = ("entry", "outcome", "parent_detected")
    junction_columns = (
        "entry",
        "junction",
        "outcome",
        "junction_shows",
        "result",
        "supporting_molecules",
    )
    entries = [
        table(Path(f"{prefix}.entries.tsv"), entry_columns)
        for prefix in (options.published, options.made)
    ]
    junctions = [
        table(Path(f"{prefix}.junctions.tsv"), junction_columns)
        for prefix in (options.published, options.made)
    ]
    rest = [json.loads(json.dumps(summary)) for summary in (published, made)]
    for summary in rest:
        summary.get("inputs_sha256", {}).pop("support", None)
    checks["every_other_field_of_the_summary"] = rest[0] == rest[1]
    for name in ("entries", "junctions"):
        checks[f"the_{name}_table_whole"] = (
            Path(f"{options.published}.{name}.tsv").read_bytes()
            == Path(f"{options.made}.{name}.tsv").read_bytes()
        )
    checks["every_entry"] = [[row[name] for name in entry_columns] for row in entries[0]] == [
        [row[name] for name in entry_columns] for row in entries[1]
    ]
    checks["every_junction"] = [
        [row[name] for name in junction_columns] for row in junctions[0]
    ] == [[row[name] for name in junction_columns] for row in junctions[1]]
    verified = [row for row in entries[1] if row["outcome"] == "verified"]
    shown = [
        row
        for row in junctions[1]
        if row["outcome"] == "verified" and row["junction_shows"] == "retrocopy"
    ]
    found = {
        "published": f"{options.published}.summary.json",
        "made": f"{options.made}.summary.json",
        "checks": checks,
        "verified_entries": len(verified),
        "verified_entries_with_parent_detected": sum(
            row["parent_detected"] == "yes" for row in verified
        ),
        "verified_junctions_that_show_the_copy": len(shown),
        "of_those_called": sum(row["result"] == "called" for row in shown),
        "same": all(checks.values()),
    }
    options.out.parent.mkdir(parents=True, exist_ok=True)
    options.out.write_text(json.dumps(found, indent=2) + "\n")
    if not found["same"]:
        failed = ", ".join(name for name, passed in checks.items() if not passed)
        raise SystemExit(f"not the result that was published: {failed}. See {options.out}.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
