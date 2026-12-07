"""Compare the evidence table of ``retrodetector junction-evidence`` with the legacy script.

    python compare_with_legacy.py LEGACY.spannedjunctions.tsv NEW.junction_evidence.tsv OUT_PREFIX

The legacy ``spannedjunctions.tsv`` has one row per supporting alignment and junction:
gene, transcript, junction position, read name. The same four values are taken from
the new evidence table. Rows are compared as a multiset, so a different number of
supporting alignments for the same read and junction counts as a difference.

Writes ``OUT_PREFIX.json`` with the counts, and ``OUT_PREFIX.only_legacy.tsv`` and
``OUT_PREFIX.only_new.tsv`` with up to 1,000 differing rows each. Exits with status 1
when the two differ.
"""

from __future__ import annotations

import csv
import json
import sys
from collections import Counter
from pathlib import Path


def main() -> None:
    if len(sys.argv) != 4:
        raise SystemExit(__doc__)
    legacy_path, evidence_path, prefix = sys.argv[1:]
    legacy: Counter = Counter()
    with open(legacy_path) as handle:
        for line in handle:
            gene, transcript, position, read = line.rstrip("\n").split("\t")
            legacy[(gene, transcript, int(position), read)] += 1
    new: Counter = Counter()
    with open(evidence_path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE):
            key = (row["gene_id"], row["transcript_id"], int(row["junction_position"]))
            new[(*key, row["read_name"])] += 1
    only_legacy, only_new = legacy - new, new - legacy

    def junctions(rows: Counter) -> int:
        return len({key[1:3] for key in rows})

    def called(rows: Counter, minimum: int = 10) -> int:
        reads: dict = {}
        for key in rows:
            reads.setdefault(key[1:3], set()).add(key[3])
        return sum(len(names) >= minimum for names in reads.values())

    result = {
        "legacy_rows": sum(legacy.values()),
        "new_rows": sum(new.values()),
        "rows_only_in_legacy": sum(only_legacy.values()),
        "rows_only_in_new": sum(only_new.values()),
        "legacy_junctions_with_support": junctions(legacy),
        "new_junctions_with_support": junctions(new),
        "legacy_junctions_with_10_reads": called(legacy),
        "new_junctions_with_10_reads": called(new),
        "identical": not only_legacy and not only_new,
    }
    Path(prefix).parent.mkdir(parents=True, exist_ok=True)
    with open(prefix + ".json", "w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    for name, rows in (("only_legacy", only_legacy), ("only_new", only_new)):
        with open(f"{prefix}.{name}.tsv", "w") as handle:
            handle.write("gene_id\ttranscript_id\tjunction_position\tread_name\trows\n")
            for key, count in sorted(rows.items())[:1000]:
                handle.write("\t".join(str(value) for value in (*key, count)) + "\n")
    print(json.dumps(result, indent=2))
    raise SystemExit(0 if result["identical"] else 1)


if __name__ == "__main__":
    main()
