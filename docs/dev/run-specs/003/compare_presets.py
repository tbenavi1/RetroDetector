"""Compare the junction calls of two runs on the same reads, for example two presets.

    python compare_presets.py A.reach.junctions.tsv B.reach.junctions.tsv OUT_PREFIX \
        [--final FINAL.results.tsv] [--names ont_eqx hifi_eqx]

Both inputs are ``junctions.tsv`` files written by ``junction_reach.py``, made with the
same ``--same`` and ``--diff`` files, so that the groups mean the same thing in both.
A junction is called when ``meets_min_support`` is ``yes``.

This is a measurement. Differences are expected, and there is no success criterion.

Writes ``OUT_PREFIX.json`` with, for each run, the junctions with support, the called
junctions, and the genes with a called junction, and by group:

* called in A, and of those how many are called in B, have support in B, or have none
* called in B and not in A

With ``--final`` (the legacy ``*.retrogenes.final.results.tsv``, gene in the first
column), also how many of its genes have a called junction in each run.
Also writes ``OUT_PREFIX.lost.tsv`` and ``OUT_PREFIX.gained.tsv``: junctions called in
only one of the two, with the molecule counts and median reach in both.
"""

from __future__ import annotations

import argparse
import csv
import json
from collections import Counter
from pathlib import Path


def load(path: str) -> dict[tuple, dict]:
    with open(path, newline="") as handle:
        rows = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        return {(row["transcript_id"], int(row["junction_index"])): row for row in rows}


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    parser.add_argument("a")
    parser.add_argument("b")
    parser.add_argument("out_prefix")
    parser.add_argument("--final")
    parser.add_argument("--names", nargs=2, default=("a", "b"))
    args = parser.parse_args()
    if args.names[0] == args.names[1]:
        raise SystemExit(f"the two runs need different names, and both are {args.names[0]!r}")
    runs = dict(zip(args.names, (load(args.a), load(args.b)), strict=True))
    first, second = args.names
    called = {
        name: {key for key, row in rows.items() if row["meets_min_support"] == "yes"}
        for name, rows in runs.items()
    }
    groups = {}
    for rows in runs.values():
        for key, row in rows.items():
            if groups.setdefault(key, row["group"]) != row["group"]:
                raise SystemExit(f"{key} is in two groups. Use the same --same and --diff files.")

    result: dict = {"runs": {}}
    for name, rows in runs.items():
        result["runs"][name] = {
            "junctions_with_support": len(rows),
            "called_junctions": len(called[name]),
            "genes_with_a_called_junction": len({rows[key]["gene_id"] for key in called[name]}),
        }
    by_group: dict[str, Counter] = {}
    for key in called[first] | called[second]:
        entry = by_group.setdefault(groups[key], Counter())
        if key in called[first]:
            entry[f"called_in_{first}"] += 1
            if key in called[second]:
                entry[f"of_those_called_in_{second}"] += 1
            elif key in runs[second]:
                entry[f"of_those_with_support_but_not_called_in_{second}"] += 1
            else:
                entry[f"of_those_without_support_in_{second}"] += 1
        else:
            entry[f"called_in_{second}_and_not_in_{first}"] += 1
    fields = (
        f"called_in_{first}",
        f"of_those_called_in_{second}",
        f"of_those_with_support_but_not_called_in_{second}",
        f"of_those_without_support_in_{second}",
        f"called_in_{second}_and_not_in_{first}",
    )
    result["by_group"] = {
        group: {field: counts[field] for field in fields}
        for group, counts in sorted(by_group.items())
    }
    if args.final:
        with open(args.final) as handle:
            final = {line.split("\t", 1)[0] for line in handle if line.strip()}
        result["genes_of_the_final_table"] = {"genes": len(final)}
        for name, rows in runs.items():
            genes = {rows[key]["gene_id"] for key in called[name]}
            result["genes_of_the_final_table"][f"with_a_called_junction_in_{name}"] = len(
                final & genes
            )

    Path(args.out_prefix).parent.mkdir(parents=True, exist_ok=True)
    with open(args.out_prefix + ".json", "w") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    columns = ("molecules", "meets_min_support", "median_reach")
    for label, keys in (
        ("lost", called[first] - called[second]),
        ("gained", called[second] - called[first]),
    ):
        with open(f"{args.out_prefix}.{label}.tsv", "w") as out:
            header = ["gene_id", "transcript_id", "junction_index", "group"]
            header += [f"{name}_{column}" for name in args.names for column in columns]
            out.write("\t".join(header) + "\n")
            for key in sorted(keys):
                row = runs[first].get(key) or runs[second][key]
                values = [row["gene_id"], key[0], key[1], groups[key]]
                for name in args.names:
                    other = runs[name].get(key)
                    values += [other[column] if other else "." for column in columns]
                out.write("\t".join(str(value) for value in values) + "\n")
    print(json.dumps(result, indent=2))


if __name__ == "__main__":
    main()
