#!/usr/bin/env python3
"""The two FASTQ files of a paired run: are the mates in step, and how long are they?

Run specification 008 uses this on the public reads of the nine DGRP lines of Tan et
al. 2016, before anything of RetroDetector is run on them. It reads the records and
aligns nothing.

    python docs/dev/run-specs/008/fastq_mates.py measure --run SRR018592 \\
        --mate-1 SRR018592_1.fastq.gz --mate-2 SRR018592_2.fastq.gz --out mates/SRR018592.json

``measure`` writes one JSON file for a run:

``records_1`` and ``records_2``
    The records of each file.
``names_agree``
    Whether record N of the first file and record N of the second have the same name,
    for every N that both files have. A name is the first word of the header line,
    without a ``/1`` or ``/2`` at its end. ``first_names_that_differ`` gives up to five
    places where they do not.
``in_step``
    Both files have the same number of records, and the names agree.
``lengths_1`` and ``lengths_2``
    How many mates of each file have each length.
``pairs_with_mates_of_equal_length``, ``bases_1``, ``bases_2``, and ``bases``.

A record that is not four lines with a ``+`` line and as many qualities as bases ends
the script with an error.

    python docs/dev/run-specs/008/fastq_mates.py summarize \\
        --runs docs/dev/truth-sets/tan-2016/runs.tsv --mates mates --out preflight

``summarize`` reads those JSON files for the runs of ``runs.tsv`` and writes
``<out>.runs.tsv`` and ``<out>.lines.tsv``. For each run it says whether the records
and bases are those of the archive's table, and whether the run is used. A run that
``runs.tsv`` marks ``yes`` is used. A run marked ``if_the_preflight_passes`` is used
when its two files are in step, every mate of the first file has one length, every
mate of the second file has one length, and those two lengths are the ones that
``runs.tsv`` gives for the run in ``expected_mate_lengths`` (first file, then second).
That is the criterion of ``docs/dev/truth-sets/tan-2016/scoring-rule.md``. The archive's
checksums are compared in step B of the specification, before this script.
The depth of a line is the bases of its used runs over 168 Mb, the genome size of
Table S1 of Tan et al.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import json
import sys
from collections import Counter
from pathlib import Path

GENOME_SIZE = 168_000_000
RUN_COLUMNS = (
    "line",
    "run_accession",
    "use_in_runs_tsv",
    "records_1",
    "records_2",
    "in_step",
    "lengths_1",
    "lengths_2",
    "bases",
    "records_as_in_the_archive",
    "bases_as_in_the_archive",
    "used",
)
LINE_COLUMNS = ("line", "runs_used", "pairs", "bases", "depth_at_168_mb", "mate_lengths")


class FastqError(Exception):
    pass


def records(path: Path):
    """(name, number of bases) of every record of a FASTQ file, gzipped or not."""
    opener = gzip.open if str(path).endswith(".gz") else open
    with opener(path, "rt") as handle:
        number = 0
        while True:
            header = handle.readline()
            if not header:
                return
            number += 1
            bases = handle.readline().rstrip("\n")
            plus = handle.readline()
            qualities = handle.readline().rstrip("\n")
            if not header.startswith("@") or not plus.startswith("+"):
                raise FastqError(f"{path}: record {number} is not a FASTQ record")
            if len(bases) != len(qualities):
                raise FastqError(
                    f"{path}: record {number} has {len(bases)} bases and {len(qualities)} qualities"
                )
            name = header[1:].split()[0] if header[1:].split() else ""
            if name.endswith(("/1", "/2")):
                name = name[:-2]
            yield name, len(bases)


def measure(run: str, mate_1: Path, mate_2: Path) -> dict:
    first, second = records(mate_1), records(mate_2)
    counts = [0, 0]
    lengths = [Counter(), Counter()]
    differ: list[dict] = []
    names_differ = 0
    equal_length = 0
    while True:
        one, two = next(first, None), next(second, None)
        if one is None and two is None:
            break
        for index, record in enumerate((one, two)):
            if record is not None:
                counts[index] += 1
                lengths[index][record[1]] += 1
        if one is None or two is None:
            continue
        if one[0] != two[0]:
            names_differ += 1
            if len(differ) < 5:
                differ.append({"record": counts[0], "name_1": one[0], "name_2": two[0]})
        equal_length += one[1] == two[1]
    bases = [sum(length * count for length, count in found.items()) for found in lengths]
    agree = names_differ == 0
    return {
        "run": run,
        "mate_1": str(mate_1),
        "mate_2": str(mate_2),
        "records_1": counts[0],
        "records_2": counts[1],
        "names_agree": agree,
        "records_whose_names_differ": names_differ,
        "first_names_that_differ": differ,
        "in_step": agree and counts[0] == counts[1],
        "lengths_1": {str(length): lengths[0][length] for length in sorted(lengths[0])},
        "lengths_2": {str(length): lengths[1][length] for length in sorted(lengths[1])},
        "pairs_with_mates_of_equal_length": equal_length,
        "bases_1": bases[0],
        "bases_2": bases[1],
        "bases": sum(bases),
    }


def passes(found: dict, expected: str) -> bool:
    """The criterion for a run that is used only if the preflight passes.

    ``expected`` is ``first;second``, the length of the mates of each file.
    """
    wanted = expected.split(";")
    if len(wanted) != 2 or not all(length.isdigit() for length in wanted):
        raise SystemExit(f"expected_mate_lengths must be two lengths, not {expected!r}")
    lengths = [list(found["lengths_1"]), list(found["lengths_2"])]
    return bool(found["in_step"] and lengths == [[wanted[0]], [wanted[1]]])


def summarize(runs: Path, mates: Path, out: str) -> int:
    with open(runs, newline="") as handle:
        listed = list(csv.DictReader(handle, delimiter="\t"))
    run_rows, lines = [], {}
    missing = [
        row["run_accession"]
        for row in listed
        if not (mates / f"{row['run_accession']}.json").exists()
    ]
    if missing:
        raise SystemExit(f"no measurement for {', '.join(missing)}")
    for row in listed:
        found = json.loads((mates / f"{row['run_accession']}.json").read_text())
        if row["use"] == "yes":
            used = True
        elif row["use"] == "if_the_preflight_passes":
            used = passes(found, row.get("expected_mate_lengths", "."))
        else:
            raise SystemExit(f"{runs}: unknown use {row['use']!r}")
        # the archive counts a pair as one read
        same_records = found["records_1"] == found["records_2"] == int(row["read_count"])
        run_rows.append(
            [
                row["line"],
                row["run_accession"],
                row["use"],
                found["records_1"],
                found["records_2"],
                "yes" if found["in_step"] else "no",
                ";".join(f"{length}:{count}" for length, count in found["lengths_1"].items()),
                ";".join(f"{length}:{count}" for length, count in found["lengths_2"].items()),
                found["bases"],
                "yes" if same_records else "no",
                "yes" if found["bases"] == int(row["base_count"]) else "no",
                "yes" if used else "no",
            ]
        )
        line = lines.setdefault(row["line"], {"runs": [], "pairs": 0, "bases": 0, "lengths": set()})
        if used:
            line["runs"].append(row["run_accession"])
            line["pairs"] += min(found["records_1"], found["records_2"])
            line["bases"] += found["bases"]
            line["lengths"] |= set(map(int, found["lengths_1"])) | set(map(int, found["lengths_2"]))
    line_rows = [
        [
            name,
            ";".join(line["runs"]) or ".",
            line["pairs"],
            line["bases"],
            f"{line['bases'] / GENOME_SIZE:.1f}",
            ";".join(map(str, sorted(line["lengths"]))) or ".",
        ]
        for name, line in sorted(lines.items())
    ]
    for name, columns, rows in (
        ("runs", RUN_COLUMNS, run_rows),
        ("lines", LINE_COLUMNS, line_rows),
    ):
        with open(f"{out}.{name}.tsv", "w", newline="") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(columns)
            writer.writerows(rows)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    one = commands.add_parser("measure")
    one.add_argument("--run", required=True)
    one.add_argument("--mate-1", type=Path, required=True)
    one.add_argument("--mate-2", type=Path, required=True)
    one.add_argument("--out", type=Path, required=True)
    many = commands.add_parser("summarize")
    many.add_argument("--runs", type=Path, required=True)
    many.add_argument("--mates", type=Path, required=True)
    many.add_argument("--out", required=True)
    options = parser.parse_args()
    if options.command == "measure":
        try:
            found = measure(options.run, options.mate_1, options.mate_2)
        except FastqError as error:
            raise SystemExit(str(error)) from error
        options.out.parent.mkdir(parents=True, exist_ok=True)
        options.out.write_text(json.dumps(found, indent=2) + "\n")
        return 0
    return summarize(options.runs, options.mates, options.out)


if __name__ == "__main__":
    sys.exit(main())
