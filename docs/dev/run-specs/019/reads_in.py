#!/usr/bin/env python3
"""Run specification 019: every read of every run of a line went into both mappings.

The scoring script takes a run of a line without any read in the evidence for no error,
since a run can have none that crosses a junction. So that a run was mapped whole is
checked here, before the evidence is made, against what the preflight counted.

    python reads_in.py --lines preflight.lines.tsv --runs preflight.runs.tsv \\
        --line 380 --bam bam/380 --out bam/380/reads_in.tsv

It reads, for every run that the lines table gives for the line (``runs_used``) and for
each of the two targets (``transcripts`` and ``genome``),

``<bam>/<run>.<target>.all.flagstat.json``
    ``samtools flagstat -O json`` of everything that ``bwa mem`` wrote for the run,
    with the reads that it did not map,

``<bam>/<target>.<run>.flagstat.json``
    the same of the records of the one file of the line that have the read group of
    the run in their tag (``samtools view -d RG:<run>``, which passes no record without
    the tag: ``-r`` passes those too),

and, for each target, ``<bam>/<target>.flagstat.json``: the same of the one file of the
line, which has the mapped records of all its runs.

**It ends with an error, and writes no table,** when

- a run of the line is not in the runs table as a run of this line that is used,
- ``bwa mem`` did not write as many first mates and second mates as the preflight
  counted records in the two files of the run, or its primary records are not their
  sum, or a record is not of a pair or failed a check of quality,
- **the records of a run in the file of the line are not the mapped records of that
  run:** as many records, all of them mapped, as many primary, secondary, and
  supplementary ones, and no more first or second mates among them than the run has.
  So a run that was left out, and a run that was put in twice in the place of another
  with as many mapped records, are both found (review agent, 13 December 2026),
- the file of the line has a record that is of none of its runs: one without a read
  group, or with another. The file as a whole must have what its runs have together,
  count for count: its records, its mapped, primary, secondary, and supplementary
  records, and its first and second mates. On a line with one run, a record that lost
  its tag is found so, and a count of the whole file that is of another file is too.

A run without any mapped record is no error, and a run need have no read in the
evidence.

The table has one row for a run and a target, and one row ``all`` for the file of the
line: the reads of each mate that ``bwa mem`` wrote, its records, and the mapped
records by kind, and beside them the records and the mapped first and second mates
that the file of the line has for the run.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from pathlib import Path

TARGETS = ("transcripts", "genome")
COLUMNS = ("line", "run", "target", "reads_1", "reads_2", "records", "mapped_records")
COLUMNS += ("primary_mapped", "secondary", "supplementary", "records_in_the_file_of_the_line")
COLUMNS += ("mapped_first_mates_there", "mapped_second_mates_there")
# what the records of a run in the file of the line must have, each as the mapped
# records of the run have it
ALIKE = (("total", "mapped"), ("mapped", "mapped"), ("primary mapped", "primary mapped"))
ALIKE += (("primary", "primary mapped"), ("secondary", "secondary"))
ALIKE += (("supplementary", "supplementary"),)
# what the file of a line must have as its runs have it together
TOGETHER = ("total", "mapped", "primary", "primary mapped", "secondary", "supplementary")
TOGETHER += ("paired in sequencing", "read1", "read2")


def table(path: Path, needed: tuple[str, ...]) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        missing = [name for name in needed if name not in (reader.fieldnames or ())]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return list(reader)


def counts_of(path: Path) -> dict[str, int]:
    """The counts of ``samtools flagstat -O json``. Nothing may have failed a check."""
    if not path.exists():
        raise SystemExit(f"{path} is missing")
    try:
        whole = json.loads(path.read_text())
        passed, failed = whole["QC-passed reads"], whole["QC-failed reads"]
        names = ("total", "primary", "secondary", "supplementary", "mapped", "primary mapped")
        names += ("paired in sequencing", "read1", "read2")
        found = {name: passed[name] for name in names}
        failed_records = failed["total"]
    except (ValueError, KeyError, TypeError):
        raise SystemExit(f"{path}: not the output of samtools flagstat -O json") from None
    if any(not isinstance(value, int) or isinstance(value, bool) for value in found.values()):
        raise SystemExit(f"{path}: a count is not a whole number")
    if failed_records != 0:
        raise SystemExit(f"{path}: {failed_records} records failed a check of quality")
    return found


def check(lines: Path, runs: Path, line: str, bam: Path) -> list[list]:
    of_line = [row for row in table(lines, ("line", "runs_used", "state")) if row["line"] == line]
    if len(of_line) != 1 or of_line[0]["state"] != "ok":
        raise SystemExit(f"{lines}: line {line} is not there once with a usable run")
    used = [run for run in of_line[0]["runs_used"].split(";") if run not in ("", ".")]
    if not used or len(set(used)) != len(used):
        raise SystemExit(f"{lines}: the runs of line {line} are {used!r}")
    needed = ("line", "run_accession", "records_1", "records_2", "used")
    counted = {row["run_accession"]: row for row in table(runs, needed)}
    rows: list[list] = []
    in_the_file = {target: dict.fromkeys(TOGETHER, 0) for target in TARGETS}
    for run in used:
        known = counted.get(run)
        if known is None or known["line"] != line or known["used"] != "yes":
            raise SystemExit(f"{runs}: {run} is not a run of line {line} that is used")
        first, second = int(known["records_1"]), int(known["records_2"])
        for target in TARGETS:
            path = bam / f"{run}.{target}.all.flagstat.json"
            found = counts_of(path)
            wrote = (found["read1"], found["read2"], found["primary"])
            if wrote != (first, second, first + second):
                raise SystemExit(
                    f"{path}: bwa mem wrote {wrote[0]} first mates, {wrote[1]} second mates, "
                    f"and {wrote[2]} primary records, and the preflight counted {first} and "
                    f"{second} records in the two files of {run}. The run was not mapped whole."
                )
            if found["paired in sequencing"] != found["primary"]:
                raise SystemExit(f"{path}: a primary record is not of a pair")
            # the records of this run in the file of the line, by its read group
            there_path = bam / f"{target}.{run}.flagstat.json"
            there = counts_of(there_path)
            differing = [
                f"{name} is {there[name]} and not {found[of_the_run]}"
                for name, of_the_run in ALIKE
                if there[name] != found[of_the_run]
            ]
            if (
                differing
                or there["read1"] > first
                or there["read2"] > second
                or there["read1"] + there["read2"] != there["primary"]
            ):
                raise SystemExit(
                    f"{there_path}: the records of {run} in the file of line {line} are not "
                    f"the mapped records of the run: {', '.join(differing) or 'its mates'}, "
                    f"with {there['read1']} first and {there['read2']} second mates of "
                    f"{first} and {second}. A run is in the file once, whole, and under its "
                    "own read group."
                )
            for name in TOGETHER:
                in_the_file[target][name] += there[name]
            rows.append(
                [line, run, target, found["read1"], found["read2"], found["total"]]
                + [found["mapped"], found["primary mapped"], found["secondary"]]
                + [found["supplementary"], there["total"], there["read1"], there["read2"]]
            )
    for target in TARGETS:
        path = bam / f"{target}.flagstat.json"
        found = counts_of(path)
        differing = [
            f"{name} is {found[name]} and not {in_the_file[target][name]}"
            for name in TOGETHER
            if found[name] != in_the_file[target][name]
        ]
        if differing or found["mapped"] != found["total"]:
            raise SystemExit(
                f"{path}: the file of line {line} does not have what its runs have in it "
                f"together, by their read groups: "
                f"{', '.join(differing) or 'a record is not mapped'}. "
                "A record is of none of the runs of the line, by a tag that is missing or is "
                "another, or is not mapped, or the count is of another file."
            )
        rows.append(
            [line, "all", target, ".", ".", found["total"], found["mapped"]]
            + [found["primary mapped"], found["secondary"], found["supplementary"]]
            + [found["total"], found["read1"], found["read2"]]
        )
    return rows


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--lines", type=Path, required=True)
    parser.add_argument("--runs", type=Path, required=True)
    parser.add_argument("--line", required=True)
    parser.add_argument("--bam", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    rows = check(options.lines, options.runs, options.line, options.bam)
    with open(options.out, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(COLUMNS)
        writer.writerows(rows)
    print(
        f"line {options.line}: {len(rows) - len(TARGETS)} mappings of whole runs", file=sys.stderr
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
