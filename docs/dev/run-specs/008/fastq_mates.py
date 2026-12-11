#!/usr/bin/env python3
"""The FASTQ files of a paired run: are they the archive's, are the mates in step, and
how long are they?

Run specification 008 uses this on the public reads of the nine DGRP lines of Tan et
al. 2016, before anything of RetroDetector is run on them. It reads records and
checksums. It aligns nothing.

Three commands, one after the other for a run:

    python docs/dev/run-specs/008/fastq_mates.py archive --run SRR018592 \\
        --table archive/SRR018592.tsv --fastq fastq --out status/SRR018592.json
    python docs/dev/run-specs/008/fastq_mates.py measure \\
        --status status/SRR018592.json --out mates/SRR018592.json
    python docs/dev/run-specs/008/fastq_mates.py summarize \\
        --runs docs/dev/truth-sets/tan-2016/runs.tsv --status status --mates mates \\
        --out preflight

``archive``
    Reads the archive's table for the run (one header line and one line, with the
    columns ``run_accession``, ``fastq_ftp``, and ``fastq_md5`` by name) and compares
    the MD5 of every file it lists with the file of that name in ``--fastq``. It always
    writes a status and ends without an error, so that a loop over the runs goes on.
    The ``status`` is ``verified`` when the run has files ``RUN_1`` and ``RUN_2`` and
    every listed file has the archive's checksum. Otherwise it is
    ``no_archive_table``, ``another_run_in_the_table``, ``no_files_listed``,
    ``not_two_mate_files``, ``file_missing``, or ``checksum_differs``. A third file,
    of reads without a mate, is checked like the others, and its records and bases are
    counted.

``measure``
    Only for a run whose status is ``verified``. For any other it says so, writes
    nothing, and ends without an error. It reads the two mate files record by record:
    the records of each, whether the names agree in order, and how many mates have each
    length. A name is the first word of the header line without a ``/1`` or ``/2`` at
    its end. ``in_step`` means that both files have the same number of records, at
    least one, and that the names agree. A record that is not four lines, with a name,
    at least one base, a ``+`` line, and as many qualities as bases, makes the file
    unreadable, and so does a file without a record. The measurement then holds the
    ``error`` and nothing else, and the run is not usable.

``summarize``
    Sets the measurements beside ``runs.tsv``, which is the frozen list of the runs,
    and writes ``<out>.runs.tsv`` and ``<out>.lines.tsv``. It ends with an error when a
    run of the list has no status, when a verified run has no measurement, or when a
    status or a measurement names another run or other files than its own.

    What was planned and what was measured are kept apart. ``planned`` is the ``use``
    of ``runs.tsv``. ``usable`` says whether the files are verified and the mates in
    step. ``used`` is ``yes`` for a planned run that is usable, and for a run marked
    ``if_the_preflight_passes`` that is usable and whose mates have the lengths of
    ``expected_mate_lengths`` (first file, then second), each file with one length.
    ``state`` is ``ok``, ``passed``, ``did_not_pass``, or ``technical_failure``: a run
    that was planned and is not usable. Such a run counts for nothing, and its line
    says ``a_planned_run_failed`` until the failure is corrected.

    ``records_as_in_the_list`` and ``bases_as_in_the_list`` compare the two mate files
    with the counts of ``runs.tsv``: ``yes``, ``with_the_reads_without_a_mate`` when
    they agree once the third file is added, or ``no``.
    ``archive_now_as_in_the_list`` says whether the archive's table of today gives the
    counts of ``runs.tsv``. The depth of a line is the bases of the mates of its used
    runs over 168 Mb, the genome size of Table S1 of Tan et al. Reads without a mate
    are never part of it.
"""

from __future__ import annotations

import argparse
import csv
import gzip
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

GENOME_SIZE = 168_000_000
RUN_COLUMNS = (
    "line",
    "run_accession",
    "planned",
    "archive_status",
    "records_1",
    "records_2",
    "in_step",
    "lengths_1",
    "lengths_2",
    "bases",
    "reads_without_a_mate",
    "records_as_in_the_list",
    "bases_as_in_the_list",
    "archive_now_as_in_the_list",
    "usable",
    "used",
    "state",
)
LINE_COLUMNS = (
    "line",
    "runs_used",
    "runs_not_used",
    "pairs",
    "bases",
    "depth_at_168_mb",
    "mate_lengths",
    "state",
)


class FastqError(Exception):
    pass


def open_text(path: Path):
    return gzip.open(path, "rt") if str(path).endswith(".gz") else open(path)


def records(path: Path):
    """(name, number of bases) of every record of a FASTQ file, gzipped or not."""
    with open_text(path) as handle:
        number = 0
        while True:
            header = handle.readline()
            if not header:
                if number == 0:
                    raise FastqError(f"{path}: no record")
                return
            number += 1
            lines = [handle.readline() for _ in range(3)]
            if "" in lines:
                raise FastqError(f"{path}: record {number} is cut off")
            bases, plus, qualities = (line.rstrip("\n") for line in lines)
            words = header[1:].split()
            if not header.startswith("@") or not plus.startswith("+") or not words:
                raise FastqError(f"{path}: record {number} is not a FASTQ record with a name")
            if not bases:
                raise FastqError(f"{path}: record {number} has no bases")
            if len(bases) != len(qualities):
                raise FastqError(
                    f"{path}: record {number} has {len(bases)} bases and {len(qualities)} qualities"
                )
            name = words[0]
            if name.endswith(("/1", "/2")):
                name = name[:-2]
            if not name:
                raise FastqError(f"{path}: record {number} has no name")
            yield name, len(bases)


def md5_of(path: Path) -> str:
    digest = hashlib.md5()  # noqa: S324, the archive publishes MD5
    with open(path, "rb") as handle:
        for block in iter(lambda: handle.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def archive(run: str, table: Path, fastq: Path) -> dict:
    """The status of a run: what the archive lists, and whether the files are those."""
    status: dict = {"run": run, "status": None, "files": {}, "note": ""}

    def ended(name: str, note: str = "") -> dict:
        status["status"], status["note"] = name, note
        return status

    if not table.exists() or not table.read_text().strip():
        return ended("no_archive_table", f"{table} is missing or empty")
    with open(table, newline="") as handle:
        rows = list(csv.DictReader(handle, delimiter="\t"))
    if len(rows) != 1 or rows[0].get("run_accession") != run:
        return ended("another_run_in_the_table", f"{table} does not hold one line for {run}")
    row = rows[0]
    for name in ("sample_accession", "library_layout", "read_count", "base_count"):
        status[name] = row.get(name, "")
    files = [name for name in row.get("fastq_ftp", "").split(";") if name]
    sums = [name for name in row.get("fastq_md5", "").split(";") if name]
    if not files or len(files) != len(sums):
        return ended("no_files_listed", "fastq_ftp and fastq_md5 do not list the same files")
    names = [name.rsplit("/", 1)[-1] for name in files]
    mates = [f"{run}_1.fastq.gz", f"{run}_2.fastq.gz"]
    if not set(mates) <= set(names) or len(names) > 3:
        return ended("not_two_mate_files", f"the archive lists {', '.join(names)}")
    for name, wanted in zip(names, sums, strict=True):
        path = fastq / name
        if not path.exists():
            return ended("file_missing", f"{path} is not there")
        found = md5_of(path)
        status["files"][name] = found
        if found != wanted:
            return ended("checksum_differs", f"{name} has {found}, and the archive {wanted}")
    status["mates"] = [str(fastq / name) for name in mates]
    status["reads_without_a_mate"] = {"records": 0, "bases": 0}
    for name in names:
        if name not in mates:
            try:
                lengths = [length for _name, length in records(fastq / name)]
            except FastqError as error:
                return ended("checksum_differs", f"the third file cannot be read: {error}")
            status["reads_without_a_mate"] = {"records": len(lengths), "bases": sum(lengths)}
    return ended("verified")


def measure(status: dict) -> dict:
    mate_1, mate_2 = (Path(name) for name in status["mates"])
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
        "run": status["run"],
        "files": status["files"],
        "mate_1": str(mate_1),
        "mate_2": str(mate_2),
        "records_1": counts[0],
        "records_2": counts[1],
        "names_agree": agree,
        "records_whose_names_differ": names_differ,
        "first_names_that_differ": differ,
        "in_step": agree and counts[0] == counts[1] and counts[0] > 0,
        "lengths_1": {str(length): lengths[0][length] for length in sorted(lengths[0])},
        "lengths_2": {str(length): lengths[1][length] for length in sorted(lengths[1])},
        "pairs_with_mates_of_equal_length": equal_length,
        "bases_1": bases[0],
        "bases_2": bases[1],
        "bases": sum(bases),
    }


def has_expected_lengths(found: dict, expected: str) -> bool:
    """Every mate of each file has the one length that is expected for that file."""
    wanted = expected.split(";")
    if len(wanted) != 2 or not all(length.isdigit() for length in wanted):
        raise SystemExit(f"expected_mate_lengths must be two lengths, not {expected!r}")
    return [list(found["lengths_1"]), list(found["lengths_2"])] == [[wanted[0]], [wanted[1]]]


def as_in_the_list(measured: int, alone: int, listed: int) -> str:
    if measured == listed:
        return "yes"
    return "with_the_reads_without_a_mate" if measured + alone == listed else "no"


def load(folder: Path, run: str, what: str) -> dict | None:
    path = folder / f"{run}.json"
    if not path.exists():
        return None
    found = json.loads(path.read_text())
    if found.get("run") != run:
        raise SystemExit(f"{path} is the {what} of {found.get('run')!r} and not of {run}")
    return found


def summarize(runs: Path, statuses: Path, mates: Path, out: str) -> int:
    with open(runs, newline="") as handle:
        listed = list(csv.DictReader(handle, delimiter="\t"))
    run_rows, lines = [], {}
    for row in listed:
        run, planned = row["run_accession"], row["use"]
        if planned not in ("yes", "if_the_preflight_passes"):
            raise SystemExit(f"{runs}: unknown use {planned!r}")
        status = load(statuses, run, "status")
        if status is None:
            raise SystemExit(f"no status for {run}: run the archive command for every run")
        verified = status["status"] == "verified"
        found = load(mates, run, "measurement") if verified else None
        if verified and found is None:
            raise SystemExit(f"{run} is verified and has no measurement")
        if found is not None and found.get("files") != status["files"]:
            raise SystemExit(f"the measurement of {run} is of other files than its status")
        unreadable = found is not None and "error" in found
        usable = bool(found and not unreadable and found["in_step"])
        if planned == "yes":
            used = usable
            state = "ok" if usable else "technical_failure"
        else:
            used = usable and has_expected_lengths(found, row.get("expected_mate_lengths", "."))
            state = "passed" if used else "did_not_pass"
        alone = status.get("reads_without_a_mate", {"records": 0, "bases": 0})
        now = "."
        if status.get("read_count", "").isdigit() and status.get("base_count", "").isdigit():
            same = (status["read_count"], status["base_count"]) == (
                row["read_count"],
                row["base_count"],
            )
            now = "yes" if same else "no"
        if found is None or unreadable:
            measured = ["."] * 6 + [str(alone["records"]) if verified else ".", ".", "."]
        else:
            same_count = found["records_1"] == found["records_2"]
            records_fit = as_in_the_list(
                found["records_1"], alone["records"], int(row["read_count"])
            )
            measured = [
                found["records_1"],
                found["records_2"],
                "yes" if found["in_step"] else "no",
                ";".join(f"{length}:{count}" for length, count in found["lengths_1"].items()),
                ";".join(f"{length}:{count}" for length, count in found["lengths_2"].items()),
                found["bases"],
                alone["records"],
                records_fit if same_count else "no",
                as_in_the_list(found["bases"], alone["bases"], int(row["base_count"])),
            ]
        run_rows.append(
            [row["line"], run, planned, "unreadable" if unreadable else status["status"]]
            + [*measured, now]
            + ["yes" if usable else "no", "yes" if used else "no", state]
        )
        line = lines.setdefault(
            row["line"],
            {"used": [], "not": [], "pairs": 0, "bases": 0, "lengths": set(), "failed": False},
        )
        line["failed"] |= state == "technical_failure"
        if used:
            line["used"].append(run)
            line["pairs"] += found["records_1"]
            line["bases"] += found["bases"]
            line["lengths"] |= set(map(int, found["lengths_1"])) | set(map(int, found["lengths_2"]))
        else:
            line["not"].append(f"{run}:{state}")
    line_rows = [
        [
            name,
            ";".join(line["used"]) or ".",
            ";".join(line["not"]) or ".",
            line["pairs"],
            line["bases"],
            f"{line['bases'] / GENOME_SIZE:.1f}",
            ";".join(map(str, sorted(line["lengths"]))) or ".",
            "a_planned_run_failed" if line["failed"] else "ok" if line["used"] else "no_usable_run",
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
    failed = [row[1] for row in run_rows if row[-1] == "technical_failure"]
    if failed:
        print(f"planned and not usable: {', '.join(failed)}", file=sys.stderr)
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    commands = parser.add_subparsers(dest="command", required=True)
    first = commands.add_parser("archive")
    first.add_argument("--run", required=True)
    first.add_argument("--table", type=Path, required=True)
    first.add_argument("--fastq", type=Path, required=True)
    first.add_argument("--out", type=Path, required=True)
    one = commands.add_parser("measure")
    one.add_argument("--status", type=Path, required=True)
    one.add_argument("--out", type=Path, required=True)
    many = commands.add_parser("summarize")
    many.add_argument("--runs", type=Path, required=True)
    many.add_argument("--status", type=Path, required=True)
    many.add_argument("--mates", type=Path, required=True)
    many.add_argument("--out", required=True)
    options = parser.parse_args()
    if options.command == "archive":
        status = archive(options.run, options.table, options.fastq)
        options.out.parent.mkdir(parents=True, exist_ok=True)
        options.out.write_text(json.dumps(status, indent=2) + "\n")
        print(f"{options.run}: {status['status']} {status['note']}".rstrip(), file=sys.stderr)
        return 0
    if options.command == "measure":
        status = json.loads(options.status.read_text())
        if status["status"] != "verified":
            print(f"{status['run']} is {status['status']}: not measured", file=sys.stderr)
            return 0
        try:
            found = measure(status)
        except FastqError as error:
            # written down, so that the loop over the runs goes on and the summary can
            # say that the run is not usable
            found = {"run": status["run"], "files": status["files"], "error": str(error)}
            print(f"{status['run']}: {error}", file=sys.stderr)
        options.out.parent.mkdir(parents=True, exist_ok=True)
        options.out.write_text(json.dumps(found, indent=2) + "\n")
        return 0
    return summarize(options.runs, options.status, options.mates, options.out)


if __name__ == "__main__":
    sys.exit(main())
