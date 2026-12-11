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
    ``not_two_mate_files``, ``file_missing``, ``file_unreadable``,
    ``checksum_differs``, or ``could_not_be_checked`` for anything else that went
    wrong, with the cause in ``note``. A third file, of reads without a mate, is read
    once: its records and bases are counted from the very bytes whose checksum is
    compared.

``measure``
    Only for a run whose status is ``verified``. For any other it says so, writes
    nothing, and ends without an error. It reads the two mate files record by record:
    the records of each, whether the names agree in order, and how many mates have each
    length. A name is the first word of the header line without a ``/1`` or ``/2`` at
    its end. ``in_step`` means that both files have the same number of records, at
    least one, and that the names agree. A record that is not four lines, with a name,
    at least one base, a ``+`` line, and as many qualities as bases, makes the file
    unreadable, and so does a file without a record, a damaged or cut-off gzip file,
    and text that is not UTF-8. The measurement then holds the ``error`` and nothing
    else, and the run is not usable.

    The checksum is taken again while the records are read, of the compressed bytes
    that are read, and it is written as ``md5_of_the_bytes_measured``. If a file is no
    longer the one that ``archive`` verified, the measurement is an ``error``. So a
    measurement is always of verified bytes, also when a file was replaced between the
    two commands.

``summarize``
    Sets the measurements beside ``runs.tsv``, which is the frozen list of the runs,
    and writes ``<out>.runs.tsv`` and ``<out>.lines.tsv``. It ends with an error when a
    run of the list has no status, when a verified run has no measurement, or when a
    status or a measurement names another run or other files than its own, or a
    measurement without an error is not of the bytes that the status verified.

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
import io
import json
import sys
import zlib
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


class HashedBytes:
    """A file opened for reading that keeps the MD5 of the bytes read from it."""

    def __init__(self, path: Path):
        self.raw = open(path, "rb")  # noqa: SIM115, closed by close()
        self.digest = hashlib.md5()  # noqa: S324, the archive publishes MD5

    def read(self, size: int = -1) -> bytes:
        block = self.raw.read(size)
        self.digest.update(block)
        return block

    def md5_of_the_whole_file(self) -> str:
        """Reads what is left, so that the checksum is of every byte of the file."""
        while self.read(1 << 20):
            pass
        return self.digest.hexdigest()

    def close(self) -> None:
        self.raw.close()


def records(path: Path, checksum: dict | None = None):
    """(name, number of bases) of every record of a FASTQ file, gzipped or not.

    With ``checksum``, the MD5 of the bytes of the file, as they were read for these
    records, is put in it under the file's name once the last record is read.
    """
    try:
        source = HashedBytes(path)
    except OSError as error:
        raise FastqError(f"{path}: cannot be opened: {error}") from error
    try:
        if str(path).endswith(".gz"):
            text = io.TextIOWrapper(gzip.GzipFile(fileobj=source, mode="rb"), encoding="utf-8")
        else:
            text = io.TextIOWrapper(io.BufferedReader(_Raw(source)), encoding="utf-8")
        yield from _records(path, text)
        if checksum is not None:
            checksum[path.name] = source.md5_of_the_whole_file()
    except (OSError, EOFError, zlib.error, UnicodeDecodeError) as error:
        # a damaged or cut-off gzip file, or text that is not text
        raise FastqError(f"{path}: cannot be read: {type(error).__name__}: {error}") from error
    finally:
        source.close()


class _Raw(io.RawIOBase):
    """HashedBytes as the raw stream of a file that is not compressed."""

    def __init__(self, source: HashedBytes):
        self.source = source

    def readable(self) -> bool:
        return True

    def readinto(self, buffer) -> int:
        block = self.source.read(len(buffer))
        buffer[: len(block)] = block
        return len(block)


def _records(path: Path, handle):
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
    source = HashedBytes(path)
    try:
        return source.md5_of_the_whole_file()
    finally:
        source.close()


def archive(run: str, table: Path, fastq: Path) -> dict:
    """The status of a run: what the archive lists, and whether the files are those."""
    status: dict = {"run": run, "status": None, "files": {}, "note": ""}

    def ended(name: str, note: str = "") -> dict:
        status["status"], status["note"] = name, note
        return status

    try:
        text = table.read_text() if table.exists() else ""
    except (OSError, UnicodeDecodeError) as error:
        return ended("no_archive_table", f"{table} cannot be read: {error}")
    if not text.strip():
        return ended("no_archive_table", f"{table} is missing or empty")
    rows = list(csv.DictReader(io.StringIO(text, newline=""), delimiter="\t"))
    if len(rows) != 1 or rows[0].get("run_accession") != run:
        return ended("another_run_in_the_table", f"{table} does not hold one line for {run}")
    # a line with fewer fields than the header has None for the missing ones
    row = {name: value or "" for name, value in rows[0].items() if isinstance(name, str)}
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
    alone = {"records": 0, "bases": 0}
    for name, wanted in zip(names, sums, strict=True):
        path = fastq / name
        if not path.exists():
            return ended("file_missing", f"{path} is not there")
        try:
            if name in mates:
                found = md5_of(path)
            else:
                # the reads without a mate: counted from the bytes that are hashed
                read: dict = {}
                for _name, length in records(path, read):
                    alone["records"] += 1
                    alone["bases"] += length
                found = read[name]
        except (OSError, FastqError) as error:
            return ended("file_unreadable", f"{name} cannot be read: {error}")
        status["files"][name] = found
        if found != wanted:
            return ended("checksum_differs", f"{name} has {found}, and the archive {wanted}")
    status["mates"] = [str(fastq / name) for name in mates]
    status["reads_without_a_mate"] = alone
    return ended("verified")


def measure(status: dict) -> dict:
    mate_1, mate_2 = (Path(name) for name in status["mates"])
    read: dict = {}
    first, second = records(mate_1, read), records(mate_2, read)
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
    for mate in (mate_1, mate_2):
        if read.get(mate.name) != status["files"].get(mate.name):
            raise FastqError(
                f"{mate}: the bytes that were measured have the MD5 {read.get(mate.name)}, and "
                f"the status verified {status['files'].get(mate.name)}. The file was changed "
                "after it was verified. Run the archive command again."
            )
    return {
        "run": status["run"],
        "files": status["files"],
        "md5_of_the_bytes_measured": read,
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
        if found is not None and not unreadable:
            for mate in status["mates"]:
                name = Path(mate).name
                measured_md5 = found.get("md5_of_the_bytes_measured", {}).get(name)
                if measured_md5 is None or measured_md5 != status["files"].get(name):
                    raise SystemExit(
                        f"the measurement of {run} is not of the bytes of {name} that its "
                        "status verified. Run the archive and the measure command again."
                    )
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
        try:
            status = archive(options.run, options.table, options.fastq)
        except Exception as error:  # noqa: BLE001, the loop over the runs must go on
            status = {"run": options.run, "status": "could_not_be_checked", "files": {}}
            status["note"] = f"{type(error).__name__}: {error}"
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
        except Exception as error:  # noqa: BLE001, the loop over the runs must go on
            # written down, so that the loop over the runs goes on and the summary can
            # say that the run is not usable
            cause = (
                str(error) if isinstance(error, FastqError) else f"{type(error).__name__}: {error}"
            )
            found = {"run": status["run"], "files": status["files"], "error": cause}
            print(f"{status['run']}: {error}", file=sys.stderr)
        options.out.parent.mkdir(parents=True, exist_ok=True)
        options.out.write_text(json.dumps(found, indent=2) + "\n")
        return 0
    return summarize(options.runs, options.status, options.mates, options.out)


if __name__ == "__main__":
    sys.exit(main())
