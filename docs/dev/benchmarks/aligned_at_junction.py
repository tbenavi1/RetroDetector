#!/usr/bin/env python3
"""Read bases aligned at a junction: what the support for an intron would be if a record
had to align some, or had to hold the junction's own two bases.

``retrodetector junction-evidence`` counts a record for a junction when the record
**covers** ten transcript bases on each side of it, with at most ten read bases
inserted there. It does not ask that a read base is aligned to any of them. A record
with a deletion or a skip over the junction covers the window and counts. This script
measures what would change if it did not, for candidate rules that the package does
not have. **It describes. It changes no count and no call of the package.**

Two steps.

    samtools view TX.bam | python aligned_at_junction.py records \\
        --evidence tx.junction_evidence.tsv --out records.tsv

reads the alignments that the evidence table was made from, in the same order, and
writes for every row of the table what its record does at the junction (one row for a
record and a junction, with the read group, the read name, and the mate of the record):

``aligned_left``, ``aligned_right``
    read bases aligned to the last ``--overhang`` transcript bases before the junction
    and to the first after it (``retrodetector.cigar.junction_window``). The step
    stops when a table that has these columns gives other numbers, which is how a
    wrong ``--overhang`` is found.
``before_aligned``, ``after_aligned``
    whether a read base is aligned to the last base before the junction and to the
    first after it: the two bases that meet there.
``crossed_by``
    ``D`` or ``N`` when one deletion or skip covers both of those bases.
``gap_length``
    reference bases of the longest deletion or skip that covers either of them.
``inserted_at_junction``
    read bases inserted between the two.

Record numbers count every line that is neither a header nor blank, from 1, as
``retrodetector junction-evidence`` counts them. The step stops when a record is not
the one that the table gives for its number, by read name, flag, transcript, first
base on the transcript, and read group (the ``RG`` tag of the record, or none).

    python aligned_at_junction.py compare --records records.tsv \\
        --rows g.genome_evidence.tsv --introns g.genome_intron_support.tsv \\
        --out compare/aligned

applies each condition to the rows of the genome stage, **row by row, before the
molecules of an intron are counted again.** A row is one record at one junction. A
molecule still counts for an intron when one row of it, of either mate and at any
transcript of the gene that has the intron, passes the condition and is not
``parent_with_intron``. That is how the genome stage counts, with rows left out. No
condition can add a molecule or a call.

**The conditions.** ``as_now`` leaves every row. The others leave a row when

``aligned_K``
    at least K read bases are aligned on each side, of the ``--overhang`` bases there
    (``--aligned``, by default 1, 5, and 10). With K equal to the overhang, every
    base of the window is aligned.
``not_crossed``
    no deletion or skip covers both bases that meet at the junction.
``boundary_aligned``
    a read base is aligned to each of those two bases. A deletion that begins or ends
    at the junction fails this and passes ``not_crossed``.
``aligned_K_and_not_crossed``, ``aligned_K_and_boundary_aligned``
    both, for each K below the overhang.

Those leave the insertion allowance of the evidence stage as it is: a row with read
bases inserted at the junction passes every one of them that its aligned bases pass.
Two more conditions are measured beside them and do not:

``junction_held``
    ``boundary_aligned``, and no read base is inserted between the two bases. The
    read then has the two bases next to each other, as the transcript has them.
``aligned_K_and_junction_held``
    both, for each K between 1 and the overhang.

**Tables.** ``.conditions.tsv`` has one row for a condition: the rows left and
rejected, those of them whose category counts, the pairs of a molecule and an intron
that count now and under the condition (``molecule_introns``; the difference is the
molecules that lose their last row that qualifies at an intron), and the introns
called now and under the condition. ``.introns.tsv`` has one row for each row of the
intron table, with the molecules that count and the call under each condition.
``.kinds.tsv`` counts the rows by what their record does at the junction and by their
category. ``.summary.json`` repeats the conditions table with the parameters.

``--junction-support`` takes the support table of the same run of the genome stage
(``genome_support.tsv``) and adds ``.junctions.tsv``: the same for each junction of a
transcript, where a molecule counts by its rows at that junction alone. The row for
an intron stays the unit of a call. The junctions are for setting a run beside an
older one that named junctions.

``--classes TABLE`` with ``--class-columns NAME ...`` (both need ``--junction-support``)
adds ``.by_class.tsv``. The table has one line for a junction (``gene_id``,
``transcript_id``, ``junction_index``) and says something of it in the named columns,
as the table of run 006 says what most reads of a junction were in run 003. For each
combination of those values and each condition: the junctions, those that are called,
the genes with one that is called, and the molecules that count. A junction of the
table that has no row here is counted, with zero, and is never left out. A junction
with rows that the table does not have is counted under ``not_in_the_table``.

``--row-classes TABLE`` with ``--row-class-columns NAME ...`` adds ``.by_row_class.tsv``.
The table has one line for a row of the genome stage (``record_number``,
``transcript_id``, ``junction_index``) and says something of it in the named columns,
as the table of run 011 says where the two read bases of a row lie. For each
combination of those values and each category: the rows, and the rows that each
condition leaves. A row that the table does not have is counted under
``not_in_the_table``. This is a table of rows, and rows are not molecules.

A record number says which record only within one reading of the alignments, so the
records table carries the read group, the read name, and the mate of every record,
and the step compares them with those of the rows of the genome stage. Two tables that
were made from the same alignments in another order agree in every count of ``as_now``
and would give other counts under a condition. The same holds for ``--row-classes``:
where that table has ``read_name`` or ``category``, they must be those of the row.

The step stops when the tables are not of one run: when a row of the genome stage has
no row in the records table, or is there twice, or is of another read, or when the
molecules of an intron or of a junction counted here under ``as_now`` are not those of
the table of the stage.
"""

from __future__ import annotations

import argparse
import csv
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
from typing import NamedTuple

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "src"))

from retrodetector.cigar import junction_boundary, junction_window, parse_cigar  # noqa: E402

NOT_COUNTED = "parent_with_intron"
CATEGORIES = ("elsewhere", "parent_without_intron", "unclear", "not_aligned", "parent_with_intron")
# the columns of an evidence table that say which record a row is of, in the order of
# the first four fields of a SAM line
RECORD = ("read_name", "flag", "transcript_id", "alignment_start")
RECORD_COLUMNS = (
    "record_number",
    "read_group",
    "read_name",
    "mate",
    "transcript_id",
    "junction_index",
    "overhang",
    "aligned_left",
    "aligned_right",
    "before_aligned",
    "after_aligned",
    "crossed_by",
    "gap_length",
    "inserted_at_junction",
)
DEFAULT_OVERHANG = 10
DEFAULT_ALIGNED = (1, 5, 10)
AS_NOW = "as_now"


class Measured(NamedTuple):
    """What one record does at one junction."""

    overhang: int
    aligned_left: int
    aligned_right: int
    before_aligned: bool
    after_aligned: bool
    crossed_by: str
    gap_length: int
    inserted: int
    # whose record it is, as the records table says: read group, read name, and mate.
    # Empty when not known, and then not compared.
    read: tuple[str, str, str] = ("", "", "")


def columns_of(path: str, needed: tuple[str, ...]) -> tuple[list[str], list[dict[str, str]]]:
    """The columns and rows of a table that must have these columns."""
    with open(path, newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE)
        names = list(reader.fieldnames or ())
        missing = [name for name in needed if name not in names]
        if missing:
            raise SystemExit(f"{path}: no column {', '.join(missing)}")
        return names, list(reader)


def yes(flag: bool) -> str:
    return "yes" if flag else "no"


def measure(cigar: str, position: int, junction: int, overhang: int) -> Measured:
    operations = parse_cigar(cigar)
    window = junction_window(operations, position, junction, overhang)
    boundary = junction_boundary(operations, position, junction)
    return Measured(
        overhang,
        window.aligned_left,
        window.aligned_right,
        boundary.before_aligned,
        boundary.after_aligned,
        boundary.crossed_by,
        boundary.gap_length,
        boundary.inserted,
    )


def write_records(lines, evidence, out_path, overhang: int = DEFAULT_OVERHANG) -> int:
    """What the record of every row of an evidence table does at the row's junction,
    from the lines of the alignments that the table was made from. Returns the number
    of rows written."""
    if overhang < 1:
        raise SystemExit("--overhang must be at least 1")
    needed = ("record_number", *RECORD, "junction_index", "junction_position")
    needed += ("read_group", "mate")
    names, rows = columns_of(str(evidence), needed)
    checked = "window_aligned_left" in names and "window_aligned_right" in names
    # what the table says of a record, and the junctions that it has a row for
    wanted: dict[int, tuple[str, ...]] = {}
    junctions: dict[int, list[dict[str, str]]] = defaultdict(list)
    for row in rows:
        number = int(row["record_number"])
        record = tuple(row[name] for name in RECORD)
        if wanted.setdefault(number, record) != record:
            raise SystemExit(f"{evidence}: record {number} is two records")
        junctions[number].append(row)
    found = written = number = 0
    Path(out_path).parent.mkdir(parents=True, exist_ok=True)
    with open(out_path, "w") as out:
        out.write("\t".join(RECORD_COLUMNS) + "\n")
        for line in lines:
            if line.startswith("@") or not line.strip():
                continue
            number += 1
            # every line is read, also after the last record of the table: a program
            # that writes into a closed pipe ends with an error
            record = wanted.get(number)
            if record is None:
                continue
            fields = line.rstrip("\r\n").split("\t")
            if tuple(fields[:4]) != record:
                raise SystemExit(
                    f"record {number} is {' '.join(fields[:4])}, and {evidence} gives "
                    f"{' '.join(record)} (read, flag, transcript, first base). "
                    "These are not the alignments that the table was made from, in their order."
                )
            # The read group is read from the record itself, as the evidence stage reads
            # it: the RG tag, or nothing. Two reads of two groups can share a name, a
            # flag, a transcript, and a first base, and copying the group from the
            # table would then agree with any record.
            group = next((tag[5:] for tag in fields[11:] if tag.startswith("RG:Z:")), "")
            if any(row["read_group"] != group for row in junctions[number]):
                raise SystemExit(
                    f"record {number}, of read {record[0]!r}, is of read group {group!r}, and "
                    f"{evidence} gives {junctions[number][0]['read_group']!r}. "
                    "These are not the alignments that the table was made from, in their order."
                )
            found += 1
            for row in junctions[number]:
                at = measure(fields[5], int(fields[3]), int(row["junction_position"]), overhang)
                if checked and (at.aligned_left, at.aligned_right) != (
                    int(row["window_aligned_left"]),
                    int(row["window_aligned_right"]),
                ):
                    raise SystemExit(
                        f"record {number}, junction {row['junction_index']} of "
                        f"{row['transcript_id']}: {at.aligned_left} and {at.aligned_right} "
                        f"aligned bases in a window of {overhang}, and {evidence} gives "
                        f"{row['window_aligned_left']} and {row['window_aligned_right']}. "
                        "Give the --overhang that the evidence was made with."
                    )
                values = [number, row["read_group"], record[0], row["mate"]]
                values += [row["transcript_id"], row["junction_index"]]
                values += [overhang, at.aligned_left, at.aligned_right]
                values += [yes(at.before_aligned), yes(at.after_aligned), at.crossed_by]
                values += [at.gap_length, at.inserted]
                out.write("\t".join(map(str, values)) + "\n")
                written += 1
    if found != len(wanted):
        raise SystemExit(
            f"{len(wanted) - found} of the {len(wanted)} records of {evidence} were not "
            f"among the {number} records read"
        )
    return written


def records(options) -> int:
    written = write_records(sys.stdin, options.evidence, options.out, options.overhang)
    print(f"{written} rows of {options.evidence}", file=sys.stderr)
    return 0


def load_records(path: str) -> dict[tuple[int, str, str], Measured]:
    """The records table, by record number, transcript, and junction."""
    measured: dict[tuple[int, str, str], Measured] = {}
    for row in columns_of(path, RECORD_COLUMNS)[1]:
        key = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        if key in measured:
            raise SystemExit(f"{path}: record {key[0]} is there twice for one junction")
        measured[key] = Measured(
            int(row["overhang"]),
            int(row["aligned_left"]),
            int(row["aligned_right"]),
            row["before_aligned"] == "yes",
            row["after_aligned"] == "yes",
            row["crossed_by"],
            int(row["gap_length"]),
            int(row["inserted_at_junction"]),
            (row["read_group"], row["read_name"], row["mate"]),
        )
    return measured


def conditions_for(aligned: tuple[int, ...], overhang: int) -> dict:
    """The conditions, by name, each a test of what a record does at a junction."""
    if any(count < 1 or count > overhang for count in aligned):
        raise SystemExit(f"--aligned must be from 1 to the overhang of the records, {overhang}")

    def at_least(count: int):
        return lambda at: min(at.aligned_left, at.aligned_right) >= count

    def not_crossed(at: Measured) -> bool:
        return not at.crossed_by

    def boundary(at: Measured) -> bool:
        return at.before_aligned and at.after_aligned

    def held(at: Measured) -> bool:
        return boundary(at) and not at.inserted

    def both(first, second):
        return lambda at: first(at) and second(at)

    found = {AS_NOW: lambda at: True}
    counts = sorted(set(aligned))
    for count in counts:
        found[f"aligned_{count}"] = at_least(count)
    tests = {"not_crossed": not_crossed, "boundary_aligned": boundary, "junction_held": held}
    found.update(tests)
    for name, test in tests.items():
        for count in counts:
            # with every base of the window aligned, the first two hold already, and
            # the two bases at the junction are a narrower test than one base on each
            # side. The third is given with the counts between those two only.
            if count == overhang or (count == 1 and name != "not_crossed"):
                continue
            found[f"aligned_{count}_and_{name}"] = both(at_least(count), test)
    return found


class Regrouped(NamedTuple):
    """The rows of the genome stage under each condition, counted again."""

    rows: int
    counting_rows: int
    rows_left: Counter  # by condition
    counting_rows_left: Counter
    molecules: dict  # intron -> every molecule with a row there
    counting: dict  # condition -> intron -> the molecules that count
    kinds: Counter  # (smaller flank, boundary, crossed by, inserted, category) -> rows
    # the same two for a junction of a transcript: (gene, transcript, junction index)
    junction_molecules: dict
    junction_counting: dict


def boundary_of(at: Measured) -> str:
    return ("neither", "one", "both")[at.before_aligned + at.after_aligned]


def regroup(rows: list[dict[str, str]], measured: dict, conditions: dict, source: str = "rows"):
    """Apply each condition to the rows, and count the molecules of every intron again.

    A molecule is a read group and a read name, and an intron is a gene, a contig, and
    the first and last base, as in the genome stage.
    """
    rows_left: Counter = Counter()
    counting_rows_left: Counter = Counter()
    molecules: dict[tuple, set] = defaultdict(set)
    counting: dict[str, dict[tuple, set]] = {name: defaultdict(set) for name in conditions}
    at_junction: dict[tuple, set] = defaultdict(set)
    counting_at: dict[str, dict[tuple, set]] = {name: defaultdict(set) for name in conditions}
    kinds: Counter = Counter()
    counting_rows = 0
    taken: set[tuple] = set()
    for row in rows:
        key = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        at = measured.get(key)
        if at is None:
            raise SystemExit(
                f"{source}: record {key[0]} at junction {key[2]} of {key[1]} has no row "
                "in the records table. The tables are not of one run."
            )
        if key in taken:
            raise SystemExit(
                f"{source}: record {key[0]} has two rows at junction {key[2]} of {key[1]}"
            )
        taken.add(key)
        # A record number says which record only within one reading of the alignments.
        # Two tables made from the same alignments in another order agree in every
        # count and name other records, so the read is compared too.
        here = (row["read_group"], row["read_name"], row.get("mate", at.read[2]))
        if at.read[1] and here != at.read:
            raise SystemExit(
                f"{source}: record {key[0]} at junction {key[2]} of {key[1]} is of read "
                f"group {here[0]!r}, read {here[1]!r}, mate {here[2]}, and the records "
                f"table gives {at.read[0]!r}, {at.read[1]!r}, {at.read[2]}. The two tables "
                "were not made from the same alignments in the same order."
            )
        if row["category"] not in CATEGORIES:
            raise SystemExit(f"{source}: a category {row['category']!r}")
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        molecule = (row["read_group"], row["read_name"])
        counts = row["category"] != NOT_COUNTED
        counting_rows += counts
        molecules[intron].add(molecule)
        junction = (row["gene_id"], row["transcript_id"], row["junction_index"])
        at_junction[junction].add(molecule)
        smaller = min(at.aligned_left, at.aligned_right)
        kinds[(smaller, boundary_of(at), at.crossed_by, at.inserted, row["category"])] += 1
        for name, test in conditions.items():
            if test(at):
                rows_left[name] += 1
                if counts:
                    counting_rows_left[name] += 1
                    counting[name][intron].add(molecule)
                    counting_at[name][junction].add(molecule)
    return Regrouped(
        len(rows),
        counting_rows,
        rows_left,
        counting_rows_left,
        molecules,
        counting,
        kinds,
        at_junction,
        counting_at,
    )


NOT_IN_THE_TABLE = "not_in_the_table"


def by_row_class(options, rows: list[dict[str, str]], measured: dict, conditions: dict) -> None:
    """The rows by what another table says of each, and what each condition leaves."""
    if not options.row_class_columns:
        raise SystemExit("--row-classes needs --row-class-columns")
    names = tuple(options.row_class_columns)
    key = ("record_number", "transcript_id", "junction_index")
    class_of: dict[tuple, tuple[str, ...]] = {}
    # what the table says of the row itself, where it has the column, to compare
    same = ("read_name", "category")
    said_of: dict[tuple, dict[str, str]] = {}
    columns, lines = columns_of(options.row_classes, (*key, *names))
    for row in lines:
        which = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        if which in class_of:
            raise SystemExit(
                f"{options.row_classes}: two lines for record {which[0]} at {which[1:]}"
            )
        class_of[which] = tuple(row[name] for name in names)
        said_of[which] = {name: row[name] for name in same if name in columns}
    absent = (NOT_IN_THE_TABLE,) * len(names)
    counts: dict[tuple, Counter] = defaultdict(Counter)
    for row in rows:
        which = (int(row["record_number"]), row["transcript_id"], row["junction_index"])
        for name, value in said_of.get(which, {}).items():
            if value != row[name]:
                raise SystemExit(
                    f"record {which[0]} at junction {which[2]} of {which[1]}: {name} is "
                    f"{row[name]!r} in {options.rows} and {value!r} in {options.row_classes}. "
                    "The two tables are not of the same rows."
                )
        here = counts[(*class_of.get(which, absent), row["category"])]
        here["rows"] += 1
        at = measured[which]
        for name, test in conditions.items():
            here[name] += test(at)
    others = [name for name in conditions if name != AS_NOW]
    with open(str(options.out) + ".by_row_class.tsv", "w") as handle:
        handle.write("\t".join([*names, "category", "rows", *(f"left_{n}" for n in others)]) + "\n")
        for group in sorted(counts):
            values = [*group, counts[group]["rows"], *(counts[group][name] for name in others)]
            handle.write("\t".join(map(str, values)) + "\n")


def junctions_and_classes(options, found: Regrouped, conditions: dict) -> None:
    """The table of junctions and, when asked, the table by class. See the head."""
    minimum = options.min_support
    others = [name for name in conditions if name != AS_NOW]
    needed = ("gene_id", "transcript_id", "junction_index", "junction_informative")
    needed += ("molecules", "supporting_molecules", "meets_min_support")
    columns = ["gene_id", "transcript_id", "junction_index", "junction_informative"]
    columns += ["molecules", "supporting", "called"]
    columns += [f"supporting_{name}" for name in others]
    columns += [f"called_{name}" for name in others]
    # junction -> condition -> (molecules that count, called)
    result: dict[tuple, dict[str, tuple[int, bool]]] = {}
    with open(str(options.out) + ".junctions.tsv", "w") as handle:
        handle.write("\t".join(columns) + "\n")
        for row in columns_of(options.junction_support, needed)[1]:
            junction = (row["gene_id"], row["transcript_id"], row["junction_index"])
            if junction in result:
                raise SystemExit(f"{options.junction_support}: {' '.join(junction)} twice")
            now = len(found.junction_counting[AS_NOW].get(junction, ()))
            everyone = len(found.junction_molecules.get(junction, ()))
            if (everyone, now) != (int(row["molecules"]), int(row["supporting_molecules"])):
                raise SystemExit(
                    f"{' '.join(junction)}: {everyone} molecules and {now} that count in "
                    f"{options.rows}, and {row['molecules']} and {row['supporting_molecules']} "
                    f"in {options.junction_support}. The tables are not of one run."
                )
            informative = row["junction_informative"] != "no"
            if (row["meets_min_support"] == "yes") != (now >= minimum and informative):
                raise SystemExit(
                    f"{' '.join(junction)}: meets_min_support is {row['meets_min_support']} "
                    f"with {now} molecules in {options.junction_support}. Give the "
                    "--min-support of the run."
                )
            left = {
                name: len(found.junction_counting[name].get(junction, ())) for name in conditions
            }
            result[junction] = {
                name: (left[name], left[name] >= minimum and informative) for name in conditions
            }
            values = [*junction, row["junction_informative"], everyone, now]
            values += [yes(result[junction][AS_NOW][1])]
            values += [left[name] for name in others]
            values += [yes(result[junction][name][1]) for name in others]
            handle.write("\t".join(map(str, values)) + "\n")
    missing = set(found.junction_molecules) - set(result)
    if missing:
        raise SystemExit(
            f"{len(missing)} junctions of {options.rows} have no row in "
            f"{options.junction_support}. The tables are not of one run."
        )
    if not options.classes:
        if options.class_columns:
            raise SystemExit("--class-columns needs --classes")
        return
    if not options.class_columns:
        raise SystemExit("--classes needs --class-columns")
    names = tuple(options.class_columns)
    class_of: dict[tuple, tuple[str, ...]] = {}
    key = ("gene_id", "transcript_id", "junction_index")
    for row in columns_of(options.classes, (*key, *names))[1]:
        junction = tuple(row[name] for name in key)
        if junction in class_of:
            raise SystemExit(f"{options.classes}: {' '.join(junction)} twice")
        class_of[junction] = tuple(row[name] for name in names)
    nothing = {name: (0, False) for name in conditions}
    counts: dict[tuple, Counter] = defaultdict(Counter)
    genes: dict[tuple, set] = defaultdict(set)
    called_genes: dict[tuple, set] = defaultdict(set)
    absent = (NOT_IN_THE_TABLE,) * len(names)
    for junction in sorted(set(class_of) | set(result)):
        group = class_of.get(junction, absent)
        for name in conditions:
            supporting, called = result.get(junction, nothing)[name]
            here = counts[(group, name)]
            here["junctions"] += 1
            here["junctions_with_rows"] += junction in result
            here["called"] += called
            here["molecules"] += supporting
            genes[(group, name)].add(junction[0])
            if called:
                called_genes[(group, name)].add(junction[0])
    with open(str(options.out) + ".by_class.tsv", "w") as handle:
        head = [*names, "condition", "junctions", "junctions_with_rows", "genes", "called"]
        head += ["genes_called", "molecules"]
        handle.write("\t".join(head) + "\n")
        for group in sorted({group for group, _name in counts}):
            for name in conditions:
                here = counts[(group, name)]
                values = [*group, name, here["junctions"], here["junctions_with_rows"]]
                values += [len(genes[(group, name)]), here["called"]]
                values += [len(called_genes[(group, name)]), here["molecules"]]
                handle.write("\t".join(map(str, values)) + "\n")


CONDITION_COLUMNS = (
    "condition",
    "rows",
    "rows_left",
    "rows_rejected",
    "counting_rows",
    "counting_rows_left",
    "counting_rows_rejected",
    "molecule_introns",
    "molecule_introns_left",
    "molecule_introns_lost",
    "introns_with_a_molecule_lost",
    "introns_called",
    "introns_called_left",
    "introns_called_lost",
    "genes_called",
    "genes_called_left",
)


def compare(options) -> int:
    Path(str(options.out)).parent.mkdir(parents=True, exist_ok=True)
    measured = load_records(options.records)
    overhangs = {at.overhang for at in measured.values()}
    if len(overhangs) > 1:
        raise SystemExit(f"{options.records}: more than one overhang")
    overhang = overhangs.pop() if overhangs else DEFAULT_OVERHANG
    conditions = conditions_for(tuple(options.aligned), overhang)
    needed = ("record_number", "read_group", "read_name", "mate", "gene_id", "transcript_id")
    needed += ("junction_index", "contig", "intron_start", "intron_end", "category")
    rows = columns_of(options.rows, needed)[1]
    found = regroup(rows, measured, conditions, options.rows)
    if options.row_classes:
        by_row_class(options, rows, measured, conditions)
    elif options.row_class_columns:
        raise SystemExit("--row-class-columns needs --row-classes")

    minimum = options.min_support
    needed = ("gene_id", "contig", "intron_start", "intron_end", "junction_informative")
    needed += ("molecules", "supporting_molecules", "meets_min_support")
    totals = {name: Counter() for name in conditions}
    genes = {name: set() for name in conditions}
    others = [name for name in conditions if name != AS_NOW]
    intron_columns = ["gene_id", "contig", "intron_start", "intron_end", "junction_informative"]
    intron_columns += ["molecules", "supporting", "called"]
    intron_columns += [f"supporting_{name}" for name in others]
    intron_columns += [f"called_{name}" for name in others]
    out = Path(str(options.out) + ".introns.tsv")
    out.parent.mkdir(parents=True, exist_ok=True)
    seen = set()
    with open(out, "w") as handle:
        handle.write("\t".join(intron_columns) + "\n")
        for row in columns_of(options.introns, needed)[1]:
            intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
            if intron in seen:
                raise SystemExit(f"{options.introns}: {' '.join(intron)} is there twice")
            seen.add(intron)
            now = len(found.counting[AS_NOW].get(intron, ()))
            everyone = len(found.molecules.get(intron, ()))
            if (everyone, now) != (int(row["molecules"]), int(row["supporting_molecules"])):
                raise SystemExit(
                    f"{' '.join(intron)}: {everyone} molecules and {now} that count in "
                    f"{options.rows}, and {row['molecules']} and {row['supporting_molecules']} "
                    f"in {options.introns}. The tables are not of one run."
                )
            informative = row["junction_informative"] != "no"
            called = row["meets_min_support"] == "yes"
            if called != (now >= minimum and informative):
                raise SystemExit(
                    f"{' '.join(intron)}: meets_min_support is {row['meets_min_support']} "
                    f"with {now} molecules and junction_informative "
                    f"{row['junction_informative']}. Give the --min-support of the run. A run "
                    "that counts uninformative junctions is not read by this script."
                )
            left = {name: len(found.counting[name].get(intron, ())) for name in conditions}
            calls = {name: left[name] >= minimum and informative for name in conditions}
            for name in conditions:
                here = totals[name]
                here["molecule_introns"] += now
                here["molecule_introns_left"] += left[name]
                here["introns_with_a_molecule_lost"] += left[name] < now
                here["introns_called"] += called
                here["introns_called_left"] += calls[name]
                if calls[name]:
                    genes[name].add(row["gene_id"])
            values = [*intron, row["junction_informative"], everyone, now, yes(called)]
            values += [left[name] for name in others]
            values += [yes(calls[name]) for name in others]
            handle.write("\t".join(map(str, values)) + "\n")
    not_in_table = set(found.molecules) - seen
    if not_in_table:
        raise SystemExit(
            f"{len(not_in_table)} introns of {options.rows} have no row in {options.introns}. "
            "The tables are not of one run."
        )

    if options.junction_support:
        junctions_and_classes(options, found, conditions)
    elif options.classes or options.class_columns:
        raise SystemExit("--classes and --class-columns need --junction-support")

    lines = []
    for name in conditions:
        here = totals[name]
        rows_left, counting_left = found.rows_left[name], found.counting_rows_left[name]
        lines.append(
            {
                "condition": name,
                "rows": found.rows,
                "rows_left": rows_left,
                "rows_rejected": found.rows - rows_left,
                "counting_rows": found.counting_rows,
                "counting_rows_left": counting_left,
                "counting_rows_rejected": found.counting_rows - counting_left,
                "molecule_introns": here["molecule_introns"],
                "molecule_introns_left": here["molecule_introns_left"],
                "molecule_introns_lost": here["molecule_introns"] - here["molecule_introns_left"],
                "introns_with_a_molecule_lost": here["introns_with_a_molecule_lost"],
                "introns_called": here["introns_called"],
                "introns_called_left": here["introns_called_left"],
                "introns_called_lost": here["introns_called"] - here["introns_called_left"],
                "genes_called": len(genes[AS_NOW]),
                "genes_called_left": len(genes[name]),
            }
        )
    with open(str(options.out) + ".conditions.tsv", "w") as handle:
        handle.write("\t".join(CONDITION_COLUMNS) + "\n")
        for line in lines:
            handle.write("\t".join(str(line[column]) for column in CONDITION_COLUMNS) + "\n")
    with open(str(options.out) + ".kinds.tsv", "w") as handle:
        handle.write("smaller_flank\tboundary\tcrossed_by\tinserted_at_junction\tcategory\trows\n")
        for kind in sorted(found.kinds, key=lambda kind: (kind[0], kind[1], kind[2], kind[3])):
            handle.write("\t".join(map(str, (*kind, found.kinds[kind]))) + "\n")
    summary = {
        "records": options.records,
        "rows": options.rows,
        "introns": options.introns,
        "overhang": overhang,
        "aligned": sorted(set(options.aligned)),
        "min_support": minimum,
        "junction_support": options.junction_support,
        "classes": options.classes,
        "class_columns": options.class_columns,
        "row_classes": options.row_classes,
        "row_class_columns": options.row_class_columns,
        "rows_by_boundary": {
            name: sum(count for kind, count in found.kinds.items() if kind[1] == name)
            for name in ("both", "one", "neither")
        },
        "rows_crossed_by": {
            code: sum(count for kind, count in found.kinds.items() if kind[2] == code)
            for code in ("D", "N")
        },
        "rows_with_read_bases_inserted_at_the_junction": sum(
            count for kind, count in found.kinds.items() if kind[3]
        ),
        "rows_with_no_aligned_base_on_a_side": sum(
            count for kind, count in found.kinds.items() if kind[0] == 0
        ),
        "conditions": lines,
    }
    with open(str(options.out) + ".summary.json", "w") as handle:
        json.dump(summary, handle, indent=2)
        handle.write("\n")
    for line in lines:
        print(
            f"{line['condition']}: {line['rows_rejected']} of {line['rows']} rows rejected, "
            f"{line['molecule_introns_lost']} of {line['molecule_introns']} molecules at an "
            f"intron lost, {line['introns_called_left']} of {line['introns_called']} introns "
            "still called",
            file=sys.stderr,
        )
    return 0


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    steps = parser.add_subparsers(dest="step", required=True)
    step = steps.add_parser("records", help="what every record does at its junction")
    step.add_argument("--evidence", required=True)
    step.add_argument("--overhang", type=int, default=DEFAULT_OVERHANG)
    step.add_argument("--out", required=True)
    step.set_defaults(run=records)
    step = steps.add_parser("compare", help="the support of every intron under each condition")
    step.add_argument("--records", required=True)
    step.add_argument("--rows", required=True)
    step.add_argument("--introns", required=True)
    step.add_argument("--aligned", type=int, nargs="+", default=list(DEFAULT_ALIGNED))
    step.add_argument("--min-support", type=int, default=10)
    step.add_argument("--junction-support")
    step.add_argument("--classes")
    step.add_argument("--class-columns", nargs="+")
    step.add_argument("--row-classes")
    step.add_argument("--row-class-columns", nargs="+")
    step.add_argument("--out", required=True)
    step.set_defaults(run=compare)
    options = parser.parse_args()
    return options.run(options)


if __name__ == "__main__":
    sys.exit(main())
