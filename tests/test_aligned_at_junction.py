"""``aligned_at_junction.py``: what the support of an intron would be if a record had to
align read bases at the junction."""

import csv
import importlib.util
import json
import subprocess
import sys
from pathlib import Path

import pytest

from retrodetector.genome_evidence import write_genome_evidence
from retrodetector.junction_evidence import write_junction_evidence

SCRIPT = Path(__file__).resolve().parents[1] / "docs/dev/benchmarks/aligned_at_junction.py"
CONDITIONS = (
    "as_now",
    "aligned_1",
    "aligned_5",
    "aligned_10",
    "not_crossed",
    "boundary_aligned",
    "junction_held",
    "aligned_1_and_not_crossed",
    "aligned_5_and_not_crossed",
    "aligned_5_and_boundary_aligned",
    "aligned_5_and_junction_held",
)
# gene g has one intron, which t1 has after base 100 and t2, which starts 50 bases
# earlier, after base 150. Gene k has one intron, after base 60 of t3.
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "g\tt1\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
    "g\tt2\t1\t40\tchr1\t+\t501\t900\t400\t40\t110\n"
    "g\tt2\t2\t150\tchr1\t+\t1101\t1600\t500\t110\t100\n"
    "k\tt3\t1\t60\tchr3\t+\t2001\t2400\t400\t60\t60\n"
)
G = ("g", "chr1", "1101", "1600")
K = ("k", "chr3", "2001", "2400")
# what a record on t1 from its first base does at the junction after base 100, by CIGAR:
# aligned bases on each side, the two bases, what crosses, the longest gap, inserted
KINDS = {
    "held": ("200M", (10, 10, "yes", "yes", "", 0, 0)),
    # the review's record: nine aligned bases on each side and neither of the two bases
    "crossed": ("99M2D99M", (9, 9, "no", "no", "D", 2, 0)),
    "skipped": ("99M2N99M", (9, 9, "no", "no", "N", 2, 0)),
    # both flanks deleted
    "flanks": ("80M40D80M", (0, 0, "no", "no", "D", 40, 0)),
    # a deletion that begins at the junction and takes half of the flank after it
    "begins": ("100M5D95M", (10, 5, "yes", "no", "", 5, 0)),
    # a deletion that ends one base before the junction: the two bases are aligned,
    # with one aligned base before them
    "ends_before": ("90M9D101M", (1, 10, "yes", "yes", "", 0, 0)),
    # read bases inserted between the two bases
    "inserted": ("100M4I96M", (10, 10, "yes", "yes", "", 0, 4)),
    # a deletion beside the junction that reaches neither base
    "beside": ("95M2D103M", (8, 10, "yes", "yes", "", 0, 0)),
}
# the conditions that each kind passes, beside as_now
PASSES = {
    "held": set(CONDITIONS),
    "crossed": {"aligned_1", "aligned_5"},
    "skipped": {"aligned_1", "aligned_5"},
    "flanks": set(),
    "begins": {"aligned_1", "aligned_5", "not_crossed"},
    "ends_before": {"aligned_1", "not_crossed", "boundary_aligned", "junction_held"},
    "inserted": set(CONDITIONS) - {"junction_held", "aligned_5_and_junction_held"},
    "beside": set(CONDITIONS) - {"aligned_10"},
}
PASSES["begins"] |= {"aligned_1_and_not_crossed", "aligned_5_and_not_crossed"}
PASSES["ends_before"] |= {"aligned_1_and_not_crossed"}


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def run(*arguments, stdin: str = "") -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, arguments)],
        input=stdin,
        capture_output=True,
        text=True,
    )


def read(path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def record(name: str, flag: int, reference: str, position: int, cigar: str) -> str:
    return f"{name}\t{flag}\t{reference}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def bases(cigar: str) -> int:
    """The read bases of a CIGAR without clips."""
    count, number = 0, ""
    for character in cigar:
        if character.isdigit():
            number += character
            continue
        count += int(number) if character in "MI=X" else 0
        number = ""
    return count


def a_read(name: str, cigar: str, transcript: str = "t1", position: int = 1, flag: int = 0):
    """A read with one record on a transcript and one record elsewhere in the genome."""
    return (
        [record(name, flag, transcript, position, cigar)],
        [record(name, flag, "chr2", 5001, f"{bases(cigar)}M")],
    )


def stages(folder: Path, reads, **options) -> dict[str, Path]:
    """Both stages of the package on made-up reads, and the lines of the transcript
    alignments. ``reads`` are pairs of transcript lines and genome lines. ``junctions``
    is another table of junctions than ``JUNCTIONS``."""
    folder.mkdir(parents=True, exist_ok=True)
    table = folder / "junctions.tsv"
    table.write_text(options.pop("junctions", JUNCTIONS))
    transcript = [line for on_transcript, _genome in reads for line in on_transcript]
    genome = [line for _transcript, on_genome in reads for line in on_genome]
    write_junction_evidence(transcript, table, folder, "tx")
    evidence = folder / "tx/tx.junction_evidence.tsv"
    write_genome_evidence(genome, table, evidence, folder, "g", probe=10, **options)
    sam = folder / "transcripts.sam"
    sam.write_text("@SQ\tSN:t1\tLN:200\n" + "".join(transcript))
    return {
        "sam": sam,
        "evidence": evidence,
        "rows": folder / "g/g.genome_evidence.tsv",
        "introns": folder / "g/g.genome_intron_support.tsv",
        "junction_support": folder / "g/g.genome_support.tsv",
    }


def both_steps(folder: Path, reads, *more, **options):
    made = stages(folder, reads, **options)
    records = folder / "records.tsv"
    done = run(
        "records", "--evidence", made["evidence"], "--out", records, stdin=made["sam"].read_text()
    )
    assert done.returncode == 0, done.stderr
    out = folder / "compare/aligned"
    done = run(
        "compare",
        "--records",
        records,
        "--rows",
        made["rows"],
        "--introns",
        made["introns"],
        "--out",
        out,
        *more,
    )
    assert done.returncode == 0, done.stderr
    introns = {
        (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"]): row
        for row in read(f"{out}.introns.tsv")
    }
    conditions = {row["condition"]: row for row in read(f"{out}.conditions.tsv")}
    return made, read(records), introns, conditions, out


def test_the_conditions_and_their_names():
    module = load()
    assert tuple(module.conditions_for((1, 5, 10), 10)) == CONDITIONS
    # a count that is the whole window implies the two tests of the two bases
    assert "aligned_25_and_not_crossed" not in module.conditions_for((5, 25), 25)
    assert "aligned_5_and_not_crossed" in module.conditions_for((5, 25), 25)
    for wrong in ((0,), (11,)):
        with pytest.raises(SystemExit, match="--aligned must be from 1 to the overhang"):
            module.conditions_for(wrong, 10)


def test_records_says_what_each_record_does_at_its_junction(tmp_path):
    reads = [a_read(name, cigar) for name, (cigar, _expected) in KINDS.items()]
    _made, records, _introns, _conditions, _out = both_steps(tmp_path, reads)
    assert [row["read_name"] for row in records] == list(KINDS)
    for row in records:
        expected = KINDS[row["read_name"]][1]
        found = (
            int(row["aligned_left"]),
            int(row["aligned_right"]),
            row["before_aligned"],
            row["after_aligned"],
            row["crossed_by"],
            int(row["gap_length"]),
            int(row["inserted_at_junction"]),
        )
        assert found == expected, row["read_name"]
        assert (row["transcript_id"], row["junction_index"], row["overhang"]) == ("t1", "1", "10")


@pytest.mark.parametrize("kind", list(KINDS))
def test_each_condition_on_ten_molecules_of_one_kind(tmp_path, kind):
    cigar = KINDS[kind][0]
    reads = [a_read(f"m{number}", cigar) for number in range(10)]
    _made, _records, introns, conditions, _out = both_steps(tmp_path, reads)
    # as the package counts: ten molecules, and a call, whatever the record does there
    row = introns[G]
    assert (row["molecules"], row["supporting"], row["called"]) == ("10", "10", "yes")
    for name in CONDITIONS[1:]:
        passes = name in PASSES[kind]
        assert row[f"supporting_{name}"] == ("10" if passes else "0"), name
        assert row[f"called_{name}"] == ("yes" if passes else "no"), name
        line = conditions[name]
        assert int(line["rows_rejected"]) == (0 if passes else 10)
        assert int(line["molecule_introns_lost"]) == (0 if passes else 10)
        assert int(line["introns_called_lost"]) == (0 if passes else 1)
        assert int(line["genes_called_left"]) == (1 if passes else 0)
    assert conditions["as_now"]["rows_rejected"] == "0"
    assert conditions["as_now"]["introns_called_left"] == "1"


def test_the_review_agents_ten_molecules(tmp_path):
    """Ten molecules whose record has a deletion of twenty bases over the junction and
    no aligned base in the window, and of which the genome says nothing: the package
    calls the intron with ten supporting molecules and none resolved."""
    reads = [([record(f"m{n}", 0, "t3", 1, "50M20D50M")], []) for n in range(10)]
    # one other read with a genome record, since a genome file of no read is an error
    reads.append(a_read("other", "200M"))
    made, records, introns, conditions, _out = both_steps(tmp_path, reads)
    (stage_row,) = [row for row in read(made["introns"]) if row["gene_id"] == "k"]
    assert (stage_row["supporting_molecules"], stage_row["resolved_molecules"]) == ("10", "0")
    assert stage_row["meets_min_support"] == "yes"
    of_k = [row for row in records if row["transcript_id"] == "t3"]
    assert {(row["aligned_left"], row["aligned_right"], row["crossed_by"]) for row in of_k} == {
        ("0", "0", "D")
    }
    row = introns[K]
    assert (row["supporting"], row["called"]) == ("10", "yes")
    for name in CONDITIONS[1:]:
        assert (row[f"supporting_{name}"], row[f"called_{name}"]) == ("0", "no"), name
    assert conditions["aligned_1"]["introns_called_lost"] == "1"
    assert conditions["aligned_1"]["introns_with_a_molecule_lost"] == "1"


def test_a_molecule_counts_by_another_record_of_it(tmp_path):
    """The conditions are applied to rows, and the molecules are counted again: a
    molecule with one record that fails and one that passes still counts, whether
    the other record is of its other mate or on another transcript of the gene."""
    reads = []
    for number in range(4):  # the first mate crosses the junction, the second holds it
        name = f"mates{number}"
        reads.append(a_read(name, KINDS["crossed"][0], flag=65))
        reads.append(a_read(name, "200M", flag=129))
    for number in range(3):  # the same read on t1, crossed, and on t2, held
        name = f"transcripts{number}"
        first, genome = a_read(name, KINDS["crossed"][0])
        reads.append((first + [record(name, 256, "t2", 51, "198M")], genome))
    for number in range(5):  # nothing else
        reads.append(a_read(f"alone{number}", KINDS["crossed"][0]))
    _made, _records, introns, conditions, _out = both_steps(tmp_path, reads)
    row = introns[G]
    assert (row["molecules"], row["supporting"], row["called"]) == ("12", "12", "yes")
    assert (row["supporting_not_crossed"], row["called_not_crossed"]) == ("7", "no")
    assert row["supporting_aligned_5"] == "12"
    line = conditions["not_crossed"]
    # twelve rows are rejected, and five molecules lose the last row that qualifies
    assert (line["rows"], line["rows_rejected"]) == ("19", "12")
    assert (line["molecule_introns"], line["molecule_introns_lost"]) == ("12", "5")
    assert (line["introns_called"], line["introns_called_lost"]) == ("1", "1")


def test_a_molecule_whose_other_row_does_not_count_is_lost():
    """Of two rows of a molecule, the one that passes is ``parent_with_intron``: the
    molecule counts now, by the other row, and not under the condition."""
    module = load()
    conditions = module.conditions_for((1, 5, 10), 10)
    held = module.Measured(10, 10, 10, True, True, "", 0, 0)
    crossed = module.Measured(10, 9, 9, False, False, "D", 2, 0)

    def row(number, name, category):
        return {
            "record_number": str(number),
            "read_group": "",
            "read_name": name,
            "mate": "0",
            "gene_id": "g",
            "transcript_id": "t1",
            "junction_index": "1",
            "contig": "chr1",
            "intron_start": "1101",
            "intron_end": "1600",
            "category": category,
        }

    rows = [row(1, "m", "elsewhere"), row(2, "m", "parent_with_intron")]
    rows += [row(3, "n", "parent_with_intron"), row(4, "o", "unclear")]
    measured = {
        (1, "t1", "1"): crossed,
        (2, "t1", "1"): held,
        (3, "t1", "1"): held,
        (4, "t1", "1"): held,
    }
    found = module.regroup(rows, measured, conditions)
    assert found.molecules[G] == {("", "m"), ("", "n"), ("", "o")}
    assert found.counting["as_now"][G] == {("", "m"), ("", "o")}
    assert found.counting["not_crossed"][G] == {("", "o")}
    assert (found.rows, found.counting_rows) == (4, 2)
    assert (found.rows_left["not_crossed"], found.counting_rows_left["not_crossed"]) == (3, 1)
    # no condition adds a molecule
    for name in conditions:
        assert found.counting[name][G] <= found.counting["as_now"][G]
    with pytest.raises(SystemExit, match="has no row in the records table"):
        module.regroup(rows, {key: held for key in list(measured)[:3]}, conditions)
    with pytest.raises(SystemExit, match="a category 'other'"):
        module.regroup([row(1, "m", "other")], measured, conditions)


def test_the_tables_of_the_comparison(tmp_path):
    reads = [a_read(f"{kind}{n}", KINDS[kind][0]) for kind in KINDS for n in range(2)]
    _made, _records, introns, conditions, out = both_steps(tmp_path, reads)
    assert list(conditions) == list(CONDITIONS)
    row = introns[G]
    assert (row["molecules"], row["supporting"], row["called"]) == ("16", "16", "yes")
    for name in CONDITIONS[1:]:
        expected = 2 * sum(name in passes for passes in PASSES.values())
        assert int(row[f"supporting_{name}"]) == expected, name
        assert row[f"called_{name}"] == ("yes" if expected >= 10 else "no")
        line = conditions[name]
        assert int(line["rows_left"]) + int(line["rows_rejected"]) == int(line["rows"]) == 16
        assert int(line["counting_rows_left"]) == expected
        assert int(line["molecule_introns_left"]) == expected
        assert int(line["molecule_introns"]) == 16
    kinds = read(f"{out}.kinds.tsv")
    assert sum(int(row["rows"]) for row in kinds) == 16
    assert {row["category"] for row in kinds} == {"elsewhere"}
    by = {
        (row["smaller_flank"], row["boundary"], row["crossed_by"], row["inserted_at_junction"]): (
            int(row["rows"])
        )
        for row in kinds
    }
    assert by == {
        ("0", "neither", "D", "0"): 2,
        ("1", "both", "", "0"): 2,
        ("5", "one", "", "0"): 2,
        ("8", "both", "", "0"): 2,
        ("9", "neither", "D", "0"): 2,
        ("9", "neither", "N", "0"): 2,
        ("10", "both", "", "0"): 2,
        ("10", "both", "", "4"): 2,
    }
    summary = json.loads(Path(f"{out}.summary.json").read_text())
    assert summary["overhang"] == 10 and summary["aligned"] == [1, 5, 10]
    assert summary["rows_by_boundary"] == {"both": 8, "one": 2, "neither": 6}
    assert summary["rows_crossed_by"] == {"D": 4, "N": 2}
    assert summary["rows_with_read_bases_inserted_at_the_junction"] == 2
    assert summary["rows_with_no_aligned_base_on_a_side"] == 2
    assert [line["condition"] for line in summary["conditions"]] == list(CONDITIONS)


def test_other_counts_of_aligned_bases_can_be_asked(tmp_path):
    reads = [a_read(f"m{number}", KINDS["begins"][0]) for number in range(10)]
    _made, _records, introns, conditions, _out = both_steps(tmp_path, reads, "--aligned", 5, 6)
    assert "aligned_6_and_junction_held" in conditions and "aligned_1" not in conditions
    row = introns[G]
    assert (row["supporting_aligned_5"], row["supporting_aligned_6"]) == ("10", "0")


def test_records_stops_when_the_alignments_are_not_those_of_the_table(tmp_path):
    reads = [a_read(name, cigar) for name, (cigar, _expected) in KINDS.items()]
    made = stages(tmp_path, reads)
    lines = made["sam"].read_text().splitlines(True)
    out = tmp_path / "records.tsv"
    swapped = [lines[0], lines[2], lines[1], *lines[3:]]
    done = run("records", "--evidence", made["evidence"], "--out", out, stdin="".join(swapped))
    assert done.returncode != 0
    assert "These are not the alignments that the table was made from" in done.stderr
    done = run("records", "--evidence", made["evidence"], "--out", out, stdin="".join(lines[:4]))
    assert done.returncode != 0
    assert "5 of the 8 records" in done.stderr
    # another window gives other counts than the table has
    done = run(
        "records",
        "--evidence",
        made["evidence"],
        "--overhang",
        25,
        "--out",
        out,
        stdin="".join(lines),
    )
    assert done.returncode != 0
    assert "Give the --overhang that the evidence was made with" in done.stderr


def test_records_reads_every_line_of_a_pipe(tmp_path):
    """Records after the last one of the table are read too, so that the program that
    writes them does not end with an error under ``pipefail``."""
    reads = [a_read("m", "200M")]
    made = stages(tmp_path, reads)
    more = "".join(record(f"later{n}", 0, "t1", 1, "5M") for n in range(40000))
    made["sam"].write_text(made["sam"].read_text() + more)
    out = tmp_path / "records.tsv"
    command = (
        f"set -euo pipefail; cat '{made['sam']}' | '{sys.executable}' '{SCRIPT}' records "
        f"--evidence '{made['evidence']}' --out '{out}'"
    )
    done = subprocess.run(["bash", "-c", command], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert len(read(out)) == 1


def test_compare_stops_when_the_tables_are_not_of_one_run(tmp_path):
    reads = [a_read(f"m{number}", "200M") for number in range(10)]
    made, records, _introns, _conditions, out = both_steps(tmp_path, reads)
    table = tmp_path / "records.tsv"
    lines = table.read_text().splitlines(True)

    def compare(records_path=table, introns=made["introns"], *more):
        return run(
            "compare",
            "--records",
            records_path,
            "--rows",
            made["rows"],
            "--introns",
            introns,
            "--out",
            out,
            *more,
        )

    fewer = tmp_path / "fewer.tsv"
    fewer.write_text("".join(lines[:-1]))
    done = compare(fewer)
    assert done.returncode != 0 and "has no row in the records table" in done.stderr
    twice = tmp_path / "twice.tsv"
    twice.write_text("".join([*lines, lines[-1]]))
    done = compare(twice)
    assert done.returncode != 0 and "is there twice for one junction" in done.stderr
    other = tmp_path / "other.tsv"
    other.write_text(made["introns"].read_text().replace("\t10\t", "\t9\t", 1))
    done = compare(table, other)
    assert done.returncode != 0 and "The tables are not of one run" in done.stderr
    done = compare(table, made["introns"], "--min-support", 5, "--aligned", 5)
    assert done.returncode == 0, done.stderr
    done = compare(table, made["introns"], "--min-support", 11)
    assert done.returncode != 0 and "Give the --min-support of the run" in done.stderr
    empty = tmp_path / "empty.tsv"
    empty.write_text(made["introns"].read_text().splitlines(True)[0])
    done = compare(table, empty)
    assert done.returncode != 0 and "have no row in" in done.stderr


def test_the_junctions_and_what_another_table_says_of_them(tmp_path):
    """Six molecules hold the junction of t1 and six cross it, and six others hold the
    same intron on t2. Without the records that cross, the junction of t1 loses its
    call and the intron of the gene keeps it."""
    reads = [a_read(f"held{n}", "200M") for n in range(6)]
    reads += [a_read(f"crossed{n}", KINDS["crossed"][0]) for n in range(6)]
    reads += [a_read(f"other{n}", "200M", transcript="t2", position=51) for n in range(6)]
    classes = tmp_path / "classes.tsv"
    classes.write_text(
        "gene_id\ttranscript_id\tjunction_index\tmajority\tkept\n"
        "g\tt1\t1\tintron_present\tyes\n"
        "g\tt2\t1\tmapped_elsewhere\tno\n"
    )
    made = stages(tmp_path, reads)
    records = tmp_path / "records.tsv"
    sam = made["sam"].read_text()
    assert (
        run("records", "--evidence", made["evidence"], "--out", records, stdin=sam).returncode == 0
    )
    out = tmp_path / "compare/aligned"
    base = ["compare", "--records", records, "--rows", made["rows"]]
    base += ["--introns", made["introns"], "--out", out]
    with_junctions = [*base, "--junction-support", made["junction_support"]]
    done = run(*with_junctions, "--classes", classes, "--class-columns", "majority", "kept")
    assert done.returncode == 0, done.stderr
    (intron,) = read(f"{out}.introns.tsv")
    assert (intron["supporting"], intron["called"]) == ("18", "yes")
    assert (intron["supporting_not_crossed"], intron["called_not_crossed"]) == ("12", "yes")
    junctions = {
        (row["transcript_id"], row["junction_index"]): row for row in read(f"{out}.junctions.tsv")
    }
    assert set(junctions) == {("t1", "1"), ("t2", "2")}
    first, second = junctions[("t1", "1")], junctions[("t2", "2")]
    assert (first["molecules"], first["supporting"], first["called"]) == ("12", "12", "yes")
    assert (first["supporting_not_crossed"], first["called_not_crossed"]) == ("6", "no")
    assert (first["supporting_aligned_5"], first["called_aligned_5"]) == ("12", "yes")
    assert (second["supporting"], second["called"], second["supporting_not_crossed"]) == (
        "6",
        "no",
        "6",
    )
    by_class = {
        (row["majority"], row["kept"], row["condition"]): row for row in read(f"{out}.by_class.tsv")
    }
    assert len(by_class) == 3 * len(CONDITIONS)

    def counts(majority, kept, condition):
        row = by_class[(majority, kept, condition)]
        names = ("junctions", "junctions_with_rows", "genes", "called", "genes_called", "molecules")
        return tuple(int(row[name]) for name in names)

    assert counts("intron_present", "yes", "as_now") == (1, 1, 1, 1, 1, 12)
    assert counts("intron_present", "yes", "not_crossed") == (1, 1, 1, 0, 0, 6)
    # a junction of the table without a row here is counted, with zero
    assert counts("mapped_elsewhere", "no", "as_now") == (1, 0, 1, 0, 0, 0)
    # and a junction with rows that the table does not have is not left out
    assert counts("not_in_the_table", "not_in_the_table", "as_now") == (1, 1, 1, 0, 0, 6)
    summary = json.loads(Path(f"{out}.summary.json").read_text())
    assert summary["class_columns"] == ["majority", "kept"]

    done = run(*base, "--classes", classes, "--class-columns", "majority")
    assert done.returncode != 0 and "need --junction-support" in done.stderr
    done = run(*with_junctions, "--classes", classes)
    assert done.returncode != 0 and "--classes needs --class-columns" in done.stderr
    done = run(*with_junctions, "--class-columns", "majority")
    assert done.returncode != 0 and "--class-columns needs --classes" in done.stderr
    done = run(*with_junctions, "--classes", classes, "--class-columns", "nothing")
    assert done.returncode != 0 and "no column nothing" in done.stderr
    other = tmp_path / "other_support.tsv"
    lines = made["junction_support"].read_text().splitlines(True)
    other.write_text("".join(lines[:-1]))
    done = run(*base, "--junction-support", other)
    assert done.returncode != 0 and "junctions of" in done.stderr
    other.write_text("".join([*lines, lines[-1]]))
    done = run(*base, "--junction-support", other)
    assert done.returncode != 0 and "twice" in done.stderr


def test_the_rows_by_what_another_table_says_of_each(tmp_path):
    reads = [a_read(f"held{n}", "200M") for n in range(3)]
    reads += [a_read(f"flanks{n}", KINDS["flanks"][0]) for n in range(4)]
    made = stages(tmp_path, reads)
    records = tmp_path / "records.tsv"
    sam = made["sam"].read_text()
    assert (
        run("records", "--evidence", made["evidence"], "--out", records, stdin=sam).returncode == 0
    )
    places = tmp_path / "places.tsv"
    lines = ["record_number\ttranscript_id\tjunction_index\tpattern"]
    lines += [
        f"{number}\tt1\t1\t{'far' if number <= 3 else 'in_the_gene'}" for number in range(1, 7)
    ]
    places.write_text("\n".join(lines) + "\n")
    out = tmp_path / "compare/aligned"
    base = ["compare", "--records", records, "--rows", made["rows"]]
    base += ["--introns", made["introns"], "--out", out]
    done = run(*base, "--row-classes", places, "--row-class-columns", "pattern")
    assert done.returncode == 0, done.stderr
    found = {row["pattern"]: row for row in read(f"{out}.by_row_class.tsv")}
    assert set(found) == {"far", "in_the_gene", "not_in_the_table"}
    assert {row["category"] for row in found.values()} == {"elsewhere"}
    assert (found["far"]["rows"], found["far"]["left_boundary_aligned"]) == ("3", "3")
    assert (found["in_the_gene"]["rows"], found["in_the_gene"]["left_aligned_1"]) == ("3", "0")
    # the seventh row has no line in the table, and is counted
    assert (found["not_in_the_table"]["rows"], found["not_in_the_table"]["left_not_crossed"]) == (
        "1",
        "0",
    )
    assert list(found["far"])[:3] == ["pattern", "category", "rows"]
    assert [name[5:] for name in list(found["far"])[3:]] == list(CONDITIONS[1:])
    done = run(*base, "--row-classes", places)
    assert done.returncode != 0 and "--row-classes needs --row-class-columns" in done.stderr
    done = run(*base, "--row-class-columns", "pattern")
    assert done.returncode != 0 and "--row-class-columns needs --row-classes" in done.stderr
    places.write_text("\n".join([*lines, "1\tt1\t1\tin_the_gene"]) + "\n")
    done = run(*base, "--row-classes", places, "--row-class-columns", "pattern")
    assert done.returncode != 0 and "two lines for record 1" in done.stderr


def test_two_tables_of_another_order_of_the_alignments_are_refused(tmp_path):
    """The review's case: eleven records at one junction, ten that hold it and one with
    a deletion over it that the genome stage leaves out. A records table that was made
    from the same alignments in reverse order has the same record numbers for other
    reads. Every count of ``as_now`` is the same, and a condition would take a
    molecule that holds the junction."""
    reads = [a_read(f"held{n}", "200M") for n in range(10)]
    # a read of the gene itself: the transcript record crosses the junction with a
    # deletion, and the genome record runs through the intron
    reads.append(
        (
            [record("parent", 0, "t1", 1, KINDS["crossed"][0])],
            [record("parent", 0, "chr1", 1002, "198M")],
        )
    )
    made = stages(tmp_path / "a", reads)
    rows = read(made["rows"])
    assert [row["category"] for row in rows].count("parent_with_intron") == 1
    reverse = stages(tmp_path / "b", reads[::-1])
    records = tmp_path / "reversed.tsv"
    sam = reverse["sam"].read_text()
    done = run("records", "--evidence", reverse["evidence"], "--out", records, stdin=sam)
    assert done.returncode == 0, done.stderr
    assert [row["read_name"] for row in read(records)][0] == "parent"
    out = tmp_path / "compare/aligned"
    done = run(
        "compare",
        "--records",
        records,
        "--rows",
        made["rows"],
        "--introns",
        made["introns"],
        "--out",
        out,
    )
    assert done.returncode != 0
    assert "were not made from the same alignments in the same order" in done.stderr
    assert "'parent'" in done.stderr and "'held0'" in done.stderr
    assert not Path(f"{out}.conditions.tsv").exists()
    # both tables of the other order together are one run, and give the same counts
    done = run(
        "compare",
        "--records",
        records,
        "--rows",
        reverse["rows"],
        "--introns",
        reverse["introns"],
        "--out",
        out,
    )
    assert done.returncode == 0, done.stderr
    conditions = {row["condition"]: row for row in read(f"{out}.conditions.tsv")}
    assert conditions["aligned_5_and_boundary_aligned"]["introns_called_left"] == "1"
    assert conditions["aligned_5_and_boundary_aligned"]["molecule_introns_left"] == "10"


def test_the_records_table_says_whose_record_it_is_and_a_row_is_taken_once(tmp_path):
    reads = [a_read("m", "200M", flag=65), a_read("m", "200M", flag=129)]
    made = stages(tmp_path, reads)
    records = tmp_path / "records.tsv"
    sam = made["sam"].read_text()
    assert (
        run("records", "--evidence", made["evidence"], "--out", records, stdin=sam).returncode == 0
    )
    assert [(row["read_group"], row["read_name"], row["mate"]) for row in read(records)] == [
        ("", "m", "1"),
        ("", "m", "2"),
    ]
    out = tmp_path / "compare/aligned"

    def compare(records_path, rows):
        return run(
            "compare",
            "--records",
            records_path,
            "--rows",
            rows,
            "--introns",
            made["introns"],
            "--out",
            out,
        )

    assert compare(records, made["rows"]).returncode == 0
    # the other mate under the same record number
    lines = records.read_text().splitlines(True)
    swapped = tmp_path / "swapped.tsv"
    swapped.write_text(lines[0] + lines[1].replace("\tm\t1\t", "\tm\t2\t") + lines[2])
    done = compare(swapped, made["rows"])
    assert done.returncode != 0 and "mate 1, and the records table gives" in done.stderr
    # a row of the genome stage twice
    rows = made["rows"].read_text().splitlines(True)
    twice = tmp_path / "twice.tsv"
    twice.write_text("".join([*rows, rows[-1]]))
    done = compare(records, twice)
    assert done.returncode != 0 and "has two rows at junction 1 of t1" in done.stderr


def test_the_table_of_row_classes_must_be_of_the_same_rows(tmp_path):
    reads = [a_read(f"m{n}", "200M") for n in range(3)]
    made = stages(tmp_path, reads)
    records = tmp_path / "records.tsv"
    sam = made["sam"].read_text()
    assert (
        run("records", "--evidence", made["evidence"], "--out", records, stdin=sam).returncode == 0
    )
    out = tmp_path / "compare/aligned"
    places = tmp_path / "places.tsv"
    head = "record_number\ttranscript_id\tjunction_index\tread_name\tcategory\tpattern\n"

    def compare(lines):
        places.write_text(head + "".join(lines))
        return run(
            "compare",
            "--records",
            records,
            "--rows",
            made["rows"],
            "--introns",
            made["introns"],
            "--out",
            out,
            "--row-classes",
            places,
            "--row-class-columns",
            "pattern",
        )

    right = [f"{n + 1}\tt1\t1\tm{n}\telsewhere\tfar\n" for n in range(3)]
    assert compare(right).returncode == 0
    done = compare([right[0], right[1].replace("\tm1\t", "\tm2\t"), right[2]])
    assert done.returncode != 0 and "read_name is 'm1'" in done.stderr
    assert "not of the same rows" in done.stderr
    done = compare([*right[:2], right[2].replace("elsewhere", "unclear")])
    assert done.returncode != 0 and "category is 'elsewhere'" in done.stderr
    # the same line twice is refused too
    done = compare([*right, right[0]])
    assert done.returncode != 0 and "two lines for record 1" in done.stderr


def test_two_reads_of_two_groups_under_one_name_are_told_apart(tmp_path):
    """The case of the second review: nine reads that hold the junction of t3, and two
    records with one name, flag, transcript, and first base, of read groups A and B.
    Both have nine and ten aligned bases in the two flanks, and only the first has both
    bases of the junction. The genome leaves out the read of B. With the two lines
    exchanged in the alignments, the counts of ``as_now`` are the same, and the
    condition would take the molecule of A."""
    reads = [a_read(f"held{n}", "120M", transcript="t3") for n in range(9)]

    def of_group(group: str, cigar: str, genome: tuple[str, int]):
        tag = f"\tRG:Z:{group}\n"
        return (
            [record("same", 0, "t3", 1, cigar).rstrip("\n") + tag],
            [record("same", 0, genome[0], genome[1], "120M").rstrip("\n") + tag],
        )

    # the junction is after base 60: 57M1D63M has bases 60 and 61, and 59M1D61M lacks 60
    reads.append(of_group("A", "57M1D63M", ("chr2", 5001)))
    reads.append(of_group("B", "59M1D61M", ("chr3", 1941)))
    made = stages(tmp_path, reads)
    rows = read(made["rows"])
    assert {(row["read_group"], row["category"]) for row in rows if row["read_name"] == "same"} == {
        ("A", "elsewhere"),
        ("B", "parent_with_intron"),
    }
    records = tmp_path / "records.tsv"
    lines = made["sam"].read_text().splitlines(True)
    done = run("records", "--evidence", made["evidence"], "--out", records, stdin="".join(lines))
    assert done.returncode == 0, done.stderr
    of_same = {row["read_group"]: row for row in read(records) if row["read_name"] == "same"}
    assert (of_same["A"]["before_aligned"], of_same["B"]["before_aligned"]) == ("yes", "no")
    assert {(row["aligned_left"], row["aligned_right"]) for row in of_same.values()} == {
        ("9", "10")
    }
    out = tmp_path / "compare/aligned"
    done = run(
        "compare",
        "--records",
        records,
        "--rows",
        made["rows"],
        "--introns",
        made["introns"],
        "--out",
        out,
    )
    assert done.returncode == 0, done.stderr
    conditions = {row["condition"]: row for row in read(f"{out}.conditions.tsv")}
    assert conditions["aligned_5_and_boundary_aligned"]["molecule_introns_left"] == "10"
    # the two lines of the two groups exchanged: the same four fields, and other groups
    assert "RG:Z:A" in lines[-2] and "RG:Z:B" in lines[-1]
    exchanged = "".join([*lines[:-2], lines[-1], lines[-2]])
    done = run("records", "--evidence", made["evidence"], "--out", records, stdin=exchanged)
    assert done.returncode != 0
    assert "is of read group 'B', and" in done.stderr and "gives 'A'" in done.stderr
    # a record without the tag is of no group, as in the evidence stage
    without = "".join([*lines[:-2], lines[-2].replace("\tRG:Z:A", ""), lines[-1]])
    done = run("records", "--evidence", made["evidence"], "--out", records, stdin=without)
    assert done.returncode != 0 and "is of read group '', and" in done.stderr


def test_the_runs_on_each_side_of_a_junction():
    from retrodetector.cigar import parse_cigar

    def runs(cigar: str, position: int = 1, junction: int = 20):
        return load().runs(parse_cigar(cigar), position, junction)

    assert runs("60M") == (20, "end", 0, 40, "end", 0)
    assert runs("5S15M1X4M40M3H") == (20, "S", 5, 40, "H", 3)  # a substitution is no gap
    assert runs("19M4I41M") == (1, "I", 4, 40, "end", 0)
    assert runs("15M2D43M") == (3, "D", 2, 40, "end", 0)
    assert runs("24M3N33M") == (20, "end", 0, 4, "N", 3)
    # read bases inserted between the two bases: each side has its own stretch
    assert runs("20M4I40M") == (20, "end", 0, 40, "I", 4)[:3] + (40, "end", 0)
    # a base at the junction without a read base has a run of 0, and what lies there
    assert runs("20M4D36M") == (20, "end", 0, 0, "D", 4)
    assert runs("16M4D40M") == (0, "D", 4, 40, "end", 0)
    assert runs("18M5D37M") == (0, "D", 5, 0, "D", 5)
    # the nearest of two operations in a row ends a stretch
    assert runs("15M3I2D43M")[:3] == (3, "D", 2)
    assert runs("25M3I2D30M")[3:] == (5, "I", 3)
    # a record that begins after the junction, or ends before it
    assert runs("7S60M", 30) == (0, "S", 7, 0, "S", 7)
    assert runs("10M2H") == (0, "H", 2, 0, "H", 2)
    assert runs("20M") == (20, "end", 0, 0, "end", 0)
    # padding is no gap and ends no stretch, here and in the direct-support benchmark
    assert runs("20M1P20M") == (20, "end", 0, 20, "end", 0)
    assert runs("15M2P5M3P4M2D16M") == (20, "end", 0, 4, "D", 2)
    spec = importlib.util.spec_from_file_location("direct", SCRIPT.parent / "direct_support.py")
    direct = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(direct)
    assert direct.gapless("20M1P20M", 1, 20) == (20, 20)
    assert direct.gapless("15M2P5M3P4M2D16M", 1, 20) == (20, 4)


def test_gapless_is_one_stretch_with_enough_bases_on_each_side():
    import random
    from collections import Counter

    module = load()
    spec = importlib.util.spec_from_file_location(
        "direct_support", SCRIPT.parent / "direct_support.py"
    )
    direct = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(direct)
    random_ = random.Random(15)
    seen = Counter()
    for _case in range(400):
        # a record of 60 to 90 aligned bases around a junction after base 40, with up
        # to four gaps anywhere in it
        lengths = [random_.randint(1, 30) for _piece in range(random_.randint(1, 5))]
        pieces = [f"{lengths[0]}M"]
        for length in lengths[1:]:
            pieces.append(f"{random_.randint(1, 6)}{random_.choice('IDN')}{length}M")
        cigar = random_.choice(("", "4S")) + "".join(pieces) + random_.choice(("", "9H"))
        position = random_.randint(20, 45)
        at = module.measure(cigar, position, 40, 10)
        block = direct.gapless(cigar, position, 40)
        joined = at.before_aligned and at.after_aligned and not at.inserted
        # the stretch of the benchmark is the two runs, where one stretch holds both
        assert block == ((at.run_left, at.run_right) if joined else (0, 0)), cigar
        for flank in (1, 3, 4, 5, 6, 8, 10, 12):
            assert module.gapless(at, flank) == (min(block) >= flank), (cigar, flank)
        assert module.gapless(at, 1) == joined
        name = module.failure(at, 5)
        seen[name] += 1
        assert (name == "gapless") == module.gapless(at, 5)
        # the classes of run 012 and the two that are new
        held = min(at.aligned_left, at.aligned_right) >= 5 and joined
        assert (name in ("gapless", "gap_beside")) == held, cigar
        if name in ("inadequate_flank", "gap_beside"):
            assert joined and module.limiting(at)[3] < 5, cigar
            assert (module.short_side(at, 5) == ".") == (name == "gap_beside"), cigar
    assert set(seen) == {"gapless", *module.FAILURES}
    conditions = module.conditions_for((5,), 10, (1, 5, 5, 12))
    assert tuple(conditions)[-3:] == ("gapless_1", "gapless_5", "gapless_12")
    with pytest.raises(SystemExit, match="--gapless must be at least 1"):
        module.conditions_for((5,), 10, (0,))
    # a records table of before has no runs, and says so when they are asked for
    old = module.Measured(10, 10, 10, True, True, "", 0, 0)
    with pytest.raises(SystemExit, match="the records table has no runs"):
        conditions["gapless_5"](old)
    assert conditions["aligned_5_and_junction_held"](old)


def test_the_classes_of_what_fails_gapless():
    module = load()
    expected = {
        "200M": "gapless",
        "99M2D99M": "crossed",
        "80M40N80M": "crossed",
        "100M5D95M": "one_boundary_base",
        "96M4D100M": "one_boundary_base",
        "100M4I96M": "inserted_at_boundary",
        "97M2I103M": "gap_beside",  # an insertion three bases before the junction
        "103M3D94M": "gap_beside",
        "105M3D92M": "gapless",  # and a deletion five bases after it
        "104M96S": "inadequate_flank",  # the alignment ends four bases after it
        "90M6D104M": "inadequate_flank",  # four aligned bases before it in the window
        "197S3M100M": "inadequate_flank",
        "97M2I9M92S": "gap_beside",  # an insertion three bases before it, and six after
    }
    for cigar, name in expected.items():
        position = 98 if cigar.startswith("197S") else 1
        assert module.failure(module.measure(cigar, position, 100, 10), 5) == name, cigar
    # the side with the shorter run. On a tie the row is counted once, with what ends
    # each of the two runs (review agent, 12 December 2026, at a junction after base 20)
    at = module.measure("17M1I6M2D15M", 1, 20, 10)
    assert (at.run_left, at.run_right) == (3, 3)
    assert module.limiting(at) == ("tie", "I/D", "1/2", 3)
    assert module.limiting(module.measure("100M4M96S", 1, 100, 10)) == ("right", "S", ".", 4)
    assert module.limiting(module.measure("40M", 1, 20, 10)) == ("tie", "end/end", "./.", 20)
    # the side with the shorter run is not always the side with too few aligned bases
    at = module.measure("17M1I7M6D10M", 1, 20, 10)
    assert (at.run_left, at.run_right, at.aligned_left, at.aligned_right) == (3, 4, 10, 4)
    assert module.limiting(at) == ("left", "I", "1", 3)
    assert (module.short_side(at, 5), module.failure(at, 5)) == ("right", "inadequate_flank")
    sides = {"40M": ".", "12M6D22M": "left", "22M7D11M": "right", "12M6D4M7D11M": "both"}
    for cigar, side in sides.items():
        assert module.short_side(module.measure(cigar, 1, 20, 10), 5) == side, cigar
    assert [module.length_said(*pair) for pair in (("I", 10), ("D", 11), ("S", 3), ("end", 0))] == [
        "10",
        "11+",
        ".",
        ".",
    ]


def test_one_row_of_one_mate_must_pass_the_whole_condition():
    """The six cases of the review agent (12 December 2026): a pair at one intron."""
    module = load()
    conditions = module.conditions_for((5,), 10, (5,))
    stricter = ("aligned_5_and_boundary_aligned", "aligned_5_and_junction_held", "gapless_5")
    passes, flank_only, boundary_only = "200M", "100M4D100M", "90M9D101M"
    left_4, right_4 = "90M6D104M", "104M6D90M"
    for cigar, flank, boundary in (
        (passes, True, True),
        (flank_only, True, False),
        (boundary_only, False, True),
        (left_4, False, True),
        (right_4, False, True),
    ):
        at = module.measure(cigar, 1, 100, 10)
        assert (min(at.aligned_left, at.aligned_right) >= 5) == flank, cigar
        assert (at.before_aligned and at.after_aligned) == boundary, cigar
    kept, excluded = "elsewhere", "parent_with_intron"
    cases = {
        "the flanks on one mate and the two bases on the other": (
            [(flank_only, kept), (boundary_only, kept)],
            0,
        ),
        "four and ten bases on one mate, ten and four on the other": (
            [(left_4, kept), (right_4, kept)],
            0,
        ),
        "only the row that is left out passes": ([(passes, excluded), (left_4, kept)], 0),
        "only the first mate passes": ([(passes, kept), (left_4, kept)], 1),
        "only the second mate passes": ([(left_4, kept), (passes, kept)], 1),
        "both mates pass": ([(passes, kept), (passes, kept)], 1),
    }
    for said, (of_mates, expected) in cases.items():
        rows, measured = [], {}
        for mate, (cigar, category) in enumerate(of_mates, start=1):
            key = (mate, "t1", "1")
            measured[key] = module.measure(cigar, 1, 100, 10)._replace(read=("", "pair", str(mate)))
            rows.append(
                {
                    "record_number": str(mate),
                    "transcript_id": "t1",
                    "junction_index": "1",
                    "read_group": "",
                    "read_name": "pair",
                    "mate": str(mate),
                    "category": category,
                    "gene_id": "g",
                    "contig": "chr1",
                    "intron_start": "1101",
                    "intron_end": "1600",
                }
            )
        found = module.regroup(rows, measured, conditions)
        intron = ("g", "chr1", "1101", "1600")
        assert len(found.counting["as_now"][intron]) == 1, said
        for name in stricter:
            assert len(found.counting[name].get(intron, ())) == expected, (said, name)


def test_compare_with_gapless_conditions_and_what_fails_them(tmp_path):
    # at the intron of g: twelve reads that hold the junction, eleven with an insertion
    # three bases before it, ten with four aligned bases before it, three with an
    # insertion at it, and two crossed. One read holds the junction with a record that
    # the genome stage leaves out. At the intron of k: ten reads with a deletion beside it
    reads = [a_read(f"held{n}", "200M") for n in range(12)]
    reads += [a_read(f"beside{n}", "97M2I103M") for n in range(11)]
    reads += [a_read(f"short{n}", "90M6D104M") for n in range(10)]
    reads += [a_read(f"inserted{n}", "100M4I96M") for n in range(3)]
    reads += [a_read(f"crossed{n}", "99M2D99M") for n in range(2)]
    reads += [([record("parent", 0, "t1", 1, "200M")], [record("parent", 0, "chr1", 1001, "200M")])]
    reads += [a_read(f"other{n}", "62M3D55M", "t3") for n in range(10)]
    listed = tmp_path / "listed.tsv"
    listed.write_text("gene_id\tcontig\tintron_start\tintron_end\nDmel_g\tchr1\t1101\t1600\n")
    more = ("--aligned", 5, "--gapless", 1, 3, 5, 12, "--gap-introns", listed)
    _made, _records, introns, conditions, out = both_steps(tmp_path / "run", reads, *more)
    names = ("supporting", "supporting_aligned_5_and_boundary_aligned")
    names += ("supporting_aligned_5_and_junction_held", "supporting_gapless_1")
    names += ("supporting_gapless_3", "supporting_gapless_5", "supporting_gapless_12")
    # four aligned bases on a side fail the flank of five, and pass a stretch of three
    assert [introns[G][name] for name in names] == ["38", "26", "23", "33", "33", "12", "12"]
    assert introns[G]["called_gapless_5"] == "yes" and introns[G]["molecules"] == "39"
    k = ("k", "chr3", "2001", "2400")
    assert [introns[k][name] for name in names] == ["10", "10", "10", "10", "0", "0", "0"]
    assert (introns[k]["called_gapless_1"], introns[k]["called_gapless_3"]) == ("yes", "no")
    line = conditions["gapless_5"]
    assert (line["introns_called"], line["introns_called_left"]) == ("2", "1")
    assert (line["genes_called"], line["genes_called_left"]) == ("2", "1")
    assert conditions["gapless_1"]["molecule_introns_left"] == "43"
    # a gene whose count goes to 0 has lost its last call
    genes = {row["gene_id"]: row for row in read(f"{out}.genes.tsv")}
    assert (genes["g"]["introns"], genes["g"]["called"], genes["g"]["called_gapless_5"]) == (
        "1",
        "1",
        "1",
    )
    assert (genes["k"]["called"], genes["k"]["called_gapless_1"]) == ("1", "1")
    assert (genes["k"]["called_gapless_3"], genes["k"]["called_gapless_5"]) == ("0", "0")
    by_class = {row["class"]: row for row in read(f"{out}.breakdown.tsv")}
    assert list(by_class) == list(load().BREAKDOWN)
    counts = {
        name: (row["rows"], row["counting_rows"], row["molecule_introns"])
        for name, row in by_class.items()
    }
    assert counts == {
        "gapless": ("13", "12", "12"),  # the row that is left out is a row, and no molecule
        "crossed": ("2", "2", "2"),
        "one_boundary_base": ("0", "0", "0"),
        "no_boundary_base": ("0", "0", "0"),
        "inserted_at_boundary": ("3", "3", "3"),
        "inadequate_flank": ("10", "10", "10"),
        "gap_beside": ("21", "21", "21"),
        "mixed": ("0", "0", "0"),
        "left_out": ("0", "0", "1"),
    }
    assert sum(int(row["molecule_introns"]) for row in by_class.values()) == 39 + 10
    gaps = {
        tuple(
            row[name] for name in ("class", "side", "ends_with", "length", "run", "short_side")
        ): (row["counting_rows"])
        for row in read(f"{out}.gaps.tsv")
    }
    assert gaps == {
        ("gap_beside", "left", "I", "2", "3", "."): "11",
        ("gap_beside", "right", "D", "3", "2", "."): "10",
        ("inadequate_flank", "left", "D", "6", "4", "left"): "10",
    }
    of_g = read(f"{out}.intron_gaps.tsv")
    assert {row["gene_id"] for row in of_g} == {"g"}  # as the rows name it, without a prefix
    found = {
        (row["class"], row["counts"], row["side"], row["ends_with"], row["length"]): (
            row["run_left"],
            row["run_right"],
            row["short_side"],
            row["rows"],
            row["molecules_with_such_a_row"],
        )
        for row in of_g
    }
    assert found == {
        ("gapless", "yes", "tie", "end/end", "./."): ("5+", "5+", ".", "12", "12"),
        ("gapless", "no", "tie", "end/end", "./."): ("5+", "5+", ".", "1", "1"),
        ("gap_beside", "yes", "left", "I", "2"): ("3", "5+", ".", "11", "11"),
        ("inadequate_flank", "yes", "left", "D", "6"): ("4", "5+", "left", "10", "10"),
        ("inserted_at_boundary", "yes", "right", "end", "."): ("5+", "5+", ".", "3", "3"),
        ("crossed", "yes", "tie", "D/D", "2/2"): ("0", "0", ".", "2", "2"),
    }
    # the molecules of the listed intron by class, one class for each
    of_g = read(f"{out}.intron_breakdown.tsv")
    assert [row["class"] for row in of_g] == list(load().BREAKDOWN)
    assert {row["class"]: row["molecules"] for row in of_g if row["molecules"] != "0"} == {
        "gapless": "12",
        "crossed": "2",
        "inserted_at_boundary": "3",
        "inadequate_flank": "10",
        "gap_beside": "11",
        "left_out": "1",
    }
    assert sum(int(row["molecules"]) for row in of_g) == int(introns[G]["molecules"])
    summary = json.loads(Path(f"{out}.summary.json").read_text())
    assert (summary["gapless"], summary["breakdown_flank"]) == ([1, 3, 5, 12], 5)
    # without --gapless there is none of this, and the summary is as it was
    _made, _records, _introns, _conditions, plain = both_steps(tmp_path / "plain", reads)
    for name in ("genes", "breakdown", "gaps", "intron_gaps", "intron_breakdown"):
        assert not Path(f"{plain}.{name}.tsv").exists()
    assert "gapless" not in json.loads(Path(f"{plain}.summary.json").read_text())
    # an intron of the list without a row, and the list without the conditions
    listed.write_text("gene_id\tcontig\tintron_start\tintron_end\ng\tchr1\t1101\t1601\n")
    arguments = ["compare", "--records", tmp_path / "run/records.tsv", "--rows", _made["rows"]]
    arguments += ["--introns", _made["introns"], "--out", tmp_path / "again/aligned"]
    done = run(*arguments, "--gapless", 5, "--gap-introns", listed)
    assert done.returncode != 0 and "no row of" in done.stderr and "g chr1 1101 1601" in done.stderr
    done = run(*arguments, "--gap-introns", listed)
    assert done.returncode != 0 and "--gap-introns needs --gapless" in done.stderr
    # a records table of before, without the runs
    old = tmp_path / "old.records.tsv"
    lines = (tmp_path / "run/records.tsv").read_text().splitlines()
    old.write_text("".join("\t".join(line.split("\t")[:-6]) + "\n" for line in lines))
    arguments[2] = old
    assert run(*arguments).returncode == 0
    done = run(*arguments, "--gapless", 5)
    assert done.returncode != 0 and "the records table has no runs" in done.stderr


def test_a_molecule_has_one_class_at_an_intron(tmp_path):
    """The two groupings of the review agent (12 December 2026): three rows at each of
    two introns, of two molecules each, at a junction after base 20. The rows are the
    same in both groupings. Which rows share a molecule is not."""
    from types import SimpleNamespace

    module = load()
    crossed_2, crossed_3, one_base, passes = "19M2D19M", "18M3D20M", "19M1D19M", "40M"
    for cigar, name in ((crossed_2, "crossed"), (crossed_3, "crossed"), (passes, "gapless")):
        assert module.failure(module.measure(cigar, 1, 20, 10), 5) == name
    assert module.failure(module.measure(one_base, 1, 20, 10), 5) == "one_boundary_base"
    listed = tmp_path / "listed.tsv"
    listed.write_text(
        "gene_id\tcontig\tintron_start\tintron_end\n"
        "a\tchr1\t101\t200\nb\tchr1\t301\t400\nc\tchr1\t501\t600\n"
    )

    def tables(sharing: dict[str, tuple], name: str) -> tuple[dict, bytes]:
        """``sharing`` gives, for each gene, the molecule and category of each row."""
        rows, measured = [], {}
        cigars = {"a": (crossed_2, crossed_3, one_base), "b": (crossed_2, crossed_3, one_base)}
        cigars["c"] = (passes, crossed_2, passes, one_base, passes)
        starts = {"a": "101", "b": "301", "c": "501"}
        for gene, of_rows in sharing.items():
            for cigar, (molecule, category) in zip(cigars[gene], of_rows, strict=True):
                number = len(rows) + 1
                key = (number, f"t{gene}", "1")
                measured[key] = module.measure(cigar, 1, 20, 10)._replace(read=("", molecule, "0"))
                rows.append(
                    {
                        "record_number": str(number),
                        "transcript_id": f"t{gene}",
                        "junction_index": "1",
                        "read_group": "",
                        "read_name": molecule,
                        "category": category,
                        "gene_id": f"Dmel_{gene}",
                        "contig": "chr1",
                        "intron_start": starts[gene],
                        "intron_end": str(int(starts[gene]) + 99),
                    }
                )
        out = tmp_path / name / "aligned"
        out.parent.mkdir()
        options = SimpleNamespace(breakdown_flank=5, out=out, gap_introns=str(listed))
        options.gene_prefix, options.rows = "Dmel_", "rows"
        module.breakdown(options, rows, measured)
        found: dict[str, dict[str, int]] = {}
        for row in read(f"{out}.intron_breakdown.tsv"):
            if row["molecules"] != "0":
                found.setdefault(row["gene_id"], {})[row["class"]] = int(row["molecules"])
        return found, Path(f"{out}.intron_gaps.tsv").read_bytes()

    kept, excluded = "elsewhere", "parent_with_intron"
    first_and_second = ((("m1", kept), ("m1", kept), ("m2", kept)),)
    first_and_third = ((("m1", kept), ("m2", kept), ("m1", kept)),)
    # at c: one molecule with a passing row and a failing one, one whose only passing
    # row is left out, and one with nothing but a row that is left out
    of_c = (("p", kept), ("p", kept), ("q", excluded), ("q", kept), ("r", excluded))
    one, gaps_one = tables({"a": first_and_second[0], "b": first_and_third[0], "c": of_c}, "one")
    two, gaps_two = tables({"a": first_and_third[0], "b": first_and_second[0], "c": of_c}, "two")
    together = {"crossed": 1, "one_boundary_base": 1}
    apart = {"mixed": 1, "crossed": 1}
    assert (one["Dmel_a"], one["Dmel_b"]) == (together, apart)
    assert (two["Dmel_a"], two["Dmel_b"]) == (apart, together)
    # the table of rows by gap cannot tell the two apart, which is why it is not the
    # table of molecules by class
    assert gaps_one == gaps_two
    assert one["Dmel_c"] == two["Dmel_c"] == {"gapless": 1, "one_boundary_base": 1, "left_out": 1}


def lost_reads():
    """At the intron of g, after base 100 of t1: twelve reads that hold the junction,
    six with two bases inserted three bases before it, four pairs with that on one
    mate and a deleted base three bases after the junction on the other, three with
    four bases inserted at the junction, two with twelve bases deleted four bases
    before it, one pair of which one mate holds the junction, and two that are
    crossed. At the intron of k, after base 60 of t3: ten reads with a base inserted
    two bases before the junction and three deleted two bases after it."""
    reads = [a_read(f"held{n}", "200M") for n in range(12)]
    reads += [a_read(f"before{n}", "97M2I103M") for n in range(6)]
    for n in range(4):
        reads.append(a_read(f"both{n}", "97M2I103M", flag=65))
        reads.append(a_read(f"both{n}", "103M1D96M", flag=129))
    reads += [a_read(f"inserted{n}", "100M4I96M") for n in range(3)]
    reads += [a_read(f"far{n}", "84M12D104M") for n in range(2)]
    reads += [a_read("kept", "97M2I103M", flag=65), a_read("kept", "200M", flag=129)]
    reads += [a_read(f"crossed{n}", "99M2D99M") for n in range(2)]
    reads += [a_read(f"other{n}", "58M1I4M3D55M", "t3") for n in range(10)]
    return reads


def test_what_keeps_a_row_from_one_stretch():
    module = load()

    def breaks(cigar: str, flank: int, junction: int = 100) -> tuple:
        return module.breaks_of(module.measure(cigar, 1, junction, 10), flank)

    assert breaks("200M", 5) == () and breaks("200M", 10) == ()
    assert breaks("97M2I103M", 5) == (("left", "I", 2, 3),)
    assert breaks("97M2I103M", 3) == ()
    assert breaks("103M1D96M", 5) == (("right", "D", 1, 3),)
    # the length is in full, where the tables of gaps say 11+
    assert breaks("84M12D104M", 5) == (("left", "D", 12, 4),)
    assert breaks("100M4I96M", 5) == (("junction", "I", 4, 0),)
    assert breaks("100M4I2M1D94M", 5) == (("junction", "I", 4, 0), ("right", "D", 1, 2))
    # a deletion over both bases at the junction ends both runs at 0
    assert breaks("99M2D99M", 1) == (("left", "D", 2, 0), ("right", "D", 2, 0))
    assert breaks("58M1I4M3D55M", 5, 60) == (("left", "I", 1, 2), ("right", "D", 3, 2))
    # a row has a break exactly when it is not gapless
    conditions = module.conditions_for((5,), 10, (1, 3, 5))
    for cigar, _expected in KINDS.values():
        at = module.measure(cigar, 1, 100, 10)
        for flank in (1, 3, 5):
            assert bool(module.breaks_of(at, flank)) != conditions[f"gapless_{flank}"](at), cigar


def test_the_molecules_that_a_flank_takes_away(tmp_path):
    """The exact count that the review agent asked for (12 December 2026): a molecule
    once at an intron, with the breaks of all of its rows that pass the rule to start
    from."""
    nominated = "aligned_5_and_boundary_aligned"
    pairs = ("gapless_1:gapless_3", "gapless_1:gapless_5", f"{nominated}:gapless_5")
    more = ("--aligned", 5, "--gapless", 1, 3, 5, "--lost", *pairs)
    _made, _records, introns, _conditions, out = both_steps(tmp_path / "run", lost_reads(), *more)
    names = ("supporting", f"supporting_{nominated}", "supporting_gapless_1")
    names += ("supporting_gapless_3", "supporting_gapless_5")
    assert [introns[G][name] for name in names] == ["30", "26", "25", "25", "13"]
    assert [introns[K][name] for name in names] == ["10", "10", "10", "0", "0"]
    lines = read(f"{out}.lost.tsv")
    module = load()
    assert tuple(lines[0]) == module.LOST_COLUMNS
    found = {(line["from"], line["to"], line["gene_id"]): line for line in lines}
    assert list(found) == [
        ("gapless_1", "gapless_3", "g"),
        ("gapless_1", "gapless_3", "k"),
        ("gapless_1", "gapless_5", "g"),
        ("gapless_1", "gapless_5", "k"),
        (nominated, "gapless_5", "g"),
        (nominated, "gapless_5", "k"),
    ]

    def of(line: dict, *columns: str) -> list[str]:
        return [line[name] for name in columns]

    counts = ("supporting_from", "supporting_to", "lost", "called_from", "called_to")
    top = ("breaks", "top_side", "top_ends_with", "top_length", "top_run", "tied")
    split = ("only_top", "top_and_others", "without_top")
    # a flank of three takes nothing at g: every row with a gap has three bases before it
    line = found[("gapless_1", "gapless_3", "g")]
    assert of(line, *counts) == ["25", "25", "0", "yes", "yes"]
    assert of(line, *top, *split) == ["0", ".", ".", ".", ".", "0", "0", "0", "0"]
    # a flank of five: six molecules with the insertion alone, four with it on one mate
    # and the deletion on the other, and two with the long deletion. The pair with a
    # mate that holds the junction is not lost
    line = found[("gapless_1", "gapless_5", "g")]
    assert of(line, *counts) == ["25", "13", "12", "yes", "yes"]
    assert of(line, *top) == ["3", "left", "I", "2", "3", "1"]
    assert of(line, *split) == ["6", "4", "2"]
    # ten of the twelve have the top break, which is under nine in ten
    share = ("with_top", "share_with_top", "share_class")
    assert of(line, *share) == ["10", "0.8333", "50_to_90"]
    assert of(found[("gapless_1", "gapless_3", "g")], *share) == ["0", ".", "no_loss"]
    assert of(found[(nominated, "gapless_5", "g")], *share) == ["10", "0.7692", "50_to_90"]
    assert of(found[("gapless_1", "gapless_5", "k")], *share) == ["10", "1.0000", "90_or_more"]
    # from the nominated condition: the reads with bases inserted at the junction are
    # there, and those with four aligned bases on a side are not
    line = found[(nominated, "gapless_5", "g")]
    assert of(line, *counts) == ["26", "13", "13", "yes", "yes"]
    assert of(line, *top, *split) == ["3", "left", "I", "2", "3", "1", "6", "4", "3"]
    # at k every molecule has two breaks, which tie: the first by side is named, and
    # the call is lost at a flank of three already
    for start, end in (
        ("gapless_1", "gapless_3"),
        ("gapless_1", "gapless_5"),
        (nominated, "gapless_5"),
    ):
        line = found[(start, end, "k")]
        assert of(line, *counts) == ["10", "0", "10", "yes", "no"]
        assert of(line, *top, *split) == ["2", "left", "I", "1", "2", "2", "0", "10", "0"]
    for line in lines:
        assert int(line["lost"]) == int(line["supporting_from"]) - int(line["supporting_to"])
        assert sum(int(line[name]) for name in split) == int(line["lost"])
        intron = (line["gene_id"], line["contig"], line["intron_start"], line["intron_end"])
        assert line["supporting_from"] == introns[intron][f"supporting_{line['from']}"]
        assert line["supporting_to"] == introns[intron][f"supporting_{line['to']}"]
    # the breaks, with lengths in full
    breaks = read(f"{out}.lost_breaks.tsv")
    assert tuple(breaks[0]) == module.BREAK_COLUMNS
    said = [
        "\t".join(row[name] for name in ("from", "to", "gene_id", *module.BREAK_COLUMNS[6:]))
        for row in breaks
    ]
    assert said == [
        "gapless_1\tgapless_3\tk\tleft\tI\t1\t2\t10\t0\t10",
        "gapless_1\tgapless_3\tk\tright\tD\t3\t2\t10\t0\t10",
        "gapless_1\tgapless_5\tg\tleft\tI\t2\t3\t10\t6\t10",
        "gapless_1\tgapless_5\tg\tright\tD\t1\t3\t4\t0\t4",
        "gapless_1\tgapless_5\tg\tleft\tD\t12\t4\t2\t2\t2",
        "gapless_1\tgapless_5\tk\tleft\tI\t1\t2\t10\t0\t10",
        "gapless_1\tgapless_5\tk\tright\tD\t3\t2\t10\t0\t10",
        f"{nominated}\tgapless_5\tg\tleft\tI\t2\t3\t10\t6\t10",
        f"{nominated}\tgapless_5\tg\tright\tD\t1\t3\t4\t0\t4",
        f"{nominated}\tgapless_5\tg\tjunction\tI\t4\t0\t3\t3\t3",
        f"{nominated}\tgapless_5\tk\tleft\tI\t1\t2\t10\t0\t10",
        f"{nominated}\tgapless_5\tk\tright\tD\t3\t2\t10\t0\t10",
    ]
    summary = json.loads(Path(f"{out}.summary.json").read_text())
    assert summary["lost"] == list(pairs)
    # every other table is as it is without --lost
    _made, _records, _introns, _conditions, plain = both_steps(
        tmp_path / "plain", lost_reads(), *more[:6]
    )
    for path in sorted(Path(f"{plain}.conditions.tsv").parent.iterdir()):
        if path.name != "aligned.summary.json":
            assert path.read_bytes() == (Path(f"{out}").parent / path.name).read_bytes(), path.name
    made = {path.name for path in Path(f"{out}").parent.iterdir()}
    assert made - {path.name for path in Path(f"{plain}").parent.iterdir()} == {
        "aligned.lost.tsv",
        "aligned.lost_breaks.tsv",
    }
    assert "lost" not in json.loads(Path(f"{plain}.summary.json").read_text())


def test_a_rule_that_is_not_the_stricter_one_is_refused(tmp_path):
    """A flank of three is not stricter than the nominated condition: a read with four
    aligned bases on a side passes the first and not the second. The pair is refused
    by what the two rules ask for, before the rows are read (review agent, 12 December
    2026: with one such row at an intron that the nominated condition does not call,
    the count went through and both tables had their headers alone)."""
    nominated = "aligned_5_and_boundary_aligned"
    module = load()
    implied = {
        "as_now": 1,
        "not_crossed": 1,
        "boundary_aligned": 1,
        "junction_held": 1,
        "gapless_1": 1,
        "gapless_3": 3,
        "gapless_5": 5,
        "aligned_1": 1,
        "aligned_5": 5,
        "aligned_10": 10,
        "aligned_1_and_not_crossed": 1,
        "aligned_5_and_not_crossed": 5,
        nominated: 5,
        "aligned_5_and_junction_held": 5,
        "something_else": None,
        "aligned_5_and_something": None,
    }
    for name, flank in implied.items():
        assert module.flank_that_implies(name) == flank, name
    conditions = module.conditions_for((1, 5, 10), 10, (1, 3, 5))
    assert set(CONDITIONS) <= set(conditions) and set(conditions) <= set(implied)
    # by the rules themselves, on every kind of row of this file and at every flank
    for name, test in conditions.items():
        for flank in (1, 3, 5):
            if flank >= implied[name]:
                for cigar, _expected in KINDS.values():
                    at = module.measure(cigar, 1, 100, 10)
                    assert test(at) or not conditions[f"gapless_{flank}"](at), (name, flank, cigar)
    assert module.lost_pairs(["gapless_1:gapless_5", f"{nominated}:gapless_5"], conditions) == [
        ("gapless_1", "gapless_5", 5),
        (nominated, "gapless_5", 5),
    ]
    # the review's row: four aligned bases before the junction, alone at its intron
    one_row = [a_read("alone", "90M6D104M")]
    at = module.measure("90M6D104M", 1, 100, 10)
    assert conditions["gapless_3"](at) and not conditions[nominated](at)
    for name, reads in (("many", lost_reads()), ("one", one_row)):
        made = stages(tmp_path / name, reads, min_support=1)
        records = tmp_path / name / "records.tsv"
        text = made["sam"].read_text()
        assert (
            run("records", "--evidence", made["evidence"], "--out", records, stdin=text).returncode
            == 0
        )
        out = tmp_path / name / "compare/aligned"
        arguments = ["compare", "--records", records, "--rows", made["rows"], "--introns"]
        arguments += [made["introns"], "--out", out, "--aligned", 5, "--min-support", 1]

        def stops(*more, arguments=arguments) -> str:
            done = run(*arguments, *more)
            assert done.returncode != 0
            return done.stderr

        said = stops("--gapless", 1, 3, 5, "--lost", f"{nominated}:gapless_3")
        assert f"--lost {nominated}:gapless_3: gapless_3 is not the stricter rule." in said
        assert f"A row can pass it and not {nominated}. From a flank of 5 it could not." in said
        # nothing is written: the step stops before the rows
        assert not out.parent.exists() or not list(out.parent.glob("aligned.lost*"))
        assert not Path(f"{out}.introns.tsv").exists()
        said = stops("--gapless", 1, 3, 5, "--lost", "gapless_5:gapless_3")
        assert "gapless_3 is not the stricter rule" in said and "From a flank of 5" in said
        for pair in ("gapless_1", "gapless_1:aligned_5", "gapless_1:gapless_4", "held:gapless_5"):
            said = stops("--gapless", 1, 3, 5, "--lost", pair)
            assert f"--lost {pair}: give RULE:gapless_K, both conditions of this run" in said
        said = stops("--lost", "gapless_1:gapless_5")
        assert "--lost gapless_1:gapless_5: give RULE:gapless_K" in said
        twice = ("gapless_1:gapless_5", "gapless_3:gapless_5", "gapless_1:gapless_5")
        said = stops("--gapless", 1, 3, 5, "--lost", *twice)
        assert "--lost gapless_1:gapless_5: the pair is given more than once" in said
    # a pair that is stricter by its rules goes through for the one row, which is lost
    # at a flank of five and has its one break
    done = run(
        *arguments[:-2], "--min-support", 1, "--gapless", 1, 3, 5, "--lost", "gapless_3:gapless_5"
    )
    assert done.returncode == 0, done.stderr
    (line,) = read(f"{out}.lost.tsv")
    assert (line["supporting_from"], line["supporting_to"], line["lost"]) == ("1", "0", "1")
    assert (line["called_from"], line["called_to"], line["share_class"]) == (
        "yes",
        "no",
        "90_or_more",
    )
    (of_break,) = read(f"{out}.lost_breaks.tsv")
    assert [of_break[name] for name in ("side", "ends_with", "length", "run")] == [
        "left",
        "D",
        "6",
        "4",
    ]


def test_a_molecule_under_the_second_rule_alone_stops_the_count_at_any_intron(tmp_path):
    """The second check, behind the one on the rules: were a rule to pass a row that the
    rule to start from does not, the count stops, also at an intron that the first rule
    does not call and that would have no line."""
    from types import SimpleNamespace

    module = load()
    made = stages(tmp_path, [a_read("alone", "90M6D104M")])
    records = tmp_path / "records.tsv"
    text = made["sam"].read_text()
    assert (
        run("records", "--evidence", made["evidence"], "--out", records, stdin=text).returncode == 0
    )
    measured = module.load_records(str(records))
    real = module.conditions_for((5,), 10, (1, 3, 5))
    # the nominated condition under the name of a rule that a flank of three implies
    conditions = {**real, "gapless_1": real["aligned_5_and_boundary_aligned"]}
    rows = read(made["rows"])
    found = module.regroup(rows, measured, conditions)
    intron = ("g", "chr1", "1101", "1600")
    assert (
        not found.counting["gapless_1"].get(intron)
        and len(found.counting["gapless_3"][intron]) == 1
    )
    options = SimpleNamespace(lost=["gapless_1:gapless_3"], introns=str(made["introns"]))
    options.min_support, options.out = 10, tmp_path / "aligned"
    with pytest.raises(
        SystemExit, match="a molecule counts under gapless_3 and not under gapless_1"
    ):
        module.lost(options, rows, measured, conditions, found)
    assert not Path(f"{options.out}.lost.tsv").exists()


def test_where_the_share_with_the_top_break_lies():
    module = load()
    assert module.SHARE_CLASSES == ("90_or_more", "50_to_90", "under_50", "no_loss")
    for with_top, gone, expected in (
        (0, 0, "no_loss"),
        (10, 10, "90_or_more"),
        (9, 10, "90_or_more"),
        (89, 100, "50_to_90"),
        (899, 1000, "50_to_90"),
        (5, 10, "50_to_90"),
        (1, 2, "50_to_90"),
        (49, 100, "under_50"),
        (1, 3, "under_50"),
    ):
        assert module.share_class(with_top, gone) == expected, (with_top, gone)
