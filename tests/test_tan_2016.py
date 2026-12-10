"""The tables and the script for the PCR-confirmed retrocopies of Tan et al. 2016.

The script is tried on a made-up annotation. The committed tables were made from the
annotation of the fly on the cluster, which is not in the repository, so they are
checked for what they must say and for the numbers that the documents quote.
"""

import csv
import importlib.util
import random
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
FOLDER = REPO / "docs/dev/truth-sets/tan-2016"
SCRIPT = FOLDER / "assay_junctions.py"


def load():
    spec = importlib.util.spec_from_file_location(SCRIPT.stem, SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


# ---- the script, on a made-up annotation

RNG = random.Random(7)
EXONS = ["".join(RNG.choice("ACGT") for _ in range(length)) for length in (120, 80, 150)]
SPLICED = "".join(EXONS)
PRIMER_1 = SPLICED[60:80]  # in the first exon
PRIMER_2 = SPLICED[240:260]  # in the third exon, so both junctions lie between


def annotation(folder: Path, transcripts: dict[str, tuple[str, str, list[tuple[int, int]]]]):
    """Write a FASTA and a junction table. transcript -> (gene, sequence, junctions as
    (position, intron length))."""
    folder.mkdir(parents=True, exist_ok=True)
    with open(folder / "t.fa", "w") as fasta, open(folder / "j.tsv", "w") as junctions:
        junctions.write(
            "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
            "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
        )
        for name, (gene, sequence, where) in transcripts.items():
            fasta.write(f">{name} gene_id={gene} location=c:1-9 strand=+\n{sequence}\n")
            start = 1000
            for index, (position, length) in enumerate(where, 1):
                junctions.write(
                    f"{gene}\t{name}\t{index}\t{position}\tc\t+\t{start + position}\t"
                    f"{start + position + length - 1}\t{length}\t50\t60\n"
                )
                start += length
    return folder / "j.tsv", folder / "t.fa"


def events(folder: Path, rows: list[tuple[str, str, str, str]]) -> Path:
    path = folder / "events.tsv"
    with open(path, "w") as out:
        out.write(
            "event\tline\tgene_in_table_s4\tgene_ids\tprimer_1\tprimer_2\t"
            "retro_length_s4\tparental_length_s4\trows_of_table_s4\n"
        )
        for event, genes, primer_1, primer_2 in rows:
            out.write(f"{event}\t1\tx\t{genes}\t{primer_1}\t{primer_2}\t0\t0\t.\n")
    return path


def run(folder: Path, transcripts, rows) -> dict[str, dict[str, str]]:
    junctions, fasta = annotation(folder, transcripts)
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "--events", str(events(folder, rows))]
        + ["--junctions", str(junctions), "--transcripts", str(fasta)]
        + ["--out", str(folder / "assay")],
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr
    return {row["event"]: row for row in table(folder / "assay_events.tsv")}


def test_the_junctions_between_two_primers(tmp_path):
    module = load()
    turned = module.reverse_complement(PRIMER_2)
    found = run(
        tmp_path,
        {
            "t1": ("g", SPLICED, [(120, 70), (200, 300)]),
            # the same gene without the middle exon: one junction, another intron
            "t2": ("g", EXONS[0] + EXONS[2], [(120, 450)]),
        },
        [("E1", "g", PRIMER_1, turned), ("E2", "g", turned, PRIMER_1)],
    )
    for event in ("E1", "E2"):  # the order of the two primers in the table does not matter
        row = found[event]
        assert row["status"] == "assay_junctions"
        assert row["transcripts_used"] == "2" and row["transcripts_not_used"] == "."
        assert row["assay_introns"] == "c:1120-1189;c:1120-1569;c:1270-1569"
        # 200 bases of t1 and 120 of t2, and on the genome 570 for both
        assert row["transcript_products"] == "120;200"
        assert row["genomic_products"] == "570"
    rows = table(tmp_path / "assay_junctions.tsv")
    assert {row["where"] for row in rows} == {"between_the_primers"}
    assert len(rows) == 2 * 3


def test_a_junction_that_a_primer_lies_across_is_no_assay_junction(tmp_path):
    module = load()
    # a primer made on the genome: its first base is of the intron, and the rest is the
    # second exon. In the transcript it has one base that differs, at the junction.
    first_of_exon = SPLICED[120:139]
    on_the_genome = ("A" if SPLICED[119] != "A" else "C") + first_of_exon
    found = run(
        tmp_path,
        {"t1": ("g", SPLICED, [(120, 70), (200, 300)])},
        [("E1", "g", on_the_genome, module.reverse_complement(PRIMER_2))],
    )["E1"]
    assert found["primer_mismatches"] == "1"
    assert found["junctions_inside_a_primer"] == "c:1120-1189"
    assert found["assay_introns"] == "c:1270-1569"
    # the product runs from the base at the junction, and only the second intron is added
    assert found["transcript_products"] == "141"
    assert found["genomic_products"] == "441"


def test_transcripts_that_are_not_used(tmp_path):
    module = load()
    turned = module.reverse_complement(PRIMER_2)
    found = run(
        tmp_path,
        {
            "one": ("g", EXONS[0], []),
            "none": ("g", EXONS[1], []),
            "twice": ("g", SPLICED + SPLICED, [(120, 70)]),
            # both primers as written: they do not point at each other
            "same_way": ("h", SPLICED, [(120, 70)]),
            "a": ("p", EXONS[0] + EXONS[1], [(120, 70)]),
            "b": ("q", EXONS[1] + EXONS[2], [(80, 70)]),
        },
        [
            ("E1", "g", PRIMER_1, turned),
            ("E2", "h", PRIMER_1, PRIMER_2),
            ("E3", "p;q", PRIMER_1, turned),
        ],
    )
    assert found["E1"]["status"] == "no_assay_junction"
    assert found["E1"]["transcripts_not_used"] == (
        "a_primer_more_than_once:1;no_primer:1;one_primer:1"
    )
    assert found["E2"]["transcripts_not_used"] == "primers_do_not_face_each_other:1"
    assert found["E3"]["status"] == "primers_in_two_genes"
    assert found["E3"]["transcripts_not_used"] == "one_primer:2"
    assert found["E3"]["assay_introns"] == "."


@pytest.mark.parametrize(
    ("position", "expected"),
    [
        (19, None),  # the junction lies before the first primer
        (20, "inside_a_primer"),
        (38, "inside_a_primer"),
        (39, "between_the_primers"),  # after the last base of the first primer
        (99, "between_the_primers"),  # before the first base of the second
        (100, "inside_a_primer"),
        (118, "inside_a_primer"),
        (119, None),
    ],
)
def test_where_a_junction_lies(position, expected):
    assert load().where(position, (20, 39), (100, 119)) == expected


# ---- the committed tables

LINES = {"303", "306", "335", "380", "399", "427", "437", "714", "859"}


def test_the_ten_events():
    rows = table(FOLDER / "events.tsv")
    assert [row["event"] for row in rows] == [f"T{number:02d}" for number in range(1, 11)]
    assert {row["line"] for row in rows} == LINES
    assert sum(row["line"] == "303" for row in rows) == 2
    for row in rows:
        assert set(row["primer_1"] + row["primer_2"]) <= set("ACGT")
        assert row["gene_ids"] == ";".join(
            "Dmel_" + name for name in row["gene_in_table_s4"].split("_")
        )
    assert rows[-1]["gene_ids"] == "Dmel_CG4799;Dmel_CG11924"
    assert rows[-1]["parental_length_s4"] == "0"


def test_the_assay_tables_belong_to_the_events():
    listed = {row["event"]: row for row in table(FOLDER / "events.tsv")}
    mapped = {row["event"]: row for row in table(FOLDER / "assay_events.tsv")}
    assert list(mapped) == list(listed)
    between: dict[str, set[str]] = {}
    for row in table(FOLDER / "assay_junctions.tsv"):
        assert row["gene_id"] in listed[row["event"]]["gene_ids"].split(";")
        length = int(row["intron_end"]) - int(row["intron_start"]) + 1
        assert length == int(row["intron_length"])
        if row["where"] == "between_the_primers":
            intron = f"{row['contig']}:{row['intron_start']}-{row['intron_end']}"
            between.setdefault(row["event"], set()).add(intron)
            # none is set aside by the package: no intron of 10 bases or fewer, and no
            # exon beside it that is short by the rule of 22 and 20
            assert length > 10
            assert min(int(row["left_exon_length"]), int(row["right_exon_length"])) >= 22
    for event, row in mapped.items():
        assert row["retro_length_s4"] == listed[event]["retro_length_s4"]
        assert row["parental_length_s4"] == listed[event]["parental_length_s4"]
        wanted = set(row["assay_introns"].split(";")) - {"."}
        assert between.get(event, set()) == wanted
        assert (row["status"] == "assay_junctions") == bool(wanted)


def test_what_the_documents_say_of_the_events():
    """README.md and scoring-rule.md of the folder."""
    mapped = {row["event"]: row for row in table(FOLDER / "assay_events.tsv")}
    introns = {event: row["assay_introns"].split(";") for event, row in mapped.items()}
    assert sum(len(found) for event, found in introns.items() if event != "T10") == 11
    assert [len(introns[f"T{number:02d}"]) for number in range(1, 10)] == [
        2,
        2,
        1,
        1,
        1,
        1,
        1,
        1,
        1,
    ]
    assert mapped["T10"]["status"] == "primers_in_two_genes"
    assert mapped["T10"]["transcripts_used"] == "0"
    # every transcript that is used gives one pair of lengths
    products = {
        event: (int(row["transcript_products"]), int(row["genomic_products"]))
        for event, row in mapped.items()
        if event != "T10"
    }
    assert products == {
        "T01": (425, 545),
        "T02": (376, 780),
        "T03": (71, 140),
        "T04": (262, 360),
        "T05": (100, 204),
        "T06": (191, 255),
        "T07": (111, 176),
        "T08": (269, 331),
        "T09": (281, 444),
    }
    # where the annotation and Table S4 differ
    differ = {
        event: (
            products[event][0] - int(mapped[event]["retro_length_s4"]),
            products[event][1] - int(mapped[event]["parental_length_s4"]),
        )
        for event in products
    }
    assert {event: found for event, found in differ.items() if found != (0, 0)} == {
        "T01": (153, 0),
        "T03": (1, -1),
        "T04": (0, -1),
        "T05": (0, 4),
        "T06": (0, 30),
        "T09": (0, 1),
    }
    assert mapped["T08"]["primer_mismatches"] == "1"
    assert mapped["T08"]["junctions_inside_a_primer"] == "NT_033779.5:17404841-17405355"
    assert mapped["T04"]["transcripts_used"] == "12"
    readme = (FOLDER / "README.md").read_text()
    for found in introns.values():
        for intron in found:
            if intron != ".":
                assert intron.split(":")[1] in readme


def test_the_runs():
    rows = table(FOLDER / "runs.tsv")
    assert len(rows) == 12 and {row["line"] for row in rows} == LINES
    assert {row["library_layout_ena"] for row in rows} == {"PAIRED"}
    later = [row for row in rows if row["use"] != "yes"]
    assert [(row["run_accession"], row["use"]) for row in later] == [
        ("SRR018591", "if_the_preflight_passes")
    ]
    bases: dict[str, int] = {}
    in_s1: dict[str, int] = {}
    for row in rows:
        if row["use"] == "yes":
            bases[row["line"]] = bases.get(row["line"], 0) + int(row["base_count"])
            if row["bases_of_those_runs_in_table_s1"].isdigit():
                in_s1[row["line"]] = int(row["bases_of_those_runs_in_table_s1"])
    # the runs of now hold the paired Illumina bases of Table S1, to the base
    assert bases == in_s1
    assert bases["303"] == 29486219138 and bases["859"] == 2768961600
    depth = {line: round(count / 168e6, 1) for line, count in bases.items()}
    assert depth == {
        "303": 175.5,
        "306": 70.3,
        "335": 16.2,
        "380": 18.3,
        "399": 17.5,
        "427": 17.2,
        "437": 49.1,
        "714": 18.8,
        "859": 16.5,
    }
    assert sum(16 <= found < 19 for found in depth.values()) == 6


def test_the_rule_names_its_settings():
    rule = (FOLDER / "scoring-rule.md").read_text()
    assert "version 0, proposed" in rule and "Not frozen" in rule
    assert "`--probe 10`" in rule
    assert "**Primary result:** C = 10" in rule
    assert "C = 5 and at C = 2" in rule
    for name in ("found", "below_the_cutoff", "zero", "not_assessable"):
        assert f"`{name}`" in rule
