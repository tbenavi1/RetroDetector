"""``reading_places.py``: where the read bases at a junction lie, by the annotation, and
what the tables of the opposed readings of run 006 say."""

import csv
import hashlib
import json
import statistics
import subprocess
import sys
from collections import Counter
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SCRIPT = REPO / "docs/dev/benchmarks/reading_places.py"
FOLDER = REPO / "docs/dev/benchmarks/opposed_readings"
RUN_006 = REPO / "docs/dev/run-reports/006"

# Two genes side by side on c1 and one alone on c2.
#   P: exons 101-200, 301-400, and 501-600, so introns 201-300 and 401-500
#   N: exons 1001-1100 and 1161-1300, so one intron of 60 bases, 1101-1160.
#      A second transcript of N has a longer intron there, 1101-1200.
#   Q: on c2, exons 101-200 and 301-400
TRANSCRIPTS = (
    "transcript_id\tgene_id\tcontig\tstart\tend\texon_starts\texon_ends\n"
    "NM_000001.1\tDmel_P\tc1\t101\t600\t101,301,501\t200,400,600\n"
    "NM_000002.1\tDmel_N\tc1\t1001\t1300\t1001,1161\t1100,1300\n"
    "NM_000003.1\tDmel_N\tc1\t1001\t1300\t1001,1201\t1100,1300\n"
    "NM_000004.1\tDmel_Q\tc2\t101\t400\t101,301\t200,400\n"
)
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tcontig\tintron_start\tintron_end\n"
    "Dmel_P\tNM_000001.1\t1\tc1\t201\t300\n"
    "Dmel_P\tNM_000001.1\t2\tc1\t401\t500\n"
    "Dmel_N\tNM_000002.1\t1\tc1\t1101\t1160\n"
    "Dmel_N\tNM_000003.1\t1\tc1\t1101\t1200\n"
    "Dmel_Q\tNM_000004.1\t1\tc2\t201\t300\n"
)
LEGACY = "lcl|c1_mrna_NM_000001.1_7"
HEADER = "gene_id\ttranscript_id\tjunction_index\tread_name\tcategory\tgenome_before\tgenome_after"
CALLS = (
    "transcript_id\tjunction_index\tmajority_in_run_003\tstill_called\n"
    f"{LEGACY}\t1\tintron_present\tyes\n"
    f"{LEGACY}\t2\tmapped_elsewhere\tno\n"
)


def run(folder: Path, rows: list[str], header: str = HEADER, calls: bool = True):
    folder.mkdir(parents=True, exist_ok=True)
    (folder / "transcripts.tsv").write_text(TRANSCRIPTS)
    (folder / "junctions.tsv").write_text(JUNCTIONS)
    (folder / "rows.tsv").write_text("\n".join([header, *rows]) + "\n")
    (folder / "calls.tsv").write_text(CALLS)
    command = [sys.executable, str(SCRIPT), "--rows", folder / "rows.tsv"]
    command += [
        "--junctions",
        folder / "junctions.tsv",
        "--transcripts",
        folder / "transcripts.tsv",
    ]
    command += ["--out", folder / "out"]
    if calls:
        command += ["--calls", folder / "calls.tsv"]
    return subprocess.run(command, capture_output=True, text=True)


def read(path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def row(name: str, before: str, after: str, junction: int = 1, category: str = "elsewhere") -> str:
    return f"P\t{LEGACY}\t{junction}\t{name}\t{category}\t{before}\t{after}"


def test_the_place_of_each_base_and_the_pattern_of_a_row(tmp_path):
    rows = [
        # at the gene itself, with its intron between the two bases
        row("at_the_gene", "c1:150", "c1:350", category="parent_with_intron"),
        # in an exon of the neighbor and in its intron of 60 bases
        row("neighbor_with_an_intron", "c1:1090", "c1:1150"),
        # in two exons of the neighbor. The first transcript has an exon at 1170, so the
        # base is in an exon although the second transcript has an intron there
        row("neighbor", "c1:1050", "c1:1170"),
        # in an exon of the gene and in another intron of it
        row("the_gene_elsewhere", "c1:450", "c1:550"),
        row("between", "c1:700", "c1:800"),
        row("far", "c2:150", "c2:250"),
        row("no_place", ".", "c1:150", category="not_aligned"),
    ]
    done = run(tmp_path, rows)
    assert done.returncode == 0, done.stderr
    found = {line["read_name"]: line for line in read(tmp_path / "out.rows.tsv")}
    assert all(line["annotation_gene"] == "Dmel_P" for line in found.values())
    assert all(line["intron_start"] == "201" for line in found.values())

    gene = found["at_the_gene"]
    assert (gene["place_before"], gene["place_after"]) == ("parent_exon", "parent_exon")
    assert (gene["pattern"], gene["distance"]) == ("parent_exon+parent_exon", "50")

    neighbor = found["neighbor_with_an_intron"]
    assert (neighbor["place_before"], neighbor["place_after"]) == ("other_exon", "other_intron")
    assert neighbor["pattern"] == "other_exon+other_intron"
    assert (neighbor["other_genes"], neighbor["in_an_intron_of"]) == ("Dmel_N", "Dmel_N:60")
    # of the two annotated introns of the neighbor that hold the base, the shorter
    assert (neighbor["exon_and_intron_of"], neighbor["its_intron_length"]) == ("Dmel_N", "60")
    assert neighbor["distance"] == "790"

    both = found["neighbor"]
    assert both["pattern"] == "other_exon+other_exon"
    assert (both["exon_and_intron_of"], both["its_intron_length"]) == (".", ".")

    assert found["the_gene_elsewhere"]["pattern"] == "parent_exon+parent_intron"
    assert found["the_gene_elsewhere"]["place_before"] == "parent_intron"
    assert found["between"]["pattern"] == "between_genes+between_genes"
    assert (found["far"]["pattern"], found["far"]["distance"]) == ("other_contig", ".")
    assert found["no_place"]["pattern"] == "no_place"

    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert (summary["rows"], summary["read_names"]) == (7, 7)
    assert (summary["introns"], summary["genes"]) == (1, 1)
    assert summary["rows_not_in_the_annotation"] == 0
    assert summary["rows_whose_intron_differs_from_the_annotation"] is None
    assert summary["rows_by_category_and_distance_from_the_intron"] == [
        {
            "category": "elsewhere",
            "distance": "up_to_1000",
            "rows": 4,
            "by_majority_in_run_003_and_still_called": {"intron_present/yes": 4},
        },
        {
            "category": "parent_with_intron",
            "distance": "up_to_100",
            "rows": 1,
            "by_majority_in_run_003_and_still_called": {"intron_present/yes": 1},
        },
    ]
    name = "rows_with_an_exon_and_an_intron_of_one_other_gene_by_category_and_intron_length"
    assert [(item["intron_length"], item["rows"]) for item in summary[name]] == [("up_to_150", 1)]
    patterns = {
        (item["category"], item["pattern"]): item
        for item in summary["rows_by_category_and_pattern"]
    }
    assert len(patterns) == 7
    assert patterns[("elsewhere", "other_contig")] == {
        "category": "elsewhere",
        "pattern": "other_contig",
        "rows": 1,
        "by_majority_in_run_003_and_still_called": {"intron_present/yes": 1},
    }
    for name, digest in summary["inputs_sha256"].items():
        assert digest == hashlib.sha256((tmp_path / f"{name}.tsv").read_bytes()).hexdigest()

    (intron,) = read(tmp_path / "out.introns.tsv")
    assert (intron["gene_id"], intron["rows"], intron["read_names"]) == ("Dmel_P", "7", "7")
    assert (intron["other_exon+other_intron"], intron["other_exon+other_exon"]) == ("1", "1")
    assert intron["other_genes"] == "Dmel_N:2"
    assert (intron["junctions"], intron["junctions_still_called"]) == ("1", "1")
    assert intron["majorities_in_run_003"] == "intron_present"


def test_a_read_is_counted_once_for_an_intron_and_a_junction_by_its_own_calls(tmp_path):
    rows = [
        row("a", "c1:1090", "c1:1150"),
        row("a", "c1:1091", "c1:1151"),
        row("b", "c1:1090", "c1:1150", junction=2),
    ]
    done = run(tmp_path, rows)
    assert done.returncode == 0, done.stderr
    first, second = read(tmp_path / "out.introns.tsv")
    assert (first["intron_start"], first["rows"], first["read_names"]) == ("201", "2", "1")
    assert (second["intron_start"], second["junctions_still_called"]) == ("401", "0")
    assert second["majorities_in_run_003"] == "mapped_elsewhere"
    # without the table of calls
    done = run(tmp_path / "plain", rows, calls=False)
    assert done.returncode == 0, done.stderr
    first, _second = read(tmp_path / "plain/out.introns.tsv")
    assert (first["junctions_still_called"], first["majorities_in_run_003"]) == (".", ".")
    summary = json.loads((tmp_path / "plain/out.summary.json").read_text())
    assert summary["inputs_sha256"]["calls"] is None


def test_rows_that_the_annotation_does_not_have_are_counted_and_kept(tmp_path):
    header = HEADER + "\tcontig\tintron_start\tintron_end\trecord_number\tmore"
    rows = [
        # the names of the annotation itself, and the intron of the table agrees
        "Dmel_P\tNM_000001.1\t1\ta\telsewhere\tc1:1090\tc1:1150\tc1\t201\t300\t11\tx",
        # the intron of the table is another: counted, and the annotation's is kept
        f"P\t{LEGACY}\t1\tb\telsewhere\tc1:1090\tc1:1150\tc1\t201\t299\t12\tx",
        # a transcript that the annotation lacks, and a junction that it lacks
        "P\tlcl|c1_mrna_NM_999999.1_9\t1\tc\telsewhere\tc1:1090\tc1:1150\tc1\t1\t2\t13\tx",
        f"P\t{LEGACY}\t9\td\telsewhere\tc1:1090\tc1:1150\tc1\t1\t2\t14\tx",
        # the gene of the row is another than the annotation's for that transcript
        f"Z\t{LEGACY}\t1\te\telsewhere\tc1:1090\tc1:1150\tc1\t201\t300\t15\tx",
    ]
    done = run(tmp_path, rows, header)
    assert done.returncode == 0, done.stderr
    found = read(tmp_path / "out.rows.tsv")
    assert [line["read_name"] for line in found] == ["a", "b", "c", "d", "e"]
    # the columns that say which reading it is are kept, and no other
    assert "record_number" in found[0] and "more" not in found[0]
    assert [line["pattern"] for line in found] == ["other_exon+other_intron"] * 2 + ["."] * 3
    assert found[1]["intron_end"] == "300"
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["rows"] == 5
    assert summary["rows_not_in_the_annotation"] == 2
    assert summary["rows_with_another_gene_in_the_annotation"] == 1
    assert summary["rows_whose_intron_differs_from_the_annotation"] == 1
    done = run(tmp_path / "short", ["P\tx"], "gene_id\ttranscript_id")
    assert done.returncode != 0 and "no column junction_index" in done.stderr


# ---- the tables of the opposed readings of run 006


def published() -> tuple[list[dict[str, str]], list[dict[str, str]], dict]:
    summary = json.loads((FOLDER / "probe50.summary.json").read_text())
    return read(FOLDER / "probe50.rows.tsv"), read(FOLDER / "probe50.introns.tsv"), summary


def test_the_tables_are_of_the_committed_readings_and_the_annotation_of_run_005():
    rows, introns, summary = published()
    listed = dict(
        reversed(line.split(maxsplit=1))
        for line in (RUN_006 / "files.sha256").read_text().splitlines()
    )
    assert summary["inputs_sha256"]["rows"] == listed["reads/probe50.opposed.tsv"]
    assert summary["inputs_sha256"]["calls"] == listed["compare/probe50.junctions.tsv"]
    assert (
        summary["inputs_sha256"]["rows"]
        == hashlib.sha256((RUN_006 / "reads/probe50.opposed.tsv").read_bytes()).hexdigest()
    )
    left = (REPO / "docs/dev/run-reports/005/left-on-cluster.tsv").read_text()
    for name in ("junctions", "transcripts"):
        assert f"fly.{name}.tsv" in left and summary["inputs_sha256"][name] in left
    # every reading of the table of run 006, in its order, and all in the annotation
    opposed = read(RUN_006 / "reads/probe50.opposed.tsv")
    keys = ("gene_id", "transcript_id", "junction_index", "read_name", "record_number")
    assert [[line[key] for key in keys] for line in rows] == [
        [line[key] for key in keys] for line in opposed
    ]
    assert summary["rows"] == len(rows) == 11309
    assert summary["rows_not_in_the_annotation"] == 0
    assert summary["rows_with_another_gene_in_the_annotation"] == 0
    assert all(line["annotation_gene"] == "Dmel_" + line["gene_id"] for line in rows)
    assert (summary["read_names"], summary["introns"], summary["genes"]) == (4771, 120, 94)
    assert len(introns) == 120 and sum(int(line["rows"]) for line in introns) == 11309


def test_what_the_readme_says_of_the_opposed_readings():
    rows, introns, summary = published()
    # every reading lies on the contig of its intron, within 100,000 bases of it
    assert all(line["pattern"] not in ("other_contig", "no_place", ".") for line in rows)
    distances = [int(line["distance"]) for line in rows]
    assert max(distances) <= 100_000 and min(distances) > 0
    assert sum(d <= 100 for d in distances) == 149
    assert sum(100 < d <= 1_000 for d in distances) == 1185
    assert sum(1_000 < d <= 10_000 for d in distances) == 7789
    assert sum(d > 10_000 for d in distances) == 2186
    patterns = Counter(line["pattern"] for line in rows)
    assert patterns == {
        "other_exon+other_intron": 4702,
        "other_exon+other_exon": 3103,
        "parent_exon+parent_exon": 2991,
        "parent_exon+parent_intron": 224,
        "between_genes+between_genes": 224,
        "parent_intron+parent_intron": 65,
    }
    # every row with an exon and an intron of other genes has them of one gene
    one_gene = [line for line in rows if line["exon_and_intron_of"] != "."]
    assert len(one_gene) == 4702
    assert all(line["pattern"] == "other_exon+other_intron" for line in one_gene)
    lengths = [int(line["its_intron_length"]) for line in one_gene]
    assert (statistics.median(lengths), min(lengths), max(lengths)) == (66, 52, 2917)
    assert sum(length <= 100 for length in lengths) == 4067
    assert sum(length <= 150 for length in lengths) == 4245
    assert len({(line["gene_id"], line["exon_and_intron_of"]) for line in one_gene}) == 143
    # distinct read names by pattern
    names: dict[str, set] = {}
    for line in rows:
        names.setdefault(line["pattern"], set()).add(line["read_name"])
    assert {pattern: len(found) for pattern, found in names.items()} == {
        "other_exon+other_intron": 2211,
        "other_exon+other_exon": 1719,
        "parent_exon+parent_exon": 726,
        "between_genes+between_genes": 178,
        "parent_exon+parent_intron": 140,
        "parent_intron+parent_intron": 65,
    }
    # the introns by the pattern that most of their read names have
    columns = [name for name in introns[0] if "+" in name]
    most = Counter(max(columns, key=lambda name: (int(line[name]), name)) for line in introns)
    assert most == {
        "other_exon+other_intron": 63,
        "other_exon+other_exon": 30,
        "parent_exon+parent_exon": 20,
        "between_genes+between_genes": 4,
        "parent_exon+parent_intron": 2,
        "parent_intron+parent_intron": 1,
    }
    # every junction of these readings is still called at probe 50
    assert all(line["junctions"] == line["junctions_still_called"] for line in introns)
    assert sum(int(line["junctions"]) for line in introns) == 221
    by_majority = Counter()
    for item in summary["rows_by_category_and_pattern"]:
        for group, number in item["by_majority_in_run_003_and_still_called"].items():
            by_majority[group] += number
    assert by_majority == {
        "intron_present/yes": 9060,
        "mapped_elsewhere/yes": 1416,
        "intron_deleted/yes": 569,
        "none/yes": 236,
        "conflicting/yes": 28,
    }


# the genes of the twelve readings that the review agent drew: the pattern of all their
# opposed readings, and for a neighbor with an intron its gene and that intron's length
DRAWN = {
    "CG14205": ("other_exon+other_intron", 58, 62, {("Dmel_CG14219", "60")}),
    "CG5887": ("other_exon+other_intron", 30, 30, {("Dmel_CG5925", "118")}),
    "CG10842": ("other_exon+other_intron", 8, 8, {("Dmel_CG10843", "57")}),
    "CG2060": ("other_exon+other_intron", 35, 35, {("Dmel_CG2062", "54")}),
    "CG13794": ("other_exon+other_intron", 292, 292, None),
    "CG12519": ("other_exon+other_intron", 140, 140, {("Dmel_CR33940", "55")}),
    "CG7333": ("other_exon+other_exon", 89, 89, None),
    "CG13063": ("other_exon+other_exon", 188, 188, None),
    "CG12047": ("parent_exon+parent_exon", 28, 28, None),
    "CG33196": ("parent_exon+parent_exon", 1919, 2017, None),
    "CG40196": ("parent_exon+parent_exon", 72, 72, None),
}


def test_the_genes_of_the_twelve_drawn_readings_come_out_as_they_were_read():
    rows, _introns, _summary = published()
    for gene, (pattern, with_it, all_rows, neighbor) in DRAWN.items():
        of_gene = [line for line in rows if line["gene_id"] == gene]
        assert len(of_gene) == all_rows, gene
        assert sum(line["pattern"] == pattern for line in of_gene) == with_it, gene
        if neighbor:
            found = {
                (line["exon_and_intron_of"], line["its_intron_length"])
                for line in of_gene
                if line["pattern"] == pattern
            }
            assert found == neighbor, gene
    # the neighbors without the intron
    for gene, other in (("CG7333", "Dmel_CG16727"), ("CG13063", "Dmel_CG13043")):
        assert {line["other_genes"] for line in rows if line["gene_id"] == gene} == {other}
    # CG13794 and its neighbor CG13795, with introns of 57 and 59 bases there
    found = Counter(
        (line["exon_and_intron_of"], line["its_intron_length"])
        for line in rows
        if line["gene_id"] == "CG13794"
    )
    assert found == {
        ("Dmel_CG13795", "59"): 153,
        ("Dmel_CG13795", "57"): 138,
        ("Dmel_CG33296", "121"): 1,
    }
