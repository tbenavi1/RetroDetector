"""Run specification 014: what its markdown names, the numbers that it takes from the
tables of run 012, the review agent's draw, and its steps as written."""

import csv
import hashlib
import json
import re
import subprocess
from pathlib import Path

import pytest
import short_read_stage as stage
from test_inspect_draw import made  # noqa: F401

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/014-the-review-agents-draw-of-run-012.md"
FOLDER = REPO / "docs/dev/run-specs/014"
REPORTS = REPO / "docs/dev/run-reports"
DRAW_SUM = "c3820b1dcbd5b1fcc90eb2f8ca823e285c5439acc2053e0aa617d03cdaa6b384"
NOMINATED = "aligned_5_and_boundary_aligned"


def blocks() -> dict[str, str]:
    found: dict[str, str] = {}
    step = "start"
    inside = False
    for line in SPEC.read_text().splitlines():
        heading = re.match(r"### ([A-Z])\. ", line)
        if heading:
            step = heading.group(1)
        elif line.startswith("```"):
            inside = line == "```sh"
        elif inside:
            found[step] = found.get(step, "") + line + "\n"
    return found


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def strata(rows: list[dict[str, str]]) -> dict[str, list[tuple[str, int, str]]]:
    """The review agent's strata of the long table, with the digest that orders each."""
    found: dict[str, list] = {
        name: [] for name in ("cross", "boundary", "flank", "joint", "underhalf")
    }
    for number, row in enumerate(rows, 2):  # the line of the table, with its header
        if row["called"] != "yes":
            continue
        if row[f"called_{NOMINATED}"] == "no":
            if int(row["supporting_not_crossed"]) < 10:
                name = "cross"
            elif int(row["supporting_boundary_aligned"]) < 10:
                name = "boundary"
            elif int(row["supporting_aligned_5"]) < 10:
                name = "flank"
            else:
                name = "joint"
        elif int(row[f"supporting_{NOMINATED}"]) / int(row["supporting"]) < 0.5:
            name = "underhalf"
        else:
            continue
        digest = hashlib.sha256(f"95afe62|{number}".encode()).hexdigest()
        found[name].append((digest, number, row["gene_id"]))
    return found


def test_the_draw_is_the_review_agents_file_and_comes_out_of_its_rule():
    draw = FOLDER / "draw.tsv"
    assert hashlib.sha256(draw.read_bytes()).hexdigest() == DRAW_SUM
    text = SPEC.read_text()
    assert text.count(DRAW_SUM) == 2 and f"DRAW_SUM={DRAW_SUM}\n" in blocks()["start"]
    drawn = table(draw)
    assert len(drawn) == 15 and "16 lines" in text
    long_table = table(REPORTS / "012/long/aligned.introns.tsv")
    found = strata(long_table)
    assert {name: len(items) for name, items in found.items()} == {
        "cross": 22,
        "boundary": 12,
        "flank": 8,
        "joint": 1,
        "underhalf": 13,
    }
    for name, of in (("cross", 22), ("boundary", 12), ("flank", 8), ("underhalf", 13)):
        assert f"| 3 of {of} |" in text, name
        picked, genes = [], []
        for _digest, number, gene in sorted(found[name]):
            if gene not in genes:
                genes.append(gene)
                picked.append(number)
        in_the_draw = [
            int(row["long_table_line"])
            for row in drawn
            if (row["selection"], row["stratum"]) == ("draw", name)
        ]
        assert in_the_draw == picked[:3], name
    (joint,) = [row for row in drawn if row["selection"] == "singleton"]
    assert int(joint["long_table_line"]) == found["joint"][0][1]
    targeted = [row for row in drawn if row["selection"] == "targeted"]
    assert [row["gene_id"] for row in targeted] == ["CG2033", "CG3019"]
    # every line of the draw is the line of the long table that it names
    for row in drawn:
        line = long_table[int(row["long_table_line"]) - 2]
        assert (line["gene_id"], line["contig"], line["intron_start"], line["intron_end"]) == (
            row["gene_id"],
            row["contig"],
            row["intron_start"],
            row["intron_end"],
        )
        assert line["supporting"] == row["as_now"]


def same_intron(row, entry) -> bool:
    return (row["intron_start"], row["intron_end"]) == (entry["intron_start"], entry["intron_end"])


def sites_of(rows, entry, prefix=""):
    start, end = int(entry["intron_start"]), int(entry["intron_end"])
    return [
        row
        for row in rows
        if row["gene_id"] == prefix + entry["gene_id"]
        and row["contig"] == entry["contig"]
        and int(row["intron_start"]) <= end + 50
        and int(row["intron_end"]) >= start - 50
    ]


def test_what_the_specification_says_is_known_beforehand():
    text = SPEC.read_text()
    drawn = table(FOLDER / "draw.tsv")
    long_table = table(REPORTS / "012/long/aligned.introns.tsv")
    in_all = with_another = 0
    for entry in drawn:
        sites = sites_of(long_table, entry)
        in_all += len(sites)
        with_another += len(sites) > 1
        (here,) = [row for row in sites if same_intron(row, entry)]
        direct = int(here[f"supporting_{NOMINATED}"])
        shifted = int(here["supporting_aligned_5_and_not_crossed"]) - direct
        numbers = (
            f"| {int(here['molecules']):,} | {int(here['supporting']):,} | {direct} | {shifted} |"
        )
        (line,) = [
            line for line in text.splitlines() if line.startswith(f"| {entry['long_table_line']} |")
        ]
        assert entry["gene_id"] in line and line.endswith(numbers), entry["gene_id"]
        if entry["selection"] != "targeted":
            assert len(sites) == 1, entry["gene_id"]
    assert (in_all, with_another) == (19, 2)
    assert "19 sites in all, and 2 drawn introns with another site" in text
    by_gene = {entry["gene_id"]: entry for entry in drawn}
    offsets = {
        gene: sorted(
            (
                int(row["intron_start"]) - int(by_gene[gene]["intron_start"]),
                int(row["intron_end"]) - int(by_gene[gene]["intron_end"]),
            )
            for row in sites_of(long_table, by_gene[gene])
        )
        for gene in ("CG2033", "CG3019")
    }
    assert offsets["CG2033"] == [(-1160, -98), (0, 0), (0, 4), (0, 8)]
    assert offsets["CG3019"] == [(-6, -5), (0, 0)]
    # the joint failure
    (entry,) = [row for row in drawn if row["selection"] == "singleton"]
    (joint,) = [row for row in sites_of(long_table, entry) if same_intron(row, entry)]
    assert joint["gene_id"] == "CG32602"
    assert [
        joint[f"supporting{name}"]
        for name in ("", "_aligned_5", "_boundary_aligned", f"_{NOMINATED}")
    ] == ["162", "21", "157", "4"]
    assert "Of its 162 molecules, 21 keep the call under `aligned_5` and 157 under" in text
    # part S
    short_table = table(REPORTS / "012/short/aligned.introns.tsv")
    shared = [row for row in drawn if row["short_line_if_shared_boundary_loss"] != "."]
    assert [row["gene_id"] for row in shared] == ["CG40196", "CG2033", "CG3019"]
    in_all = with_another = 0
    said = {}
    for entry in shared:
        sites = sites_of(short_table, entry, "Dmel_")
        in_all += len(sites)
        with_another += len(sites) > 1
        (here,) = [row for row in sites if same_intron(row, entry)]
        assert short_table[int(entry["short_line_if_shared_boundary_loss"]) - 2] is here
        direct = int(here[f"supporting_{NOMINATED}"])
        shifted = int(here["supporting_aligned_5_and_not_crossed"]) - direct
        said[entry["gene_id"]] = (int(here["supporting"]), direct, shifted)
        others = sorted(
            (int(row["supporting"]), int(row[f"supporting_{NOMINATED}"]))
            for row in sites
            if row is not here
        )
        assert all(count == direct for count, direct in others)
        said[entry["gene_id"] + " others"] = [count for count, _direct in others]
    assert (in_all, with_another) == (7, 2)
    assert said["CG40196"] == (120, 0, 120) and "120, 0, and 120 for CG40196" in text
    assert said["CG2033"] == (58, 1, 57) and "58, 1, and 57 for CG2033" in text
    assert said["CG3019"] == (46, 0, 46) and "46, 0, and 46 for CG3019" in text
    assert said["CG2033 others"] == [38, 56, 59] and "59, 38, and 56 molecules" in text
    assert said["CG3019 others"] == [46]


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    found = blocks()
    assert sorted(found) == ["A", "B", "C", "start"]
    assert set(re.findall(r"\$S/(\w+\.\w+)", text)) == {"inspect_draw.py", "draw.tsv"}
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path == "docs/dev/run-reports/014/", path
    for path in re.findall(r"\$REP12/([\w./]+)", text):
        assert (REPORTS / "012" / path).exists(), path
    source = (FOLDER / "inspect_draw.py").read_text()
    commands = "".join(found.values()).replace("\\\n", " ")
    options = set(re.findall(r"(--[a-z][a-z0-9-]+)", commands))
    assert options == {
        "--draw",
        "--draw-sha256",
        "--records",
        "--rows",
        "--introns",
        "--out",
        "--examples",
        "--genome-sam",
        "--shared-only",
    }
    for option in options:
        assert f'"{option}"' in source, option
    # the files that stay on scratch, by the manifests that the specification names
    left = {row["path"]: row for row in table(REPORTS / "012/left-on-cluster.tsv")}
    for path, row in left.items():
        assert f"`{path}`" in text and f"`{row['sha256']}`" in text, path
        assert f"{int(row['lines']):,} lines" in text
    for report, path, lines in (
        ("009", "run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv", 673273),
        ("006", "run006/work/genome/supporting.sam", 83467),
        ("010", "run010/work/genome/iso1/iso1.genome_evidence.tsv", 100270),
        ("010", "run010/work/genome/supporting.sam", 107090),
        ("010", "run010/work/bam/transcripts.bam", None),
    ):
        (line,) = [
            line
            for line in (REPORTS / report / "left-on-cluster.tsv").read_text().splitlines()
            if f"/{path}\t" in line
        ]
        assert path.split("/work/")[1] in text or path in text, path
        if lines:
            assert int(line.split("\t")[2]) == lines and f"{lines:,} lines" in text, path


def test_the_specification_keeps_off_the_held_out_reads_and_looks_no_gene_up():
    text = SPEC.read_text()
    assert "touches none of them" in text and "SRP000694" not in text
    assert "It reads no file of run 008" in text
    assert "**Look no gene up.**" in text
    assert "nobody opens `docs/dev/truth-sets/bai-panel-curation/`" in text
    assert "It aligns nothing" in text and "bwa" not in "".join(blocks().values())
    assert "Write no base of a read into the report" in text
    assert "stay apart in every statement of the report" in text
    assert "which is the baseline that run 012 counted" in text


@pytest.mark.skipif(bool(stage.missing_tools()), reason="needs bwa and samtools on the PATH")
def test_the_steps_run_as_written(made, tmp_path):  # noqa: F811
    """On the made-up reads of ``test_inspect_draw``, with both parts on the same files."""
    folder = tmp_path / "checkout/docs/dev/run-specs/014"
    folder.mkdir(parents=True)
    (folder / "inspect_draw.py").symlink_to(FOLDER / "inspect_draw.py")
    folder.joinpath("draw.tsv").write_text(made["draw"].read_text())
    for part in ("long", "short"):
        report = tmp_path / f"checkout/docs/dev/run-reports/012/{part}"
        report.mkdir(parents=True)
        (report / "aligned.introns.tsv").write_text(Path(made["introns"]).read_text())
    w10 = tmp_path / "w10"
    (w10 / "bam").mkdir(parents=True)
    (w10 / "genome/iso1").mkdir(parents=True)
    bam = w10 / "bam/transcripts.bam"
    header = "".join(f"@SQ\tSN:{name}\tLN:400\n" for name in ("t1", "t3", "t4", "t5"))
    records = "".join(line for line in made["sam"].read_text().splitlines(True) if line[0] != "@")
    subprocess.run(
        ["samtools", "view", "-b", "-o", str(bam), "-"],
        input=header + records,
        text=True,
        check=True,
    )
    (w10 / "genome/supporting.sam").write_text(made["genome"].read_text())
    (w10 / "genome/iso1/iso1.genome_evidence.tsv").write_text(Path(made["rows"]).read_text())
    found = blocks()
    digest = hashlib.sha256(made["draw"].read_bytes()).hexdigest()
    start = found["start"].replace(f"DRAW_SUM={DRAW_SUM}", f"DRAW_SUM={digest}")
    settings = {
        "C": tmp_path / "checkout",
        "RECORDS_L": made["records"],
        "ROWS_L": made["rows"],
        "TX_BAM": bam,
        "GENOME_L": made["genome"],
        "RECORDS_S": made["records"],
        "W10": w10,
    }
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    text += start + "".join(found[step] for step in "ABC")
    # the symlinked script finds the package and the benchmark script of this checkout
    work = tmp_path / "work"
    work.mkdir()
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-3000:]
    long_summary = json.loads((work / "long/inspect.summary.json").read_text())
    assert (long_summary["drawn_introns"], long_summary["sites"]) == (2, 3)
    short_summary = json.loads((work / "short/inspect.summary.json").read_text())
    assert (short_summary["drawn_introns"], short_summary["shared_only"]) == (1, True)
    for part in ("long", "short"):
        for name in (
            "sites",
            "kinds",
            "molecules",
            "examples",
            "transcript_records",
            "genome_records",
        ):
            assert len(table(work / f"{part}/inspect.{name}.tsv")) > 0, (part, name)
    shown = table(work / "long/inspect.transcript_records.tsv")
    assert len(shown) == len(table(work / "long/inspect.examples.tsv"))
