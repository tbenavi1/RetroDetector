"""Run specification 014: what its markdown names, the numbers that it takes from the
tables of run 012, the review agent's draw, and its steps as written."""

import csv
import hashlib
import importlib.util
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


def relation(row, entry) -> str:
    """What the script calls a site of a drawn intron."""
    module_spec = importlib.util.spec_from_file_location("inspect_draw", FOLDER / "inspect_draw.py")
    module = importlib.util.module_from_spec(module_spec)
    module_spec.loader.exec_module(module)
    site = ("", "", int(row["intron_start"]), int(row["intron_end"]))
    here = ("", "", int(entry["intron_start"]), int(entry["intron_end"]))
    return module.relation_of(site, here, 50)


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
    in_all = 0
    with_a = {"candidate": 0, "context": 0}
    for entry in drawn:
        sites = sites_of(long_table, entry)
        in_all += len(sites)
        for name in with_a:
            with_a[name] += any(relation(row, entry) == name for row in sites)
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
    assert (in_all, with_a) == (19, {"candidate": 2, "context": 1})
    assert "19 sites in all, 2 drawn introns with a candidate, and 1 with a context site" in text
    assert "has another site.** For those thirteen there is no other qualifying site" in text
    assert "line 693 has 184 molecules, of which 173 count" in text
    by_gene = {entry["gene_id"]: entry for entry in drawn}

    def others(rows, gene: str, prefix: str = "") -> dict[str, list[tuple[int, int, int, int]]]:
        """The other sites of a targeted intron by relation: the two offsets, the
        molecules that count, the direct ones, and those without an inserted base."""
        found: dict[str, list] = {"candidate": [], "context": []}
        for row in sites_of(rows, by_gene[gene], prefix):
            if same_intron(row, by_gene[gene]):
                continue
            found[relation(row, by_gene[gene])].append(
                (
                    int(row["intron_start"]) - int(by_gene[gene]["intron_start"]),
                    int(row["intron_end"]) - int(by_gene[gene]["intron_end"]),
                    int(row["supporting"]),
                    int(row[f"supporting_{NOMINATED}"]),
                    int(row["supporting_aligned_5_and_junction_held"]),
                )
            )
        return {name: sorted(sites) for name, sites in found.items()}

    # two candidates with the start of the drawn intron, and a neighbor that ends 36
    # bases before it begins, which leaves 35 between the two
    assert others(long_table, "CG2033") == {
        "candidate": [(0, 4, 166, 166, 166), (0, 8, 166, 166, 1)],
        "context": [(-1160, -98, 166, 166, 166)],
    }
    start, end = (int(by_gene["CG2033"][name]) for name in ("intron_start", "intron_end"))
    assert start - (end - 98) - 1 == 35 and "with 35 bases between the two" in text
    assert "their ends 4 and 8 bases on. Each has 166 molecules" in text
    assert "all 166 are direct without an inserted base. At the one 8 bases on, 1 is" in text
    assert others(long_table, "CG3019") == {"candidate": [(-6, -5, 77, 77, 77)], "context": []}
    assert "6 and 5 bases before at its two ends, with 77 molecules, all direct, and all" in text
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
    in_all = 0
    with_a = {"candidate": 0, "context": 0}
    said = {}
    for entry in shared:
        sites = sites_of(short_table, entry, "Dmel_")
        in_all += len(sites)
        for name in with_a:
            with_a[name] += any(relation(row, entry) == name for row in sites)
        (here,) = [row for row in sites if same_intron(row, entry)]
        assert short_table[int(entry["short_line_if_shared_boundary_loss"]) - 2] is here
        direct = int(here[f"supporting_{NOMINATED}"])
        shifted = int(here["supporting_aligned_5_and_not_crossed"]) - direct
        said[entry["gene_id"]] = (int(here["supporting"]), direct, shifted)
    assert (in_all, with_a) == (7, {"candidate": 2, "context": 1})
    assert "7 sites in all, 2 drawn introns with a candidate, and 1 with a context site" in text
    assert said["CG40196"] == (120, 0, 120) and "120, 0, and 120 for CG40196" in text
    assert said["CG2033"] == (58, 1, 57) and "58, 1, and 57 for CG2033" in text
    assert said["CG3019"] == (46, 0, 46) and "46, 0, and 46 for CG3019" in text
    assert others(short_table, "CG2033", "Dmel_") == {
        "candidate": [(0, 4, 59, 59, 59), (0, 8, 38, 38, 1)],
        "context": [(-1160, -98, 56, 56, 56)],
    }
    assert "have 59 and 38 molecules that count and its context site has 56" in text
    assert "59 of the 59 at the candidate 4 bases on and 1 of the 38 at the one 8 bases on" in text
    assert others(short_table, "CG3019", "Dmel_") == {
        "candidate": [(-6, -5, 46, 46, 46)],
        "context": [],
    }
    # step D: the joint intron on the pairs, which is no line of part S in the draw
    (entry,) = [row for row in drawn if row["long_table_line"] == "669"]
    assert entry["short_line_if_shared_boundary_loss"] == "." and entry["selection"] == "singleton"
    (here,) = sites_of(short_table, entry, "Dmel_")
    assert short_table[439 - 2] is here and "is line 439 of the short table" in text
    assert "CG32602 at 14,282,191 to 14,282,248" in text
    assert (entry["intron_start"], entry["intron_end"]) == ("14282191", "14282248")
    counts = ("molecules", "supporting", f"supporting_{NOMINATED}", "supporting_aligned_5")
    counts += ("supporting_boundary_aligned", "supporting_not_crossed")
    counts += ("supporting_aligned_5_and_not_crossed",)
    assert [here[name] for name in counts] == ["599", "585", "0", "0", "161", "208", "0"]
    assert "has 599 molecules, of which 585 count. None is direct." in text
    assert "`aligned_5` leaves 0, `boundary_aligned` 161, and `not_crossed` 208" in text


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    found = blocks()
    assert sorted(found) == ["A", "B", "C", "D", "start"]
    assert set(re.findall(r"\$S/(\w+\.\w+)", text)) == {"inspect_draw.py", "draw.tsv"}
    # the report of this run is not there yet, and that of run 013 is a pull request
    later = {
        "docs/dev/run-reports/014/",
        "docs/dev/run-reports/013/compare/rule.changed_rows.tsv",
    }
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path in later, path
    # set in the shared setup, so that step D can run in a job script of its own
    assert "CHANGED=$C/docs/dev/run-reports/013/compare/rule.changed_rows.tsv\n" in found["start"]
    assert "CHANGED=" not in found["C"] + found["D"]
    assert (
        found["C"].count("if [ -f $CHANGED ]; then") == found["D"].count("if [ -f $CHANGED ]") == 1
    )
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
        "--lines",
        "--changed-rows",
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
    assert "assigns no origin to a molecule" in text
    # the words that the review agent asked for, and the claim that it asked to leave out
    assert "*also meets the direct criterion there*" in text
    assert "Name no junction that a pattern would imply" in text
    assert "*no other qualifying site with rows in these tables*" in text
    assert "Do not say that a read runs on beside a place, or that it does not." in text
    assert 'choose no "best" site for them' in text
    for phrase in ("belong to another", "fits that annotation better", "do they run on"):
        assert phrase not in text, phrase
    # every read name of an intron stays on scratch
    assert "**`long/inspect.molecules.tsv` stays on scratch.**" in text
    assert "if it is under 5 MB" not in text
    deliverables = text.split("## Deliverables")[1]
    listed = deliverables.split("3. `files.sha256`")[0]
    assert "molecules.tsv" not in listed and "at any size" in deliverables
    # the added comparison is apart from the three of part S, and the draw is frozen
    assert "apart from the three of step C" in text
    assert "step D takes one of its lines again for another sample, and adds none" in text
    assert "without pairing a molecule of one sample with a molecule of the other" in text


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
    names = ("t1", "t3", "t4", "t5", "t6", "t7")
    header = "".join(f"@SQ\tSN:{name}\tLN:400\n" for name in names)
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
    # the made-up draw has line 7 where the review agent's has line 669
    assert found["D"].count("--lines 669") == 2
    text += start + "".join(found[step] for step in "ABCD").replace("--lines 669", "--lines 7")
    # the symlinked script finds the package and the benchmark script of this checkout
    work = tmp_path / "work"
    work.mkdir()
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-3000:]
    long_summary = json.loads((work / "long/inspect.summary.json").read_text())
    assert (long_summary["drawn_introns"], long_summary["sites"]) == (2, 5)
    short_summary = json.loads((work / "short/inspect.summary.json").read_text())
    assert (short_summary["drawn_introns"], short_summary["shared_only"]) == (1, True)
    joint_summary = json.loads((work / "short/joint.summary.json").read_text())
    assert (joint_summary["drawn_introns"], joint_summary["lines"]) == (1, ["7"])
    assert joint_summary["shared_only"] is False
    tables = ("sites", "candidates", "patterns", "kinds", "placement", "molecules", "examples")
    tables += ("transcript_records", "genome_records")
    for out in ("long/inspect", "short/inspect", "short/joint"):
        for name in tables:
            assert len(table(work / f"{out}.{name}.tsv")) > 0, (out, name)
        assert (work / f"{out}.row_pairs.tsv").exists()
        # every table of the report has the selection, the stratum, and the line
        for name in (*tables, "row_pairs"):
            with open(work / f"{out}.{name}.tsv") as handle:
                assert handle.readline().split("\t")[:3] == [
                    "selection",
                    "stratum",
                    "long_table_line",
                ]
    # without the report of run 013 in the checkout, nothing is said of its rows
    assert not list(work.glob("short/*.changed_rows.tsv"))
    # and with it, its rows are counted at each intron by gene, contig, and both ends
    changed = tmp_path / "checkout/docs/dev/run-reports/013/compare/rule.changed_rows.tsv"
    changed.parent.mkdir(parents=True)
    columns = ("category_before", "category", "read_group", "read_name", "gene_id", "contig")
    columns += ("intron_start", "intron_end")
    rows = [
        ("parent_with_intron", "unclear", "", "left0", "Dmel_g", "chr1", "1105", "1600"),
        ("parent_with_intron", "unclear", "", "left0", "Dmel_g", "chr1", "1105", "1600"),
        ("parent_with_intron", "unclear", "", "left1", "Dmel_g", "chr1", "1105", "1600"),
        ("parent_with_intron", "unclear", "", "other", "Dmel_g", "chr1", "1101", "1600"),
        ("parent_with_intron", "unclear", "", "other", "Dmel_g", "chr2", "1105", "1600"),
    ]
    changed.write_text("".join("\t".join(row) + "\n" for row in (columns, *rows)))
    done = subprocess.run(["bash", "-c", text], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-3000:]
    (of_shared,) = table(work / "short/inspect.changed_rows.tsv")
    assert (of_shared["long_table_line"], of_shared["changed_rows"]) == ("9", "0")
    assert of_shared["rows_by_category_before_and_after"] == "."
    (of_joint,) = table(work / "short/joint.changed_rows.tsv")
    assert (of_joint["long_table_line"], of_joint["changed_rows"]) == ("7", "3")
    assert of_joint["changed_molecules"] == "2"
    assert of_joint["rows_by_category_before_and_after"] == "parent_with_intron>unclear:3"
    # step D in a job script of its own, with the shared setup and nothing of step C
    # (review agent: the script runs under ``set -u``)
    alone = tmp_path / "alone"
    alone.mkdir()
    only = "".join(f"{name}={value}\n" for name, value in settings.items())
    only += start + found["D"].replace("--lines 669", "--lines 7")
    done = subprocess.run(["bash", "-c", only], cwd=alone, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr[-3000:]
    assert table(alone / "short/joint.changed_rows.tsv") == [of_joint]
    shown = table(work / "long/inspect.transcript_records.tsv")
    assert len(shown) == len(table(work / "long/inspect.examples.tsv"))
