"""What run specification 007 quotes and calls is in the repository."""

import re
import subprocess
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/007-places-with-22-and-20-and-the-bai-panel.md"
REPORTS = REPO / "docs/dev/run-reports"
TRUTH = REPO / "docs/dev/truth-sets"
TEXT = SPEC.read_text()
FINAL = (
    "result-files/retrogenes/ncbi_dmel/A4xISO1_F1/long/ncbi_dmel.A4xISO1_F1.junctover10."
    "insertthresh10.totalsupport10.retrogenes.final.results.tsv"
)


def commands() -> list[str]:
    blocks = re.findall(r"```sh\n(.*?)```", TEXT, flags=re.S)
    return [line for block in blocks for line in block.replace("\\\n", " ").splitlines()]


def test_the_checksums_that_the_specification_quotes_are_those_of_the_reports():
    quoted = {
        "$R5/ann/fly/fly.junctions.tsv": (
            "005/left-on-cluster.tsv",
            "/scratch/rranallo-benavidez/retrodetector-work/run005/work/ann/fly/fly.junctions.tsv",
        ),
        "$R3/replay/ont_run001/ont_run001.junction_support.tsv": (
            "003/not-copied.tsv",
            "replay/ont_run001/ont_run001.junction_support.tsv",
        ),
        "$R3/legacy.junctions.tsv": ("003/not-copied.tsv", "legacy.junctions.tsv"),
    }
    for where, (table, name) in quoted.items():
        (line,) = [line for line in TEXT.splitlines() if line.startswith("| ") and where in line]
        (checksum,) = re.findall(r"`([0-9a-f]{64})`", line)
        rows = [row.split("\t") for row in (REPORTS / table).read_text().splitlines()]
        assert [row[3] for row in rows if row[0] == name] == [checksum], where
        assert f"{checksum}  " in TEXT
    # the final table of run 001 is in the repository, under the path that is given
    assert f"$REP1/{FINAL}" in TEXT and (REPORTS / "001" / FINAL).is_file()
    listed = dict(
        reversed(line.split("  ", 1))
        for line in (REPORTS / "001/result-files.sha256").read_text().splitlines()
    )
    assert TEXT.count(listed[FINAL]) == 2
    # the digest of the panel, as the script and the test of the curation have it
    digest = re.search(
        r'PANEL_DIGEST = "([0-9a-f]{64})"', (TRUTH / "bai_panel_match.py").read_text()
    )
    assert digest.group(1) in TEXT


def test_the_numbers_that_the_specification_quotes_from_the_short_exon_table():
    rows = (REPO / "docs/dev/benchmarks/short_exon_rules/k11_w3.ref.tsv").read_text().splitlines()
    header = next(row for row in rows if row.startswith("short_exon")).split("\t")
    by_rule = {
        tuple(row.split("\t")[:2]): dict(zip(header, row.split("\t"), strict=True))
        for row in rows[5:]
    }
    new, old = by_rule[("22", "20")], by_rule[("20", "20")]
    assert (new["set_aside_junctions"], new["counted_not_right"]) == ("892", "93")
    assert old["set_aside_junctions"] == "664"
    assert "**892**" in TEXT and "against 664 in run 005" in TEXT and "228 more junctions" in TEXT
    assert "892 junctions set aside and 93 of the others not right" in TEXT
    # the script is given the rule in the form it takes
    shown = subprocess.run(
        [sys.executable, str(REPO / "docs/dev/benchmarks/short_exon_rules.py"), "--help"],
        capture_output=True,
        text=True,
    ).stdout
    assert "--rule" in shown and "--out" in shown


def test_the_scripts_and_options_of_the_specification_exist():
    lines = commands()
    for name in ("assembly_junctions.py", "locus_alleles.py", "bai_panel_match.py"):
        assert (TRUTH / name).is_file() and any(f"$T/{name}" in line for line in lines), name
    for name in ("junction_table_summary.py", "compare_places.py"):
        assert (REPO / "docs/dev/run-specs/004" / name).is_file()
        assert any(f"$S4/{name}" in line for line in lines), name
    # every comparison with the panel names a mode of the script, with options it has
    calls = [
        line.split("bai_panel_match.py", 1)[1].split()
        for line in lines
        if "bai_panel_match.py" in line and "sha256sum" not in line
    ]
    assert [call[0] for call in calls] == ["rows", "support", "support", "calls"]
    for call in calls:
        shown = subprocess.run(
            [sys.executable, str(TRUTH / "bai_panel_match.py"), call[0], "--help"],
            capture_output=True,
            text=True,
        ).stdout
        for option in (word for word in call if word.startswith("--")):
            assert option in shown, option
    # no option for short exons is given, so the defaults of the script are the rule
    assert not any("--short" in line for line in lines)
    # the options of the two other scripts
    for script, mode in (("locus_alleles.py", "places"), ("locus_alleles.py", "compare")):
        shown = subprocess.run(
            [sys.executable, str(TRUTH / script), mode, "--help"], capture_output=True, text=True
        ).stdout
        used = {
            option
            for line in lines
            if f"{script} {mode}" in line
            for option in re.findall(r"(--[a-z-]+)", line.split(f"{script} {mode}", 1)[1])
        }
        assert used and all(option in shown for option in used), (mode, used)


def test_the_rule_document_names_what_the_script_does():
    rule = (TRUTH / "bai-panel-matching.md").read_text()
    script = (TRUTH / "bai_panel_match.py").read_text()
    assert "TOLERANCE = 10" in script and "10 bases or less" in rule
    # every result that the script can write is explained in the rule
    for name in re.findall(r'result = "([a-z_]+)"', script):
        assert f"`{name}`" in rule, name
    for name in re.findall(r'found = "([a-z_]+)"', script):
        assert f"`{name}`" in rule, name
