"""What run specification 007 quotes and calls is in the repository."""

import json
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
    assert [call[0] for call in calls] == ["rows", "support", "calls"]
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


def checks() -> list[str]:
    """The Python checks that the specification runs inline, in their order."""
    return re.findall(r"python - <<EOF\n(.*?)\nEOF\n", TEXT, flags=re.S)


def run_check(text: str, folder: Path, **values: str):
    for name, value in values.items():
        text = text.replace(f"${name}", value)
    assert "$" not in text, text
    return subprocess.run([sys.executable, "-c", text], cwd=folder, capture_output=True, text=True)


def test_step_b_stops_unless_every_table_has_the_rule_and_its_counts(tmp_path):
    check, _flags = checks()
    settings, assemblies = "k11_w3 k13_w5", "ref iso1 a4 a4old"
    report = REPORTS / "005"

    def summaries(**changed) -> None:
        (tmp_path / "rows").mkdir(exist_ok=True)
        for setting in settings.split():
            for name in assemblies.split():
                old = json.loads((report / f"rows/{setting}.{name}.summary.json").read_text())
                new = {
                    **old,
                    "short_exon": 22,
                    "short_terminal_exon": 20,
                    "junctions_set_aside": 892,
                    "junctions_set_aside_unknown": 0,
                }
                if (setting, name) == ("k13_w5", "a4old"):
                    new.update(changed)
                (tmp_path / f"rows/{setting}.{name}.summary.json").write_text(json.dumps(new))

    values = {"SETTINGS": settings, "ASSEMBLIES": assemblies, "REP5": str(report)}
    summaries()
    done = run_check(check, tmp_path, **values)
    assert done.returncode == 0, done.stderr
    assert done.stdout.count("same rows as run 005") == 8
    # one table of the eight with other counts, another rule, or other rows
    for changed, said in (
        (
            {"junctions_set_aside": 0, "junctions_set_aside_unknown": 7},
            "ARE NOT 892 WITH 0 UNKNOWN",
        ),
        ({"junctions_set_aside": 891}, "ARE NOT 892 WITH 0 UNKNOWN"),
        ({"junctions_set_aside_unknown": 1}, "ARE NOT 892 WITH 0 UNKNOWN"),
        ({"short_exon": 20}, "THE RULE IS NOT 22 AND 20"),
        ({"rows": 1}, "ROWS DIFFER FROM RUN 005"),
    ):
        summaries(**changed)
        done = run_check(check, tmp_path, **values)
        assert done.returncode == 1 and said in done.stdout, changed


def test_step_c_counts_with_the_flags_that_were_written(tmp_path):
    _summaries, check = checks()
    committed = (
        "# made by a test\n"
        "short_exon\tshort_terminal_exon\tset_aside_unknown\tset_aside_junctions\t"
        "set_aside_not_right\tcounted_not_right\n"
        "20\t20\t0\t1\t1\t2\n"
        "22\t20\t0\t2\t1\t1\n"
    )
    (tmp_path / "short_exon_rules").mkdir()
    (tmp_path / "short_exon_rules/k11_w3.ref.tsv").write_text(committed)
    for name in ("rows", "summary"):
        (tmp_path / name).mkdir()
    control = (
        "outcome\ttranscript_id\tjunction_index\n"
        "no_intron_at_gene\ta\t1\n"
        "no_row_at_gene\tb\t1\n"
        "exact_after_shift\tc\t1\n"
    )
    (tmp_path / "summary/k11_w3.ref.control.tsv").write_text(control)

    # four transcripts of one junction each, so both exons are terminal: short below 20
    lengths = {"a": (19, 300), "b": (20, 300), "c": (300, 5), "d": (21, 21)}

    def flags(*values: str, exons=lengths):
        lines = ["transcript_id\tjunction_index\tleft_exon_length\tright_exon_length\tset_aside"]
        for name, value in zip("abcd", values, strict=True):
            lines.append(f"{name}\t1\t{exons[name][0]}\t{exons[name][1]}\t{value}")
        (tmp_path / "rows/k11_w3.ref.per_junction.tsv").write_text("\n".join(lines) + "\n")
        return run_check(check, tmp_path, SETTINGS="k11_w3", B=str(tmp_path))

    done = flags("short_adjacent_exon", ".", "short_adjacent_exon", ".")
    assert done.returncode == 0, done.stderr
    assert "the flags that were written are the rule" in done.stdout
    assert "for their two exons: 0 []" in done.stdout
    # one junction more set aside, another one set aside with the same counts, a length
    # that is unknown, and nothing set aside
    for values in (
        ("short_adjacent_exon", ".", "short_adjacent_exon", "short_adjacent_exon"),
        (".", "short_adjacent_exon", "short_adjacent_exon", "."),
        ("short_adjacent_exon", ".", "short_adjacent_exon", "unknown"),
        (".", ".", ".", "."),
    ):
        done = flags(*values)
        assert done.returncode == 1 and "ARE NOT WHAT THE RULE COUNTS" in done.stdout, values
    assert "for their two exons: 2 [('a', '1'), ('c', '1')]" in done.stdout
    # an exon with a junction on both sides is short below 22: the second exon of e
    table = (
        "transcript_id\tjunction_index\tleft_exon_length\tright_exon_length\tset_aside\n"
        "e\t1\t300\t21\tshort_adjacent_exon\n"
        "e\t2\t21\t21\tshort_adjacent_exon\n"
        "e\t3\t21\t20\t.\n"
    )
    (tmp_path / "rows/k11_w3.ref.per_junction.tsv").write_text(table)
    (tmp_path / "summary/k11_w3.ref.control.tsv").write_text(control.splitlines()[0] + "\n")
    done = run_check(check, tmp_path, SETTINGS="k11_w3", B=str(tmp_path))
    assert "for their two exons: 1 [('e', '3')]" in done.stdout


def test_no_step_goes_on_to_the_panel_after_a_control_that_failed():
    lines = commands()
    first = next(number for number, line in enumerate(lines) if "bai_panel_match.py rows" in line)
    before = "\n".join(lines[:first])
    # the control line is compared inside a condition that ends the script
    assert "if ! cmp <(tail -n 1 control/$setting.ref.tsv)" in before
    assert before.count("exit 1") >= 2 and before.count("sys.exit(1 if wrong else 0)") == 2
    assert "go on" not in TEXT.split("### C.")[1].split("### D.")[0].replace("do not go on", "")
    # the genome evidence stage is not scored in this run
    assert "run006" not in "\n".join(lines)


def test_the_record_before_the_comparison_lists_every_table_that_is_compared():
    lines = commands()
    (listed,) = [line for line in lines if "logs/compared.sha256" in line]
    read = set()
    for line in lines:
        if "bai_panel_match.py" not in line or "sha256sum" in line:
            continue
        mode, *words = line.split("bai_panel_match.py", 1)[1].split()
        # the last word that is not an option or its value is the prefix of the output
        paths = [word.split("=")[-1] for word in words if not word.startswith("--")]
        prefix = next(word for word in paths if word.startswith("panel/"))
        read.update(word for word in paths if word != prefix)
    assert len(read) == 6 + 1 + 2 + 1, read
    for path in read:
        for setting in ("k11_w3", "k13_w5") if "$setting" in path else ("",):
            assert path.replace("$setting", setting) in listed.split(), path
