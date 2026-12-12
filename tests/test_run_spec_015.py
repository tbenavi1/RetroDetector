"""Run specification 015: what its markdown names, the numbers that it takes from the
tables of runs 012 and 013, the script that checks the new tables, and its steps as
written."""

import csv
import hashlib
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
import short_read_stage as stage
import test_aligned_at_junction as aligned

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/015-one-stretch-without-a-gap-at-the-junction.md"
FOLDER = REPO / "docs/dev/run-specs/015"
CHECK = FOLDER / "same_as_run_012.py"
REPORTS = REPO / "docs/dev/run-reports"
K = ("1", "3", "4", "5", "6", "8", "10")
NOMINATED, HELD = "aligned_5_and_boundary_aligned", "aligned_5_and_junction_held"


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


def check(*arguments) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(CHECK), *map(str, arguments)], capture_output=True, text=True
    )


def reads():
    """Twelve reads that hold the junction of g, eleven with a gap beside it, three with
    an insertion at it, two crossed, and ten at the junction of k with a gap beside."""
    found = [aligned.a_read(f"held{n}", "200M") for n in range(12)]
    found += [aligned.a_read(f"beside{n}", "97M2I103M") for n in range(11)]
    found += [aligned.a_read(f"inserted{n}", "100M4I96M") for n in range(3)]
    found += [aligned.a_read(f"crossed{n}", "99M2D99M") for n in range(2)]
    found += [aligned.a_read(f"other{n}", "62M3D55M", "t3") for n in range(10)]
    return found


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    found = blocks()
    assert sorted(found) == ["A", "B", "C", "D", "E", "start"]
    assert set(re.findall(r"\$S/(\w+\.\w+)", text)) == {
        "same_as_run_012.py",
        "introns_of_part_s.tsv",
    }
    for name in ("same_as_run_012.py", "introns_of_part_s.tsv"):
        assert (FOLDER / name).exists()
    assert set(re.findall(r"\$B/(\w+\.\w+)", text)) == {"aligned_at_junction.py"}
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path == "docs/dev/run-reports/015/", path
    for number in ("9", "10", "12", "13"):
        assert f"REP{number}=$C/docs/dev/run-reports/{int(number):03d}\n" in found["start"]
        for path in set(re.findall(rf"\$REP{number}/([\w./]+)", text)):
            # a prefix of tables, as --before takes it, or a file
            there = REPORTS / f"{int(number):03d}" / path
            assert there.exists() or Path(f"{there}.conditions.tsv").exists(), path
    assert "DRAW=$C/docs/dev/run-specs/014/draw.tsv\n" in found["start"]
    assert f'K="{" ".join(K)}"\n' in found["start"]
    for step in "BDE":
        assert "--gapless $K" in found[step] and "--aligned" not in found[step], step
        assert found[step].count("same_as_run_012.py --now") == (2 if step == "E" else 1)
    last = "--now short/aligned.run013 --gapless-as short/aligned --gapless $K\n"
    assert found["E"].endswith(last)
    assert "|| true" not in text.split("## Steps")[1].replace("Put no `|| true` behind it", "")
    assert "--gap-introns $DRAW" in found["B"]
    # every check is told the K that were planned, and the list of introns of its step
    for step, listed in (("B", "$DRAW"), ("D", "$S/introns_of_part_s.tsv"), ("E", "$S/introns_")):
        (first, *more) = found[step].replace("\\\n", " ").split("same_as_run_012.py --now")[1:]
        assert "--gapless $K" in first and f"--listed {listed}" in first, step
        assert all("--gapless $K" in command for command in more), step
        assert found[step].count(f"--gap-introns {listed}") == 1, step
    assert found["D"].count("$S/introns_of_part_s.tsv") == found["E"].count("_part_s.tsv") == 2
    commands = "".join(found.values()).replace("\\\n", " ")
    options = set(re.findall(r"(--[a-z][a-z0-9-]+)", commands))
    assert options == {
        "--evidence",
        "--out",
        "--records",
        "--rows",
        "--introns",
        "--junction-support",
        "--gapless",
        "--gap-introns",
        "--now",
        "--before",
        "--gapless-as",
        "--listed",
    }
    sources = aligned.SCRIPT.read_text() + CHECK.read_text()
    for option in options:
        assert f'"{option}"' in sources, option
    # the files on scratch, by the manifests that the specification names
    for report, path, lines in (
        ("006", "run006/work/evidence/ont_run001/ont_run001.junction_evidence.tsv", 673273),
        ("009", "run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv", 673273),
        ("010", "run010/work/bam/transcripts.bam", None),
        ("010", "run010/work/evidence/iso1/iso1.junction_evidence.tsv", 100270),
        ("010", "run010/work/genome/iso1/iso1.genome_evidence.tsv", 100270),
        ("013", "run013/work/genome/iso1/iso1.genome_evidence.tsv", 100270),
    ):
        (line,) = [
            line
            for line in (REPORTS / report / "left-on-cluster.tsv").read_text().splitlines()
            if f"/{path}\t" in line
        ]
        assert path in text or path.split("/work/")[1] in text, path
        if lines:
            assert int(line.split("\t")[2]) == lines and f"{lines:,} lines" in text, path
        if report == "013":
            assert f"`{line.split(chr(9))[3]}`" in text
    # the records tables of run 012, whose first fourteen columns the new ones must be
    left = {
        row["path"].rsplit("/work/", 1)[1]: row["sha256"]
        for row in table(REPORTS / "012/left-on-cluster.tsv")
    }
    # the job ends by itself when the first fourteen columns are not those of run 012
    for step, name, variable in (
        ("A", "long/records.tsv", "RECORDS_L_SUM"),
        ("C", "short/records.tsv", "RECORDS_S_SUM"),
    ):
        check_line = f'test "$(cut -f1-14 {name} | sha256sum | cut -c1-64)" = ${variable}\n'
        assert found[step].endswith(check_line)
        assert f"{variable}={left[name]}\n" in found["start"]
    assert "set -euo pipefail\n" in found["start"]
    module = aligned.load()
    assert len(module.RECORD_COLUMNS) == 14 and len(module.RUN_COLUMNS) == 6
    again = {
        row["path"].rsplit("/work/", 1)[1]: row["sha256"]
        for row in table(REPORTS / "013/left-on-cluster.tsv")
    }
    assert again["short/records.tsv"] == left["short/records.tsv"]


def test_the_numbers_that_the_specification_gives_beforehand():
    text = SPEC.read_text()

    def lines(report: str, part: str) -> dict[str, dict[str, str]]:
        path = REPORTS / report / part / "aligned.conditions.tsv"
        return {row["condition"]: row for row in table(path)}

    def left(row) -> tuple[str, str, str]:
        return (
            f"{int(row['introns_called_left']):,}",
            f"{int(row['genes_called_left']):,}",
            f"{int(row['molecule_introns_left']):,}",
        )

    long_ = lines("012", "long")
    assert len(long_) == 11
    assert {row["rows"] for row in long_.values()} == {"673272"}
    assert left(long_["as_now"]) == ("351", "219", "62,217")
    assert "`as_now` calls 351 introns of 219 genes" in text
    assert left(long_[NOMINATED]) == ("308", "200", "52,144")
    assert "leaves 308 introns of 200 genes and 52,144 of 62,217 molecules at an intron" in text
    assert left(long_[HELD]) == ("299", "194", "50,633")
    assert "`aligned_5_and_junction_held` leaves 299 of 194 and 50,633" in text
    assert left(long_["junction_held"]) == ("307", "200", "52,783")
    assert "(307 introns, 200 genes, and 52,783 molecules)" in text
    assert "all 673,272 rows, and its molecules that count are the 62,217" in text
    short = lines("012", "short")
    assert {row["rows"] for row in short.values()} == {"100269"}
    assert left(short["as_now"]) == ("184", "134", "54,425")
    assert left(short[NOMINATED]) == ("173", "131", "49,856")
    assert left(short[HELD]) == ("168", "128", "49,001")
    assert left(short["junction_held"]) == ("173", "130", "50,127")
    said = "`as_now` calls 184 introns of 134 genes, `aligned_5_and_boundary_aligned` leaves "
    said += "173 of 131 and 49,856 of 54,425 molecules, `aligned_5_and_junction_held` leaves "
    said += "168 of 128 and 49,001, and `gapless_1` is `junction_held` (173 of 130 and 50,127)"
    assert said in text and "The breakdown has all 100,269 rows." in text
    # on the rows of run 013: more molecules count now, and the two conditions are as
    # they were
    after = lines("013", "short")
    assert left(after["as_now"]) == ("184", "134", "54,447")
    assert int(after["as_now"]["molecule_introns"]) - int(short["as_now"]["molecule_introns"]) == 22
    assert "with 54,447 molecules at an intron, which is 22 more than in step D" in text
    for name in (NOMINATED, HELD):
        assert left(after[name]) == left(short[name])
    assert "49,856, 173, and 131 under `aligned_5_and_boundary_aligned`" in text
    assert "49,001, 168, and 128 under `aligned_5_and_junction_held`" in text
    assert not (REPORTS / "013/short/aligned.introns.tsv").exists()
    # the prediction of the review agent for steps D and E rests on this
    assert short["junction_held"]["counting_rows_left"] == "83798"
    assert after["junction_held"]["counting_rows_left"] == "83798"
    assert "Runs 012 and 013 both have 83,798 rows that count and pass `junction_held`" in text
    assert "lose 22 more molecules in step E" in text
    assert "The report of run 013 has no intron table of the comparison" in text
    # the lines that the breakdown by intron must have: nine classes for each listed intron
    classes = aligned.load().BREAKDOWN
    assert len(classes) == 9
    draw = table(REPO / "docs/dev/run-specs/014/draw.tsv")
    assert len(draw) * len(classes) == 135 and "on 135 lines" in text
    assert len(table(FOLDER / "introns_of_part_s.tsv")) * len(classes) == 36
    assert "each with the nine classes once, on 36 lines" in text
    # of the benchmark that the purpose names
    assert "calls 1 of 160 there" in text
    readme = (REPO / "docs/dev/benchmarks/direct_support/README.md").read_text()
    assert "| 0.2% changed | 4 or 8 bases off | 160 of 160 | 160 | 82 | 27 | 1 |" in readme


def test_the_introns_of_part_s_are_lines_of_the_draw():
    draw = (REPO / "docs/dev/run-specs/014/draw.tsv").read_text().splitlines()
    listed = (FOLDER / "introns_of_part_s.tsv").read_text().splitlines()
    assert listed[0] == draw[0]
    wanted = {"842", "480", "533", "669"}
    assert listed[1:] == [line for line in draw[1:] if line.split("\t")[2] in wanted]
    rows = table(FOLDER / "introns_of_part_s.tsv")
    assert {row["long_table_line"] for row in rows} == wanted
    # the three of step C of run 014 and the joint intron of its step D, each with rows
    # on the pairs
    assert sum(row["short_line_if_shared_boundary_loss"] != "." for row in rows) == 3
    short = {
        (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        for row in table(REPORTS / "012/short/aligned.introns.tsv")
    }
    for row in rows:
        key = (f"Dmel_{row['gene_id']}", row["contig"], row["intron_start"], row["intron_end"])
        assert key in short, row["gene_id"]
    # and every intron of the draw has rows on the long reads
    long_ = {
        (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        for row in table(REPORTS / "012/long/aligned.introns.tsv")
    }
    for row in table(REPO / "docs/dev/run-specs/014/draw.tsv"):
        assert (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"]) in long_


def test_the_specification_keeps_off_the_held_out_reads_and_chooses_nothing():
    text = SPEC.read_text()
    for said in (
        "touches none of them",
        "It reads no file of run 008",
        "**Look no gene up:**",
        "nobody opens `docs/dev/truth-sets/bai-panel-curation/`",
        "It aligns nothing",
        "**This run measures no accuracy, changes no call, and chooses nothing.**",
        "**The condition for Tan et al. is not chosen from this run alone:**",
        "Choose no setting from what a table of this run shows",
        "No table that goes into the report has a read name",
        "Name no form as the copied one",
        "Do not look them up",
        "are not compared with each other",
        # one row of one mate, as the review agent set it
        "when **one row** of it passes the whole condition",
        "**Step E, on the rows of run 013, is the main result for the pairs.**",
        "**Its column `molecules_with_such_a_row` does not add up:**",
        "**the molecules by class, from `aligned.intron_breakdown.tsv`.**",
        "**A molecule that is `left_out` did not lose support under a rule: it has none now.**",
        "**The third command checks a prediction, which is inferred and not known**",
        "**The third command stays a command that fails**",
        "Put no `|| true` behind it",
        "**Call the difference between steps D and E unresolved until it is explained,**",
        "write `D/E comparison unavailable` in the report, with the reason",
        "In any other case a missing table of step D is an error, and the job ends on it.",
        "**The tables are whole**",
        "the two steps have two baselines",
        "The condition of run 012 to set beside `gapless_5` is `aligned_5_and_junction_held`",
        "The flanks of one mate and the boundary bases of the other do not add up",
        "**A row whose category does not count (`counts` is `no`) supplies nothing:**",
    ):
        assert said in text, said
    deliverables = text.split("## Deliverables")[1]
    assert "records.tsv" in deliverables.split("3. `files.sha256`")[1]
    assert "records.tsv" not in deliverables.split("3. `files.sha256`")[0]


def test_the_check_holds_on_tables_of_one_run_and_stops_on_others(tmp_path):
    listed = tmp_path / "listed.tsv"
    listed.write_text("gene_id\tcontig\tintron_start\tintron_end\ng\tchr1\t1101\t1600\n")
    more = ("--gapless", *K, "--gap-introns", listed)
    _made, _records, _introns, _conditions, before = aligned.both_steps(tmp_path / "old", reads())
    made, _records, introns, conditions, now = aligned.both_steps(tmp_path / "new", reads(), *more)
    assert conditions["gapless_5"]["introns_called_left"] == "1"
    done = check("--now", now, "--before", before)
    assert done.returncode == 0, done.stderr
    said = done.stdout.splitlines()
    assert len(said) == 11 and all(line.startswith("holds: ") for line in said)
    assert "the 11 conditions of" in said[0] and "the 2 introns of" in said[1]
    assert "byte for byte" in said[2]
    assert said[3] == "holds: the line of gapless_1 is that of junction_held"
    assert "gapless_5 leaves no more than aligned_5_and_junction_held" in said[5]
    assert "the table of genes has the introns and the genes of all 18 conditions" in said[7]
    assert "at each of the 2 introns a longer stretch leaves no more molecules" in said[8]
    assert "no run ends at a clip" in said[9]
    last = "holds: each of the 1 listed introns has the 9 classes once, on 9 lines, and they "
    assert said[10] == last + "add up to its molecules"
    # without an earlier run, the new tables against themselves
    done = check("--now", now)
    assert done.returncode == 0 and len(done.stdout.splitlines()) == 8
    # an earlier report without an intron table
    Path(f"{before}.introns.tsv").rename(tmp_path / "kept.tsv")
    done = check("--now", now, "--before", before)
    assert done.returncode == 0 and "not compared: " in done.stdout
    assert "has no intron table" in done.stdout
    (tmp_path / "kept.tsv").rename(f"{before}.introns.tsv")
    # tables without the gapless conditions, and with them and no listed introns
    done = check("--now", before)
    assert done.returncode != 0 and "has no gapless conditions" in done.stderr
    *_rest, bare = aligned.both_steps(tmp_path / "bare", reads(), "--gapless", *K)
    done = check("--now", bare)
    assert done.returncode == 0 and "has no listed introns" in done.stdout.splitlines()[-1]

    def changed(prefix, suffix: str, old: str, new: str, expected: str) -> None:
        path = Path(f"{prefix}.{suffix}")
        text = path.read_text()
        assert text.count(old) >= 1, (suffix, old)
        path.write_text(text.replace(old, new, 1))
        done = check("--now", now, "--before", before)
        assert done.returncode != 0 and "does not hold: " in done.stderr, expected
        assert expected in done.stderr, done.stderr
        path.write_text(text)

    line = "\t".join(conditions[HELD][name] for name in conditions[HELD])
    assert line.startswith(f"{HELD}\t38\t33\t")
    # another number in the earlier run, in the new one, and in each of the other tables
    changed(before, "conditions.tsv", f"{HELD}\t38\t33\t", f"{HELD}\t38\t34\t", "rows_left is 33")
    changed(before, "introns.tsv", "\tyes\t", "\tno\t", "line 2 of the intron tables")
    changed(before, "kinds.tsv", "\t", "\t ", "kinds.tsv is not")
    changed(now, "conditions.tsv", "gapless_1\t38\t33\t", "gapless_1\t38\t32\t", "gapless_1 and")
    changed(now, "conditions.tsv", "gapless_6\t38\t12\t", "gapless_6\t38\t13\t", "leaves more than")
    changed(now, "breakdown.tsv", "gap_beside\t21\t", "gap_beside\t20\t", "rows of the breakdown")
    changed(now, "breakdown.tsv", "gapless\t12\t12\t12", "gapless\t12\t12\t11", "gapless molecules")
    changed(now, "genes.tsv", "k\t1\t1\t", "k\t1\t0\t", "in the table of genes")
    # what the review agent changed in a copy, and saw pass: the support of one rule at
    # one intron, and the molecules of one line of rows by gap
    of_k = introns[("k", "chr3", "2001", "2400")]
    names = list(of_k)
    column = names.index("supporting_gapless_5")
    fields = [of_k[name] for name in names]
    assert fields[column] == "0"
    raised = [*fields[:column], "3", *fields[column + 1 :]]
    said = "a longer stretch leaves more molecules"
    changed(now, "introns.tsv", "\t".join(fields), "\t".join(raised), said)
    fields = [introns[aligned.G][name] for name in names]
    assert fields[column : column + 4] == ["12"] * 4
    # one molecule fewer under every stretch of five or more, so that the order holds
    lowered = [*fields[:column], *["11"] * 4, *fields[column + 4 :]]
    said = "molecules, that count, and gapless by class"
    changed(now, "introns.tsv", "\t".join(fields), "\t".join(lowered), said)
    changed(now, "intron_breakdown.tsv", "\tcrossed\t2\n", "\tcrossed\t3\n", said)
    changed(now, "intron_gaps.tsv", "\t2\t2\n", "\t2\t3\n", "more molecules than rows")
    changed(now, "gaps.tsv", "\tI\t2\t3\t.\t11\n", "\tI\t2\t3\t.\t10\n", "in the table of gaps")
    changed(now, "gaps.tsv", "left\tI\t2\t", "left\tS\t.\t", "ends with S, within the window")
    assert check("--now", now, "--before", before).returncode == 0
    # two runs of the same records: what the gapless conditions leave is the same
    done = check("--now", now, "--gapless-as", bare)
    assert done.returncode == 0 and "loses 0 more molecules" in done.stdout
    assert len(done.stdout.splitlines()) == 1
    path = Path(f"{bare}.conditions.tsv")
    text = path.read_text()
    names = text.splitlines()[0].split("\t")
    (line,) = [line for line in text.splitlines() if line.startswith("gapless_3\t")]

    def with_one_more(column: str) -> str:
        fields = line.split("\t")
        fields[names.index(column)] = str(int(fields[names.index(column)]) + 1)
        return text.replace(line, "\t".join(fields))

    path.write_text(with_one_more("molecule_introns_lost"))
    done = check("--now", now, "--gapless-as", bare)
    assert done.returncode != 0 and "more molecules lost than in" in done.stderr
    path.write_text(with_one_more("counting_rows_left"))
    done = check("--now", now, "--gapless-as", bare)
    assert done.returncode != 0 and "gapless_3: counting_rows_left is" in done.stderr
    assert made["rows"].exists()


def test_the_check_stops_on_a_table_that_is_not_whole(tmp_path):
    """What the review agent took out of a copy and saw pass (12 December 2026): a whole
    intron of the breakdown by intron, all of its lines but the header, and one K of one
    of the two runs that are compared."""
    listed = tmp_path / "listed.tsv"
    head = "gene_id\tcontig\tintron_start\tintron_end\n"
    listed.write_text(head + "g\tchr1\t1101\t1600\nk\tchr3\t2001\t2400\n")
    more = ("--gapless", *K, "--gap-introns", listed)
    *_rest, now = aligned.both_steps(tmp_path / "new", reads(), *more)
    *_rest, other = aligned.both_steps(tmp_path / "other", reads(), "--gapless", *K)
    planned = ("--gapless", *K)
    assert CHECK.read_text().count('CLASSES += ("inserted_at_boundary"') == 1
    module = aligned.load()
    classes = module.BREAKDOWN
    for name in classes:
        assert f'"{name}"' in CHECK.read_text()
    done = check("--now", now, *planned, "--listed", listed)
    assert done.returncode == 0, done.stderr
    last = "holds: each of the 2 listed introns has the 9 classes once, on 18 lines, and they "
    assert done.stdout.splitlines()[-1] == last + "add up to its molecules"
    # without --listed the list is the one that the summary of the run names
    assert check("--now", now, *planned).stdout == done.stdout

    def stops(suffix: str, change, expected: str, *arguments) -> None:
        path = Path(f"{now}.{suffix}")
        text = path.read_text()
        new = change(text.splitlines(True))
        assert new != text.splitlines(True), suffix
        path.write_text("".join(new))
        done = check("--now", now, *(arguments or (*planned, "--listed", listed)))
        assert done.returncode != 0 and "does not hold: " in done.stderr, (expected, done.stdout)
        assert expected in done.stderr, done.stderr
        path.write_text(text)

    of_k = "k\tchr3\t2001\t2400\t"
    lines = Path(f"{now}.intron_breakdown.tsv").read_text().splitlines(True)
    assert len(lines) == 1 + 2 * len(classes)
    assert [line.split("\t")[4] for line in lines[1:10]] == list(classes)
    # one whole intron gone, and the header alone
    said = "intron_breakdown.tsv does not have k chr3 2001 2400 of"
    stops("intron_breakdown.tsv", lambda old: [line for line in old if of_k not in line], said)
    said = "intron_breakdown.tsv does not have g chr1 1101 1600 of"
    stops("intron_breakdown.tsv", lambda old: old[:1], said)
    stops("intron_breakdown.tsv", lambda old: old[:1], f"{listed}, nor 1 more")
    # and a run that was given no list has no such table
    done = check("--now", other, *planned, "--listed", listed)
    assert done.returncode != 0 and "intron_breakdown.tsv is not there" in done.stderr
    # a class gone that no molecule of the intron has, a class twice, and an intron more
    (empty,) = [line for line in lines if line.startswith(of_k) and "\tno_boundary_base\t" in line]
    assert empty.endswith("\t0\n")
    said = "k chr3 2001 2400 does not have each of the 9 classes once"
    stops("intron_breakdown.tsv", lambda old: [line for line in old if line != empty], said)
    stops("intron_breakdown.tsv", lambda old: [*old, empty], said)
    stops(
        "intron_breakdown.tsv",
        lambda old: [*old, *(line.replace("2001", "2002") for line in old if of_k in line)],
        "has k chr3 2002 2400, which",
    )
    said = "intron_gaps.tsv does not have k chr3 2001 2400 of"
    stops("intron_gaps.tsv", lambda old: [line for line in old if of_k not in line], said)
    # the breakdown of all rows without one of its classes
    said = "breakdown.tsv does not have each of the 9 classes once"
    stops("breakdown.tsv", lambda old: [x for x in old if not x.startswith("no_boundary")], said)
    # a list with an intron that the run was not given, and no list where the summary says
    longer = tmp_path / "longer.tsv"
    longer.write_text(listed.read_text() + "g\tchr1\t1\t2\n")
    done = check("--now", now, *planned, "--listed", longer)
    assert done.returncode != 0 and "does not have g chr1 1 2 of" in done.stderr
    listed.rename(tmp_path / "moved.tsv")
    done = check("--now", now, *planned)
    assert done.returncode != 0 and "is not there: give it with --listed" in done.stderr
    assert check("--now", now, *planned, "--listed", tmp_path / "moved.tsv").returncode == 0
    (tmp_path / "moved.tsv").rename(listed)
    # a genome with a prefix on its genes, which the list does not have
    with_prefix = tmp_path / "prefix.tsv"
    with_prefix.write_text(head + "G_g\tchr1\t1101\t1600\nG_k\tchr3\t2001\t2400\n")
    done = check("--now", now, *planned, "--listed", with_prefix)
    assert done.returncode != 0 and "does not have G_g chr1 1101 1600" in done.stderr
    done = check("--now", now, *planned, "--listed", with_prefix, "--gene-prefix", "G_")
    assert done.returncode == 0, done.stderr
    # the K: other values planned than the tables have, and a line of one K gone
    done = check("--now", now, "--gapless", "1", "3", "5", "--listed", listed)
    assert done.returncode != 0 and "and those planned are [1, 3, 5]" in done.stderr

    def without_ten(old: list[str]) -> list[str]:
        return [line for line in old if not line.startswith("gapless_10\t")]

    said = "the K that were planned are 1, 3, 4, 5, 6, 8, 10"
    stops("conditions.tsv", without_ten, said)
    stops("conditions.tsv", without_ten, "of its summary", "--listed", listed)
    stops("conditions.tsv", lambda old: [*old, old[-1]], "a condition on more than one line")
    # two runs: six K in one and seven in the other, in either direction
    compare = ("--gapless-as", other)
    assert check("--now", now, *compare, *planned).returncode == 0
    stops("conditions.tsv", without_ten, "do not have the same gapless conditions", *compare)
    stops("conditions.tsv", without_ten, said, *compare, *planned)
    path = Path(f"{other}.conditions.tsv")
    text = path.read_text()
    path.write_text("".join(without_ten(text.splitlines(True))))
    done = check("--now", now, *compare)
    assert done.returncode != 0 and "do not have the same gapless conditions" in done.stderr
    done = check("--now", now, *compare, *planned)
    assert done.returncode != 0 and said in done.stderr
    # both without it are the same six, and not the seven that were planned
    stops("conditions.tsv", without_ten, said, *compare, *planned)
    path.write_text(text)
    # a run that is not there
    done = check("--now", now, "--gapless-as", tmp_path / "nowhere/aligned", *planned)
    assert done.returncode != 0 and "is not there, and both runs have to be finished" in done.stderr
    assert check("--now", now, *compare, *planned).returncode == 0


@pytest.mark.skipif(bool(stage.missing_tools()), reason="needs bwa and samtools on the PATH")
def test_the_steps_run_as_written(tmp_path):
    """On made-up reads, with both parts on the same files."""
    checkout = tmp_path / "checkout"
    for folder in ("docs/dev/run-specs/014", "docs/dev/run-specs/015", "docs/dev/benchmarks"):
        (checkout / folder).mkdir(parents=True)
    (checkout / "src").symlink_to(REPO / "src")
    shutil.copy(aligned.SCRIPT, checkout / "docs/dev/benchmarks")
    shutil.copy(CHECK, checkout / "docs/dev/run-specs/015")
    listed = "gene_id\tcontig\tintron_start\tintron_end\ng\tchr1\t1101\t1600\n"
    (checkout / "docs/dev/run-specs/014/draw.tsv").write_text(listed + "k\tchr3\t2001\t2400\n")
    (checkout / "docs/dev/run-specs/015/introns_of_part_s.tsv").write_text(listed)
    # the runs before: the tables of the two stages, and the comparison without --gapless
    made, _records, _introns, _conditions, before = aligned.both_steps(tmp_path / "run", reads())
    bam = tmp_path / "transcripts.bam"
    header = "".join(f"@SQ\tSN:{name}\tLN:400\n" for name in ("t1", "t2", "t3"))
    records = "".join(line for line in made["sam"].read_text().splitlines(True) if line[0] != "@")
    subprocess.run(
        ["samtools", "view", "-b", "-o", str(bam), "-"],
        input=header + records,
        text=True,
        check=True,
    )
    reports = checkout / "docs/dev/run-reports"
    w10 = tmp_path / "w10"
    for folder in (
        reports / "009/genome/cli.w10",
        reports / "010/genome/iso1",
        reports / "013/genome/iso1",
        reports / "012/long",
        reports / "012/short",
        reports / "013/short",
        w10 / "bam",
        w10 / "evidence/iso1",
        w10 / "genome/iso1",
    ):
        folder.mkdir(parents=True)
    for name in ("introns", "junction_support"):
        ending = made[name].name.split(".", 1)[1]
        shutil.copy(made[name], reports / f"009/genome/cli.w10/cli.w10.{ending}")
        for report in ("010", "013"):
            shutil.copy(made[name], reports / f"{report}/genome/iso1/iso1.{ending}")
    for ending in ("conditions.tsv", "introns.tsv", "kinds.tsv", "summary.json"):
        for part in ("012/long", "012/short", "013/short"):
            if (part, ending) != ("013/short", "introns.tsv"):
                shutil.copy(f"{before}.{ending}", reports / part / f"aligned.{ending}")
    shutil.copy(bam, w10 / "bam/transcripts.bam")
    shutil.copy(made["evidence"], w10 / "evidence/iso1/iso1.junction_evidence.tsv")
    shutil.copy(made["rows"], w10 / "genome/iso1/iso1.genome_evidence.tsv")
    settings = {
        "C": checkout,
        "TX_BAM": bam,
        "E": made["evidence"],
        "ROWS": made["rows"],
        "W10": w10,
        "ROWS13": made["rows"],
    }
    found = blocks()
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    work = tmp_path / "work"
    work.mkdir()
    # with the checksums of run 012, the made-up records end the job before step B
    done = subprocess.run(
        ["bash", "-c", text + found["start"] + found["A"] + found["B"]],
        cwd=work,
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and not (work / "long/aligned.conditions.tsv").exists()
    old = (tmp_path / "run/records.tsv").read_text()
    first = "".join("\t".join(line.split("\t")[:14]) + "\n" for line in old.splitlines())
    digest = hashlib.sha256(first.encode()).hexdigest()
    start = re.sub(r"(RECORDS_[LS]_SUM)=\w{64}", rf"\1={digest}", found["start"])
    assert start.count(digest) == 2
    done = subprocess.run(
        ["bash", "-c", text + start + "".join(found[step] for step in "ABCDE")],
        cwd=work,
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr[-3000:]
    # the first fourteen columns of the new records are the records of before
    old = old.splitlines()
    for part in ("long", "short"):
        new = (work / part / "records.tsv").read_text().splitlines()
        assert [line.split("\t")[:14] for line in new] == [line.split("\t")[:14] for line in old]
        assert len(new[0].split("\t")) == 20
    assert done.stdout.count("holds: ") == 11 + 11 + 10 + 1
    assert done.stdout.count("not compared: ") == 1
    assert "loses 0 more molecules, as many as count now more" in done.stdout
    endings = ("conditions", "breakdown", "gaps", "intron_breakdown", "intron_gaps", "genes")
    endings += ("kinds", "introns")
    for out in ("long/aligned", "short/aligned", "short/aligned.run013"):
        for ending in (*endings, "junctions"):
            assert len(table(work / f"{out}.{ending}.tsv")) > 0, (out, ending)
        names = [row["condition"] for row in table(work / f"{out}.conditions.tsv")]
        assert names[:11] == list(aligned.CONDITIONS)
        assert names[11:] == [f"gapless_{flank}" for flank in K]
    # part L lists the two introns of the made-up draw, and part S the one
    assert {row["gene_id"] for row in table(work / "long/aligned.intron_gaps.tsv")} == {"g", "k"}
    assert {row["gene_id"] for row in table(work / "short/aligned.intron_gaps.tsv")} == {"g"}
    # each step in a job script of its own, with the shared setup
    alone = tmp_path / "alone"
    alone.mkdir()
    left_out = shutil.ignore_patterns("aligned.run013*")
    shutil.copytree(work / "short", alone / "short", ignore=left_out)
    done = subprocess.run(
        ["bash", "-c", text + start + found["E"]],
        cwd=alone,
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr[-3000:]
    # without the tables of step D the third command ends the job, after the tables of
    # step E and the lines of its own checks
    for path in (alone / "short").glob("aligned.*"):
        path.unlink()
    done = subprocess.run(
        ["bash", "-c", text + start + found["E"]],
        cwd=alone,
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "short/aligned.conditions.tsv is not there" in done.stderr
    assert done.stdout.count("holds: ") == 10 and done.stdout.count("not compared: ") == 1
    for ending in (*endings, "junctions"):
        assert len(table(alone / f"short/aligned.run013.{ending}.tsv")) > 0, ending
