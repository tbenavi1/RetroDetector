"""Run specification 016: what its markdown names, the numbers that it takes from the
tables of run 015, the script that checks the new tables, and its steps as written."""

import csv
import json
import re
import shutil
import subprocess
import sys
from pathlib import Path

import test_aligned_at_junction as aligned

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/016-the-molecules-that-a-flank-takes-away.md"
FOLDER = REPO / "docs/dev/run-specs/016"
CHECK = FOLDER / "lost_adds_up.py"
REPORTS = REPO / "docs/dev/run-reports"
K = ("1", "3", "4", "5", "6", "8", "10")
NOMINATED = "aligned_5_and_boundary_aligned"
PAIRS = ("gapless_1:gapless_3", "gapless_1:gapless_5", f"{NOMINATED}:gapless_5")
WHERE = ("gene_id", "contig", "intron_start", "intron_end")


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


def table(path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def check(*arguments) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(CHECK), *map(str, arguments)], capture_output=True, text=True
    )


def test_the_specification_names_what_exists():
    text = SPEC.read_text()
    found = blocks()
    assert sorted(found) == ["A", "B", "start"]
    assert set(re.findall(r"\$S/(\w+\.\w+)", text)) == {"lost_adds_up.py"} and CHECK.exists()
    assert set(re.findall(r"\$B/(\w+\.\w+)", text)) == {"aligned_at_junction.py"}
    for path in re.findall(r"`(docs/dev/[^`\s]+)`", text):
        assert (REPO / path).exists() or path == "docs/dev/run-reports/016/", path
    for number in ("9", "13", "15"):
        assert f"REP{number}=$C/docs/dev/run-reports/{int(number):03d}\n" in found["start"]
        for path in set(re.findall(rf"\$REP{number}/([\w./]+)", text)):
            there = REPORTS / f"{int(number):03d}" / path
            assert there.exists() or Path(f"{there}.conditions.tsv").exists(), path
    assert "DRAW=$C/docs/dev/run-specs/014/draw.tsv\n" in found["start"]
    assert "PART_S=$C/docs/dev/run-specs/015/introns_of_part_s.tsv\n" in found["start"]
    assert (REPO / "docs/dev/run-specs/015/introns_of_part_s.tsv").exists()
    assert f'K="{" ".join(K)}"\n' in found["start"]
    assert f'PAIRS="{" ".join(PAIRS)}"\n' in found["start"]
    assert "set -euo pipefail\n" in found["start"]
    for step, listed, out in (
        ("A", "$DRAW", "long/aligned"),
        ("B", "$PART_S", "short/aligned.run013"),
    ):
        commands = found[step].replace("\\\n", " ")
        first, second = commands.strip().split("\n")
        assert f"--gapless $K --gap-introns {listed} --lost $PAIRS --out {out}" in first
        assert "--junction-support" in first and "--aligned" not in first
        assert f"lost_adds_up.py --now {out} " in second and second.endswith("--lost $PAIRS")
        assert re.search(rf"--before +\$REP15/{re.escape(out)} ", second)
        assert f"--records $W15/{out.split('/')[0]}/records.tsv" in first
    commands = "".join(found.values()).replace("\\\n", " ")
    options = set(re.findall(r"(--[a-z][a-z0-9-]+)", commands))
    assert options == {
        "--records",
        "--rows",
        "--introns",
        "--junction-support",
        "--gapless",
        "--gap-introns",
        "--lost",
        "--out",
        "--now",
        "--before",
    }
    sources = aligned.SCRIPT.read_text() + CHECK.read_text()
    for option in options:
        assert f'"{option}"' in sources, option
    # the commands of steps B and E of run 015, with --lost and the records of that run
    before = (
        REPO / "docs/dev/run-specs/015-one-stretch-without-a-gap-at-the-junction.md"
    ).read_text()
    for said in (
        "--introns $REP9/genome/cli.w10/cli.w10.genome_intron_support.tsv",
        "--junction-support $REP9/genome/cli.w10/cli.w10.genome_support.tsv",
        "--introns $REP13/genome/iso1/iso1.genome_intron_support.tsv",
        "--junction-support $REP13/genome/iso1/iso1.genome_support.tsv",
        "--rows $ROWS13",
    ):
        assert said in text and said in before, said
    # the files on scratch, by the manifests that the specification names
    left = {
        row["path"].rsplit("/work/", 1)[1]: row
        for row in table(REPORTS / "015/left-on-cluster.tsv")
    }
    for name in ("long/records.tsv", "short/records.tsv"):
        row = left[name]
        said = f"`{name}`: SHA-256 `{row['sha256']}`, {int(row['lines']):,} lines"
        assert said in text, name
        assert row["path"] == f"/scratch/rranallo-benavidez/retrodetector-work/run015/work/{name}"
    for report, path, lines in (
        ("009", "run009/work/genome/cli.w10/cli.w10.genome_evidence.tsv", 673273),
        ("013", "run013/work/genome/iso1/iso1.genome_evidence.tsv", 100270),
    ):
        (line,) = [
            line
            for line in (REPORTS / report / "left-on-cluster.tsv").read_text().splitlines()
            if f"/{path}\t" in line
        ]
        assert path in text and int(line.split("\t")[2]) == lines and f"{lines:,} lines" in text
        if report == "013":
            assert f"`{line.split(chr(9))[3]}`" in text


def test_the_numbers_that_the_specification_gives_beforehand():
    text = SPEC.read_text()
    expected = {
        "long/aligned": (
            [
                (307, 78, 9301, 8002, 1299, 103),
                (307, 100, 14695, 11162, 3533, 49),
                (308, 101, 14028, 11281, 2747, 45),
            ],
            109,
            92,
            316,
        ),
        "short/aligned.run013": (
            [
                (173, 5, 8616, 469, 8147, 158),
                (173, 11, 9477, 9225, 252, 155),
                (173, 11, 9208, 8983, 225, 154),
            ],
            16,
            6,
            178,
        ),
    }
    for out, (of_pairs, either, both, starting) in expected.items():
        rows = table(REPORTS / "015" / f"{out}.introns.tsv")
        lose = {}
        kept_said: list[str] = []
        for pair, numbers in zip(PAIRS, of_pairs, strict=True):
            start, end = pair.split(":")
            called = [row for row in rows if row[f"called_{start}"] == "yes"]
            gone = [row for row in called if row[f"called_{end}"] == "no"]
            lose[pair] = {tuple(row[name] for name in WHERE) for row in gone}

            def less(row, start=start, end=end) -> int:
                return int(row[f"supporting_{start}"]) - int(row[f"supporting_{end}"])

            kept = [row for row in called if row[f"called_{end}"] == "yes"]
            found = (len(called), len(gone), sum(map(less, called)), sum(map(less, gone)))
            found += (sum(map(less, kept)), sum(less(row) == 0 for row in kept))
            assert found == numbers, (out, pair)
            # every intron that loses the call loses a molecule
            assert all(less(row) > 0 for row in gone)
            kept_said.append(f"{numbers[5]} of {len(kept)}")
            # the second rule is the stricter one at every intron of the table
            assert all(
                int(row[f"supporting_{end}"]) <= int(row[f"supporting_{start}"]) for row in rows
            )
            said = f"| `{start}` to `{end}` | " + " | ".join(f"{n:,}" for n in numbers) + " |"
            assert said in text, said
        said = f"{kept_said[0]}, {kept_said[1]}, and {kept_said[2]}"
        assert said in text, said
        at_five = (lose[PAIRS[1]], lose[PAIRS[2]])
        assert (len(at_five[0] | at_five[1]), len(at_five[0] & at_five[1])) == (either, both)
        assert f"are {either}, and {both} of them under both" in text
        any_start = [
            row for row in rows if "yes" in (row["called_gapless_1"], row[f"called_{NOMINATED}"])
        ]
        assert (
            len(any_start) == starting
            and f"The introns that either rule calls are {starting}." in text
        )
    # what the purpose says of run 015
    long_ = {row["condition"]: row for row in table(REPORTS / "015/long/aligned.conditions.tsv")}
    assert long_["gapless_1"]["introns_called_left"] == "307"
    assert "100 of the 307 introns that `gapless_1` calls on the long reads" in text
    assert "and 11 of 173 on the pairs of ISO1" in text
    line = {row["long_table_line"]: row for row in table(REPO / "docs/dev/run-specs/014/draw.tsv")}
    assert line["661"]["gene_id"] == "CG32580"
    (drawn,) = [
        row
        for row in table(REPORTS / "015/long/aligned.introns.tsv")
        if tuple(row[name] for name in WHERE) == tuple(line["661"][name] for name in WHERE)
    ]
    assert (drawn["supporting_gapless_1"], drawn["supporting_gapless_5"]) == ("351", "18")
    assert drawn[f"supporting_{NOMINATED}"] == "265"
    assert (drawn["intron_start"], drawn["intron_end"]) == ("16048677", "16049412")
    said = "Line 661 (CG32580, the intron from 16,048,677 to 16,049,412): 351 molecules under "
    said += "`gapless_1`, 265 under the nominated condition, and 18 under `gapless_5`, so 333 are "
    assert said + "lost from the first and 247 from the second." in text and "603 for 333" in text
    # the introns of the draw under the two rules to start from
    long_introns = {
        tuple(row[name] for name in WHERE): row
        for row in table(REPORTS / "015/long/aligned.introns.tsv")
    }
    of_draw = [long_introns[tuple(row[name] for name in WHERE)] for row in line.values()]
    under_first = [row for row in of_draw if row["called_gapless_1"] == "yes"]
    under_both = [row for row in under_first if row[f"called_{NOMINATED}"] == "yes"]
    neither = [
        row for row in of_draw if "yes" not in (row["called_gapless_1"], row[f"called_{NOMINATED}"])
    ]
    assert (len(of_draw), len(under_first), len(under_both), len(neither)) == (15, 7, 3, 8)
    assert all(
        row["called_gapless_1"] == "yes" for row in of_draw if row[f"called_{NOMINATED}"] == "yes"
    )
    assert "Of the fifteen, seven are called under `gapless_1` and three of those under" in text
    assert {"CG2033", "CG3019"} <= {row["gene_id"] for row in neither}
    for number in ("648", "693"):
        of_line = long_introns[tuple(line[number][name] for name in WHERE)]
        assert (of_line["called_gapless_1"], of_line[f"called_{NOMINATED}"]) == ("yes", "no")
        assert line[number]["stratum"] == "flank"
    most = max(
        table(REPORTS / "015/short/aligned.run013.introns.tsv"),
        key=lambda row: (
            int(row["supporting_aligned_5_and_junction_held"]) - int(row["supporting_gapless_5"])
        ),
    )
    assert (most["gene_id"], most["contig"]) == ("Dmel_CR45851", "NW_007931121.1")
    lost = int(most["supporting_aligned_5_and_junction_held"]) - int(most["supporting_gapless_5"])
    assert lost == 7340 and (most["intron_start"], most["intron_end"]) == ("36404", "37482")
    numbers = [most[f"supporting_{name}"] for name in ("gapless_1", NOMINATED, "gapless_5")]
    assert numbers == ["7340", "7348", "0"]
    assert "**`Dmel_CR45851` on `NW_007931121.1`, from 36,404 to 37,482,**" in text
    assert "7,340 under `gapless_1`, 7,348 under the nominated condition, and none under" in text
    (other,) = [
        row
        for row in table(REPORTS / "015/short/aligned.run013.introns.tsv")
        if row["gene_id"] == "Dmel_CR46483" and row[f"supporting_{NOMINATED}"] == "249"
    ]
    assert (other["contig"], other["intron_start"], other["intron_end"]) == (
        "NT_037436.4",
        "24965097",
        "24972537",
    )
    assert (other["supporting_gapless_1"], other["supporting_gapless_5"]) == ("0", "0")
    assert "**`Dmel_CR46483` on `NT_037436.4`, from 24,965,097 to 24,972,537:** 249" in text
    # a flank of three is not stricter than the nominated condition on these reads either
    rows = table(REPORTS / "015/long/aligned.introns.tsv")
    assert any(
        int(row["supporting_gapless_3"]) > int(row[f"supporting_{NOMINATED}"]) for row in rows
    )


def test_the_specification_keeps_off_the_held_out_reads_and_chooses_nothing():
    text = SPEC.read_text()
    for said in (
        "touches none of them",
        "It reads no file of run 008",
        "**Look no gene up:**",
        "nobody opens `docs/dev/truth-sets/bai-panel-curation/`",
        "**This run measures no accuracy, changes no call, and chooses nothing.**",
        "It aligns nothing and reads the records that run 015 wrote",
        "Choose no setting from what a table of this run shows",
        "No table that goes into the report has a read name",
        "**A break names no other boundary.**",
        "**Name no boundary that a break would amount to,**",
        "**A break that recurs at an intron has more than one possible cause**",
        "Name no form as the copied one",
        "The cut-offs of 90% and 50% are a way to count and define no kind of intron.",
        "**The three pairs are counted apart and are never added:**",
        "**Each pair of rules apart, and each sample apart.**",
        "**An intron that loses no molecule has no share**",
        "**An intron that the rule to start from does not call has no line.**",
        "Count the tied introns apart wherever top breaks are tallied by kind",
        "by what the two rules ask for, before it reads a row",
        "**The document stays short, and the tables carry the rest**",
        "Do not add them.",
        "**A molecule is a pair here,**",
        "are not compared with each other",
        "Make no records table again: a table that differs is a finding.",
        "the script refuses such a pair",
    ):
        assert said in text, said
    deliverables = text.split("## Deliverables")[1]
    assert "records.tsv" not in deliverables


def made(tmp_path: Path, name: str, *more):
    arguments = ("--junction-support", tmp_path / name / "g/g.genome_support.tsv")
    arguments += ("--gapless", *K, *more)
    return aligned.both_steps(tmp_path / name, aligned.lost_reads(), *arguments)


def test_the_check_holds_on_tables_of_one_run_and_stops_on_others(tmp_path):
    listed = tmp_path / "listed.tsv"
    listed.write_text("gene_id\tcontig\tintron_start\tintron_end\ng\tchr1\t1101\t1600\n")
    *_rest, before = made(tmp_path, "before", "--gap-introns", listed)
    *_rest, now = made(tmp_path, "now", "--gap-introns", listed, "--lost", *PAIRS)
    done = check("--now", now, "--before", before, "--lost", *PAIRS)
    assert done.returncode == 0, done.stderr
    said = done.stdout.splitlines()
    assert [line.split(":")[0] for line in said] == ["holds"] * 5 + ["counted"] * 9 + [
        "example"
    ] * 3
    assert said[14:] == [
        f"example: {pair}, most molecules lost: k chr3 2001 2400: 10 of 10 lost, 10 with the "
        "top break (1.0000), which is left I 1 2, tied 2"
        for pair in PAIRS
    ]
    assert "the 9 tables of" in said[0] and "byte for byte" in said[0]
    assert said[1] == "holds: the table of lost molecules has the 3 pairs of rules of the run"
    assert "on each of the 6 lines the support, the loss, and the calls add up" in said[3]
    assert "the 12 lines of breaks are those of the 5 lines with lost molecules" in said[4]
    assert "no intron has more molecules under the second rule" in said[2]
    tail = "at introns that lose the call and {} at introns that keep it"
    assert said[5:14:3] == [
        "counted: gapless_1:gapless_3: 2 introns, 1 lose the call, 10 molecules lost, 10 "
        + tail.format(0),
        "counted: gapless_1:gapless_5: 2 introns, 1 lose the call, 22 molecules lost, 10 "
        + tail.format(12),
        f"counted: {NOMINATED}:gapless_5: 2 introns, 1 lose the call, 23 molecules lost, 10 "
        + tail.format(13),
    ]
    lose = "the 1 introns that lose the call: 1 90_or_more (1 tied), 0 50_to_90, 0 under_50, "
    lose += "0 no_loss"
    assert said[6] == "counted: gapless_1:gapless_3, " + lose
    assert said[9] == "counted: gapless_1:gapless_5, " + lose
    keep = "the 1 introns that keep the call: 0 90_or_more, {} 50_to_90, 0 under_50, {} no_loss"
    assert said[7] == "counted: gapless_1:gapless_3, " + keep.format(0, 1)
    assert said[10] == "counted: gapless_1:gapless_5, " + keep.format(1, 0)
    assert said[13] == f"counted: {NOMINATED}:gapless_5, " + keep.format(1, 0)
    # without the run before, and with other pairs than those of the run
    assert len(check("--now", now).stdout.splitlines()) == 16
    done = check("--now", now, "--lost", *PAIRS[:2])
    assert done.returncode != 0 and "and not gapless_1:gapless_3 gapless_1:gapless_5" in done.stderr
    done = check("--now", before)
    assert done.returncode != 0 and "has no pairs of rules for --lost" in done.stderr

    def changed(prefix, suffix: str, old: str, new: str, expected: str) -> None:
        path = Path(f"{prefix}.{suffix}")
        text = path.read_text()
        assert text.count(old) >= 1, (suffix, old)
        path.write_text(text.replace(old, new, 1))
        done = check("--now", now, "--before", before, "--lost", *PAIRS)
        assert done.returncode != 0 and "does not hold: " in done.stderr, expected
        assert expected in done.stderr, done.stderr
        path.write_text(text)

    # a table of the run before that is not the new one
    changed(before, "introns.tsv", "\tyes\t", "\tno\t", "introns.tsv is not")
    changed(before, "intron_gaps.tsv", "\t", "\t ", "intron_gaps.tsv is not")
    lines = Path(f"{now}.lost.tsv").read_text().splitlines()
    of_g = "gapless_1\tgapless_5\tg\tchr1\t1101\t1600\tyes\t25\t13\t12\tyes\tyes\t3\t"
    of_g += "left\tI\t2\t3\t1\t6\t4\t2\t10\t0.8333\t50_to_90"
    assert of_g in lines
    intron = "gapless_1\tgapless_5\tg\tchr1\t1101\t1600\t"

    def line_with(**values) -> str:
        names = lines[0].split("\t")
        fields = of_g.split("\t")
        for name, value in values.items():
            fields[names.index(name)] = value
        return "\t".join(fields)

    for values, expected in (
        ({"supporting_to": "12"}, "the support is 25 and 12"),
        ({"lost": "11"}, "11 molecules lost of 25 and 13"),
        ({"called_to": "no"}, "called yes and no, with 25 and 13 molecules"),
        ({"only_top": "7"}, "[7, 4, 2] molecules by the top break, and 12 lost"),
        ({"only_top": "5", "without_top": "3"}, "the share with the top break is not 9 0.7500"),
        (
            {"only_top": "5", "without_top": "3", "with_top": "9", "share_with_top": "0.7500"},
            "10 molecules have the top break, and the line says otherwise",
        ),
        ({"only_top": "5", "top_and_others": "5"}, "with the top break alone differ"),
        ({"with_top": "11"}, "the share with the top break is not 10 0.8333 50_to_90"),
        ({"share_with_top": "0.83"}, "the share with the top break is not 10 0.8333 50_to_90"),
        ({"share_class": "90_or_more"}, "the share with the top break is not 10 0.8333 50_to_90"),
        ({"junction_informative": "no"}, "junction_informative is not that of the intron table"),
        ({"breaks": "2"}, "3 lines of breaks, and the line says 2"),
        ({"tied": "2"}, "1 breaks have 10 molecules, and tied is 2"),
        (
            {"top_ends_with": "D", "top_length": "12", "top_run": "4"},
            "the top break is not the one",
        ),
        ({"top_side": "right"}, "the top break is not the one"),
    ):
        changed(now, "lost.tsv", of_g, line_with(**values), expected)
    # a line gone, and one twice
    changed(now, "lost.tsv", of_g + "\n", "", "1 lines of 1 introns, and 2 introns are called")
    changed(now, "lost.tsv", of_g + "\n", of_g + "\n" + of_g + "\n", "3 lines of 2 introns")
    none_lost = "gapless_1\tgapless_3\tg\tchr1\t1101\t1600\tyes\t25\t25\t0\tyes\tyes\t"
    none_lost += "0\t.\t.\t.\t.\t0\t0\t0\t0\t0\t.\tno_loss"
    wrong = none_lost.replace("\t.\tno_loss", "\t0.0000\tunder_50")
    changed(now, "lost.tsv", none_lost, wrong, "the share with the top break is not 0 . no_loss")
    assert none_lost in lines
    changed(
        now, "lost.tsv", none_lost, none_lost.replace("\t0\t.\t.", "\t1\t.\t."), "a break is named"
    )
    # the breaks
    top = intron + "left\tI\t2\t3\t10\t6\t10"
    assert top in Path(f"{now}.lost_breaks.tsv").read_text().splitlines()
    for new, expected in (
        (intron + "left\tI\t2\t3\t10\t6\t9", "6 molecules with it alone, 10 with it, 9 rows"),
        (intron + "left\tI\t2\t3\t10\t11\t10", "11 molecules with it alone, 10 with it"),
        (intron + "left\tI\t2\t5\t10\t6\t10", "a run of 5, for a flank of 5"),
        # a run of 0 on a side, of rows with both bases at the junction aligned
        (intron + "left\tI\t2\t0\t10\t6\t10", "a run of 0 on a side, of rows that pass gapless_1"),
        (intron + "left\tS\t2\t3\t10\t6\t10", "a break on the side left ended by S"),
        (intron + "left\tend\t2\t3\t10\t6\t10", "ended by end"),
        (intron + "middle\tI\t2\t3\t10\t6\t10", "a break on the side middle"),
        (intron + "junction\tI\t2\t0\t10\t6\t10", "bases inserted at the junction where there"),
        (intron + "left\tI\t2\t3\t13\t6\t13", "13 molecules have the top break"),
        (top + "\n" + top, "4 lines of breaks, and the line says 3"),
    ):
        changed(now, "lost_breaks.tsv", top, new, expected)
    changed(now, "lost_breaks.tsv", top + "\n", "", "2 lines of breaks, and the line says 3")
    other = "gapless_1\tgapless_3\tg\tchr1\t1101\t1600\tleft\tI\t2\t2\t1\t1\t1\n"
    changed(
        now, "lost_breaks.tsv", top + "\n", top + "\n" + other, "a break where no molecule is lost"
    )
    done = check("--now", now, "--before", before, "--lost", *PAIRS)
    assert done.returncode == 0, done.stderr


def test_the_check_stops_on_what_the_review_changed_in_a_copy(tmp_path):
    """The review agent, 12 December 2026: two lost molecules, each with the same two
    breaks, an inserted base two bases before the junction and a deleted one two bases
    after it. Three changes of one cell each went through the first version of the
    check, and a table where a rule to start from has no molecule and the second rule
    has one was taken for whole."""
    reads = [aligned.a_read(f"both{n}", "98M1I4M1D97M") for n in range(2)]
    reads += [aligned.a_read(f"held{n}", "200M") for n in range(2)]
    made_ = aligned.stages(tmp_path, reads, min_support=2)
    records = tmp_path / "records.tsv"
    text = made_["sam"].read_text()
    done = aligned.run("records", "--evidence", made_["evidence"], "--out", records, stdin=text)
    assert done.returncode == 0, done.stderr
    now = tmp_path / "compare/aligned"
    arguments = ["compare", "--records", records, "--rows", made_["rows"], "--introns"]
    arguments += [made_["introns"], "--out", now, "--min-support", 2, "--gapless", 1, 3, 5]
    done = aligned.run(*arguments, "--lost", "gapless_1:gapless_5")
    assert done.returncode == 0, done.stderr
    intron = "gapless_1\tgapless_5\tg\tchr1\t1101\t1600\t"
    line = intron + "yes\t4\t2\t2\tyes\tyes\t2\tleft\tI\t1\t2\t2\t0\t2\t0\t2\t1.0000\t90_or_more"
    assert Path(f"{now}.lost.tsv").read_text().splitlines()[1:] == [line]
    breaks = [intron + "left\tI\t1\t2\t2\t0\t2", intron + "right\tD\t1\t2\t2\t0\t2"]
    assert Path(f"{now}.lost_breaks.tsv").read_text().splitlines()[1:] == breaks
    assert check("--now", now).returncode == 0

    def changed(suffix: str, old: str, new: str, expected: str) -> None:
        path = Path(f"{now}.{suffix}")
        text = path.read_text()
        assert text.count(old) == 1, (suffix, old)
        path.write_text(text.replace(old, new))
        done = check("--now", now)
        assert done.returncode != 0 and expected in done.stderr, done.stderr
        path.write_text(text)

    # one molecule with the second break alone, where both have the first break too
    said = "1 lost molecules have more than one break, and the breaks are beside another on [2, 1]"
    changed("lost_breaks.tsv", breaks[1], intron + "right\tD\t1\t2\t2\t1\t2", said)
    # and with each break alone on one molecule, neither is beside another on both
    both = "\n".join(breaks)
    alone = "\n".join(item[: -len("0\t2")] + "1\t2" for item in breaks)
    assert alone != both
    lost_line = line.replace("\t2\t0\t2\t0\t2\t1.0000", "\t2\t1\t1\t0\t2\t1.0000")
    path = Path(f"{now}.lost.tsv")
    kept = path.read_text()
    path.write_text(kept.replace(line, lost_line))
    changed("lost_breaks.tsv", both, alone, "0 lost molecules have more than one break")
    path.write_text(kept)
    # a run of 0 on a side: the rows pass a rule that has both bases at the junction
    said = "a run of 0 on a side, of rows that pass gapless_1"
    changed("lost_breaks.tsv", breaks[1], intron + "right\tD\t1\t0\t2\t0\t2", said)
    # the junction is informative in the intron table
    said = "junction_informative is not that of the intron table"
    changed("lost.tsv", intron + "yes\t4\t2", intron + "no\t4\t2", said)
    # more molecules under the second rule than under the first, at any intron
    names = Path(f"{now}.introns.tsv").read_text().splitlines()[0].split("\t")
    (of_g,) = [row for row in table(f"{now}.introns.tsv") if row["gene_id"] == "g"]
    assert (of_g["supporting_gapless_1"], of_g["supporting_gapless_5"]) == ("4", "2")
    fields = [of_g[name] for name in names]
    more = list(fields)
    more[names.index("supporting_gapless_1")] = "1"
    more[names.index("called_gapless_1")] = "no"
    said = "g chr1 1101 1600: 1 more molecules under gapless_5 than under gapless_1"
    changed("introns.tsv", "\t".join(fields), "\t".join(more), said)


def test_the_steps_run_as_written(tmp_path):
    """On made-up reads, with both parts on the same files. Nothing is aligned."""
    checkout = tmp_path / "checkout"
    for folder in ("docs/dev/run-specs/014", "docs/dev/run-specs/015", "docs/dev/run-specs/016"):
        (checkout / folder).mkdir(parents=True)
    (checkout / "docs/dev/benchmarks").mkdir()
    (checkout / "src").symlink_to(REPO / "src")
    shutil.copy(aligned.SCRIPT, checkout / "docs/dev/benchmarks")
    shutil.copy(CHECK, checkout / "docs/dev/run-specs/016")
    listed = "gene_id\tcontig\tintron_start\tintron_end\ng\tchr1\t1101\t1600\n"
    (checkout / "docs/dev/run-specs/014/draw.tsv").write_text(listed + "k\tchr3\t2001\t2400\n")
    (checkout / "docs/dev/run-specs/015/introns_of_part_s.tsv").write_text(listed)
    reports = checkout / "docs/dev/run-reports"
    w15 = tmp_path / "w15"
    for folder in (
        reports / "009/genome/cli.w10",
        reports / "013/genome/iso1",
        reports / "015/long",
        reports / "015/short",
        w15 / "long",
        w15 / "short",
    ):
        folder.mkdir(parents=True)
    # run 015: the records, and the tables of its steps B and E
    stage, _records, _introns, _conditions, part_l = made(
        tmp_path, "l", "--gap-introns", checkout / "docs/dev/run-specs/014/draw.tsv"
    )
    *_rest, part_s = made(
        tmp_path, "s", "--gap-introns", checkout / "docs/dev/run-specs/015/introns_of_part_s.tsv"
    )
    for path in Path(f"{part_l}").parent.iterdir():
        shutil.copy(path, reports / "015/long" / path.name)
    for path in Path(f"{part_s}").parent.iterdir():
        shutil.copy(path, reports / "015/short" / path.name.replace("aligned.", "aligned.run013."))
    for name in ("introns", "junction_support"):
        ending = stage[name].name.split(".", 1)[1]
        shutil.copy(stage[name], reports / f"009/genome/cli.w10/cli.w10.{ending}")
        shutil.copy(stage[name], reports / f"013/genome/iso1/iso1.{ending}")
    for part in ("long", "short"):
        shutil.copy(tmp_path / "l/records.tsv", w15 / part / "records.tsv")
    settings = {"C": checkout, "W15": w15, "ROWS": stage["rows"], "ROWS13": stage["rows"]}
    found = blocks()
    text = "".join(f"{name}={value}\n" for name, value in settings.items())
    work = tmp_path / "work"
    work.mkdir()
    done = subprocess.run(
        ["bash", "-c", text + found["start"] + found["A"] + found["B"]],
        cwd=work,
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr[-3000:]
    assert done.stdout.count("holds: ") == 10 and done.stdout.count("counted: ") == 18
    assert done.stdout.count("example: ") == 6
    assert done.stdout.count("the 9 tables of") == 2
    for out in ("long/aligned", "short/aligned.run013"):
        lost = table(work / f"{out}.lost.tsv")
        assert len(lost) == 6 and len(table(work / f"{out}.lost_breaks.tsv")) == 12
        assert json.loads((work / f"{out}.summary.json").read_text())["lost"] == list(PAIRS)
    # each step in a job script of its own, with the shared setup
    alone = tmp_path / "alone"
    alone.mkdir()
    done = subprocess.run(
        ["bash", "-c", text + found["start"] + found["B"]],
        cwd=alone,
        capture_output=True,
        text=True,
    )
    assert done.returncode == 0, done.stderr[-3000:]
    assert not (alone / "long/aligned.lost.tsv").exists()
    # a table of run 015 that the new run does not make again ends the job
    path = reports / "015/long/aligned.gaps.tsv"
    path.write_text(path.read_text() + "x\n")
    done = subprocess.run(
        ["bash", "-c", text + found["start"] + found["A"] + found["B"]],
        cwd=tmp_path / "work",
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "aligned.gaps.tsv is not" in done.stderr
    assert "short/aligned.run013" not in done.stdout
