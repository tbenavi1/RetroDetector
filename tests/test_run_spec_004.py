"""The two summary scripts of run specification 004.

``docs/dev/run-specs/004/junction_table_summary.py`` turns one table of the truth-set
junction script into counts: a control at the annotated genes, where the truth is known,
and the candidates elsewhere. ``compare_places.py`` compares the places of two runs.
"""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from collections import Counter
from pathlib import Path

import pytest
from assembly_truth import junction_rows, places_of, read_rows

from retrodetector.annotation import prepare_annotation
from retrodetector.simulate import Scenario, write_simulation

SCRIPTS = Path(__file__).resolve().parents[1] / "docs/dev/run-specs/004"
DIVERGED = (0.99, 0.95, 0.9, 0.85, 0.8, 0.75)


def run(script: str, *arguments) -> subprocess.CompletedProcess:
    command = [sys.executable, str(SCRIPTS / script), *map(str, arguments)]
    return subprocess.run(command, capture_output=True, text=True, check=False)


@pytest.fixture(scope="module")
def simulated(tmp_path_factory):
    pytest.importorskip("mappy", reason="needs minimap2's Python module")
    root = tmp_path_factory.mktemp("run004")
    scenario = Scenario(seed=11, long_depth=0, short_depth=0, diverged_copies=DIVERGED)
    simulation = write_simulation(scenario, root / "sim")
    prepare_annotation(root / "sim/reference.fa", root / "sim/annotation.gtf", root / "ref")
    rows = {name: junction_rows(simulation, root, name) for name in ("reference", "haplotype1")}
    return root, simulation, rows


def summary_of(root: Path, assembly: str) -> dict:
    done = run(
        "junction_table_summary.py",
        root / "ref/annotation/annotation.junctions.tsv",
        root / f"truth.{assembly}.junctions.tsv",
        root / f"summary.{assembly}",
    )
    assert done.returncode == 0, done.stderr
    return json.loads((root / f"summary.{assembly}.summary.json").read_text())


def test_on_the_annotated_assembly_every_junction_is_exact(simulated):
    root, simulation, rows = simulated
    summary = summary_of(root, "reference")
    junctions = sum(len(t.junctions) for t in simulation.transcripts)
    control = summary["control_at_annotated_genes"]
    assert control["junctions"]["exact"] == junctions == summary["annotated_junctions"]
    assert sum(control["junctions"].values()) == junctions
    assert control["distinct_introns"]["exact"] == junctions
    assert control["also_without_intron_at_gene"] == 0
    # only the header: no junction has another outcome
    assert (root / "summary.reference.control.tsv").read_text().count("\n") == 1
    states = Counter(row["state"] for row in rows["reference"])
    assert summary["rows_by_state"] == dict(states) and summary["rows"] == len(rows["reference"])
    # the candidates are the junctions of the copies that the reference holds
    away = [r for r in rows["reference"] if r["state"] == "no_intron"]
    assert {r["at_annotated_locus"] for r in away} == {"no"}
    candidates = summary["candidates"]
    assert candidates["rows"] == len(away) == candidates["junctions"]
    assert candidates["genes"] == len({r["gene_id"] for r in away})
    # one stretch for each place of the locus script, and one copy at each identity
    assert candidates["stretches"] == len(places_of(root, "reference"))
    by_identity = candidates["stretches_by_alignment_identity"]
    assert sum(by_identity.values()) == candidates["stretches"]
    # the copies of this seed are identical to their parents or at one of six identities
    assert by_identity["0.99_and_above"] >= 1
    assert sum(1 for band, stretches in by_identity.items() if stretches) >= 5
    assert sum(candidates["stretches_by_rows_in_them"].values()) == candidates["stretches"]
    assert sum(candidates["rows_by_identity_of_the_weaker_flank"].values()) == len(away)


def test_an_assembly_without_annotation_has_no_control(simulated):
    root, _simulation, rows = simulated
    summary = summary_of(root, "haplotype1")
    assert "control_at_annotated_genes" not in summary
    assert not (root / "summary.haplotype1.control.tsv").exists()
    without = [r for r in rows["haplotype1"] if r["state"] == "no_intron"]
    assert summary["candidates"]["rows"] == len(without)
    assert "has no annotation" in summary["candidates"]["meaning"]
    assert summary["candidates"]["stretches"] == len(places_of(root, "haplotype1"))
    # the genes themselves, with their introns, are among the other rows
    others = summary["candidates"]["rows_in_other_states_that_are_not_at_the_annotated_gene"]
    assert others["intron_like"] == sum(r["state"] == "intron_like" for r in rows["haplotype1"])


ANNOTATION = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand"
    "\tintron_start\tintron_end\tintron_length\n"
    "g\tt\t1\t100\tc\t+\t1101\t1600\t500\n"
    "g\tt\t2\t200\tc\t+\t1701\t2200\t500\n"
    "g\tt\t3\t300\tc\t+\t2301\t2800\t500\n"
    "g\tt\t4\t400\tc\t+\t2901\t2906\t6\n"
    "g\tt\t5\t500\tc\t+\t3007\t3506\t500\n"
    "g\tt\t6\t600\tc\t+\t3607\t4106\t500\n"
    "g\tt\t7\t700\tc\t+\t4207\t4706\t500\n"
    # a second transcript of the gene with the first two introns, and a gene on the other strand
    "g\tt2\t1\t100\tc\t+\t1101\t1600\t500\n"
    "g\tt2\t2\t200\tc\t+\t1701\t2200\t500\n"
    "h\tu\t1\t80\tc\t-\t9001\t9300\t300\n"
)
COLUMNS = (
    "gene_id transcript_id junction_index contig strand left_position right_position gap "
    "gap_shift state left_identity right_identity block_start block_end "
    "alignment_identity at_annotated_locus"
).split()


def row(transcript, index, left, right, state, **changes) -> str:
    values = {
        "gene_id": "h" if transcript == "u" else "g",
        "transcript_id": transcript,
        "junction_index": index,
        "contig": "c",
        "strand": "-" if transcript == "u" else "+",
        "left_position": left,
        "right_position": right,
        "gap": abs(right - left) - 1,
        "gap_shift": 0,
        "state": state,
        "left_identity": "1.0000",
        "right_identity": "1.0000",
        "block_start": min(left, right) - 100,
        "block_end": max(left, right) + 100,
        "alignment_identity": "1.0000",
        "at_annotated_locus": "yes",
    }
    return "\t".join(str({**values, **changes}[column]) for column in COLUMNS) + "\n"


def test_the_outcomes_of_the_control(tmp_path):
    rows = (
        row("t", 1, 1100, 1601, "intron_like")  # exact
        + row("t", 1, 1100, 1101, "no_intron")  # and a row without the intron as well
        + row("t", 2, 1700, 2201, "intron_like", gap_shift=-3)  # exact once moved back
        + row("t", 3, 2290, 2791, "intron_like")  # an intron, 10 bases to the side
        + row("t", 4, 2900, 2907, "uninformative")
        + row("t", 5, 3006, 3007, "no_intron")  # the intron is said to be missing
        + row("t", 5, 3006, 3900, "other_gap")
        + row("t", 6, 3606, 5000, "other_gap")
        # junction 7 of t has no row at the gene. It has one elsewhere, in a copy at 82%.
        + row(
            "t",
            7,
            70000,
            70001,
            "no_intron",
            at_annotated_locus="no",
            alignment_identity="0.8200",
            left_identity="0.6667",
        )
        + row(
            "t",
            6,
            69900,
            69901,
            "no_intron",
            at_annotated_locus="no",
            alignment_identity="0.8200",
            block_start=69800,
            block_end=70101,
            gap_shift=2,
        )
        # the second transcript has only its first junction right
        + row("t2", 1, 1100, 1601, "intron_like")
        + row("t2", 2, 1700, 1701, "no_intron")
        # the minus strand: left is the higher position
        + row("u", 1, 9301, 9000, "intron_like")
        + row(
            "u", 1, 50000, 50001, "no_intron", at_annotated_locus="no", alignment_identity="0.9990"
        )
        + row("u", 1, 60000, 60400, "other_gap", at_annotated_locus="no")
    )
    (tmp_path / "annotation.tsv").write_text(ANNOTATION)
    (tmp_path / "rows.tsv").write_text("\t".join(COLUMNS) + "\n" + rows)
    done = run(
        "junction_table_summary.py",
        tmp_path / "annotation.tsv",
        tmp_path / "rows.tsv",
        tmp_path / "out",
    )
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    control = summary["control_at_annotated_genes"]
    assert control["junctions"] == {
        "exact": 3,
        "exact_after_shift": 1,
        "intron_elsewhere_in_gene": 1,
        "uninformative": 1,
        "no_intron_at_gene": 2,
        "other_gap_at_gene": 1,
        "no_row_at_gene": 1,
    }
    assert control["also_without_intron_at_gene"] == 1
    # an intron that two transcripts share takes the better of their two outcomes
    assert control["distinct_introns"] == {
        "exact": 2,
        "exact_after_shift": 1,
        "intron_elsewhere_in_gene": 1,
        "uninformative": 1,
        "no_intron_at_gene": 1,
        "other_gap_at_gene": 1,
        "no_row_at_gene": 1,
    }
    listed = read_rows(tmp_path / "out.control.tsv")
    assert [(r["outcome"], r["transcript_id"], r["junction_index"]) for r in listed] == [
        ("exact_after_shift", "t", "2"),
        ("intron_elsewhere_in_gene", "t", "3"),
        ("uninformative", "t", "4"),
        ("no_intron_at_gene", "t", "5"),
        ("other_gap_at_gene", "t", "6"),
        ("no_row_at_gene", "t", "7"),
        ("no_intron_at_gene", "t2", "2"),
    ]
    assert listed[3]["rows_at_gene"] == (
        "no_intron:3006-3007:gap=0:shift=0;other_gap:3006-3900:gap=893:shift=0"
    )
    assert listed[5]["rows_at_gene"] == "."
    candidates = summary["candidates"]
    assert (candidates["rows"], candidates["junctions"], candidates["genes"]) == (3, 3, 2)
    assert candidates["rows_with_a_shifted_gap"] == 1
    # the two rows of t lie in stretches that overlap, and are one stretch
    assert candidates["stretches"] == 2
    assert candidates["stretches_by_alignment_identity"]["0.99_and_above"] == 1
    assert candidates["stretches_by_alignment_identity"]["0.80_and_above"] == 1
    assert candidates["stretches_by_rows_in_them"] == {"1": 1, "2": 1}
    assert candidates["rows_by_identity_of_the_weaker_flank"] == {"0.6": 1, "1.0": 2}
    assert candidates["rows_in_other_states_that_are_not_at_the_annotated_gene"] == {"other_gap": 1}


def test_tables_that_do_not_belong_together_are_refused(tmp_path):
    (tmp_path / "annotation.tsv").write_text(ANNOTATION)
    (tmp_path / "rows.tsv").write_text("\t".join(COLUMNS) + "\n" + row("x", 1, 10, 20, "no_intron"))
    done = run(
        "junction_table_summary.py",
        tmp_path / "annotation.tsv",
        tmp_path / "rows.tsv",
        tmp_path / "out",
    )
    assert done.returncode != 0 and "belong together" in done.stderr
    (tmp_path / "rows.tsv").write_text("\t".join(COLUMNS[:-1]) + "\n")
    done = run(
        "junction_table_summary.py",
        tmp_path / "annotation.tsv",
        tmp_path / "rows.tsv",
        tmp_path / "out",
    )
    assert done.returncode != 0 and "at_annotated_locus" in done.stderr
    (tmp_path / "rows.tsv").write_text("\t".join(COLUMNS) + "\n")
    done = run(
        "junction_table_summary.py",
        tmp_path / "annotation.tsv",
        tmp_path / "rows.tsv",
        tmp_path / "out",
    )
    assert done.returncode != 0 and "no rows" in done.stderr
    # the column is filled in some rows and not in others
    mixed = row("t", 1, 1100, 1601, "intron_like") + row(
        "t", 2, 5, 6, "no_intron", at_annotated_locus="."
    )
    (tmp_path / "rows.tsv").write_text("\t".join(COLUMNS) + "\n" + mixed)
    done = run(
        "junction_table_summary.py",
        tmp_path / "annotation.tsv",
        tmp_path / "rows.tsv",
        tmp_path / "out",
    )
    assert done.returncode != 0 and "some rows only" in done.stderr


def places_table(path: Path, places: list[tuple]) -> None:
    header = "place_id\tcontig\tstart\tend\tlength\tmembers\tjunctions\n"
    lines = [
        f"{contig}:{start}-{end}\t{contig}\t{start}\t{end}\t{end - start + 1}\tt:1\t{junctions}\n"
        for contig, start, end, junctions in places
    ]
    path.write_text("# a comment line, as the script writes\n" + header + "".join(lines))


def test_places_of_two_runs_are_compared_by_overlap(tmp_path):
    places_table(
        tmp_path / "a.tsv",
        [("c", 100, 200, 1), ("c", 1000, 1500, 3), ("c", 5000, 5100, 2), ("d", 100, 200, 1)],
    )
    # the second run has the second place a little longer, one place more, and nothing on d
    places_table(
        tmp_path / "b.tsv",
        [("c", 90, 99, 1), ("c", 980, 1510, 3), ("c", 5100, 5200, 1), ("e", 100, 200, 4)],
    )
    done = run("compare_places.py", tmp_path / "a.tsv", tmp_path / "b.tsv", tmp_path / "out")
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "out.json").read_text())
    assert (summary["places_first"], summary["shared_first"], summary["only_first"]) == (4, 2, 2)
    assert (summary["places_second"], summary["shared_second"], summary["only_second"]) == (4, 2, 2)
    assert summary["junctions_in_places_only_first"] == 2
    assert summary["junctions_in_places_only_second"] == 5
    assert [r["place_id"] for r in read_rows(tmp_path / "out.only_first.tsv")] == [
        "c:100-200",
        "d:100-200",
    ]
    assert [r["place_id"] for r in read_rows(tmp_path / "out.only_second.tsv")] == [
        "c:90-99",
        "e:100-200",
    ]
    # a long place of the other table that starts before a shorter one still counts
    places_table(tmp_path / "a.tsv", [("c", 500, 510, 1)])
    places_table(tmp_path / "b.tsv", [("c", 100, 900, 1), ("c", 200, 210, 1)])
    done = run("compare_places.py", tmp_path / "a.tsv", tmp_path / "b.tsv", tmp_path / "out")
    assert json.loads((tmp_path / "out.json").read_text())["only_first"] == 0


def test_the_simulated_places_are_the_same_with_either_seed_setting(simulated, tmp_path):
    root, simulation, _rows = simulated
    first = places_of(root, "haplotype1")
    (tmp_path / "k9.tsv").write_text((root / "haplotype1.places.tsv").read_text())
    junction_rows(simulation, root, "haplotype1", mapping=(("k", 11), ("w", 3)))
    places_of(root, "haplotype1")
    done = run(
        "compare_places.py", tmp_path / "k9.tsv", root / "haplotype1.places.tsv", tmp_path / "out"
    )
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "out.json").read_text())
    assert summary["only_first"] == summary["only_second"] == 0
    assert summary["places_first"] == summary["places_second"] == len(first)


# ---- the panel for the older assembly


def alleles_table(path, states: dict[str, str]) -> None:
    lines = ["place_id\tstate\treason\tother_contig"]
    for place, state in states.items():
        reason = "." if state in ("occupied", "empty", "with_introns") else f"why_{state}"
        lines.append(f"{place}\t{state}\t{reason}\tc")
    path.write_text("\n".join(lines) + "\n")


def test_the_panel_is_chosen_from_two_comparisons_by_rule(tmp_path):
    first = {f"p{n:02d}": "occupied" for n in range(40)}
    second = dict(first)
    # two places with different states, three unresolved, four that cannot be assessed
    first.update(d1="occupied", d2="empty", u1="unresolved", u2="occupied", u3="unknown")
    second.update(d1="empty", d2="with_introns", u1="occupied", u2="unresolved", u3="unresolved")
    first.update(
        n1="unknown", n2="occupied", n3="unknown", n4="empty", e1="empty", i1="with_introns"
    )
    second.update(n1="occupied", n2="unknown", n3="unknown", n4="unknown", e1="empty")
    second.update(i1="with_introns")
    alleles_table(tmp_path / "ref.tsv", first)
    alleles_table(tmp_path / "iso1.tsv", second)
    arguments = ["choose", tmp_path / "ref.tsv", tmp_path / "iso1.tsv"]
    done = run("panel.py", *arguments, tmp_path / "out", "--sample", 10)
    assert done.returncode == 0, done.stderr
    summary = json.loads((tmp_path / "out.panel.json").read_text())
    assert summary["places_by_group"] == {
        "concordant_empty": 1,
        "concordant_occupied": 40,
        "concordant_with_introns": 1,
        "discordant": 2,
        "not_assessed": 4,
        "unresolved": 3,
    }
    assert summary["in_panel_by_group"] == {
        "concordant_empty": 1,
        "concordant_occupied": 10,
        "concordant_with_introns": 1,
        "discordant": 2,
        "unresolved": 3,
    }
    assert summary["in_panel"] == 17 and summary["places"] == 51
    panel = read_rows(tmp_path / "out.panel.tsv")
    groups = Counter(row["group"] for row in panel)
    assert groups == summary["in_panel_by_group"]
    by_place = {row["place_id"]: row for row in panel}
    assert by_place["u3"]["reason_at_first"] == "why_unknown"
    assert (by_place["d2"]["state_at_first"], by_place["d2"]["state_at_second"]) == (
        "empty",
        "with_introns",
    )
    assert not {"n1", "n2", "n3", "n4"} & set(by_place)
    # the same seed draws the same sample, whatever the order of the rows, and another
    # seed draws another
    sample = sorted(place for place in by_place if place.startswith("p"))
    alleles_table(tmp_path / "ref.tsv", dict(reversed(first.items())))
    for seed, same in ((4, True), (5, False)):
        done = run("panel.py", *arguments, tmp_path / "again", "--sample", 10, "--seed", seed)
        assert done.returncode == 0, done.stderr
        again = sorted(
            row["place_id"]
            for row in read_rows(tmp_path / "again.panel.tsv")
            if row["place_id"].startswith("p")
        )
        assert (again == sample) is same

    # what the older assembly says about the panel
    older = dict.fromkeys(first, "occupied")
    older.update(d1="empty", u1="unknown", u2="unresolved", e1="with_introns")
    alleles_table(tmp_path / "old.tsv", older)
    done = run(
        "panel.py", "report", tmp_path / "out.panel.tsv", tmp_path / "old.tsv", tmp_path / "r"
    )
    assert done.returncode == 0, done.stderr
    report = json.loads((tmp_path / "r.panel_report.json").read_text())
    counts = report["state_at_older_by_group"]
    assert report["places"] == 17
    assert counts["discordant"] == {
        "occupied": 1,
        "empty": 1,
        "with_introns": 0,
        "unresolved": 0,
        "unknown": 0,
    }
    assert (counts["unresolved"]["occupied"], counts["unresolved"]["unknown"]) == (1, 1)
    assert counts["unresolved"]["unresolved"] == 1
    assert counts["concordant_occupied"]["occupied"] == 10
    assert counts["concordant_empty"]["with_introns"] == 1
    rows = {row["place_id"]: row for row in read_rows(tmp_path / "r.panel_report.tsv")}
    assert len(rows) == 17
    assert (rows["u1"]["state_at_older"], rows["u1"]["reason_at_older"]) == (
        "unknown",
        "why_unknown",
    )


def test_panel_tables_that_do_not_belong_together_are_refused(tmp_path):
    alleles_table(tmp_path / "a.tsv", {"p1": "occupied", "p2": "empty"})
    alleles_table(tmp_path / "b.tsv", {"p1": "occupied", "p3": "empty"})
    done = run("panel.py", "choose", tmp_path / "a.tsv", tmp_path / "b.tsv", tmp_path / "out")
    assert done.returncode != 0 and "same places" in done.stderr
    alleles_table(tmp_path / "b.tsv", {"p1": "occupied", "p2": "gone"})
    done = run("panel.py", "choose", tmp_path / "a.tsv", tmp_path / "b.tsv", tmp_path / "out")
    assert done.returncode != 0 and "unknown state gone" in done.stderr
    (tmp_path / "b.tsv").write_text("place_id\tstate\n")
    done = run("panel.py", "choose", tmp_path / "a.tsv", tmp_path / "b.tsv", tmp_path / "out")
    assert done.returncode != 0 and "missing columns reason" in done.stderr
    alleles_table(tmp_path / "b.tsv", {"p1": "occupied", "p2": "occupied"})
    done = run("panel.py", "choose", tmp_path / "a.tsv", tmp_path / "b.tsv", tmp_path / "out")
    assert done.returncode == 0, done.stderr
    # the older assembly was asked about other places
    alleles_table(tmp_path / "old.tsv", {"p1": "occupied"})
    done = run(
        "panel.py", "report", tmp_path / "out.panel.tsv", tmp_path / "old.tsv", tmp_path / "r"
    )
    assert done.returncode != 0 and "not in" in done.stderr


# ---- the control, through both scripts

JUNCTION_SCRIPT = SCRIPTS.parents[1] / "truth-sets/assembly_junctions.py"
HEADER = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\n"
)
GENE = HEADER + "g\tt\t1\t50\tc\t+\t1051\t1150\t100\ng\tt\t2\t150\tc\t+\t1251\t1350\t100\n"


def control_summary(tmp_path, table: str, sam: str) -> dict:
    """The summary of the rows that the junction script writes for the alignments."""
    (tmp_path / "annotation.tsv").write_text(table)
    command = [sys.executable, str(JUNCTION_SCRIPT), tmp_path / "annotation.tsv", tmp_path / "rows"]
    done = subprocess.run(
        [*map(str, command), "--annotated-assembly"], input=sam, capture_output=True, text=True
    )
    assert done.returncode == 0, done.stderr
    done = run(
        "junction_table_summary.py",
        tmp_path / "annotation.tsv",
        tmp_path / "rows.junctions.tsv",
        tmp_path / "out",
    )
    assert done.returncode == 0, done.stderr
    return json.loads((tmp_path / "out.summary.json").read_text())


def sam_line(flag: int, position: int, cigar: str) -> str:
    return f"t\t{flag}\tc\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def test_a_junction_far_from_the_gene_is_a_candidate_and_not_the_gene(tmp_path):
    """Found by the review agent. One alignment holds the first junction at the gene and
    the second one without its intron, 9,000 bases away. The second was counted as an
    intron missing at the gene, and not as a candidate."""
    summary = control_summary(tmp_path, GENE, sam_line(0, 1001, "50=100N50=9000N100="))
    control = summary["control_at_annotated_genes"]
    assert {name: n for name, n in control["junctions"].items() if n} == {
        "exact": 1,
        "no_row_at_gene": 1,
    }
    assert summary["candidates"]["rows"] == 1 and summary["candidates"]["stretches"] == 1
    # the gene as annotated: both junctions exact, and no candidate
    summary = control_summary(tmp_path, GENE, sam_line(0, 1001, "50=100N100=100N50="))
    assert summary["control_at_annotated_genes"]["junctions"]["exact"] == 2
    assert summary["candidates"]["rows"] == 0


def test_a_row_on_the_other_strand_is_not_the_annotated_intron(tmp_path):
    """Found by the review agent. The two bases beside an intron are the same two on
    either strand, so the strand has to be compared as well."""
    summary = control_summary(tmp_path, GENE, sam_line(16, 1001, "50=100N100=100N50="))
    control = summary["control_at_annotated_genes"]["junctions"]
    assert (control["exact"], control["no_row_at_gene"]) == (0, 2)
    assert summary["candidates"]["rows_in_other_states_that_are_not_at_the_annotated_gene"] == {
        "intron_like": 2
    }
    # and in a table that says "at the gene" for such a row, the summary still looks
    table = HEADER.replace("\tjunction_position", "") + "g\tt\t1\tc\t+\t1101\t1600\t500\n"
    (tmp_path / "annotation.tsv").write_text(table)
    for strand, contig, outcome in (
        ("+", "c", "exact"),
        ("-", "c", "intron_elsewhere_in_gene"),
        ("+", "d", "intron_elsewhere_in_gene"),
    ):
        rows = row("t", 1, 1100, 1601, "intron_like", strand=strand, contig=contig)
        (tmp_path / "rows.tsv").write_text("\t".join(COLUMNS) + "\n" + rows)
        done = run(
            "junction_table_summary.py",
            tmp_path / "annotation.tsv",
            tmp_path / "rows.tsv",
            tmp_path / "out",
        )
        assert done.returncode == 0, done.stderr
        control = json.loads((tmp_path / "out.summary.json").read_text())
        assert control["control_at_annotated_genes"]["junctions"][outcome] == 1, (strand, contig)


def test_the_weaker_flank_is_reported_as_the_junction_script_measured_it(tmp_path):
    """Found by the review agent. Ten of the 30 bases of a flank lie beyond a jump of the
    alignment. The script's threshold saw 20 of 30, and the summary said 1.0."""
    table = HEADER + "g\tt\t1\t40\tc\t+\t9041\t9540\t500\n"
    summary = control_summary(tmp_path, table, sam_line(0, 1001, "20=500N80="))
    assert summary["candidates"]["rows"] == 1
    assert summary["candidates"]["rows_by_identity_of_the_weaker_flank"] == {"0.6": 1}


def test_the_aligner_itself_shows_a_second_copy_of_half_a_flank(tmp_path):
    """The same check as in the locus tests, with the minimap2 program in place of its
    Python module. It runs where the program is installed."""
    if shutil.which("minimap2") is None:
        pytest.skip("needs the minimap2 program")
    done = run("flank_rival_check.py", tmp_path)
    assert done.returncode == 0, done.stderr
    result = json.loads(done.stdout)
    assert len(result["with_every_chain"]) == 2 and len(result["without"]) == 1


@pytest.mark.parametrize("gene_first", [True, False])
def test_the_control_does_not_depend_on_the_order_of_the_records(tmp_path, gene_first):
    """Found by the review agent. With a reverse alignment that has the same first
    position and gap before the gene's own, the junction script dropped the gene's row,
    and the control counted no row at the gene."""
    table = HEADER + "g\tt\t1\t50\tc\t+\t1051\t1150\t100\n"
    gene, reverse = sam_line(0, 1001, "50=100N50="), sam_line(272, 900, "50=100N1X49=")
    summary = control_summary(tmp_path, table, gene + reverse if gene_first else reverse + gene)
    control = summary["control_at_annotated_genes"]["junctions"]
    assert {name: n for name, n in control.items() if n} == {"exact": 1}
    assert summary["rows"] == 2
    # the intron at the junction, and the same junction with the intron two bases aside
    moved = sam_line(256, 1001, "50=2X100N48=")
    summary = control_summary(tmp_path, table, gene + moved if gene_first else moved + gene)
    control = summary["control_at_annotated_genes"]["junctions"]
    assert {name: n for name, n in control.items() if n} == {"exact": 1}
    assert summary["rows"] == 1
