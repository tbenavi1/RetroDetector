"""The script that sets a result beside the panel of Bai et al.

Every table of results in these tests is made up. The panel is the real one, read from
its frozen folder, and nothing here sets a result of the project beside it.
"""

import csv
import importlib.util
import json
import shutil
import subprocess
import sys
from collections import defaultdict
from pathlib import Path

import pytest

TRUTH = Path(__file__).resolve().parents[1] / "docs/dev/truth-sets"
SCRIPT = TRUTH / "bai_panel_match.py"
PANEL = TRUTH / "bai-panel-curation"


def load():
    spec = importlib.util.spec_from_file_location("bai_panel_match", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def panel_table(name: str) -> list[dict[str, str]]:
    with open(PANEL / name, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


ENTRIES = {row["entry"]: row for row in panel_table("entries.tsv")}
JUNCTIONS = panel_table("junctions.tsv")
SPANS = {(row["entry"], row["role"]): row for row in panel_table("genes.tsv")}


def annotation() -> tuple[str, dict[str, tuple[str, str]]]:
    """A junction table that holds every intron of the panel, and where each one is."""
    introns: dict[str, set] = defaultdict(set)
    for junction in JUNCTIONS:
        introns[junction["parent_transcript_id"]].add(
            (junction["intron_contig"], int(junction["intron_first"]), int(junction["intron_last"]))
        )
    lines = [
        "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
        "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length"
    ]
    number = {}
    gene = {junction["parent_transcript_id"]: junction["parent_gene_id"] for junction in JUNCTIONS}
    for transcript, found in sorted(introns.items()):
        for index, (contig, first, last) in enumerate(sorted(found), 1):
            number[(transcript, contig, first, last)] = str(index)
            values = (gene[transcript], transcript, index, 100 * index, contig, "+", first, last)
            lines.append("\t".join(map(str, (*values, last - first + 1, 100, 100))))
    where = {
        junction["junction"]: (
            junction["parent_transcript_id"],
            number[
                (
                    junction["parent_transcript_id"],
                    junction["intron_contig"],
                    int(junction["intron_first"]),
                    int(junction["intron_last"]),
                )
            ],
        )
        for junction in JUNCTIONS
    }
    return "\n".join(lines) + "\n", where


TABLE, WHERE = annotation()
ROW_HEADER = (
    "gene_id\ttranscript_id\tjunction_index\tcontig\tstrand\tleft_position\tright_position\t"
    "state\tset_aside\n"
)
(INTRON_36,) = [
    j["junction"] for j in JUNCTIONS if j["entry"] == "36" and j["junction_shows"] == "intron"
]
RETROCOPY_36 = sorted(
    j["junction"] for j in JUNCTIONS if j["entry"] == "36" and j["junction_shows"] == "retrocopy"
)
BETWEEN = {j["junction"] for j in JUNCTIONS if j["junction_interval"].startswith("between:")}
LOW = {
    j["junction"]: int(j["junction_interval"].split("-")[0])
    for j in JUNCTIONS
    if j["junction"] not in BETWEEN
}


def a_row(
    junction: str,
    low: int,
    state: str = "no_intron",
    aside: str = ".",
    gap: int = 0,
    other_strand: bool = False,
) -> str:
    """A row of the junction of the panel, at the retrogene of its entry and on its strand."""
    entry = junction.split(".")[0]
    transcript, index = WHERE[junction]
    contig = ENTRIES[entry]["retrogene_contig"]
    strand = ENTRIES[entry]["retrogene_strand"]
    if other_strand:
        strand = "-" if strand == "+" else "+"
    values = ("g", transcript, index, contig, strand, low, low + 1 + gap, state, aside)
    return "\t".join(map(str, values)) + "\n"


def between(junction: str) -> int:
    """The base that the junction of the panel lies directly after, for a ``between``."""
    (found,) = [j for j in JUNCTIONS if j["junction"] == junction]
    assert found["junction_interval"].startswith("between:"), found["junction_interval"]
    return int(found["junction_interval"][8:].split("|")[0])


def run(tmp_path, *arguments):
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, arguments)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
    )


def out_table(path: Path, key: str) -> dict[str, dict[str, str]]:
    with open(path, newline="") as handle:
        return {row[key]: row for row in csv.DictReader(handle, delimiter="\t")}


# ---- the panel and its intervals


def test_the_panel_is_read_only_as_the_curator_froze_it(tmp_path):
    module = load()
    panel = module.load_panel(PANEL)
    assert len(panel["entries"]) == 97 and len(panel["junctions"]) == 200
    copy = tmp_path / "panel"
    shutil.copytree(PANEL, copy)
    with open(copy / "entries.tsv", "a") as handle:
        handle.write("\n")
    with pytest.raises(SystemExit, match="entries.tsv is not the file that the curator froze"):
        module.load_panel(copy)
    with open(copy / "SHA256SUMS", "a") as handle:
        handle.write("\n")
    with pytest.raises(SystemExit, match="is not the list that the curator froze"):
        module.load_panel(copy)


def test_where_a_junction_of_the_panel_can_lie():
    module = load()
    assert module.junction_points("between:18454874|18454875") == (18454874, 18454874)
    # anywhere from just before the first base to just after the last one
    assert module.junction_points("6067809-6067865") == (6067808, 6067865)
    for wrong in ("between:5|7", "9-3", "somewhere"):
        with pytest.raises(SystemExit):
            module.junction_points(wrong)
    # every interval of the panel is of one of the two forms, inside its retrogene
    for junction in JUNCTIONS:
        first, last = module.junction_points(junction["junction_interval"])
        entry = ENTRIES[junction["entry"]]
        assert int(entry["retrogene_start"]) - 1 <= first <= last <= int(entry["retrogene_end"])


def test_a_place_as_the_legacy_table_writes_it():
    module = load()
    assert module.a_place("2L:300-100") == ("2L", 100, 300)
    assert module.a_place("NT_033779.5:18454649-18455419") == ("NT_033779.5", 18454649, 18455419)
    with pytest.raises(SystemExit):
        module.a_place("2L")


# ---- rows of the assembly method


def rows_inputs(tmp_path, rows: str, aside: dict | None = None, uninformative=None, more=""):
    (tmp_path / "table.tsv").write_text(TABLE + more)
    (tmp_path / "rows.tsv").write_text(ROW_HEADER + rows)
    lines = ["transcript_id\tjunction_index\tjunction_informative\tset_aside"]
    added = {tuple(line.split("\t")[1:3]) for line in more.splitlines()}
    for where in sorted(set(WHERE.values()) | added):
        informative = "no" if where in (uninformative or ()) else "yes"
        lines.append("\t".join((*where, informative, (aside or {}).get(where, "."))))
    (tmp_path / "per_junction.tsv").write_text("\n".join(lines) + "\n")
    return ["rows", "rows.tsv", "per_junction.tsv", "table.tsv"]


def test_rows_at_the_junctions_of_an_entry(tmp_path):
    # entry 2 has three junctions that the panel shows joined, each between two bases
    rows = (
        a_row("2.1", between("2.1"))  # exactly there
        + a_row("2.2", between("2.2") + 3)  # three bases to the side
        # the same junction with something between its exons, by its upper side
        + a_row("2.2", between("2.2") - 600 + 9, state="intron_like", gap=600)
        + a_row("2.3", between("2.3") + 11)  # too far: elsewhere in the retrogene
        # entry 4: a row with its intron, and nothing else
        + a_row("4.1", LOW["4.1"], state="intron_like", gap=900)
    )
    done = run(tmp_path, *rows_inputs(tmp_path, rows), "out")
    assert done.returncode == 0, done.stderr
    junctions = out_table(tmp_path / "out.junctions.tsv", "junction")
    assert len(junctions) == 200
    assert (junctions["2.1"]["result"], junctions["2.1"]["distance"]) == ("joined", "0")
    assert (junctions["2.2"]["result"], junctions["2.2"]["distance"]) == ("joined", "3")
    assert junctions["2.2"]["states_at_the_junction"] == "intron_like;no_intron"
    assert junctions["2.3"]["result"] == "row_elsewhere_in_the_retrogene"
    assert junctions["4.1"]["result"] == "row_in_another_state"
    assert junctions["3.2"]["result"] == "no_row"
    assert junctions["2.1"]["annotation_junctions"] == ":".join(WHERE["2.1"])
    assert {line["junctions_of_other_genes"] for line in junctions.values()} == {"."}
    assert {line["joined_rows_of_other_genes"] for line in junctions.values()} == {"0"}
    assert {line["informative"] for line in junctions.values()} == {"yes"}
    entries = out_table(tmp_path / "out.entries.tsv", "entry")
    assert len(entries) == 97
    two = entries["2"]
    assert (two["outcome"], two["junctions_show_retrocopy"]) == ("verified", "3")
    assert two["retrocopy_junctions_joined"] == "2"
    assert two["retrocopy_junctions_joined_exactly"] == "1"
    assert two["retrocopy_junctions_joined_within_3"] == "2"
    assert two["retrocopy_junctions_elsewhere"] == "1"
    assert two["found_by_a_junction"] == "yes"
    assert entries["4"]["found_by_a_junction"] == "no"
    assert entries["3"]["found_by_a_junction"] == "no"
    # an entry without a junction that shows a retrocopy cannot be found this way
    assert entries["1"]["junctions_spanned"] == "0" and entries["1"]["found_by_a_junction"] == "."
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["mode"] == "rows" and summary["tolerance"] == 10
    assert summary["entries_by_outcome"] == {
        "verified": 65,
        "ambiguous": 13,
        "intron_present": 0,
        "not_assessable": 19,
    }
    assert summary["entries_with_mixed_junction_evidence"] == ["36"]
    assert summary["retrocopy_junctions"]["all"] == 185
    assert summary["retrocopy_junctions"]["joined"] == 2
    assert summary["retrocopy_junctions"]["joined_exactly"] == 1
    assert summary["retrocopy_junctions"]["eligible"] == 185
    assert summary["rule_version"] == 1
    assert summary["introns_that_another_gene_has_as_well"] == 0
    assert summary["retrocopy_junctions"]["intron_only_under_another_gene"] == 0
    assert summary["found_by_a_junction"]["verified"] == {"no": 64, "yes": 1}
    assert summary["found_by_a_junction"]["not_assessable"] == {".": 19}
    # the strict reading leaves out the three verified entries whose parent no list holds
    strict = summary["found_by_a_junction"]["verified_without_the_parents_that_no_list_holds"]
    assert sum(strict.values()) == 62
    assert set(summary["inputs_sha256"]) == {"rows", "per_junction", "junction_table"}
    # a comparison is not written over
    again = run(tmp_path, "rows", "rows.tsv", "per_junction.tsv", "table.tsv", "out")
    assert again.returncode != 0 and "is not written over" in again.stderr


def test_a_junction_that_the_panel_gives_as_a_stretch(tmp_path):
    # a junction of the panel that lies somewhere in a stretch of bases
    name = sorted(LOW, key=lambda j: tuple(map(int, j.split("."))))[0]
    (found,) = [j for j in JUNCTIONS if j["junction"] == name]
    first, last = (int(value) for value in found["junction_interval"].split("-"))
    rows = a_row(name, first - 1) + a_row(name, last)
    done = run(tmp_path, *rows_inputs(tmp_path, rows), "ends")
    assert done.returncode == 0, done.stderr
    line = out_table(tmp_path / "ends.junctions.tsv", "junction")[name]
    assert (line["result"], line["distance"], line["rows_at_the_junction"]) == ("joined", "0", "2")
    (tmp_path / "far").mkdir()
    done = run(tmp_path / "far", *rows_inputs(tmp_path / "far", a_row(name, last + 4)), "out")
    assert done.returncode == 0, done.stderr
    line = out_table(tmp_path / "far/out.junctions.tsv", "junction")[name]
    assert (line["result"], line["distance"]) == ("joined", "4")


CONTIG_2 = ENTRIES["2"]["retrogene_contig"]
STRAND_2 = ENTRIES["2"]["retrogene_strand"]


def test_rows_that_do_not_count(tmp_path):
    transcript, index = WHERE["2.1"]
    here = between("2.1")
    rows = (
        # a row that is set aside for a short exon is not a joined junction
        a_row("2.1", here, aside="short_adjacent_exon")
        # a row of the same junction on another contig, at the same numbers
        + f"g\t{transcript}\t{index}\tchrOther\t{STRAND_2}\t{here}\t{here + 1}\tno_intron\t.\n"
        # a row of another junction at the place of this one
        + f"g\tNM_none.1\t1\t{CONTIG_2}\t{STRAND_2}\t{here}\t{here + 1}\tno_intron\t.\n"
    )
    arguments = rows_inputs(tmp_path, rows, aside={(transcript, index): "short_adjacent_exon"})
    done = run(tmp_path, *arguments, "out")
    assert done.returncode == 0, done.stderr
    line = out_table(tmp_path / "out.junctions.tsv", "junction")["2.1"]
    assert (line["result"], line["set_aside"], line["rows_at_the_junction"]) == (
        "joined_in_a_row_that_is_set_aside",
        "yes",
        "1",
    )
    entry = out_table(tmp_path / "out.entries.tsv", "entry")["2"]
    assert entry["retrocopy_junctions_set_aside"] == "1" and entry["found_by_a_junction"] == "no"
    assert entry["retrocopy_junctions_eligible"] == "2"
    # an entry whose junctions are all set aside or too short to tell is not a miss
    (tmp_path / "all").mkdir()
    three = {WHERE[name] for name in ("2.1", "2.2", "2.3")}
    arguments = rows_inputs(
        tmp_path / "all",
        "",
        aside={WHERE["2.1"]: "short_adjacent_exon"},
        uninformative=three - {WHERE["2.1"]},
    )
    done = run(tmp_path / "all", *arguments, "out")
    assert done.returncode == 0, done.stderr
    entry = out_table(tmp_path / "all/out.entries.tsv", "entry")["2"]
    assert entry["retrocopy_junctions_uninformative"] == "2"
    assert (entry["retrocopy_junctions_eligible"], entry["found_by_a_junction"]) == ("0", ".")
    # the two tables must be of one run
    lines = (tmp_path / "all/per_junction.tsv").read_text().splitlines()
    kept = [line for line in lines if line.split("\t")[:2] != list(WHERE["2.1"])]
    (tmp_path / "all/per_junction.tsv").write_text("\n".join(kept) + "\n")
    done = run(tmp_path / "all", *arguments, "other")
    assert done.returncode != 0 and "The two tables must be of one run" in done.stderr


def test_a_row_on_the_other_strand_is_not_the_junction_found(tmp_path):
    # the junctions of entry 2, joined exactly where the panel has them, on the strand
    # that the retrogene is not on
    rows = "".join(a_row(name, between(name), other_strand=True) for name in ("2.1", "2.2", "2.3"))
    # and a junction of entry 3 on both strands
    rows += a_row("3.2", between("3.2")) + a_row("3.2", between("3.2"), other_strand=True)
    done = run(tmp_path, *rows_inputs(tmp_path, rows), "out")
    assert done.returncode == 0, done.stderr
    junctions = out_table(tmp_path / "out.junctions.tsv", "junction")
    line = junctions["2.1"]
    assert (line["result"], line["distance"], line["rows_at_the_junction"]) == (
        "joined_on_the_other_strand",
        ".",
        "0",
    )
    assert line["joined_rows_on_the_other_strand"] == "1"
    assert line["retrogene_strand"] == ENTRIES["2"]["retrogene_strand"]
    assert (junctions["3.2"]["result"], junctions["3.2"]["joined_rows_on_the_other_strand"]) == (
        "joined",
        "1",
    )
    entries = out_table(tmp_path / "out.entries.tsv", "entry")
    assert entries["2"]["retrocopy_junctions_joined_on_the_other_strand"] == "3"
    assert (entries["2"]["retrocopy_junctions_joined"], entries["2"]["found_by_a_junction"]) == (
        "0",
        "no",
    )
    assert entries["3"]["found_by_a_junction"] == "yes"
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["retrocopy_junctions"]["joined"] == 1
    assert summary["retrocopy_junctions"]["joined_on_the_other_strand"] == 3
    # a strand that is neither is refused
    (tmp_path / "rows.tsv").write_text(ROW_HEADER + rows.replace("\t+\t", "\t.\t", 1))
    done = run(tmp_path, "rows", "rows.tsv", "per_junction.tsv", "table.tsv", "again")
    assert done.returncode != 0 and "a strand that is not + or -" in done.stderr


def with_the_intron_of(junction: str, gene: str, transcript: str) -> str:
    """A line of a junction table: another transcript with the intron of a panel junction."""
    (found,) = [j for j in JUNCTIONS if j["junction"] == junction]
    first, last = int(found["intron_first"]), int(found["intron_last"])
    values = (gene, transcript, 1, 100, found["intron_contig"], "+", first, last)
    return "\t".join(map(str, (*values, last - first + 1, 100, 100))) + "\n"


def a_row_of(transcript: str, junction: str, low: int) -> str:
    return a_row(junction, low).replace("\t".join(WHERE[junction]), f"{transcript}\t1")


def test_only_a_transcript_of_the_curated_parent_makes_a_junction_found(tmp_path):
    parent = ENTRIES["2"]["parent_gene_id"]
    # another gene and a second isoform of the parent, both with the intron of 2.1,
    # and another gene alone with the intron of 3.2
    more = (
        with_the_intron_of("2.1", "Dmel_other", "NM_other.1")
        + with_the_intron_of("2.1", parent, "NM_isoform.1")
        + with_the_intron_of("3.2", "Dmel_other", "NM_other.2")
    )
    here = between("2.1")
    # the only row at 2.1 is of the other gene, exactly there and on the right strand
    folder = tmp_path / "other"
    folder.mkdir()
    rows = a_row_of("NM_other.1", "2.1", here) + a_row_of("NM_other.2", "3.2", between("3.2"))
    done = run(folder, *rows_inputs(folder, rows, more=more), "out")
    assert done.returncode == 0, done.stderr
    line = out_table(folder / "out.junctions.tsv", "junction")["2.1"]
    assert (line["result"], line["distance"], line["joined_rows_of_other_genes"]) == (
        "no_row",
        ".",
        "1",
    )
    assert line["annotation_junctions"] == f"{':'.join(WHERE['2.1'])};NM_isoform.1:1"
    assert (line["junctions_of_other_genes"], line["other_genes"]) == ("NM_other.1:1", "Dmel_other")
    entries = out_table(folder / "out.entries.tsv", "entry")
    assert entries["2"]["found_by_a_junction"] == "no"
    assert entries["3"]["found_by_a_junction"] == "no"
    summary = json.loads((folder / "out.summary.json").read_text())
    assert summary["retrocopy_junctions"]["joined"] == 0
    assert summary["retrocopy_junctions"]["joined_only_in_a_row_of_another_gene"] == 2
    assert summary["introns_that_another_gene_has_as_well"] == 2
    # the row of a second isoform of the parent is the junction found
    folder = tmp_path / "isoform"
    folder.mkdir()
    rows = a_row_of("NM_isoform.1", "2.1", here + 2)
    done = run(folder, *rows_inputs(folder, rows, more=more), "out")
    assert done.returncode == 0, done.stderr
    line = out_table(folder / "out.junctions.tsv", "junction")["2.1"]
    assert (line["result"], line["distance"], line["joined_rows_of_other_genes"]) == (
        "joined",
        "2",
        "0",
    )
    assert out_table(folder / "out.entries.tsv", "entry")["2"]["found_by_a_junction"] == "yes"
    # an intron that the junction table has under another gene alone
    folder = tmp_path / "only"
    folder.mkdir()
    arguments = rows_inputs(folder, a_row_of("NM_other.2", "3.2", between("3.2")), more=more)
    kept = [
        text
        for text in (folder / "table.tsv").read_text().splitlines()
        if tuple(text.split("\t")[1:3]) != WHERE["3.2"]
    ]
    (folder / "table.tsv").write_text("\n".join(kept) + "\n")
    done = run(folder, *arguments, "out")
    assert done.returncode == 0, done.stderr
    line = out_table(folder / "out.junctions.tsv", "junction")["3.2"]
    assert (line["result"], line["annotation_junctions"]) == ("intron_only_under_another_gene", ".")
    assert line["joined_rows_of_other_genes"] == "1"
    entry = out_table(folder / "out.entries.tsv", "entry")["3"]
    assert entry["retrocopy_junctions_only_under_another_gene"] == "1"
    summary = json.loads((folder / "out.summary.json").read_text())
    assert summary["retrocopy_junctions"]["intron_only_under_another_gene"] == 1


def test_a_stretch_of_the_retrogene_between_two_exons_is_no_place_for_a_junction(tmp_path):
    # junction 36.2: the retrogene kept an intron of 57 bases there, 6067809 to 6067865
    (kept,) = [j for j in JUNCTIONS if j["junction"] == INTRON_36]
    assert (kept["junction_interval"], kept["junction_shows"]) == ("6067809-6067865", "intron")
    module = load()
    first, last = module.junction_points(kept["junction_interval"])
    wanted = {
        # joined in the middle of the kept intron
        a_row(INTRON_36, first + 28): "joined_inside_the_stretch",
        # joined at one of its ends
        a_row(INTRON_36, first + 2): "joined_at_an_end_of_the_stretch",
        a_row(INTRON_36, last): "joined_at_an_end_of_the_stretch",
        # a joined row with three bases between its two sides, 6067853 and 6067857: the
        # upper of its two junction bases, 6067856, is nine from the upper end
        a_row(INTRON_36, last - 12, gap=3): "joined_at_an_end_of_the_stretch",
        a_row(INTRON_36, first + 11, gap=3): "joined_inside_the_stretch",
        a_row(INTRON_36, first - 13, gap=3): "joined_at_an_end_of_the_stretch",
        a_row(INTRON_36, first - 14, gap=3): "nothing_at_the_stretch",
        # the two exons with the kept intron between them
        a_row(INTRON_36, first, state="other_gap", gap=57): "gap_between_the_ends_of_the_stretch",
        a_row(INTRON_36, first + 3, state="intron_like", gap=52): (
            "gap_between_the_ends_of_the_stretch"
        ),
        # a gap that is not the stretch, a row that is set aside, and the other strand
        a_row(INTRON_36, first, state="other_gap", gap=20): "nothing_at_the_stretch",
        a_row(INTRON_36, first + 28, aside="short_adjacent_exon"): "nothing_at_the_stretch",
        a_row(INTRON_36, first + 28, other_strand=True): "nothing_at_the_stretch",
        "": "nothing_at_the_stretch",
    }
    for number, (rows, result) in enumerate(wanted.items()):
        folder = tmp_path / str(number)
        folder.mkdir()
        done = run(folder, *rows_inputs(folder, rows), "out")
        assert done.returncode == 0, done.stderr
        line = out_table(folder / "out.junctions.tsv", "junction")[INTRON_36]
        assert (line["result"], line["distance"]) == (result, "."), rows
        entry = out_table(folder / "out.entries.tsv", "entry")["36"]
        # it is never a junction found, of the entry or beside it
        assert (entry["other_junctions_joined"], entry["found_by_a_junction"]) == ("0", "no")
        assert entry["junctions_at_a_stretch"] == result
        summary = json.loads((folder / "out.summary.json").read_text())
        # junction 86.2 is over a stretch as well, and has no row here
        assert summary["other_junctions"]["nothing_at_the_stretch"] == 1 + (
            result == "nothing_at_the_stretch"
        )
        assert summary["other_junctions"][result] >= 1
        assert summary["retrocopy_junctions"]["joined"] == 0
    # the gap between the ends counts before a joined row beside it
    rows = a_row(INTRON_36, first + 28) + a_row(INTRON_36, first, state="other_gap", gap=57)
    folder = tmp_path / "both"
    folder.mkdir()
    assert run(folder, *rows_inputs(folder, rows), "out").returncode == 0
    line = out_table(folder / "out.junctions.tsv", "junction")[INTRON_36]
    assert line["result"] == "gap_between_the_ends_of_the_stretch"
    # every junction of the panel over a stretch longer than the tolerance shows no retrocopy
    wide = [
        j["junction"]
        for j in JUNCTIONS
        if (points := module.junction_points(j["junction_interval"]))[1] - points[0] > 10
    ]
    assert sorted(wide) == ["36.2", "86.2"]
    assert all(j["junction_shows"] != "retrocopy" for j in JUNCTIONS if j["junction"] in wide)


def test_an_intron_that_the_junction_table_does_not_hold(tmp_path):
    arguments = rows_inputs(tmp_path, a_row("2.1", between("2.1")))
    transcript, index = WHERE["2.2"]
    kept = [line for line in TABLE.splitlines() if line.split("\t")[1:3] != [transcript, index]]
    (tmp_path / "table.tsv").write_text("\n".join(kept) + "\n")
    done = run(tmp_path, *arguments, "out")
    assert done.returncode == 0, done.stderr
    line = out_table(tmp_path / "out.junctions.tsv", "junction")["2.2"]
    assert (line["result"], line["annotation_junctions"], line["set_aside"]) == (
        "intron_not_in_the_junction_table",
        ".",
        ".",
    )
    assert (
        out_table(tmp_path / "out.entries.tsv", "entry")["2"][
            "retrocopy_junctions_not_in_the_table"
        ]
        == "1"
    )
    # positions that are not the first and last base of the intron are refused
    wrong = TABLE.splitlines()
    fields = wrong[1].split("\t")
    fields[8] = str(int(fields[8]) + 1)
    (tmp_path / "table.tsv").write_text("\n".join([wrong[0], "\t".join(fields), *wrong[2:]]) + "\n")
    done = run(tmp_path, *arguments, "other")
    assert done.returncode != 0 and "are not the first and last base" in done.stderr


PLACE_HEADER = "place_id\tcontig\tstart\tend\tgene_ids\tmembers\tset_aside\n"


def a_place(name: str, entry: str, gene: str, aside: str = ".", shift: int = 0) -> str:
    span = SPANS[(entry, "retrogene")]
    start, end = int(span["start"]) + shift, int(span["end"]) + shift
    return f"{name}\t{span['contig']}\t{start}\t{end}\t{gene}\tNM_x.1:1\t{aside}\n"


def test_places_at_the_retrogene_and_what_other_assemblies_hold(tmp_path):
    parent = {entry: ENTRIES[entry]["parent_gene_id"] for entry in ENTRIES}
    places = (
        a_place("p2", "2", f"Dmel_other;{parent['2']}")
        + a_place("p2b", "2", "Dmel_other", shift=40)
        # at entry 3 only a place of another gene, and at entry 4 only one that is set aside
        + a_place("p3", "3", "Dmel_other")
        + a_place("p4", "4", parent["4"], aside="short_adjacent_exon")
        # the parent of entry 5, far from its retrogene
        + a_place("p5", "5", parent["5"], shift=10_000_000)
    )
    (tmp_path / "places.tsv").write_text("# flank=500\n" + PLACE_HEADER + places)
    (tmp_path / "iso1.tsv").write_text("place_id\tstate\np2\toccupied\np3\tunknown\n")
    (tmp_path / "a4.tsv").write_text("place_id\tstate\np3\toccupied\n")
    arguments = rows_inputs(tmp_path, a_row("2.1", between("2.1")))
    arguments += ["out", "--places", "places.tsv", "--alleles", "iso1=iso1.tsv"]
    done = run(tmp_path, *arguments, "--alleles", "a4=a4.tsv")
    assert done.returncode == 0, done.stderr
    entries = out_table(tmp_path / "out.entries.tsv", "entry")
    assert entries["2"]["place_at_the_retrogene"] == "place_of_the_parent"
    assert (entries["2"]["places"], entries["2"]["state_in_iso1"]) == ("p2", "occupied")
    assert entries["2"]["state_in_a4"] == "not_in_the_table"
    assert entries["2"]["genes_of_the_places"] == f"{parent['2']};Dmel_other"
    assert entries["3"]["place_at_the_retrogene"] == "place_of_another_gene"
    assert entries["3"]["state_in_iso1"] == "."
    assert entries["4"]["place_at_the_retrogene"] == "place_that_is_set_aside"
    assert entries["5"]["place_at_the_retrogene"] == "no_place"
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["place_at_the_retrogene"]["verified"] == {
        "no_place": 62,
        "place_of_another_gene": 1,
        "place_of_the_parent": 1,
        "place_that_is_set_aside": 1,
    }
    assert summary["state_in_iso1"]["verified"] == {".": 64, "occupied": 1}
    assert set(summary["inputs_sha256"]) == {
        "rows",
        "per_junction",
        "junction_table",
        "places",
        "alleles:iso1",
        "alleles:a4",
    }
    done = run(tmp_path, *rows_inputs(tmp_path, ""), "x", "--alleles", "iso1=iso1.tsv")
    assert done.returncode != 0 and "--alleles needs --places" in done.stderr


# ---- support of the detector


def test_support_for_the_junctions_of_the_parent(tmp_path):
    (tmp_path / "table.tsv").write_text(TABLE)
    header = (
        "transcript_id\tjunction_index\tmolecules\tsupporting_molecules\tmeets_min_support\t"
        "met_min_support_before\tresolved_meets_min_support\n"
    )
    lines = [
        ("2.1", 30, 28, "yes", "yes", "yes"),
        # called before the genome evidence, and not after it
        ("2.2", 14, 3, "no", "yes", "no"),
        # called only with molecules of which nothing is known
        (RETROCOPY_36[0], 12, 12, "yes", "yes", "no"),
        # the junction of entry 36 that shows an intron in the panel
        (INTRON_36, 50, 40, "yes", "yes", "yes"),
    ]
    text = "".join("\t".join(map(str, (*WHERE[line[0]], *line[1:]))) + "\n" for line in lines)
    (tmp_path / "support.tsv").write_text(header + text)
    done = run(tmp_path, "support", "support.tsv", "table.tsv", "out")
    assert done.returncode == 0, done.stderr
    junctions = out_table(tmp_path / "out.junctions.tsv", "junction")
    assert (junctions["2.1"]["result"], junctions["2.1"]["supporting_molecules"]) == (
        "called",
        "28",
    )
    assert junctions["2.2"]["result"] == "support_below_the_minimum"
    assert (junctions["2.2"]["molecules"], junctions["2.2"]["met_min_support_before"]) == (
        "14",
        "yes",
    )
    assert junctions["2.3"]["result"] == "no_support"
    entries = out_table(tmp_path / "out.entries.tsv", "entry")
    assert entries["2"]["parent_detected"] == "yes"
    assert entries["2"]["retrocopy_junctions_called"] == "1"
    assert entries["2"]["retrocopy_junctions_called_before_the_genome_evidence"] == "2"
    assert entries["2"]["retrocopy_junctions_below_the_minimum"] == "1"
    assert entries["2"]["retrocopy_junctions_without_support"] == "1"
    # the junction that shows an intron in the panel is counted apart
    assert entries["36"]["retrocopy_junctions_called"] == "1"
    assert entries["36"]["other_junctions_called"] == "1"
    assert entries["36"]["mixed_junction_evidence"] == "yes"
    assert entries["3"]["parent_detected"] == "no" and entries["1"]["parent_detected"] == "."
    assert entries["3"]["parent_detected_on_resolved"] == "no"
    assert entries["1"]["parent_detected_on_resolved"] == "."
    # a junction of the table without a row was measured, and had nothing
    assert (junctions["2.3"]["met_min_support_before"], junctions["2.3"]["molecules"]) == (
        "no",
        "0",
    )
    assert junctions["2.3"]["resolved_meets_min_support"] == "no"
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert summary["retrocopy_junctions"] == {
        "all": 185,
        "called": 2,
        "support_below_the_minimum": 1,
        "no_support": 182,
        "intron_not_in_the_junction_table": 0,
    }
    assert summary["parent_detected"]["verified"] == {"no": 63, "yes": 2}
    assert summary["parent_detected_on_resolved"]["verified"] == {"no": 64, "yes": 1}
    assert junctions["2.1"]["resolved_meets_min_support"] == "yes"
    assert entries["2"]["parent_detected_on_resolved"] == "yes"
    assert (entries["36"]["parent_detected"], entries["36"]["parent_detected_on_resolved"]) == (
        "yes",
        "no",
    )
    # a support table of the evidence stage has no column of molecules before
    (tmp_path / "plain.tsv").write_text(
        "transcript_id\tjunction_index\tsupporting_molecules\tmeets_min_support\n"
        + "\t".join((*WHERE["2.1"], "28", "yes"))
        + "\n"
    )
    done = run(tmp_path, "support", "plain.tsv", "table.tsv", "plain")
    assert done.returncode == 0, done.stderr
    line = out_table(tmp_path / "plain.junctions.tsv", "junction")["2.1"]
    assert (line["molecules"], line["met_min_support_before"]) == (".", ".")
    assert line["resolved_meets_min_support"] == "."
    # what it does not measure is a dot, for the entry that it detects as for any other
    plain = out_table(tmp_path / "plain.entries.tsv", "entry")
    assert (plain["2"]["parent_detected"], plain["2"]["parent_detected_on_resolved"]) == (
        "yes",
        ".",
    )
    assert plain["2"]["retrocopy_junctions_called_on_resolved"] == "."
    assert {line["parent_detected_on_resolved"] for line in plain.values()} == {"."}
    said = json.loads((tmp_path / "plain.summary.json").read_text())
    assert "parent_detected_on_resolved" not in said
    assert said["the_table_tells_resolved_support"] is False
    # a table of the genome evidence without a row measures it, and found nothing
    (tmp_path / "empty.tsv").write_text(header)
    done = run(tmp_path, "support", "empty.tsv", "table.tsv", "empty")
    assert done.returncode == 0, done.stderr
    said = json.loads((tmp_path / "empty.summary.json").read_text())
    assert said["the_table_tells_resolved_support"] is True
    assert said["parent_detected_on_resolved"]["verified"] == {"no": 65}
    assert said["parent_detected"]["verified"] == {"no": 65}
    empty = out_table(tmp_path / "empty.junctions.tsv", "junction")["2.1"]
    assert (empty["result"], empty["resolved_meets_min_support"], empty["molecules"]) == (
        "no_support",
        "no",
        "0",
    )
    # an entry whose introns the junction table does not hold is not a miss
    kept = [
        line
        for line in TABLE.splitlines()
        if tuple(line.split("\t")[1:3]) not in {WHERE[name] for name in ("2.1", "2.2", "2.3")}
    ]
    (tmp_path / "fewer.tsv").write_text("\n".join(kept) + "\n")
    done = run(tmp_path, "support", "support.tsv", "fewer.tsv", "fewer")
    assert done.returncode == 0, done.stderr
    fewer = out_table(tmp_path / "fewer.entries.tsv", "entry")["2"]
    assert fewer["parent_detected"] == "intron_not_in_the_junction_table"
    assert fewer["parent_detected_on_resolved"] == "intron_not_in_the_junction_table"
    assert (
        fewer["retrocopy_junctions_in_the_table"],
        fewer["retrocopy_junctions_not_in_the_table"],
    ) == (
        "0",
        "3",
    )
    said = json.loads((tmp_path / "fewer.summary.json").read_text())
    assert said["parent_detected"]["verified"]["intron_not_in_the_junction_table"] == 1
    # a junction table without the places of the introns cannot be compared
    (tmp_path / "legacy.tsv").write_text("gene_id\ttranscript_id\tjunction_index\ng\tt\t1\n")
    done = run(tmp_path, "support", "support.tsv", "legacy.tsv", "legacy")
    assert done.returncode != 0 and "missing columns contig" in done.stderr


# ---- calls of the legacy workflow


def a_call(
    gene: str, parent_of: str, at: str, reads: int, names: str = "contig", shift: int = 0
) -> str:
    """A line of the final results table: a copy of the parent of one entry at the
    retrogene of another."""
    parent, retrogene = SPANS[(parent_of, "parent")], SPANS[(at, "retrogene")]
    first = f"{parent[names]}:{parent['start']}-{parent['end']}"
    start, end = int(retrogene["start"]) + shift, int(retrogene["end"]) + shift
    second = f"{retrogene[names]}:{start}-{end}"
    return (
        "\t".join((gene, first, second, "tx:1-900", "+", "900", "90.0", "95.0", str(reads))) + "\n"
    )


def test_calls_of_the_legacy_workflow(tmp_path):
    calls = (
        # the parent of entry 2 at the retrogene of entry 2, by the names of the arms
        a_call("A", "2", "2", 25, names="arm")
        # another gene at the retrogene of entry 3
        + a_call("B", "2", "3", 12)
        # the parent of entry 4, somewhere else
        + a_call("C", "4", "4", 40, shift=5_000_000)
    )
    (tmp_path / "final.tsv").write_text(calls)
    done = run(tmp_path, "calls", "final.tsv", "out")
    assert done.returncode == 0, done.stderr
    entries = out_table(tmp_path / "out.entries.tsv", "entry")
    assert entries["2"]["call"] == "call_at_the_retrogene_of_the_parent"
    assert (entries["2"]["genes_called"], entries["2"]["most_reads"]) == ("A", "25")
    # the copy of the parent of entry 2 at another place is counted for entry 2 as well
    assert entries["2"]["calls_of_the_parent_elsewhere"] == "1"
    assert entries["3"]["call"] == "call_at_the_retrogene_of_another_gene"
    assert entries["4"]["call"] == "parent_called_elsewhere_only"
    assert entries["5"]["call"] == "no_call"
    assert not (tmp_path / "out.junctions.tsv").exists()
    summary = json.loads((tmp_path / "out.summary.json").read_text())
    assert (summary["calls"], summary["calls_at_a_retrogene_of_the_panel"]) == (3, 2)
    assert summary["calls_on_a_contig_that_the_panel_names"] == 3
    # names of contigs that the panel does not know are an error, and not a table of misses
    line = "A\tchrQ:1-5\tchrQ:9-20\ttx:1-900\t+\t900\t90.0\t95.0\t5\n"
    (tmp_path / "named.tsv").write_text(line)
    done = run(tmp_path, "calls", "named.tsv", "named")
    assert done.returncode != 0 and "The names are not understood" in done.stderr
    assert summary["call"]["verified"]["call_at_the_retrogene_of_the_parent"] == 1
    (tmp_path / "short.tsv").write_text("A\t2L:1-5\t2L:9-20\n")
    done = run(tmp_path, "calls", "short.tsv", "short")
    assert done.returncode != 0 and "expected 9 columns" in done.stderr
