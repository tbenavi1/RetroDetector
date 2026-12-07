"""The scripts of run specification 003, tried on simulated data before the cluster run.

``docs/dev/run-specs/003`` holds four small scripts that the HPC run uses on real
alignments. Here they run on a simulation in which the answers are known.
"""

from __future__ import annotations

import csv
import io
import json
import subprocess
import sys
from pathlib import Path

import pytest
from conftest import sam_lines_from_minimap2

from retrodetector.junction_evidence import write_junction_evidence

SCRIPTS = Path(__file__).resolve().parents[1] / "docs/dev/run-specs/003"
ARTIFACT_SEED = 14


def script(name: str, *arguments, stdin: str | None = None, check: bool = True):
    return subprocess.run(
        [sys.executable, str(SCRIPTS / name), *(str(a) for a in arguments)],
        input=stdin,
        capture_output=True,
        text=True,
        check=check,
    )


def read_table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


@pytest.fixture(scope="module")
def replay(long_read_run, tmp_path_factory):
    """The steps of the specification on one simulation."""
    run = long_read_run(ARTIFACT_SEED)
    work = tmp_path_factory.mktemp("spec003")
    reference = run.root / "ref/annotation"
    converted = work / "legacy.junctions.tsv"
    result = script(
        "legacy_junction_table.py",
        reference / "annotation.legacy.junctions.tsv",
        reference / "annotation.legacy.introns.tsv",
    )
    converted.write_text(result.stdout)
    write_junction_evidence(io.StringIO("".join(run.sam_lines)), converted, work / "out", "s")
    return run, work, converted, work / "out/s"


def test_the_legacy_tables_convert_to_the_table_of_prepare_annotation(replay):
    run, _work, converted, _out = replay
    ours = read_table(run.root / "ref/annotation/annotation.junctions.tsv")
    theirs = read_table(converted)
    assert len(theirs) == len(ours) > 50
    for mine, legacy in zip(ours, theirs, strict=True):
        assert legacy["strand"] == "."
        for column in mine:
            if column != "strand":
                assert legacy[column] == mine[column], column


def test_a_table_that_does_not_fit_is_refused(replay, tmp_path):
    run, _work, _converted, _out = replay
    reference = run.root / "ref/annotation"
    junctions = (reference / "annotation.legacy.junctions.tsv").read_text().splitlines()
    shorter = tmp_path / "shorter.tsv"
    shorter.write_text("\n".join(junctions[1:]) + "\n")
    result = script(
        "legacy_junction_table.py",
        shorter,
        reference / "annotation.legacy.introns.tsv",
        check=False,
    )
    assert result.returncode != 0 and "are not in" in result.stderr


def test_the_new_command_matches_the_legacy_script_on_these_alignments(replay, tmp_path):
    run, _work, _converted, out = replay
    legacy = run.root / "spanned"  # written by the legacy script in the fixture
    result = script(
        "compare_with_legacy.py", legacy, out / "s.junction_evidence.tsv", tmp_path / "same"
    )
    summary = json.loads((tmp_path / "same.json").read_text())
    assert summary["identical"] and summary["legacy_rows"] == summary["new_rows"] > 500
    assert result.returncode == 0
    # one row less on either side is noticed
    rows = legacy.read_text().splitlines(keepends=True)
    (tmp_path / "less.tsv").write_text("".join(rows[1:]))
    result = script(
        "compare_with_legacy.py",
        tmp_path / "less.tsv",
        out / "s.junction_evidence.tsv",
        tmp_path / "differs",
        check=False,
    )
    assert result.returncode == 1
    differs = json.loads((tmp_path / "differs.json").read_text())
    assert (differs["rows_only_in_new"], differs["rows_only_in_legacy"]) == (1, 0)
    assert len(read_table(tmp_path / "differs.only_new.tsv")) == 1


def test_reach_separates_parent_reads_from_copies(replay, tmp_path):
    run, _work, _converted, out = replay
    if run.mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {run.mappy_version}")
    with_events = {event.gene_id for event in run.simulation.events}
    (tmp_path / "same").write_text("gene017\tx\n")
    (tmp_path / "diff").write_text("".join(f"{gene}\tx\n" for gene in sorted(with_events)))
    script(
        "junction_reach.py",
        out / "s.junction_evidence.tsv",
        out / "s.junction_support.tsv",
        tmp_path / "reach",
        "--same",
        tmp_path / "same",
        "--diff",
        tmp_path / "diff",
        stdin="".join(run.sam_lines),
    )
    rows = {
        (r["transcript_id"], r["junction_index"]): r
        for r in read_table(tmp_path / "reach.junctions.tsv")
    }
    artifact = rows[("tx017", "4")]
    # 23 parent reads, each stopping 11 bases past the junction, with a gapped stretch
    assert (artifact["group"], artifact["molecules"], artifact["meets_min_support"]) == (
        "parent_only",
        "23",
        "yes",
    )
    assert float(artifact["median_reach"]) == 11 and artifact["molecules_reach_15_or_less"] == "23"
    assert float(artifact["median_indel_bases"]) == 2
    assert artifact["median_mismatches"] == "."  # this CIGAR does not mark mismatches
    for event in run.simulation.events:
        if event.kind != "retrocopy" or event.label == "two_copies_nonref":
            continue
        if event.transcript_id == "tx009":
            continue  # its junction 3 also collects parent reads
        for junction in event.retained_junctions:
            row = rows[(event.transcript_id, str(junction.index))]
            assert row["group"] == "distant"
            assert float(row["median_reach"]) > 30, (event.label, junction.index)
    summary = json.loads((tmp_path / "reach.summary.json").read_text())["groups"]
    assert summary["parent_only"] == {
        "junctions_with_support": 1,
        "called_junctions": 1,
        "called_with_median_reach_15_or_less": 1,
        "still_called_counting_only_reach_over_15": 0,
        "still_called_counting_only_reach_over_20": 0,
        "still_called_counting_only_reach_over_30": 0,
        "still_called_counting_only_reach_over_50": 0,
    }
    distant = summary["distant"]
    assert distant["called_with_median_reach_15_or_less"] == 0
    assert distant["still_called_counting_only_reach_over_15"] >= distant["called_junctions"] - 1


def test_reach_counts_mismatches_when_the_cigar_marks_them(tmp_path):
    evidence = tmp_path / "e.tsv"
    columns = (
        "record_number read_group read_name gene_id transcript_id junction_index "
        "junction_position alignment_start alignment_end"
    ).split()
    rows = [(1, "", "r1", "g", "t", 1, 50, 41, 200), (2, "", "r2", "g", "t", 1, 50, 1, 62)]
    evidence.write_text(
        "\t".join(columns) + "\n" + "".join("\t".join(map(str, row)) + "\n" for row in rows)
    )
    support = tmp_path / "s.tsv"
    support.write_text("transcript_id\tjunction_index\tmeets_min_support\nt\t1\tno\n")
    sam = (
        "r1\t0\tt\t41\t60\t3=1X2=1I2=1D1=150=\t*\t0\t0\t*\t*\n"
        "r2\t0\tt\t1\t60\t50=5=2X5=\t*\t0\t0\t*\t*\n"
    )
    script("junction_reach.py", evidence, support, tmp_path / "out", stdin=sam)
    (row,) = read_table(tmp_path / "out.junctions.tsv")
    # r1 reaches 10 on the left with 1 mismatch and 2 indel bases, r2 reaches 12 on the
    # right with 2 mismatches and no indel
    assert (row["molecules"], row["median_reach"], row["molecules_reach_15_or_less"]) == (
        "2",
        "11.0",
        "2",
    )
    assert (row["median_indel_bases"], row["median_mismatches"]) == ("1.0", "1.5")
    # records that are not the ones the evidence table was made from are refused
    result = script(
        "junction_reach.py", evidence, support, tmp_path / "bad", stdin=sam[::-1], check=False
    )
    assert result.returncode != 0


def test_parent_reads_hold_the_intron_and_copy_reads_do_not(replay, tmp_path):
    """The read-level check: genome alignments of the reads that support a junction."""
    mappy = pytest.importorskip("mappy")
    run, _work, converted, out = replay
    if run.mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {run.mappy_version}")
    arguments = (
        converted,
        out / "s.junction_evidence.tsv",
        out / "s.junction_support.tsv",
        tmp_path / "introns",
    )
    script("intron_in_reads.py", *arguments, "--names-only")
    names = set((tmp_path / "introns.read_names.txt").read_text().split())
    assert len(names) > 200
    genome = mappy.Aligner(str(run.root / "sim/reference.fa"), preset="map-hifi")
    chosen = [run.reads[name] for name in sorted(names) if run.reads[name].source == "genome"]
    script("intron_in_reads.py", *arguments, stdin="".join(sam_lines_from_minimap2(genome, chosen)))
    rows = {
        (r["transcript_id"], r["junction_index"]): r
        for r in read_table(tmp_path / "introns.junctions.tsv")
    }
    artifact = rows[("tx017", "4")]
    assert (artifact["reads_examined"], artifact["intron_present"]) == ("23", "23")
    by_label = {event.label: event for event in run.simulation.events}
    for label in ("ref_full_forward", "nonref_hom_full", "nonref_het_near_parent"):
        event = by_label[label]
        if event.transcript_id == "tx009":
            continue
        for junction in event.retained_junctions:
            row = rows.get((event.transcript_id, str(junction.index)))
            if row is None:  # called junctions only
                continue
            if label == "nonref_het_near_parent":
                # the copy is 1,500 bases from its parent, so a 3 kb read can hold the
                # copy and an intron of the parent gene at once
                assert int(row["intron_present"]) < int(row["reads_examined"]) / 2
            else:
                assert row["intron_present"] == "0", (label, junction.index, row)
    summary = json.loads((tmp_path / "introns.summary.json").read_text())
    assert summary["mostly_intron_present"] >= 1
    assert summary["mostly_not_at_parent"] >= 10


def test_one_genome_alignment_is_classified_by_what_it_shows():
    sys.path.insert(0, str(SCRIPTS))
    try:
        from intron_in_reads import classify
    finally:
        sys.path.remove(str(SCRIPTS))
    # an intron at 101 to 200
    assert classify("300M", 1, 101, 200) == "intron_present"
    assert classify("100M100D100M", 1, 101, 200) == "intron_deleted"
    assert classify("100M100N100M", 1, 101, 200) == "intron_deleted"
    assert classify("100M", 1, 101, 200) is None  # stops at the exon end
    assert classify("110M", 1, 101, 200) == "unclear"  # ten bases into the intron
    assert classify("125M", 1, 101, 200) == "intron_present"
    assert classify("100M60D140M", 1, 101, 200) == "intron_present"  # 40 intron bases aligned
    assert classify("50M", 400, 101, 200) is None
    # a 5-base intron: present when all of it is aligned
    assert classify("200M", 1, 101, 105) == "intron_present"
    assert classify("100M5D100M", 1, 101, 105) == "intron_deleted"
