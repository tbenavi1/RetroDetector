"""The scripts of run specification 003, tried on simulated data before the cluster run.

``docs/dev/run-specs/003`` holds five small scripts that the HPC run uses on real
alignments. Here they run on a simulation in which the answers are known.
"""

from __future__ import annotations

import csv
import io
import json
import os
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
        # the legacy tables hold neither the strand nor the length of the transcript,
        # which the last exon needs
        for column in mine:
            if column not in ("strand", "left_exon_length", "right_exon_length"):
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


def groups(run, tmp_path: Path) -> tuple[Path, Path]:
    """Legacy-style group files: gene017 clusters at its parent, genes with events do not."""
    with_events = {event.gene_id for event in run.simulation.events}
    (tmp_path / "same").write_text("gene017\tx\n")
    (tmp_path / "diff").write_text("".join(f"{gene}\tx\n" for gene in sorted(with_events)))
    return tmp_path / "same", tmp_path / "diff"


def reach(run, out: Path, prefix: Path, tmp_path: Path, *options, **kwargs):
    same, diff = groups(run, tmp_path)
    return script(
        "junction_reach.py",
        out / "s.junction_evidence.tsv",
        out / "s.junction_support.tsv",
        prefix,
        "--same",
        same,
        "--diff",
        diff,
        *options,
        **{"stdin": "".join(run.sam_lines), **kwargs},
    )


def by_junction(path: Path) -> dict[tuple[str, str], dict[str, str]]:
    return {(r["transcript_id"], r["junction_index"]): r for r in read_table(path)}


def test_reach_separates_parent_reads_from_copies(replay, tmp_path):
    run, _work, _converted, out = replay
    if run.mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {run.mappy_version}")
    reach(run, out, tmp_path / "new/dir/reach", tmp_path)  # the directory is created
    rows = by_junction(tmp_path / "new/dir/reach.junctions.tsv")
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
    summary = json.loads((tmp_path / "new/dir/reach.summary.json").read_text())
    assert summary["reach_only"] is False
    assert summary["cigars_read"] == summary["supporting_records"] > 200
    assert summary["groups"]["parent_only"] == {
        "junctions_with_support": 1,
        "called_junctions": 1,
        "called_with_median_reach_15_or_less": 1,
        "still_called_counting_only_reach_over_15": 0,
        "still_called_counting_only_reach_over_20": 0,
        "still_called_counting_only_reach_over_30": 0,
        "still_called_counting_only_reach_over_50": 0,
    }
    distant = summary["groups"]["distant"]
    assert distant["called_with_median_reach_15_or_less"] == 0
    assert distant["still_called_counting_only_reach_over_15"] >= distant["called_junctions"] - 1


def test_reach_refuses_a_stream_that_is_not_the_one_it_was_made_from(replay, tmp_path):
    """A truncated or different stream must not give a result that looks complete."""
    run, _work, _converted, out = replay
    supporting = sorted(
        {int(row["record_number"]) for row in read_table(out / "s.junction_evidence.tsv")}
    )
    lines = run.sam_lines

    def refused(stdin: str, message: str) -> None:
        result = reach(run, out, tmp_path / "bad", tmp_path, stdin=stdin, check=False)
        assert result.returncode != 0 and message in result.stderr, result.stderr
        assert not (tmp_path / "bad.junctions.tsv").exists()

    # ends just before the first supporting record: no CIGAR at all
    refused("".join(lines[: supporting[0] - 1]), "supporting records are not in the SAM input")
    # ends before the last one
    refused("".join(lines[: supporting[-1] - 1]), "1 of ")
    # nothing at all
    refused("", "supporting records are not in the SAM input")
    # one supporting record with the same read and transcript at another position
    number = supporting[0]
    fields = lines[number - 1].split("\t")
    fields[3] = str(int(fields[3]) + 500)
    moved = [*lines[: number - 1], "\t".join(fields), *lines[number:]]
    refused("".join(moved), f"record {number} of the SAM input does not match")
    # the same with another flag, and with a CIGAR that ends elsewhere
    fields = lines[number - 1].split("\t")
    fields[1] = str(int(fields[1]) ^ 16)
    refused("".join([*lines[: number - 1], "\t".join(fields), *lines[number:]]), "does not match")
    fields = lines[number - 1].split("\t")
    fields[5] = fields[5] + "7D3M"
    refused("".join([*lines[: number - 1], "\t".join(fields), *lines[number:]]), "does not match")
    # records in another order
    refused("".join(reversed(lines)), "does not match")


def test_reach_alone_is_asked_for_explicitly(replay, tmp_path):
    run, _work, _converted, out = replay
    reach(run, out, tmp_path / "only", tmp_path, "--reach-only", stdin="")
    summary = json.loads((tmp_path / "only.summary.json").read_text())
    assert summary["reach_only"] is True and summary["cigars_read"] == 0
    rows = read_table(tmp_path / "only.junctions.tsv")
    assert {row["median_indel_bases"] for row in rows} == {"."}
    reach(run, out, tmp_path / "full", tmp_path)
    full = read_table(tmp_path / "full.junctions.tsv")
    assert [row["median_reach"] for row in rows] == [row["median_reach"] for row in full]


def test_reach_counts_mismatches_when_the_cigar_marks_them(tmp_path):
    evidence = tmp_path / "e.tsv"
    columns = (
        "record_number read_group read_name flag gene_id transcript_id junction_index "
        "junction_position alignment_start alignment_end"
    ).split()
    rows = [(1, "", "r1", 0, "g", "t", 1, 50, 41, 200), (2, "", "r2", 16, "g", "t", 1, 50, 1, 62)]
    evidence.write_text(
        "\t".join(columns) + "\n" + "".join("\t".join(map(str, row)) + "\n" for row in rows)
    )
    support = tmp_path / "s.tsv"
    support.write_text("transcript_id\tjunction_index\tmeets_min_support\nt\t1\tno\n")
    sam = (
        "r1\t0\tt\t41\t60\t3=1X2=1I2=1D1=150=\t*\t0\t0\t*\t*\n"
        "r2\t16\tt\t1\t60\t50=5=2X5=\t*\t0\t0\t*\t*\n"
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


@pytest.mark.parametrize("first", ["ends_at_the_junction", "starts_at_the_junction"])
def test_records_of_equal_reach_give_the_same_result_in_either_order(tmp_path, first):
    """HPC run 003: a sorted and an unsorted BAM gave different indel medians at 12 junctions."""
    columns = (
        "record_number read_group read_name flag gene_id transcript_id junction_index "
        "junction_position alignment_start alignment_end"
    ).split()
    # two records of one molecule, each reaching 10 bases past the junction at base 50.
    # One has 2 indel bases in its short stretch, and the other has none.
    records = {
        "starts_at_the_junction": (
            ("", "r1", 0, "g", "t", 1, 50, 41, 200),
            "r1\t0\tt\t41\t60\t3=1X2=1I2=1D1=150=\t*\t0\t0\t*\t*\n",
        ),
        "ends_at_the_junction": (
            ("", "r1", 256, "g", "t", 1, 50, 1, 60),
            "r1\t256\tt\t1\t60\t60=\t*\t0\t0\t*\t*\n",
        ),
    }
    order = [first, *(name for name in records if name != first)]
    evidence = tmp_path / "e.tsv"
    evidence.write_text(
        "\t".join(columns)
        + "\n"
        + "".join(
            "\t".join(map(str, (number, *records[name][0]))) + "\n"
            for number, name in enumerate(order, 1)
        )
    )
    support = tmp_path / "s.tsv"
    support.write_text("transcript_id\tjunction_index\tmeets_min_support\nt\t1\tno\n")
    sam = "".join(records[name][1] for name in order)
    script("junction_reach.py", evidence, support, tmp_path / "out", stdin=sam)
    (row,) = read_table(tmp_path / "out.junctions.tsv")
    assert (row["molecules"], row["median_reach"]) == ("1", "10")
    # the record that starts first on the transcript is used, whichever came first
    assert (row["median_indel_bases"], row["median_mismatches"]) == ("0", "0")


@pytest.mark.parametrize("first", ["clean", "with_indels"])
def test_records_at_the_same_place_give_the_same_result_in_either_order(tmp_path, first):
    """Two secondary records of one molecule can share start, end, and flag."""
    columns = (
        "record_number read_group read_name flag gene_id transcript_id junction_index "
        "junction_position alignment_start alignment_end"
    ).split()
    row = ("", "r1", 256, "g", "t", 1, 50, 41, 200)
    cigars = {"clean": "160=", "with_indels": "3=1I1D156="}
    order = [first, *(name for name in cigars if name != first)]
    evidence = tmp_path / "e.tsv"
    evidence.write_text(
        "\t".join(columns)
        + "\n"
        + "".join("\t".join(map(str, (number, *row))) + "\n" for number in (1, 2))
    )
    support = tmp_path / "s.tsv"
    support.write_text("transcript_id\tjunction_index\tmeets_min_support\nt\t1\tno\n")
    sam = "".join(f"r1\t256\tt\t41\t60\t{cigars[name]}\t*\t0\t0\t*\t*\n" for name in order)
    script("junction_reach.py", evidence, support, tmp_path / "out", stdin=sam)
    (found,) = read_table(tmp_path / "out.junctions.tsv")
    assert (found["molecules"], found["median_reach"]) == ("1", "10")
    # the record with fewer indel bases in its short stretch is used, whichever came first
    assert found["median_indel_bases"] == "0"


@pytest.fixture(scope="module")
def genome_alignments(replay, tmp_path_factory):
    """Genome alignments of the reads chosen for the read-level check."""
    mappy = pytest.importorskip("mappy")
    run, _work, converted, out = replay
    work = tmp_path_factory.mktemp("introns")
    tables = (converted, out / "s.junction_evidence.tsv", out / "s.junction_support.tsv")
    script("intron_in_reads.py", "names", *tables, work / "introns")
    names = (work / "introns.read_names.txt").read_text().split()
    genome = mappy.Aligner(str(run.root / "sim/reference.fa"), preset="map-hifi")
    chosen = [run.reads[name] for name in names if run.reads[name].source == "genome"]
    return run, tables, work, names, sam_lines_from_minimap2(genome, chosen)


def test_parent_reads_hold_the_intron_and_copy_reads_do_not(genome_alignments, tmp_path):
    """The read-level check: genome alignments of the reads that support a junction."""
    run, tables, work, names, lines = genome_alignments
    if run.mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {run.mappy_version}")
    assert len(names) > 200
    same, diff = groups(run, tmp_path)
    reach(run, tables[1].parent, tmp_path / "reach", tmp_path)
    script(
        "intron_in_reads.py",
        "classify",
        *tables,
        work / "introns",
        "--reach",
        tmp_path / "reach.junctions.tsv",
        stdin="".join(lines),
    )
    rows = by_junction(work / "introns.junctions.tsv")
    artifact = rows[("tx017", "4")]
    assert (artifact["reads_examined"], artifact["intron_present"]) == ("23", "23")
    assert artifact["majority"] == "intron_present"
    by_label = {event.label: event for event in run.simulation.events}
    for label in ("ref_full_forward", "nonref_hom_full", "nonref_het_near_parent"):
        event = by_label[label]
        if event.transcript_id == "tx009":
            continue
        for junction in event.retained_junctions:
            row = rows.get((event.transcript_id, str(junction.index)))
            if row is None:  # called junctions only
                continue
            assert row["no_genome_alignment"] == "0"
            if label == "nonref_het_near_parent":
                # the copy is 1,500 bases from its parent, so a 3 kb read can hold the
                # copy and an intron of the parent gene at once
                both = int(row["intron_present"]) + int(row["conflicting"])
                assert both < int(row["reads_examined"]) / 2
            else:
                assert row["intron_present"] == "0", (label, junction.index, row)
                assert row["majority"] == "mapped_elsewhere"
    summary = json.loads((work / "introns.summary.json").read_text())
    assert summary["junctions_by_majority"]["intron_present"] >= 1
    assert summary["junctions_by_majority"]["mapped_elsewhere"] >= 10
    assert sum(summary["junctions_by_majority"].values()) == summary["junctions"] == len(rows)
    # every called junction is in exactly one cell of the cross table
    cross = summary["junctions_by_group_reach_and_majority"]
    assert sum(cell["junctions"] for cell in cross.values()) == summary["junctions"]
    assert cross["parent_only, median reach 15 or less"]["intron_present"] == 1
    assert cross["parent_only, median reach 15 or less"]["junctions"] == 1
    short_distant = cross.get("distant, median reach 15 or less", {"junctions": 0})
    assert short_distant["junctions"] == 0


def test_classify_reads_the_name_file_and_never_writes_it(genome_alignments):
    """samtools reads this file in the same pipeline, so it must not be rewritten."""
    _run, tables, work, _names, lines = genome_alignments
    names = work / "introns.read_names.txt"
    before = names.read_bytes()
    os.utime(names, ns=(1_000_000_000, 1_000_000_000))
    identity = (names.stat().st_ino, names.stat().st_mtime_ns)
    script("intron_in_reads.py", "classify", *tables, work / "introns", stdin="".join(lines))
    assert (names.stat().st_ino, names.stat().st_mtime_ns) == identity
    assert names.read_bytes() == before
    # a name file made with other settings is refused
    other = work / "other"
    script("intron_in_reads.py", "names", *tables, other, "--max-reads", "5")
    result = script(
        "intron_in_reads.py", "classify", *tables, other, stdin="".join(lines), check=False
    )
    assert result.returncode != 0 and "Run the 'names' mode again" in result.stderr
    result = script(
        "intron_in_reads.py", "classify", *tables, work / "absent", stdin="", check=False
    )
    assert result.returncode != 0 and "Run the 'names' mode first" in result.stderr


def test_a_read_without_a_genome_record_is_not_called_a_copy(genome_alignments, tmp_path):
    _run, tables, work, names, lines = genome_alignments
    # an empty genome stream is an error, not a table full of copies
    result = script(
        "intron_in_reads.py", "classify", *tables, work / "introns", stdin="", check=False
    )
    assert result.returncode != 0 and "no mapped record of any of the" in result.stderr
    # leave out every genome record of the reads behind one junction, and unmap one more
    evidence = read_table(tables[1])
    dropped = {
        r["read_name"]
        for r in evidence
        if (r["transcript_id"], r["junction_index"]) == ("tx017", "4")
    }
    kept = [line for line in lines if line.split("\t")[0] not in dropped]
    unmapped = f"{sorted(dropped)[0]}\t4\t*\t0\t0\t*\t*\t0\t0\t*\t*\n"
    script(
        "intron_in_reads.py", "classify", *tables, work / "introns", stdin="".join(kept) + unmapped
    )
    row = by_junction(work / "introns.junctions.tsv")[("tx017", "4")]
    assert (row["no_genome_alignment"], row["mapped_elsewhere"], row["intron_present"]) == (
        "23",
        "0",
        "0",
    )
    assert row["majority"] == "no_genome_alignment"
    summary = json.loads((work / "introns.summary.json").read_text())
    assert summary["chosen_reads"] - summary["chosen_reads_with_a_mapped_genome_record"] == 23
    assert summary["read_junction_pairs"]["no_genome_alignment"] >= 23


def test_called_junctions_without_evidence_are_refused(genome_alignments, tmp_path):
    """An evidence table that is incomplete, or from another run, must not shrink the report."""
    _run, tables, _work, _names, lines = genome_alignments
    junctions, evidence, support = tables
    rows = evidence.read_text().splitlines(keepends=True)
    header = rows[0].rstrip("\n").split("\t")
    at = (header.index("transcript_id"), header.index("junction_index"))
    partial = tmp_path / "partial.tsv"
    partial.write_text(
        "".join(
            row
            for number, row in enumerate(rows)
            if number == 0 or (row.split("\t")[at[0]], row.split("\t")[at[1]]) != ("tx017", "4")
        )
    )
    for mode, stdin in (("names", None), ("classify", "".join(lines))):
        result = script(
            "intron_in_reads.py",
            mode,
            junctions,
            partial,
            support,
            tmp_path / "out",
            stdin=stdin,
            check=False,
        )
        assert result.returncode != 0
        assert "1 of " in result.stderr and "tx017 junction 4" in result.stderr
        assert list(tmp_path.glob("out*")) == []
    # no called junction at all is a valid, empty result
    none = tmp_path / "none.tsv"
    none.write_text(support.read_text().replace("\tyes\n", "\tno\n"))
    script("intron_in_reads.py", "names", junctions, evidence, none, tmp_path / "empty")
    assert (tmp_path / "empty.read_names.txt").read_text() == ""
    script(
        "intron_in_reads.py", "classify", junctions, evidence, none, tmp_path / "empty", stdin=""
    )
    summary = json.loads((tmp_path / "empty.summary.json").read_text())
    assert summary["junctions"] == 0 and summary["chosen_reads"] == 0


def test_one_genome_alignment_is_classified_by_what_it_shows():
    sys.path.insert(0, str(SCRIPTS))
    try:
        from intron_in_reads import classify, combine
    finally:
        sys.path.remove(str(SCRIPTS))
    # an intron at 101 to 200
    assert classify("300M", 1, 101, 200) == "intron_present"
    assert classify("100M100D100M", 1, 101, 200) == "intron_deleted"
    assert classify("100M100N100M", 1, 101, 200) == "intron_deleted"
    assert classify("100M", 1, 101, 200) is None  # stops at the exon end
    assert classify("110M", 1, 101, 200) == "unclear"  # ten bases into the intron
    assert classify("125M", 1, 101, 200) == "intron_present"  # ends inside the intron
    assert classify("100M90D110M", 1, 101, 200) == "intron_deleted"  # 10 bases aligned
    assert classify("50M", 400, 101, 200) is None
    # intron sequence is enough for this class, even without an end of the intron. The
    # class says that much and no more.
    assert classify("20M", 501, 101, 1100) == "intron_present"
    # both at once: neither conclusion is drawn
    assert classify("100M60D140M", 1, 101, 200) == "conflicting"  # 40 aligned, 60 deleted
    assert classify("120M980D100M", 1, 101, 1100) == "conflicting"  # the review's example
    assert classify("120M30D950M", 1, 101, 1100) == "intron_present"  # a small deletion
    # a 5-base intron: present when all of it is aligned
    assert classify("200M", 1, 101, 105) == "intron_present"
    assert classify("100M5D100M", 1, 101, 105) == "intron_deleted"
    # several alignments of one read over the same intron
    assert combine(set()) == "mapped_elsewhere"
    assert combine({"unclear"}) == "unclear"
    assert combine({"intron_present", "unclear"}) == "intron_present"
    assert combine({"intron_deleted", "unclear"}) == "intron_deleted"
    assert combine({"intron_present", "intron_deleted"}) == "conflicting"
    assert combine({"conflicting", "intron_present"}) == "conflicting"


def test_the_two_presets_are_compared_junction_by_junction(replay, long_read_run, tmp_path):
    run, _work, converted, out = replay
    if run.mappy_version != "2.31":
        pytest.skip(f"measured with minimap2 2.31, this is {run.mappy_version}")
    hifi = long_read_run(ARTIFACT_SEED, preset="map-hifi")
    write_junction_evidence(io.StringIO("".join(hifi.sam_lines)), converted, tmp_path / "out", "s")
    reach(run, out, tmp_path / "ont", tmp_path)
    reach(hifi, tmp_path / "out/s", tmp_path / "hifi", tmp_path)
    final = tmp_path / "final.tsv"
    final.write_text("gene001\tx\ngene017\tx\nno_such_gene\tx\n")
    script(
        "compare_presets.py",
        tmp_path / "ont.junctions.tsv",
        tmp_path / "hifi.junctions.tsv",
        tmp_path / "cmp/presets",
        "--names",
        "ont",
        "hifi",
        "--final",
        final,
    )
    result = json.loads((tmp_path / "cmp/presets.json").read_text())
    # the junction of the gene without any event is called with map-ont only
    assert result["by_group"]["parent_only"] == {
        "called_in_ont": 1,
        "of_those_called_in_hifi": 0,
        "of_those_with_support_but_not_called_in_hifi": 0,
        "of_those_without_support_in_hifi": 1,
        "called_in_hifi_and_not_in_ont": 0,
    }
    distant = result["by_group"]["distant"]
    assert distant["of_those_called_in_hifi"] >= distant["called_in_ont"] - 2
    assert result["runs"]["ont"]["called_junctions"] > result["runs"]["hifi"]["called_junctions"]
    lost = read_table(tmp_path / "cmp/presets.lost.tsv")
    assert ("tx017", "4", "parent_only", "23", ".") in {
        (
            r["transcript_id"],
            r["junction_index"],
            r["group"],
            r["ont_molecules"],
            r["hifi_molecules"],
        )
        for r in lost
    }
    genes = result["genes_of_the_final_table"]
    assert genes["genes"] == 3
    # the same name for both runs would keep one and hide the difference
    again = script(
        "compare_presets.py",
        tmp_path / "ont.junctions.tsv",
        tmp_path / "hifi.junctions.tsv",
        tmp_path / "cmp/same",
        "--names",
        "same",
        "same",
        check=False,
    )
    assert again.returncode != 0 and "different names" in again.stderr
    assert not (tmp_path / "cmp/same.json").exists()
    assert genes["with_a_called_junction_in_ont"] - genes["with_a_called_junction_in_hifi"] == 1


def test_the_steps_run_as_written_in_a_fresh_directory(genome_alignments, long_read_run, tmp_path):
    """The command lines of the specification, with ``cat`` in place of ``samtools view``.

    This guards the argument order and the directories the specification relies on. It
    runs under ``set -euo pipefail`` in an empty directory, as the specification asks.
    """
    run, _tables, _work, _names, genome_lines = genome_alignments
    hifi = long_read_run(ARTIFACT_SEED, preset="map-hifi")
    reference = run.root / "ref/annotation"
    same, diff = groups(run, tmp_path)
    (tmp_path / "ont.sam").write_text("".join(run.sam_lines))
    (tmp_path / "hifi.sam").write_text("".join(hifi.sam_lines))
    (tmp_path / "genome.sam").write_text("".join(genome_lines))
    (tmp_path / "final.tsv").write_text("gene001\tx\n")
    work = tmp_path / "fresh"
    work.mkdir()
    steps = f"""
set -euo pipefail
mkdir -p replay compare reach introns presets
S={SCRIPTS}
python $S/legacy_junction_table.py {reference}/annotation.legacy.junctions.tsv \
    {reference}/annotation.legacy.introns.tsv > legacy.junctions.tsv
for run in ont hifi; do
    cat ../$run.sam | python -m retrodetector.cli junction-evidence \
        --junctions legacy.junctions.tsv --outdir replay --prefix $run
    cat ../$run.sam | python $S/junction_reach.py \
        replay/$run/$run.junction_evidence.tsv replay/$run/$run.junction_support.tsv \
        reach/$run --same {same} --diff {diff}
    out=replay/$run/$run
    TABLES="legacy.junctions.tsv $out.junction_evidence.tsv $out.junction_support.tsv"
    python $S/intron_in_reads.py names $TABLES introns/$run
    cat ../genome.sam | python $S/intron_in_reads.py classify $TABLES introns/$run \
        --reach reach/$run.junctions.tsv
done
python $S/compare_with_legacy.py {run.root}/spanned \
    replay/ont/ont.junction_evidence.tsv compare/ont
python $S/compare_presets.py reach/ont.junctions.tsv reach/hifi.junctions.tsv \
    presets/ont_vs_hifi --names ont hifi --final ../final.tsv
"""
    environment = {**os.environ, "PATH": f"{Path(sys.executable).parent}:{os.environ['PATH']}"}
    result = subprocess.run(
        ["bash", "-c", steps], cwd=work, capture_output=True, text=True, env=environment
    )
    assert result.returncode == 0, result.stderr[-2000:]
    written = sorted(str(path.relative_to(work)) for path in work.rglob("*") if path.is_file())
    for expected in (
        "compare/ont.json",
        "introns/hifi.summary.json",
        "introns/ont.junctions.tsv",
        "introns/ont.read_names.txt",
        "presets/ont_vs_hifi.gained.tsv",
        "presets/ont_vs_hifi.json",
        "presets/ont_vs_hifi.lost.tsv",
        "reach/hifi.summary.json",
        "reach/ont.junctions.tsv",
    ):
        assert expected in written, expected
    assert json.loads((work / "compare/ont.json").read_text())["identical"] is True
    # with pipefail, a failing first command stops the script, and nothing is reported
    broken = steps.replace(
        "cat ../$run.sam | python $S/junction_reach.py", "false | python $S/junction_reach.py"
    )
    again = tmp_path / "again"
    again.mkdir()
    result = subprocess.run(
        ["bash", "-c", broken], cwd=again, capture_output=True, text=True, env=environment
    )
    assert result.returncode != 0
    assert not (again / "reach/ont.junctions.tsv").exists()
    assert not (again / "presets").exists() or not list((again / "presets").iterdir())
