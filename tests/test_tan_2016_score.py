"""The scoring script for the data of Tan et al. 2016, on made-up tables only.

Nothing of RetroDetector has been run on the nine lines, and these tests use no read of
them: the events are the real ones, and every count is invented.
"""

import csv
import hashlib
import json
import subprocess
import sys
from pathlib import Path

from retrodetector import __version__
from retrodetector.genome_evidence import INTRON_SUPPORT_COLUMNS, write_genome_evidence
from retrodetector.junction_evidence import write_junction_evidence

REPO = Path(__file__).resolve().parents[1]
FOLDER = REPO / "docs/dev/truth-sets/tan-2016"
SCRIPT = FOLDER / "score.py"
EVENTS = {}
with open(FOLDER / "assay_events.tsv", newline="") as _handle:
    for _row in csv.DictReader(_handle, delimiter="\t"):
        EVENTS[_row["event"]] = _row
LINES = sorted({row["line"] for row in EVENTS.values()})


def support_row(
    gene: str, intron: str, molecules: int, supporting: int, resolved: int = 0, informative="yes"
):
    contig, place = intron.split(":")
    start, end = place.split("-")
    row = dict.fromkeys(INTRON_SUPPORT_COLUMNS, "0")
    row.update(
        gene_id=gene,
        contig=contig,
        intron_start=start,
        intron_end=end,
        intron_length=str(int(end) - int(start) + 1),
        junction_informative=informative,
        junctions="t:1",
        molecules=str(molecules),
        elsewhere=str(resolved),
        unclear=str(supporting - resolved),
        parent_with_intron=str(molecules - supporting),
        supporting_molecules=str(supporting),
        resolved_molecules=str(resolved),
        unresolved_molecules=str(supporting - resolved),
    )
    return row


SETTINGS = {
    "retrodetector_version": __version__,
    "probe": 10,
    "slack": 10,
    "min_support": 10,
    "max_insertions": 10,
    "max_insertions_from": "evidence summary",
    "count_uninformative_junctions": False,
    "junction_overhang": 10,
    "junction_table_check": "same_as_the_evidence",
    "reference_check": "contigs_and_lengths_in_the_header",
    "junction_table_sha256": "ab" * 32,
    "evidence_table_check": "same_as_its_summary",
    "code_revision": "cd" * 20,
    "evidence_code_revision": "cd" * 20,
}


def summary_of(folder: Path, line: str, **changes) -> Path:
    """Write the summary of the run of a line again, for the table as it is now."""
    path = folder / "support" / line / f"{line}.genome_intron_support.tsv"
    rows = max(len(path.read_text().splitlines()) - 1, 0) if path.exists() else 0
    digest = hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else ""
    whole = SETTINGS | {
        "introns_with_support_before": rows,
        "sample": line,
        "evidence_sample": line,
        "intron_support_table_sha256": digest,
        # the lines table of these tests gives every line the one run R
        "reads_by_read_group": {"R": {"reads": 1}},
    }
    beside = path.with_name(f"{line}.genome_evidence.summary.json")
    beside.write_text(json.dumps(whole | changes))
    return beside


def write(folder: Path, tables: dict[str, list[dict]], states: dict[str, str] | None = None):
    """The tables of each line with the summary of its run, and the lines table of the
    preflight."""
    for line, rows in tables.items():
        path = folder / "support" / line / f"{line}.genome_intron_support.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(
                handle, INTRON_SUPPORT_COLUMNS, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(rows)
        summary_of(folder, line)
    with open(folder / "lines.tsv", "w") as out:
        out.write(
            "line\truns_used\truns_not_used\tpairs\tbases\tdepth_at_168_mb\tmate_lengths\tstate\n"
        )
        for line in LINES:
            state = (states or {}).get(line, "ok")
            out.write(f"{line}\tR\t.\t1\t1\t17.5\t45;75\t{state}\n")


def score(folder: Path, *more: str, events: Path | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--events", str(events or FOLDER / "assay_events.tsv")]
        + ["--lines", str(folder / "lines.tsv"), "--support", str(folder / "support")]
        + ["--out", str(folder / "score"), *more],
        capture_output=True,
        text=True,
    )


def refused(done: subprocess.CompletedProcess, folder: Path, words: str) -> bool:
    """Ended with an error that says ``words``, and wrote no result."""
    return done.returncode != 0 and words in done.stderr and not list(folder.glob("score.*"))


def read(folder: Path, name: str) -> list[dict[str, str]]:
    with open(folder / f"score.{name}.tsv", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def eligible(event: str) -> list[str]:
    return EVENTS[event]["eligible_introns"].split(";")


def candidates(event: str) -> list[str]:
    return EVENTS[event]["candidate_introns"].split(";")


def gene(event: str) -> str:
    return EVENTS[event]["gene_ids"]


def test_the_results_of_the_ten_events(tmp_path):
    other_intron = "NT_033779.5:100-900"
    tables = {
        # T01 is not eligible, whatever its candidates have. T03: seven supporting
        "303": [
            support_row(gene("T01"), candidates("T01")[0], 50, 50),
            support_row(gene("T03"), eligible("T03")[0], 9, 7, 2),
        ],
        # T02: twelve at one of its two eligible introns, and three at the other
        "399": [
            support_row(gene("T02"), eligible("T02")[0], 3, 3),
            support_row(gene("T02"), eligible("T02")[1], 14, 12, 4),
        ],
        # T04: ten molecules, of which nine hold the intron
        "714": [support_row(gene("T04"), eligible("T04")[0], 10, 1)],
        "380": [],  # T05: nothing at its intron
        # T06: its intron under another gene, and thirty at another intron of its gene.
        # Fifty more at an intron of eight bases, which cannot be judged, and one intron
        # whose molecules all hold it
        "859": [
            support_row("Dmel_other", eligible("T06")[0], 40, 40),
            support_row(gene("T06"), other_intron, 30, 30),
            support_row(gene("T06"), "NT_033779.5:2001-2008", 50, 50, informative="no"),
            support_row(gene("T06"), "NT_033779.5:3001-3900", 20, 0),
        ],
        "437": [support_row(gene("T08"), eligible("T08")[0], 10, 10)],
        "335": [support_row(gene("T09"), eligible("T09")[0], 2, 2)],
        # T10, the chimera: fifteen at an intron of one of its two genes
        "427": [support_row("Dmel_CG11924", "NT_033777.3:5-50", 15, 15)],
    }
    write(tmp_path, tables, {"306": "no_usable_run"})  # T07: its line has no usable run
    done = score(tmp_path)
    assert done.returncode == 0, done.stderr
    events = {row["event"]: row for row in read(tmp_path, "events")}
    results = {
        name: (row["result_at_10"], row["result_at_5"], row["result_at_2"])
        for name, row in events.items()
    }
    assert results == {
        "T01": ("not_assessable",) * 3,
        "T02": ("found",) * 3,
        "T03": ("below_the_cutoff", "found", "found"),
        "T04": ("below_the_cutoff",) * 3,
        "T05": ("zero",) * 3,
        "T06": ("zero",) * 3,
        "T07": ("not_assessable",) * 3,
        "T08": ("found",) * 3,
        "T09": ("below_the_cutoff", "below_the_cutoff", "found"),
        "T10": ("not_assessable",) * 3,
    }
    assert events["T02"]["most_supporting_at_an_eligible_intron"] == "12"
    assert events["T07"]["line_state"] == "no_usable_run"
    assert events["T03"]["depth_at_168_mb"] == "17.5" and events["T03"]["mate_lengths"] == "45;75"
    # every candidate intron is listed with its three counts, eligible or not
    introns = read(tmp_path, "introns")
    assert len(introns) == 11
    first = next(row for row in introns if row["event"] == "T01")
    assert (first["eligible"], first["before"], first["supporting"]) == ("no", "50", "50")
    third = next(row for row in introns if row["event"] == "T03")
    assert (third["before"], third["supporting"], third["resolved"]) == ("9", "7", "2")
    assert [row["before"] for row in introns if row["event"] == "T07"] == ["."]
    assert [row["supporting"] for row in introns if row["event"] == "T06"] == ["0"]
    # the weaker table: a gene can reach the cutoff where its event does not
    genes = {(row["event"], row["gene_id"]): row for row in read(tmp_path, "genes")}
    assert len(genes) == 11
    sixth = genes[("T06", gene("T06"))]
    assert (sixth["most_supporting_at_an_intron"], sixth["reaches_10"]) == ("30", "yes")
    assert (sixth["that_intron"], sixth["that_intron_informative"]) == (other_intron, "yes")
    # the intron that cannot be judged decides nothing and is counted apart, and an
    # intron without a supporting molecule is no intron with support
    assert sixth["introns_with_support"] == "1"
    assert sixth["uninformative_introns_with_support"] == "1"
    assert sixth["most_supporting_at_an_uninformative_intron"] == "50"
    assert genes[("T10", "Dmel_CG11924")]["reaches_10"] == "yes"
    assert genes[("T10", "Dmel_CG4799")]["most_supporting_at_an_intron"] == "0"
    assert genes[("T07", gene("T07"))]["reaches_10"] == "."
    summary = json.loads((tmp_path / "score.summary.json").read_text())
    assert summary["rule_version"] == 0 and summary["primary_cutoff"] == 10
    assert (summary["events"], summary["assessable"]) == (10, 7)
    assert summary["found"] == {"10": 2, "5": 3, "2": 4}
    assert summary["results_at_the_primary_cutoff"] == {
        "found": 2,
        "below_the_cutoff": 3,
        "zero": 2,
        "not_assessable": 3,
    }
    assert len(summary["sha256_of_what_was_read"]) == 2 + 2 * 8
    assert summary["genome_evidence_was_run_with"] == SETTINGS
    assert "2 of 10 events found at 10 molecules, 7 assessable" in done.stderr


def test_with_every_line_usable_eight_events_are_assessable(tmp_path):
    write(tmp_path, {line: [] for line in LINES})
    assert score(tmp_path).returncode == 0
    summary = json.loads((tmp_path / "score.summary.json").read_text())
    assert summary["assessable"] == 8
    assert summary["results_at_the_primary_cutoff"]["zero"] == 8


def test_a_gene_with_nothing_but_an_intron_that_cannot_be_judged(tmp_path):
    """The case of the review: twelve molecules at an intron of eight bases outside the
    assay. The package does not call it, and the weaker table does not either."""
    row = support_row(gene("T09"), "NT_033777.3:5001-5008", 12, 12, informative="no")
    write(tmp_path, {line: [row] if line == "335" else [] for line in LINES})
    assert score(tmp_path).returncode == 0
    (ninth,) = [found for found in read(tmp_path, "genes") if found["event"] == "T09"]
    assert (ninth["introns_with_support"], ninth["most_supporting_at_an_intron"]) == ("0", "0")
    assert (ninth["reaches_10"], ninth["reaches_2"], ninth["that_intron"]) == ("no", "no", ".")
    assert ninth["most_supporting_at_an_uninformative_intron"] == "12"


def all_usable(folder: Path, **changed) -> None:
    write(folder, {line: changed.get(f"line_{line}", []) for line in LINES})


def test_a_support_table_that_is_not_whole_gives_no_score(tmp_path):
    """The case of the review: T07 is found at ten, and its table is then replaced by an
    empty file or by another header. Neither may turn it into a zero."""
    row = support_row(gene("T07"), eligible("T07")[0], 10, 10)
    all_usable(tmp_path, line_306=[row])
    assert score(tmp_path).returncode == 0
    (seventh,) = [found for found in read(tmp_path, "events") if found["event"] == "T07"]
    assert seventh["result_at_10"] == "found"
    path = tmp_path / "support/306/306.genome_intron_support.tsv"
    whole = path.read_text()
    for text, words in (
        ("", "no column gene_id"),
        ("gene\tplace\n", "no column gene_id"),
        (whole.replace("supporting_molecules", "supporting"), "no column supporting_molecules"),
        (whole.replace("\t10\t", "\tten\t", 1), "not a whole number"),
        (whole.rstrip("\n").rsplit("\t", 3)[0] + "\n", "not as many fields"),
        (whole.replace("\tyes\t", "\tmaybe\t", 1), "junction_informative is 'maybe'"),
    ):
        for found in tmp_path.glob("score.*"):
            found.unlink()
        path.write_text(text)
        assert refused(score(tmp_path), tmp_path, words), (text[:40], words)
    # the same intron twice, in a table that says it has two rows
    path.write_text(whole + whole.splitlines()[1] + "\n")
    summary_of(tmp_path, "306")
    assert refused(score(tmp_path), tmp_path, "has two rows")
    # resolved molecules that are not those of the two resolved categories
    wrong = dict(row, elsewhere="10", unclear="0", resolved_molecules="0")
    wrong["unresolved_molecules"] = "10"
    all_usable(tmp_path, line_306=[wrong])
    assert refused(score(tmp_path), tmp_path, "do not add up")
    # counts that do not add up
    for name in ("molecules", "supporting_molecules", "resolved_molecules", "intron_length"):
        wrong = dict(row)
        wrong[name] = str(int(row[name]) + 1)
        all_usable(tmp_path, line_306=[wrong])
        done = score(tmp_path)
        assert done.returncode != 0 and ("do not add up" in done.stderr or "length" in done.stderr)
    # a header and no row is a whole table when the run wrote no row: zero
    all_usable(tmp_path)
    assert score(tmp_path).returncode == 0
    (seventh,) = [found for found in read(tmp_path, "events") if found["event"] == "T07"]
    assert seventh["result_at_10"] == "zero"


def test_a_table_that_lost_a_row_is_no_zero(tmp_path):
    """The case of the second review: the data row of T07 removed, with the header, the
    summary of the run, and both checksums of the freeze record as they were."""
    events = hashlib.sha256((FOLDER / "assay_events.tsv").read_bytes()).hexdigest()
    hashes = ("--events-sha256", events)
    row = support_row(gene("T07"), eligible("T07")[0], 12, 12, 12)
    other = support_row(gene("T07"), "NC_004354.4:5001-5600", 3, 3, 3)
    all_usable(tmp_path, line_306=[row, other])
    assert score(tmp_path, *hashes).returncode == 0
    (seventh,) = [found for found in read(tmp_path, "events") if found["event"] == "T07"]
    assert seventh["result_at_10"] == "found"
    path = tmp_path / "support/306/306.genome_intron_support.tsv"
    lines = path.read_text().splitlines(keepends=True)
    for kept, words in (
        (lines[:1], "has 0 row(s), and the summary of the run says that 2 were written"),
        ([lines[0], lines[2]], "has 1 row(s), and the summary of the run says that 2"),
        ([*lines, lines[2].replace("5001", "7001").replace("5600", "7600")], "has 3 row(s)"),
    ):
        for found in tmp_path.glob("score.*"):
            found.unlink()
        path.write_text("".join(kept))
        assert refused(score(tmp_path, *hashes), tmp_path, words), words
    # a summary without the count, or with one that is no count
    path.write_text("".join(lines))
    beside = summary_of(tmp_path, "306")
    without = json.loads(beside.read_text())
    del without["introns_with_support_before"]
    beside.write_text(json.dumps(without))
    assert refused(score(tmp_path), tmp_path, "not a summary of genome-evidence")
    summary_of(tmp_path, "306", introns_with_support_before="2")
    assert refused(score(tmp_path), tmp_path, "is not a count")


def test_the_runs_must_be_made_as_the_rule_says_and_alike(tmp_path):
    all_usable(tmp_path)
    beside = tmp_path / "support/714/714.genome_evidence.summary.json"
    beside.unlink()
    assert refused(score(tmp_path), tmp_path, "714.genome_evidence.summary.json is missing")
    beside.write_text("{}")
    assert refused(score(tmp_path), tmp_path, "not a summary of genome-evidence")
    for name, value in (
        ("probe", 50),
        ("slack", 5),
        ("min_support", 2),
        ("max_insertions", 5),
        ("max_insertions_from", "default"),
        ("count_uninformative_junctions", True),
        ("probe", 10.0),
        ("count_uninformative_junctions", 0),
        # the cases of the dev code review of 11 December 2026: another window of the
        # evidence stage, another junction table, and a genome without a header
        ("junction_overhang", 25),
        ("junction_overhang", None),
        ("junction_table_check", "not_verified"),
        ("junction_table_check", "not_verified_another_table"),
        ("reference_check", "not_verified_no_header"),
        # those of the review of pull request 46: a header without lengths, and an
        # evidence table that could not be set against the summary of its stage
        ("reference_check", "not_verified_incomplete_header"),
        ("evidence_table_check", "not_verified"),
    ):
        summary_of(tmp_path, "714", **{name: value})
        done = score(tmp_path)
        assert refused(done, tmp_path, "not made as the rule says"), name
        assert f"{name} is" in done.stderr
    # every line with an allowance of five: alike, and not the rule's
    for line in LINES:
        summary_of(tmp_path, line, max_insertions=5)
    assert refused(score(tmp_path), tmp_path, "max_insertions is 5 and not 10")
    all_usable(tmp_path)
    summary_of(tmp_path, "714", retrodetector_version="0.3.0")
    assert refused(score(tmp_path), tmp_path, "not all run alike")
    # one revision of the code for all lines, and the one of the freeze record
    summary_of(tmp_path, "714", code_revision="ef" * 20, evidence_code_revision="ef" * 20)
    assert refused(score(tmp_path), tmp_path, "not all run alike")
    # The review of pull request 46: the evidence stage by revision A and the genome
    # stage by B, with B expected. And an evidence stage that does not say.
    summary_of(tmp_path, "714", evidence_code_revision="ef" * 20)
    done = score(tmp_path, "--revision", "cd" * 20)
    assert refused(done, tmp_path, "Both stages of a scored run are of one revision")
    assert "junction-evidence by 'efef" in done.stderr
    for missing in (None, ""):
        summary_of(tmp_path, "714", evidence_code_revision=missing)
        assert refused(score(tmp_path), tmp_path, "Both stages of a scored run are of one")
    # a run that does not say its revision is not scored, with or without an expected one
    for line in LINES:
        summary_of(tmp_path, line, code_revision="", evidence_code_revision="")
    assert refused(score(tmp_path), tmp_path, "does not say which revision")
    assert refused(score(tmp_path, "--revision", "cd" * 20), tmp_path, "does not say which")
    all_usable(tmp_path)
    summary_of(tmp_path, "714")
    assert refused(score(tmp_path, "--revision", "ef" * 20), tmp_path, "and not efef")
    assert score(tmp_path, "--revision", "cd" * 20).returncode == 0
    for found in tmp_path.glob("score.*"):
        found.unlink()
    # a summary that is of another line: the table and its summary moved together
    summary_of(tmp_path, "714", sample="306")
    assert refused(score(tmp_path), tmp_path, "and not for line '714'")
    summary_of(tmp_path, "714", sample="")
    assert refused(score(tmp_path), tmp_path, "and not for line '714'")
    # evidence that was made for no named sample, and named only at the genome stage
    for missing in ("", None, "306"):
        summary_of(tmp_path, "714", evidence_sample=missing)
        done = score(tmp_path)
        assert refused(done, tmp_path, "junction-evidence was run for the sample")
    # a read group that is not a run of the line, and a run of the line with no read
    summary_of(tmp_path, "714", reads_by_read_group={"R": {"reads": 3}, "other": {"reads": 1}})
    assert refused(score(tmp_path), tmp_path, "read group(s) ['other']")
    summary_of(tmp_path, "714", reads_by_read_group={})
    assert score(tmp_path).returncode == 0
    for found in tmp_path.glob("score.*"):
        found.unlink()
    # a summary without what it says of its own line is one of an older version
    beside = summary_of(tmp_path, "714")
    older = json.loads(beside.read_text())
    del older["intron_support_table_sha256"]
    beside.write_text(json.dumps(older))
    assert refused(score(tmp_path), tmp_path, "not a summary of genome-evidence")
    # an eligible intron that the table calls too short to judge: another junction table
    all_usable(
        tmp_path,
        line_437=[support_row(gene("T08"), eligible("T08")[0], 12, 12, informative="no")],
    )
    assert refused(score(tmp_path), tmp_path, "is not the one of the rule")
    all_usable(tmp_path, line_437=[support_row(gene("T08"), eligible("T08")[0], 0, 0)])
    assert score(tmp_path).returncode == 0


def test_the_ten_events_and_the_nine_lines_are_asked_for(tmp_path):
    all_usable(tmp_path)
    whole = (FOLDER / "assay_events.tsv").read_text()
    lines = whole.splitlines()
    header = lines[0].split("\t")
    events = tmp_path / "events.tsv"

    def changed(event: str, **values) -> str:
        out = [lines[0]]
        for line in lines[1:]:
            fields = line.split("\t")
            if fields[0] == event:
                for name, value in values.items():
                    fields[header.index(name)] = value
            out.append("\t".join(fields))
        return "\n".join(out) + "\n"

    cases = (
        ("\n".join(lines[:-1]) + "\n", "not the ten events"),  # the last event removed
        (whole + lines[-1] + "\n", "not the ten events"),  # an event twice
        (changed("T05", line="399"), "not the ten events"),  # an event in another line
        (changed("T05", eligible_introns="NC_004354.4:1-90"), "not among its candidates"),
        (changed("T05", eligibility="not_eligible"), "contradicts itself"),
        (changed("T05", gene_ids="Dmel_CG14796;Dmel_CG1"), "more than one gene"),
        (lines[0].replace("eligible_introns", "x") + "\n", "no column eligible_introns"),
    )
    for text, words in cases:
        events.write_text(text)
        assert refused(score(tmp_path, events=events), tmp_path, words), words
    # the lines: one missing, one twice with a failed row before a good one, one too many
    table = tmp_path / "lines.tsv"
    good = table.read_text().splitlines()
    failed = good[1].replace("\tok", "\ta_planned_run_failed")
    for rows, words in (
        (good[:-1], "not the nine lines"),
        ([good[0], failed, *good[1:]], "not the nine lines"),
        ([*good, good[1].replace(good[1].split("\t")[0], "999", 1)], "not the nine lines"),
        ([good[0], failed, *good[2:]], "The preflight is not complete"),
        ([good[0].replace("state", "status"), *good[1:]], "no column state"),
    ):
        table.write_text("\n".join(rows) + "\n")
        assert refused(score(tmp_path), tmp_path, words), words
    table.write_text("\n".join(good) + "\n")
    # a usable line without its table
    (tmp_path / "support/714/714.genome_intron_support.tsv").unlink()
    assert refused(score(tmp_path), tmp_path, "714.genome_intron_support.tsv is missing")


def test_the_checksums_of_the_freeze_record(tmp_path):
    all_usable(tmp_path)
    events = hashlib.sha256((FOLDER / "assay_events.tsv").read_bytes()).hexdigest()
    lines = hashlib.sha256((tmp_path / "lines.tsv").read_bytes()).hexdigest()
    done = score(tmp_path, "--events-sha256", events.upper(), "--lines-sha256", lines)
    assert done.returncode == 0, done.stderr
    for found in tmp_path.glob("score.*"):
        found.unlink()
    assert refused(score(tmp_path, "--events-sha256", "0" * 64), tmp_path, "and not 000")
    assert refused(score(tmp_path, "--lines-sha256", events), tmp_path, "lines.tsv has the SHA-256")


def test_a_table_of_as_many_rows_that_is_not_the_one_of_its_summary(tmp_path):
    """The review of pull request 46: a valid table of one row from another run, in
    which the reads lie over the parent, under the summary of the run that found ten."""
    intron = eligible("T07")[0]
    found = support_row(gene("T07"), intron, 12, 12)
    all_usable(tmp_path, line_306=[found])
    assert score(tmp_path).returncode == 0
    for made in tmp_path.glob("score.*"):
        made.unlink()
    path = tmp_path / "support/306/306.genome_intron_support.tsv"
    beside = path.with_name("306.genome_evidence.summary.json")
    stale = beside.read_text()
    all_usable(tmp_path, line_306=[support_row(gene("T07"), intron, 12, 0)])
    beside.write_text(stale)
    done = score(tmp_path)
    assert refused(done, tmp_path, "says that it wrote a table with")
    assert "306.genome_intron_support.tsv has the SHA-256" in done.stderr
    # a table without any row is a table, when its summary says so
    all_usable(tmp_path, line_306=[])
    assert score(tmp_path).returncode == 0


def test_it_reads_the_table_that_the_package_writes(tmp_path, monkeypatch):
    """Twelve made-up reads of a copy of the parent of T07, through both stages with the
    line as the prefix, and then the script."""
    intron = eligible("T07")[0]
    contig, place = intron.split(":")
    start, end = place.split("-")
    length = int(end) - int(start) + 1
    junctions = tmp_path / "junctions.tsv"
    junctions.write_text(
        "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
        "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
        + "".join(
            f"{gene('T07')}\t{name}\t1\t{position}\t{contig}\t+\t{start}\t{end}\t{length}\t100\t100\n"
            for name, position in (("t1", 100), ("t2", 150))
        )
    )
    transcript, genome = [], []
    for number in range(12):
        name, on = f"r{number}", ("t1", 1) if number % 2 else ("t2", 51)
        # every record with the read group of its run, which the lines table names
        group = "\tRG:Z:R\n"
        transcript.append(f"{name}\t0\t{on[0]}\t{on[1]}\t60\t100S200M100S\t*\t0\t0\t*\t*{group}")
        genome.append(f"{name}\t0\tother\t5001\t60\t400M\t*\t0\t0\t*\t*{group}")
    out = tmp_path / "support"
    # the made-up lines beside it say that they were run with this revision
    monkeypatch.setenv("RETRODETECTOR_REVISION", SETTINGS["code_revision"])
    write_junction_evidence(transcript, junctions, out, "tx", sample="306")
    # with the header of the genome, which a scored run must have
    header = [f"@SQ\tSN:{contig}\tLN:{int(end) + 1000}\n", "@SQ\tSN:other\tLN:100000\n"]
    write_genome_evidence(
        [*header, *genome], junctions, out / "tx/tx.junction_evidence.tsv", out, "306", probe=10
    )
    write(tmp_path, {line: [] for line in LINES if line != "306"})
    # the made-up lines name another junction table than the run of the package
    assert refused(score(tmp_path), tmp_path, "the lines were not all run alike")
    digest = hashlib.sha256(junctions.read_bytes()).hexdigest()
    for path in out.glob("*/*.genome_evidence.summary.json"):
        path.write_text(path.read_text().replace("ab" * 32, digest))
    assert refused(
        score(tmp_path, "--junctions-sha256", "0" * 64), tmp_path, "the junction table of the runs"
    )
    done = score(tmp_path, "--junctions-sha256", digest.upper())
    assert done.returncode == 0, done.stderr
    seventh = next(row for row in read(tmp_path, "events") if row["event"] == "T07")
    # six molecules on each of two transcripts: twelve at the intron
    assert seventh["most_supporting_at_an_eligible_intron"] == "12"
    assert seventh["result_at_10"] == "found"
    (row,) = [row for row in read(tmp_path, "introns") if row["event"] == "T07"]
    assert (row["before"], row["supporting"], row["resolved"]) == ("12", "12", "12")
