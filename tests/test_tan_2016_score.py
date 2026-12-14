"""The scoring script for the data of Tan et al. 2016, on made-up tables only.

Nothing of RetroDetector has been run on the nine lines, and these tests use no read of
them: the events are the real ones, and every count is invented.
"""

import csv
import hashlib
import importlib.util
import json
import os
import shutil
import stat
import subprocess
import sys
from pathlib import Path

import pytest

from retrodetector import __version__
from retrodetector.genome_evidence import INTRON_SUPPORT_COLUMNS, write_genome_evidence
from retrodetector.junction_evidence import write_junction_evidence

REPO = Path(__file__).resolve().parents[1]
FOLDER = REPO / "docs/dev/truth-sets/tan-2016"
SCRIPT = FOLDER / "score.py"
AT_JUNCTION = REPO / "docs/dev/benchmarks/aligned_at_junction.py"
BETWEEN_GENES = REPO / "docs/dev/benchmarks/between_genes.py"
NOMINATED, GAPLESS = "aligned_5_and_boundary_aligned", "gapless_5"
EVENTS = {}
with open(FOLDER / "assay_events.tsv", newline="") as _handle:
    for _row in csv.DictReader(_handle, delimiter="\t"):
        EVENTS[_row["event"]] = _row
LINES = sorted({row["line"] for row in EVENTS.values()})


def support_row(
    gene: str,
    intron: str,
    molecules: int,
    supporting: int,
    resolved: int = 0,
    informative="yes",
    nominated: int | None = None,
    gapless: int | None = None,
    elsewhere: int = 0,
    other_genes: str = ".",
    other_genes_counted: int | None = None,
):
    """A row of the package's table. ``nominated`` and ``gapless`` are the molecules of
    the row under the two other conditions, which the table of conditions gets: left
    out, every supporting molecule passes both. ``elsewhere`` of the supporting
    molecules have a row at another gene by the same mate and fit this gene better,
    and ``other_genes`` names those genes as ``between_genes.py`` writes them, with
    commas and at most five, for the table of shared support. ``other_genes_counted``
    is how many there are: left out, as many as are named."""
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
        meets_min_support="yes" if supporting >= 10 and informative != "no" else "no",
        molecules=str(molecules),
        elsewhere=str(resolved),
        unclear=str(supporting - resolved),
        parent_with_intron=str(molecules - supporting),
        supporting_molecules=str(supporting),
        resolved_molecules=str(resolved),
        unresolved_molecules=str(supporting - resolved),
    )
    nominated = supporting if nominated is None else nominated
    row[NOMINATED] = nominated
    row[GAPLESS] = nominated if gapless is None else gapless
    row["at_another_gene"], row["other_genes"] = elsewhere, other_genes
    named = 0 if other_genes == "." else len(other_genes.split(","))
    row["other_genes_counted"] = named if other_genes_counted is None else other_genes_counted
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
        "rows_table_sha256": "12" * 32,
        "evidence_table_sha256": "34" * 32,
        # the lines table of these tests gives every line the one run R
        "reads_by_read_group": {"R": {"reads": 1}},
    }
    beside = path.with_name(f"{line}.genome_evidence.summary.json")
    beside.write_text(json.dumps(whole | changes))
    # the steps beside the package name the run by what its summary says now
    for part, step in (
        ("conditions", "aligned"),
        ("conditions", "records"),
        ("shared", "between_genes"),
        ("shared", "distances"),
    ):
        its = folder / part / line / f"{line}.{step}.summary.json"
        if its.exists():
            said = json.loads(its.read_text())
            for name in ("rows_table_sha256", "intron_support_table_sha256", "code_revision"):
                if name in said and name in (whole | changes):
                    said[name] = (whole | changes)[name]
            its.write_text(json.dumps(said))
    return beside


def signed_again(path: Path) -> None:
    """The summary beside a table of conditions or of shared support, with the digest of
    the table as it is."""
    beside = path.with_name(path.name.replace(".introns.tsv", ".summary.json"))
    said = json.loads(beside.read_text())
    said["introns_table_sha256"] = hashlib.sha256(path.read_bytes()).hexdigest()
    beside.write_text(json.dumps(said))


CONDITION_COLUMNS = ("gene_id", "contig", "intron_start", "intron_end", "junction_informative")
CONDITION_COLUMNS += ("molecules", "supporting", f"supporting_{NOMINATED}", f"supporting_{GAPLESS}")


def conditions_of(
    folder: Path, line: str, rows: list[dict], records: dict | None = None, **changes
) -> Path:
    """What the two steps of ``aligned_at_junction.py`` would write for the rows of a
    line: the table of its introns under the conditions, the summary beside it, and the
    summary of the records. Both name the tables of the run of the line by the digests
    that the summary of ``genome-evidence`` has now. ``changes`` are of the first
    summary and ``records`` of the second."""
    path = folder / "conditions" / line / f"{line}.aligned.introns.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(CONDITION_COLUMNS)
        for row in rows:
            writer.writerow(
                [row[name] for name in CONDITION_COLUMNS[:6]]
                + [row["supporting_molecules"], row[NOMINATED], row[GAPLESS]]
            )
    sums = {
        "as_now": sum(int(row["supporting_molecules"]) for row in rows),
        NOMINATED: sum(int(row[NOMINATED]) for row in rows),
        GAPLESS: sum(int(row[GAPLESS]) for row in rows),
    }
    whole = {
        "overhang": 10,
        "min_support": 10,
        "aligned": [1, 5, 10],
        "gapless": [1, 3, 5],
        "conditions": [
            {
                "condition": name,
                "molecule_introns": sums["as_now"],
                "molecule_introns_left": left,
            }
            for name, left in sums.items()
        ],
    }
    of_the_run = json.loads(
        (folder / "support" / line / f"{line}.genome_evidence.summary.json").read_text()
    )
    whole |= {
        "records_table_sha256": "56" * 32,
        "rows_table_sha256": of_the_run["rows_table_sha256"],
        "intron_support_table_sha256": of_the_run["intron_support_table_sha256"],
        "introns_table_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "code_revision": of_the_run["code_revision"],
    }
    path.with_name(f"{line}.aligned.summary.json").write_text(json.dumps(whole | changes))
    measured = {
        "evidence_table_sha256": of_the_run["evidence_table_sha256"],
        "overhang": 10,
        "rows": len(rows),
        "records_table_sha256": "56" * 32,
        "code_revision": of_the_run["code_revision"],
    }
    path.with_name(f"{line}.records.summary.json").write_text(
        json.dumps(measured | (records or {}))
    )
    return path


SHARED_COLUMNS = ("gene_id", "contig", "intron_start", "intron_end", "junction_informative")
SHARED_COLUMNS += ("molecules", "supporting", "called", "at_another_gene", "compared", "only_here")
for _measure in ("edit", "edit_and_clips"):
    SHARED_COLUMNS += tuple(
        f"{_name}_by_{_measure}"
        for _name in ("here_better", "alike", "elsewhere_better", "mates_disagree")
    )
    SHARED_COLUMNS += (f"meets_without_elsewhere_better_by_{_measure}",)
    SHARED_COLUMNS += (f"meets_on_here_best_by_{_measure}",)
SHARED_COLUMNS += ("other_genes_counted", "other_genes")


def shared_row(row: dict) -> dict:
    """What ``between_genes.py compare`` would write for a row of the package's table."""
    supporting, compared = int(row["supporting_molecules"]), int(row["at_another_gene"])
    found = dict.fromkeys(SHARED_COLUMNS, "0")
    found.update({name: row[name] for name in SHARED_COLUMNS[:6]})
    found.update(
        supporting=str(supporting),
        called=row["meets_min_support"],
        at_another_gene=str(compared),
        compared=str(compared),
        only_here=str(supporting - compared),
        other_genes_counted=str(row["other_genes_counted"]),
        other_genes=row["other_genes"],
    )
    for measure in ("edit", "edit_and_clips"):
        found[f"here_better_by_{measure}"] = str(compared)
        found[f"meets_without_elsewhere_better_by_{measure}"] = row["meets_min_support"]
        found[f"meets_on_here_best_by_{measure}"] = row["meets_min_support"]
    return found


def shared_of(
    folder: Path, line: str, rows: list[dict], distances: dict | None = None, **changes
) -> Path:
    """What the two steps of ``between_genes.py`` would write for the rows of a line. Each
    of ``rows`` is a row of that table (``shared_row``). ``changes`` are of the summary
    of the comparison, and ``distances`` of the summary of the distances."""
    path = folder / "shared" / line / f"{line}.between_genes.introns.tsv"
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", newline="") as handle:
        writer = csv.DictWriter(handle, SHARED_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    of_the_run = json.loads(
        (folder / "support" / line / f"{line}.genome_evidence.summary.json").read_text()
    )
    whole = {
        "min_support": 10,
        "introns": len(rows),
        "introns_called": sum(row["called"] == "yes" for row in rows),
        "evidence_table_sha256": of_the_run["evidence_table_sha256"],
        "rows_table_sha256": of_the_run["rows_table_sha256"],
        "intron_support_table_sha256": of_the_run["intron_support_table_sha256"],
        "distances_table_sha256": "78" * 32,
        "introns_table_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "code_revision": of_the_run["code_revision"],
    }
    path.with_name(f"{line}.between_genes.summary.json").write_text(json.dumps(whole | changes))
    measured = {
        "evidence_table_sha256": of_the_run["evidence_table_sha256"],
        "distances_table_sha256": "78" * 32,
        "code_revision": of_the_run["code_revision"],
    }
    path.with_name(f"{line}.distances.summary.json").write_text(
        json.dumps(measured | (distances or {}))
    )
    return path


def write(folder: Path, tables: dict[str, list[dict]], states: dict[str, str] | None = None):
    """The tables of each line with the summary of its run, the conditions at the
    junction of the same rows, and the lines table of the preflight."""
    for line, rows in tables.items():
        path = folder / "support" / line / f"{line}.genome_intron_support.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(
                handle,
                INTRON_SUPPORT_COLUMNS,
                delimiter="\t",
                lineterminator="\n",
                extrasaction="ignore",
            )
            writer.writeheader()
            writer.writerows(rows)
        summary_of(folder, line)
        conditions_of(folder, line, rows)
        shared_of(folder, line, [shared_row(row) for row in rows])
    with open(folder / "lines.tsv", "w") as out:
        out.write(
            "line\truns_used\truns_not_used\tpairs\tbases\tdepth_at_168_mb\tmate_lengths\tstate\n"
        )
        for line in LINES:
            state = (states or {}).get(line, "ok")
            out.write(f"{line}\tR\t.\t1\t1\t17.5\t45;75\t{state}\n")


def digest_of(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest() if path.exists() else "0" * 64


def score(folder: Path, *more: str, events: Path | None = None) -> subprocess.CompletedProcess:
    """The script with the four pins of a freeze record, which it asks for: the two
    tables as they are now, and the junction table and the revision of the made-up
    runs. ``more`` comes after them, so a test can give another pin."""
    events = events or FOLDER / "assay_events.tsv"
    pins = ["--events-sha256", digest_of(events), "--lines-sha256", digest_of(folder / "lines.tsv")]
    pins += ["--junctions-sha256", SETTINGS["junction_table_sha256"]]
    pins += ["--revision", SETTINGS["code_revision"]]
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--events", str(events)]
        + ["--lines", str(folder / "lines.tsv"), "--support", str(folder / "support")]
        + ["--conditions", str(folder / "conditions"), "--shared", str(folder / "shared")]
        + ["--out", str(folder / "score"), *pins, *more],
        capture_output=True,
        text=True,
    )


def refused(done: subprocess.CompletedProcess, folder: Path, words: str) -> bool:
    """Ended with an error that says ``words``, and wrote no result."""
    return done.returncode != 0 and words in done.stderr and nothing_written(folder)


def nothing_written(folder: Path) -> bool:
    """No score, and no folder of a score that was not published."""
    return not (folder / "score").exists() and not list(folder.glob(".score.*"))


def clear(folder: Path) -> None:
    """Take a score away, so that the script can be asked again."""
    shutil.rmtree(folder / "score", ignore_errors=True)


def read(folder: Path, name: str) -> list[dict[str, str]]:
    with open(folder / "score" / f"tan-2016.{name}.tsv", newline="") as handle:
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
            support_row(
                gene("T02"),
                eligible("T02")[1],
                14,
                12,
                4,
                elsewhere=5,
                other_genes="Dmel_x:4,Dmel_y:1",
            ),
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
        name: (row["as_now_at_10"], row["as_now_at_5"], row["as_now_at_2"])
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
    assert events["T02"]["most_as_now"] == "12"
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
    # The shared support of every candidate intron, as the package counts its molecules.
    # The other genes are counted and not named.
    shared = read(tmp_path, "shared")
    assert len(shared) == 11 and {row["counts_are_of"] for row in shared} == {"as_now"}
    assert "other_genes" not in shared[0]
    second = [row for row in shared if row["event"] == "T02"]
    assert [
        (row["supporting"], row["at_another_gene"], row["other_genes_counted"]) for row in second
    ] == [
        ("3", "0", "0"),
        ("12", "5", "2"),
    ]
    assert (second[1]["compared"], second[1]["only_here"], second[1]["called"]) == ("5", "7", "yes")
    # a candidate that is in neither table of its line has nothing, and is no error
    (fifth,) = [row for row in shared if row["event"] == "T05"]
    assert (fifth["in_the_table"], fifth["supporting"], fifth["called"]) == ("no", "0", "no")
    assert (fifth["junction_informative"], fifth["other_genes_counted"]) == (".", "0")
    # and a line without a usable run has nothing to say
    (seventh,) = [row for row in shared if row["event"] == "T07"]
    assert (seventh["in_the_table"], seventh["supporting"], seventh["other_genes_counted"]) == (
        ".",
    ) * 3
    summary = json.loads((tmp_path / "score/tan-2016.summary.json").read_text())
    assert summary["rule_version"] == 1 and summary["primary_cutoff"] == 10
    assert summary["primary_condition"] == NOMINATED
    assert (summary["events"], summary["assessable"]) == (10, 7)
    # in these tables every supporting molecule passes both other conditions
    assert summary["found"] == dict.fromkeys(
        ("as_now", NOMINATED, GAPLESS), {"10": 2, "5": 3, "2": 4}
    )
    assert {row["primary_condition"] for row in events.values()} == {NOMINATED}
    assert all(row["primary_result"] == row[f"{NOMINATED}_at_10"] for row in events.values())
    assert summary["primary_results"] == {
        "found": 2,
        "below_the_cutoff": 3,
        "zero": 2,
        "not_assessable": 3,
    }
    assert len(summary["sha256_of_what_was_read"]) == 2 + 8 * 8
    assert summary["genome_evidence_was_run_with"] == SETTINGS
    assert f"2 of 10 events found at 10 molecules under {NOMINATED}, 7 assessable" in done.stderr
    assert "beside it, and never added: 2 under as_now" in done.stderr


def test_with_every_line_usable_eight_events_are_assessable(tmp_path):
    write(tmp_path, {line: [] for line in LINES})
    assert score(tmp_path).returncode == 0
    summary = json.loads((tmp_path / "score/tan-2016.summary.json").read_text())
    assert summary["assessable"] == 8
    assert summary["primary_results"]["zero"] == 8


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
    assert seventh["as_now_at_10"] == "found"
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
        clear(tmp_path)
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
    assert seventh["as_now_at_10"] == "zero"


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
    assert seventh["as_now_at_10"] == "found"
    path = tmp_path / "support/306/306.genome_intron_support.tsv"
    lines = path.read_text().splitlines(keepends=True)
    for kept, words in (
        (lines[:1], "has 0 row(s), and the summary of the run says that 2 were written"),
        ([lines[0], lines[2]], "has 1 row(s), and the summary of the run says that 2"),
        ([*lines, lines[2].replace("5001", "7001").replace("5600", "7600")], "has 3 row(s)"),
    ):
        clear(tmp_path)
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
    clear(tmp_path)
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
    clear(tmp_path)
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
    clear(tmp_path)
    assert refused(score(tmp_path, "--events-sha256", "0" * 64), tmp_path, "and not 000")
    assert refused(score(tmp_path, "--lines-sha256", events), tmp_path, "lines.tsv has the SHA-256")


def test_a_table_of_as_many_rows_that_is_not_the_one_of_its_summary(tmp_path):
    """The review of pull request 46: a valid table of one row from another run, in
    which the reads lie over the parent, under the summary of the run that found ten."""
    intron = eligible("T07")[0]
    found = support_row(gene("T07"), intron, 12, 12)
    all_usable(tmp_path, line_306=[found])
    assert score(tmp_path).returncode == 0
    clear(tmp_path)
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


def test_the_three_conditions_side_by_side(tmp_path):
    """Three counts of the same reads: the package's, the nominated condition, and one
    stretch without a gap. Each has its own result, and the primary one is named."""
    other = "NT_033779.5:100-900"
    tables = {line: [] for line in LINES}
    # T07: fourteen for the package, ten of them nominated, and four without a gap
    tables["306"] = [support_row(gene("T07"), eligible("T07")[0], 14, 14, nominated=10, gapless=4)]
    # T08: eleven for the package, and nine nominated
    tables["437"] = [support_row(gene("T08"), eligible("T08")[0], 11, 11, nominated=9, gapless=9)]
    # T02: its two eligible introns. One has the most for the package and the other the
    # most under the other two conditions. Six nominated molecules at one intron and
    # four at the other are not ten at one (review agent, 13 December 2026)
    tables["399"] = [
        support_row(gene("T02"), eligible("T02")[0], 12, 12, nominated=4, gapless=0),
        support_row(gene("T02"), eligible("T02")[1], 6, 6, nominated=6, gapless=5),
    ]
    # T06: nothing at its eligible intron, and another intron of its gene in the weaker
    # table, beside one whose molecules all pass
    tables["859"] = [
        support_row(gene("T06"), other, 30, 30, nominated=2, gapless=1),
        support_row(gene("T06"), "NT_033779.5:3001-3900", 8, 8),
    ]
    write(tmp_path, tables)
    done = score(tmp_path)
    assert done.returncode == 0, done.stderr
    events = {row["event"]: row for row in read(tmp_path, "events")}

    def results(event: str, condition: str) -> tuple[str, ...]:
        row = events[event]
        return (row[f"most_{condition}"], *(row[f"{condition}_at_{c}"] for c in (10, 5, 2)))

    assert results("T07", "as_now") == ("14", "found", "found", "found")
    assert results("T07", NOMINATED) == ("10", "found", "found", "found")
    assert results("T07", GAPLESS) == ("4", "below_the_cutoff", "below_the_cutoff", "found")
    assert results("T08", "as_now") == ("11", "found", "found", "found")
    assert results("T08", NOMINATED) == ("9", "below_the_cutoff", "found", "found")
    # the most under a condition is taken over the eligible introns for that condition
    assert results("T02", "as_now") == ("12", "found", "found", "found")
    assert results("T02", NOMINATED) == ("6", "below_the_cutoff", "found", "found")
    assert results("T02", GAPLESS) == ("5", "below_the_cutoff", "found", "found")
    assert results("T06", NOMINATED) == ("0", "zero", "zero", "zero")
    assert results("T01", GAPLESS) == (".", "not_assessable", "not_assessable", "not_assessable")
    primary = {name: row["primary_result"] for name, row in events.items()}
    assert (primary["T07"], primary["T08"], primary["T02"]) == (
        "found",
        "below_the_cutoff",
        "below_the_cutoff",
    )
    second = [row for row in read(tmp_path, "introns") if row["event"] == "T02"]
    assert [(row["supporting"], row[f"supporting_{NOMINATED}"]) for row in second] == [
        ("12", "4"),
        ("6", "6"),
    ]
    assert [row[f"supporting_{GAPLESS}"] for row in second] == ["0", "5"]
    # the weaker table stays the package's, with the most under the two others beside it,
    # which is at another intron here
    (sixth,) = [row for row in read(tmp_path, "genes") if row["event"] == "T06"]
    assert (sixth["most_supporting_at_an_intron"], sixth["that_intron"]) == ("30", other)
    assert sixth[f"most_{NOMINATED}_at_an_intron"] == "8"
    assert sixth[f"most_{GAPLESS}_at_an_intron"] == "8"
    summary = json.loads((tmp_path / "score/tan-2016.summary.json").read_text())
    assert summary["found"] == {
        "as_now": {"10": 3, "5": 3, "2": 3},
        NOMINATED: {"10": 1, "5": 3, "2": 3},
        GAPLESS: {"10": 0, "5": 2, "2": 3},
    }
    assert summary["primary_results"] == {
        "found": 1,
        "below_the_cutoff": 2,
        "zero": 5,
        "not_assessable": 2,
    }
    assert summary["conditions_were_counted_with"] == {
        "overhang": 10,
        "min_support": 10,
        "flank": 5,
    }
    assert f"1 of 10 events found at 10 molecules under {NOMINATED}, 8 assessable" in done.stderr
    assert "never added: 3 under as_now" in done.stderr
    assert f"never added: 0 under {GAPLESS}" in done.stderr


def test_conditions_that_are_not_whole_give_no_score(tmp_path):
    """The table of conditions of a line is of the run of that line, row for row, or
    nothing is scored."""
    intron = eligible("T07")[0]
    found = support_row(gene("T07"), intron, 14, 12, nominated=10, gapless=4)
    path = tmp_path / "conditions/306/306.aligned.introns.tsv"
    beside = path.with_name("306.aligned.summary.json")

    def again(rows=(found,), records: dict | None = None, **changes) -> None:
        clear(tmp_path)
        all_usable(tmp_path, line_306=[found])
        conditions_of(tmp_path, "306", list(rows), records, **changes)

    again()
    assert score(tmp_path).returncode == 0
    # no table, or no summary of it
    again()
    path.unlink()
    assert refused(score(tmp_path), tmp_path, "306.aligned.introns.tsv is missing")
    again()
    beside.unlink()
    assert refused(score(tmp_path), tmp_path, "306.aligned.summary.json is missing")
    # the count of the package and as_now are one number
    again([found | {"supporting_molecules": "11"}])
    done = score(tmp_path)
    assert refused(done, tmp_path, "must be one number")
    assert "14 molecules and 11 that count, and the package counted 14 and 12" in done.stderr
    again([found | {"molecules": "15"}])
    assert refused(score(tmp_path), tmp_path, "must be one number")
    again([found | {"junction_informative": "unknown"}])
    assert refused(score(tmp_path), tmp_path, "junction_informative of")
    # a row that the package does not have, a row that is missing, and a row twice
    extra = support_row(gene("T07"), "NC_004354.4:5-90", 3, 3)
    again([found, extra])
    assert refused(score(tmp_path), tmp_path, "has 1 intron(s) that the support table")
    again([])
    assert refused(score(tmp_path), tmp_path, "lacks 1 of its introns")
    again([found, found])
    assert refused(score(tmp_path), tmp_path, "has two rows")
    # a row that passes a later condition passes every earlier one
    for changed in ({GAPLESS: 11}, {NOMINATED: 13, GAPLESS: 4}, {GAPLESS: -1}):
        again([found | changed])
        assert refused(score(tmp_path), tmp_path, "not in their order"), changed
    again()
    path.write_text(path.read_text().replace("\t10\t4\n", "\tten\t4\n"))
    # a table that was changed after its summary was written is not the table of the run
    assert refused(score(tmp_path), tmp_path, "says that it wrote a table with")
    signed_again(path)
    assert refused(score(tmp_path), tmp_path, "not a whole number")
    # counted with the window, the minimum, and the flank of the rule
    for changes, words in (
        ({"overhang": 5}, "not counted as the rule says"),
        ({"min_support": 5}, "not counted as the rule says"),
        ({"gapless": [1, 3]}, "not counted as the rule says"),
        ({"aligned": [1, 10]}, "not counted as the rule says"),
        ({"gapless": None}, "not a summary of aligned_at_junction.py compare"),
        ({"conditions": []}, "not a summary of aligned_at_junction.py compare"),
    ):
        again(**changes)
        assert refused(score(tmp_path), tmp_path, words), changes
    # a table of another run of the same line under the summary of this one
    again()
    stale = beside.read_text()
    again([found | {NOMINATED: 9}])
    beside.write_text(stale)
    done = score(tmp_path)
    assert refused(done, tmp_path, "says that it wrote a table with")
    assert "306.aligned.introns.tsv has the SHA-256" in done.stderr
    # and a table whose sums are not those of its summary
    signed_again(path)
    assert refused(score(tmp_path), tmp_path, "and the summary beside it says 10")
    # a column that is not there
    again()
    path.write_text(path.read_text().replace(f"supporting_{GAPLESS}", "supporting_gapless_4"))
    signed_again(path)
    assert refused(score(tmp_path), tmp_path, f"no column supporting_{GAPLESS}")
    # The chain of a line, by digests: the conditions were counted from the rows and
    # the table of introns of this run of genome-evidence, from the records that the
    # records step wrote, which it measured on the evidence table of this run
    of_records = path.with_name("306.records.summary.json")
    for changes, words in (
        ({"rows_table_sha256": "9" * 64}, "read the rows of genome-evidence"),
        ({"intron_support_table_sha256": "9" * 64}, "read the table of introns of the package"),
        ({"records_table_sha256": "9" * 64}, "from a records table that is not the one"),
        ({"code_revision": "ef" * 20}, "the compare step ran with the code revision"),
        ({"code_revision": SETTINGS["code_revision"] + "+changes"}, "the compare step ran"),
        ({"introns_table_sha256": None}, "named by something that is no SHA-256"),
        ({"rows_table_sha256": "9" * 63}, "named by something that is no SHA-256"),
    ):
        again(**changes)
        assert refused(score(tmp_path), tmp_path, words), changes
    for changes, words in (
        ({"evidence_table_sha256": "9" * 64}, "the records step read the evidence table"),
        ({"records_table_sha256": "9" * 64}, "from a records table that is not the one"),
        ({"code_revision": ""}, "the records step ran with the code revision"),
        ({"overhang": 25}, "measured with a window of 25 bases"),
    ):
        again(records=changes)
        assert refused(score(tmp_path), tmp_path, words), changes
    # Two summaries that agree in naming no table (review agent, 13 December 2026): the
    # records table as null in both, and as nothing in both
    for nothing in (None, "", "56" * 31):
        again(records={"records_table_sha256": nothing}, records_table_sha256=nothing)
        assert refused(score(tmp_path), tmp_path, "named by something that is no SHA-256"), nothing
    # summaries of a version of the script that names no digest
    again()
    of_records.write_text(json.dumps({"overhang": 10}))
    assert refused(score(tmp_path), tmp_path, "do not say which tables they read and wrote")
    again()
    of_records.unlink()
    assert refused(score(tmp_path), tmp_path, "306.records.summary.json is missing")
    again()
    said = json.loads(beside.read_text())
    del said["rows_table_sha256"]
    beside.write_text(json.dumps(said))
    assert refused(score(tmp_path), tmp_path, "do not say which tables they read and wrote")
    # a line without a usable run needs no table
    again()
    write(tmp_path, {line: [] for line in LINES if line != "306"}, {"306": "no_usable_run"})
    for left in (path, beside, of_records):
        left.unlink()
    assert score(tmp_path).returncode == 0


def test_shared_support_that_is_not_whole_gives_no_score(tmp_path):
    """The table of shared support of a line is whole and of the run of that line, or
    nothing is scored. The review agent's cases of 13 December 2026: a table with its
    header and no row gave zero for a candidate with 1,340 molecules, and a row with
    999 supporting of 3 molecules was copied."""
    intron = eligible("T07")[0]
    found = support_row(gene("T07"), intron, 14, 12, elsewhere=3, other_genes="Dmel_x:3")
    row = shared_row(found)
    path = tmp_path / "shared/306/306.between_genes.introns.tsv"
    beside = path.with_name("306.between_genes.summary.json")
    of_distances = path.with_name("306.distances.summary.json")

    def again(rows=(row,), distances: dict | None = None, **changes) -> None:
        clear(tmp_path)
        all_usable(tmp_path, line_306=[found])
        shared_of(tmp_path, "306", list(rows), distances, **changes)

    again()
    assert score(tmp_path).returncode == 0
    # the header and no row: a table that was cut off, with or without a summary to match
    again()
    path.write_text(path.read_text().splitlines()[0] + "\n")
    assert refused(score(tmp_path), tmp_path, "says that it wrote a table with")
    again([])
    done = score(tmp_path)
    assert refused(done, tmp_path, "lacks 1 of its introns")
    assert "306.between_genes.introns.tsv" in done.stderr
    # a row that the package does not have, and a row twice
    again([row, shared_row(support_row(gene("T07"), "NC_004354.4:5-90", 3, 3))])
    assert refused(score(tmp_path), tmp_path, "has 1 intron(s) that the support table")
    again([row, row])
    assert refused(score(tmp_path), tmp_path, "has two rows")
    # counts that do not add up, by themselves
    for changed in (
        {"supporting": "999", "molecules": "3"},
        {"only_here": "10"},
        {"at_another_gene": "2"},
        {"at_another_gene": "13"},
        {"here_better_by_edit": "2"},
        {"alike_by_edit_and_clips": "1"},
        {"compared": "-1"},
        {"meets_on_here_best_by_edit": "maybe"},
    ):
        again([row | changed])
        assert refused(score(tmp_path), tmp_path, "the counts of the row do not add up"), changed
    again([row | {"compared": "three"}])
    assert refused(score(tmp_path), tmp_path, "not a whole number")
    # counts that add up and are not those of the package's row
    for changed in (
        {"supporting": "11", "only_here": "8"},
        {"molecules": "15"},
        {"junction_informative": "unknown"},
        {"called": "no"},
    ):
        again([row | changed], introns_called=0 if "called" in changed else 1)
        done = score(tmp_path)
        assert refused(done, tmp_path, "and the package's table has 14, 12, 'yes', and 'yes'"), (
            changed
        )
    # every column, and no other table's
    again()
    path.write_text(
        "\n".join(line.rsplit("\t", 1)[0] for line in path.read_text().splitlines()) + "\n"
    )
    signed_again(path)
    assert refused(score(tmp_path), tmp_path, "not the columns of between_genes.py compare")
    # the sums of the summary, and the minimum
    again(introns=2)
    assert refused(score(tmp_path), tmp_path, "and the summary beside it says 2 and 1")
    again(introns_called=0)
    assert refused(score(tmp_path), tmp_path, "and the summary beside it says 1 and 0")
    again(min_support=5)
    assert refused(score(tmp_path), tmp_path, "counted with a minimum of 5")
    # the chain of the line, by digests and by the revision of the code
    for changes, words in (
        ({"rows_table_sha256": "9" * 64}, "the compare step read the rows of genome-evidence"),
        ({"intron_support_table_sha256": "9" * 64}, "read the table of introns of the package"),
        ({"evidence_table_sha256": "9" * 64}, "the compare step read the evidence table"),
        ({"distances_table_sha256": "9" * 64}, "from a table of distances that is not the one"),
        ({"code_revision": "ef" * 20}, "the compare step of between_genes.py ran with"),
        ({"introns_table_sha256": None}, "named by something that is no SHA-256"),
    ):
        again(**changes)
        assert refused(score(tmp_path), tmp_path, words), changes
    for changes, words in (
        ({"evidence_table_sha256": "9" * 64}, "the distances step read the evidence table"),
        ({"code_revision": ""}, "the distances step of between_genes.py ran with"),
    ):
        again(distances=changes)
        assert refused(score(tmp_path), tmp_path, words), changes
    for nothing in (None, ""):
        again(distances={"distances_table_sha256": nothing}, distances_table_sha256=nothing)
        assert refused(score(tmp_path), tmp_path, "named by something that is no SHA-256"), nothing
    again()
    of_distances.write_text("{}")
    assert refused(score(tmp_path), tmp_path, "the two steps of between_genes.py do not say")
    for missing in (path, beside, of_distances):
        again()
        missing.unlink()
        assert refused(score(tmp_path), tmp_path, f"{missing.name} is missing")
    # the table of another line, moved with its summaries
    other = support_row(gene("T08"), eligible("T08")[0], 20, 20)
    clear(tmp_path)
    all_usable(tmp_path, line_306=[found], line_437=[other])
    assert score(tmp_path).returncode == 0
    clear(tmp_path)
    for name in (
        "between_genes.introns.tsv",
        "between_genes.summary.json",
        "distances.summary.json",
    ):
        shutil.copy(tmp_path / f"shared/437/437.{name}", tmp_path / f"shared/306/306.{name}")
    done = score(tmp_path)
    assert refused(done, tmp_path, "The tables are not of one run")
    assert "306.between_genes.summary.json" in done.stderr
    # a line without a usable run needs no table
    write(tmp_path, {line: [] for line in LINES if line != "306"}, {"306": "no_usable_run"})
    shutil.rmtree(tmp_path / "shared/306")
    assert score(tmp_path).returncode == 0


def test_the_other_genes_are_counted_and_none_is_passed_over(tmp_path):
    """``between_genes.py`` names up to five other genes with commas between them, and
    says how many there are. The published table has the number, all of them (review
    agent, 13 December 2026: lists of two and of three names were published as one)."""
    six = ",".join(f"Dmel_g{number}:{9 - number}" for number in range(5))
    two = {"elsewhere": 5, "other_genes": "Dmel_a:4,Dmel_b:2"}
    tables = {
        # none, one, two, and six of which five are named
        "306": [support_row(gene("T07"), eligible("T07")[0], 20, 20)],
        "437": [
            support_row(
                gene("T08"), eligible("T08")[0], 20, 20, elsewhere=3, other_genes="Dmel_a:3"
            )
        ],
        "859": [support_row(gene("T06"), eligible("T06")[0], 20, 20, **two)],
        "714": [
            support_row(
                gene("T04"),
                eligible("T04")[0],
                40,
                40,
                elsewhere=9,
                other_genes=six,
                other_genes_counted=6,
            )
        ],
    }
    all_usable(tmp_path, **{f"line_{line}": rows for line, rows in tables.items()})
    done = score(tmp_path)
    assert done.returncode == 0, done.stderr
    shared = {row["event"]: row for row in read(tmp_path, "shared")}
    assert [shared[event]["other_genes_counted"] for event in ("T07", "T08", "T06", "T04")] == [
        "0",
        "1",
        "2",
        "6",
    ]
    assert not any("Dmel_a" in "".join(row.values()) for row in shared.values())
    # a number of other genes that the list or the molecules contradict
    found = support_row(gene("T07"), eligible("T07")[0], 20, 20, **two)
    nowhere = {"at_another_gene": "0", "compared": "0", "only_here": "20"}
    nowhere |= {"here_better_by_edit": "0", "here_better_by_edit_and_clips": "0"}
    for changed in (
        {"other_genes_counted": "1"},
        {"other_genes_counted": "3"},
        {"other_genes_counted": "0"},
        {"other_genes": "."},
        {"other_genes": "Dmel_a:4;Dmel_b:2"},
        {"other_genes": six + ",Dmel_g5:1", "other_genes_counted": "6"},
        nowhere,
    ):
        clear(tmp_path)
        all_usable(tmp_path, line_306=[found])
        shared_of(tmp_path, "306", [shared_row(found) | changed])
        assert refused(score(tmp_path), tmp_path, "the counts of the row do not add up"), changed


def test_a_score_is_written_once_and_whole(tmp_path):
    all_usable(tmp_path)
    assert score(tmp_path).returncode == 0
    made = sorted(path.name for path in (tmp_path / "score").iterdir())
    assert made == [
        f"tan-2016.{name}"
        for name in sorted(("introns.tsv", "events.tsv", "genes.tsv", "shared.tsv", "summary.json"))
    ]
    assert not list(tmp_path.glob(".score.*"))
    before = {name: (tmp_path / "score" / name).read_bytes() for name in made}
    done = score(tmp_path)
    assert done.returncode != 0 and "is there already. A score is written once" in done.stderr
    assert before == {name: (tmp_path / "score" / name).read_bytes() for name in made}
    # the folder of a score that does not exist yet must have a folder to be made in
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "--events", str(FOLDER / "assay_events.tsv")]
        + ["--lines", str(tmp_path / "lines.tsv"), "--support", str(tmp_path / "support")]
        + ["--conditions", str(tmp_path / "conditions"), "--shared", str(tmp_path / "shared")]
        + ["--out", str(tmp_path / "nowhere/score")]
        + ["--events-sha256", "0" * 64, "--lines-sha256", "0" * 64]
        + ["--junctions-sha256", "0" * 64, "--revision", "0" * 40],
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "is no folder" in done.stderr
    # and the four pins are asked for
    done = subprocess.run(
        [sys.executable, str(SCRIPT), "--events", str(FOLDER / "assay_events.tsv")]
        + ["--lines", str(tmp_path / "lines.tsv"), "--support", str(tmp_path / "support")]
        + ["--conditions", str(tmp_path / "conditions"), "--shared", str(tmp_path / "shared")]
        + ["--out", str(tmp_path / "other")],
        capture_output=True,
        text=True,
    )
    assert done.returncode != 0 and "--events-sha256" in done.stderr
    assert not (tmp_path / "other").exists()


def test_it_reads_the_table_that_the_package_writes(tmp_path, monkeypatch):
    """Twelve made-up reads at the junction of the parent of T07, through both stages
    with the line as the prefix, through the script that counts the conditions at the
    junction, and then the scoring script. Eight reads hold the junction whole, one has
    two bases inserted at it, and three have a deletion over it."""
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
    whole, inserted, deleted = "100S200M100S", "100S100M2I100M98S", "100S95M10D95M110S"
    for number, cigar in enumerate([whole] * 8 + [inserted] + [deleted] * 3):
        # the reads with a gap lie on t1, whose junction is after its base 100
        name, on = f"r{number}", ("t1", 1) if number % 2 or cigar != whole else ("t2", 51)
        # every record with the read group of its run, which the lines table names
        group = "\tRG:Z:R\n"
        tags = "\tNM:i:0" + group
        transcript.append(f"{name}\t0\t{on[0]}\t{on[1]}\t60\t{cigar}\t*\t0\t0\t*\t*{tags}")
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
    # the conditions of line 306 are not counted yet
    assert refused(score(tmp_path), tmp_path, "306.aligned.introns.tsv is missing")
    (tmp_path / "conditions/306").mkdir(parents=True)
    (tmp_path / "shared/306").mkdir(parents=True)
    records = tmp_path / "conditions/306/306.records.tsv"
    distances = tmp_path / "shared/306/306.distances.tsv"
    evidence = ["--evidence", str(out / "tx/tx.junction_evidence.tsv")]
    of_the_run = ["--rows", str(out / "306/306.genome_evidence.tsv")]
    of_the_run += ["--introns", str(out / "306/306.genome_intron_support.tsv")]
    for script, arguments, where, lines in (
        (AT_JUNCTION, ["records", *evidence], records, transcript),
        (
            AT_JUNCTION,
            ["compare", "--records", str(records), "--gapless", "1", "3", "5", *of_the_run],
            tmp_path / "conditions/306/306.aligned",
            [],
        ),
        (BETWEEN_GENES, ["distances", *evidence], distances, transcript),
    ):
        counted = subprocess.run(
            [sys.executable, str(script), *arguments, "--out", str(where)],
            input="".join(lines),
            capture_output=True,
            text=True,
        )
        assert counted.returncode == 0, counted.stderr
    # the conditions are counted, and the shared support of line 306 is not yet
    assert refused(score(tmp_path), tmp_path, "306.between_genes.introns.tsv is missing")
    counted = subprocess.run(
        [sys.executable, str(BETWEEN_GENES), "compare", *evidence, *of_the_run]
        + ["--distances", str(distances)]
        + ["--out", str(tmp_path / "shared/306/306.between_genes")],
        capture_output=True,
        text=True,
    )
    assert counted.returncode == 0, counted.stderr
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
    # twelve molecules at the intron on two transcripts, as the package counts
    assert seventh["most_as_now"] == "12"
    assert seventh["as_now_at_10"] == "found"
    # the three with a deletion over the junction have no read base at its two bases,
    # and the one with an insertion does not have them next to each other
    assert (seventh[f"most_{NOMINATED}"], seventh[f"most_{GAPLESS}"]) == ("9", "8")
    assert (seventh[f"{NOMINATED}_at_10"], seventh[f"{NOMINATED}_at_5"]) == (
        "below_the_cutoff",
        "found",
    )
    assert (seventh["primary_condition"], seventh["primary_result"]) == (
        NOMINATED,
        "below_the_cutoff",
    )
    (row,) = [row for row in read(tmp_path, "introns") if row["event"] == "T07"]
    assert (row["before"], row["supporting"], row["resolved"]) == ("12", "12", "12")
    assert (row[f"supporting_{NOMINATED}"], row[f"supporting_{GAPLESS}"]) == ("9", "8")
    summary = json.loads((tmp_path / "score/tan-2016.summary.json").read_text())
    assert [summary["found"][name]["10"] for name in ("as_now", NOMINATED, GAPLESS)] == [1, 0, 0]
    assert summary["primary_results"]["found"] == 0
    # the shared support of the candidate: twelve molecules of the package, at no other gene
    (shared,) = [row for row in read(tmp_path, "shared") if row["event"] == "T07"]
    assert (shared["in_the_table"], shared["counts_are_of"]) == ("yes", "as_now")
    assert (shared["supporting"], shared["only_here"], shared["other_genes_counted"]) == (
        "12",
        "12",
        "0",
    )
    assert sorted(path.name for path in (tmp_path / "score").iterdir()) == [
        "tan-2016.events.tsv",
        "tan-2016.genes.tsv",
        "tan-2016.introns.tsv",
        "tan-2016.shared.tsv",
        "tan-2016.summary.json",
    ]


# ---- a rehearsal on development data: the committed tables of ISO1, and invented events

ISO1 = REPO / "docs/dev/run-reports"
ISO1_INTRONS = ISO1 / "013/genome/iso1/iso1.genome_intron_support.tsv"
ISO1_SUMMARY = ISO1 / "013/genome/iso1/iso1.genome_evidence.summary.json"
ISO1_CONDITIONS = ISO1 / "015/short/aligned.run013.introns.tsv"
ISO1_COMPARED = ISO1 / "015/short/aligned.run013.summary.json"
ISO1_SHARED = ISO1 / "013/compare/between_genes.introns.tsv"
ISO1_BETWEEN = ISO1 / "013/compare/between_genes.summary.json"
# two introns of the pairs of ISO1 at which the conditions part (review agent, 13
# December 2026): the gene, the place, and the molecules as the package counts them,
# under the nominated condition, and in one stretch without a gap
INVENTED = {
    "X01": ("Dmel_CG32443", "NT_037436.4:21306199-21315305", (45, 45, 0)),
    "X02": ("Dmel_CG32580", "NC_004354.4:16019348-16019639", (1340, 6, 6)),
}


def scoring_module():
    spec = importlib.util.spec_from_file_location("tan_2016_score", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def iso1_as_a_line(folder: Path) -> dict:
    """The committed tables of the pairs of ISO1 (runs 013 and 015), laid out as the
    scored run lays out a line. The two steps at the junction did not yet name their
    tables by digest when run 015 was made, so the summaries of the two steps get those
    names here, from the summary of the genome stage of run 013. Everything else is as
    committed."""
    support, conditions = folder / "support/iso1", folder / "conditions/iso1"
    support.mkdir(parents=True)
    conditions.mkdir(parents=True)
    shutil.copy(ISO1_INTRONS, support / "iso1.genome_intron_support.tsv")
    shutil.copy(ISO1_SUMMARY, support / "iso1.genome_evidence.summary.json")
    shutil.copy(ISO1_CONDITIONS, conditions / "iso1.aligned.introns.tsv")
    of_the_run = json.loads(ISO1_SUMMARY.read_text())
    compared = json.loads(ISO1_COMPARED.read_text()) | {
        "records_table_sha256": "56" * 32,
        "rows_table_sha256": of_the_run["rows_table_sha256"],
        "intron_support_table_sha256": of_the_run["intron_support_table_sha256"],
        "introns_table_sha256": hashlib.sha256(ISO1_CONDITIONS.read_bytes()).hexdigest(),
        "code_revision": of_the_run["code_revision"],
    }
    (conditions / "iso1.aligned.summary.json").write_text(json.dumps(compared))
    measured = {
        "evidence_table_sha256": of_the_run["evidence_table_sha256"],
        "overhang": 10,
        "records_table_sha256": "56" * 32,
        "code_revision": of_the_run["code_revision"],
    }
    (conditions / "iso1.records.summary.json").write_text(json.dumps(measured))
    shared = folder / "shared/iso1"
    shared.mkdir(parents=True)
    # Run 013 was made before the script counted the other genes, and its table has the
    # list alone, with commas. No row of it names five, so every list is whole, and the
    # count that the script writes now is the number of names.
    with open(ISO1_SHARED, newline="") as handle:
        committed = list(csv.DictReader(handle, delimiter="\t"))
    written = shared / "iso1.between_genes.introns.tsv"
    with open(written, "w", newline="") as handle:
        writer = csv.DictWriter(handle, SHARED_COLUMNS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        for row in committed:
            names = [] if row["other_genes"] == "." else row["other_genes"].split(",")
            assert len(names) < 5
            writer.writerow(row | {"other_genes_counted": len(names)})
    between = json.loads(ISO1_BETWEEN.read_text()) | {
        "evidence_table_sha256": of_the_run["evidence_table_sha256"],
        "rows_table_sha256": of_the_run["rows_table_sha256"],
        "intron_support_table_sha256": of_the_run["intron_support_table_sha256"],
        "distances_table_sha256": "78" * 32,
        "introns_table_sha256": hashlib.sha256(written.read_bytes()).hexdigest(),
        "code_revision": of_the_run["code_revision"],
    }
    (shared / "iso1.between_genes.summary.json").write_text(json.dumps(between))
    (shared / "iso1.distances.summary.json").write_text(
        json.dumps(
            {
                "evidence_table_sha256": of_the_run["evidence_table_sha256"],
                "distances_table_sha256": "78" * 32,
                "code_revision": of_the_run["code_revision"],
            }
        )
    )
    return of_the_run


def test_the_scoring_script_reads_the_committed_tables_of_iso1(tmp_path):
    """Development data, and no event: the introns of the pairs of ISO1 that reach each
    cutoff under each condition, as the review agent counted them."""
    iso1_as_a_line(tmp_path)
    score_py = scoring_module()
    folders = (tmp_path / "support", tmp_path / "conditions", tmp_path / "shared")
    found = score_py.line_of(*folders, "iso1", "SRR10728584")
    assert len(found.under) == len(found.shared) == 1018
    judged = [
        counts
        for place, counts in found.under.items()
        if found.by_place[place]["junction_informative"] != "no"
    ]
    reaching = {
        condition: [sum(counts[condition] >= cutoff for counts in judged) for cutoff in (10, 5, 2)]
        for condition in score_py.CONDITIONS
    }
    assert reaching == {
        "as_now": [184, 217, 357],
        NOMINATED: [173, 206, 339],
        GAPLESS: [162, 197, 317],
    }
    for gene_id, intron, (package, nominated, gapless) in INVENTED.values():
        counts = found.under[gene_id, intron]
        assert (counts["as_now"], counts[NOMINATED], counts[GAPLESS]) == (
            package,
            nominated,
            gapless,
        )
    # the two that the review agent named, by the other rule that calls 173 introns: the
    # two bases next to each other, with no flank asked for
    with open(ISO1_CONDITIONS, newline="") as handle:
        held = {
            (row["gene_id"], row["intron_start"]): row["supporting_gapless_1"]
            for row in csv.DictReader(handle, delimiter="\t")
        }
    assert (held["Dmel_CG32443", "21306199"], held["Dmel_CG32580", "16019348"]) == ("0", "559")
    # the other genes of the committed table, in the format of run 013: seven rows name
    # more than one gene, three of them two and four of them three
    several = sorted(
        int(row["other_genes_counted"])
        for row in found.shared.values()
        if "," in row["other_genes"]
    )
    assert several == [2, 2, 2, 3, 3, 3, 3]
    assert sum(row["other_genes_counted"] == "0" for row in found.shared.values()) == sum(
        row["other_genes"] == "." for row in found.shared.values()
    )
    # a run of the line that the lines table does not name
    with pytest.raises(SystemExit, match="read group"):
        score_py.line_of(*folders, "iso1", "SRR0")


def test_invented_events_on_the_tables_of_iso1_are_scored_from_end_to_end(tmp_path, monkeypatch):
    """The whole script on development data: two invented events at introns of ISO1,
    with their checksums pinned, in the place of the ten events and the nine lines."""
    of_the_run = iso1_as_a_line(tmp_path)
    score_py = scoring_module()
    monkeypatch.setattr(score_py, "EXPECTED_EVENTS", dict.fromkeys(INVENTED, "iso1"))
    events = tmp_path / "events.tsv"
    events.write_text(
        "event\tline\tgene_ids\tcandidate_introns\teligibility\teligibility_reason\t"
        "eligible_introns\n"
        + "".join(
            f"{name}\tiso1\t{gene_id}\t{intron}\teligible\t.\t{intron}\n"
            for name, (gene_id, intron, _) in INVENTED.items()
        )
    )
    lines = tmp_path / "lines.tsv"
    lines.write_text(
        "line\truns_used\tdepth_at_168_mb\tmate_lengths\tstate\niso1\tSRR10728584\t73.3\t150\tok\n"
    )
    pins = (digest_of(events), digest_of(lines), of_the_run["junction_table_sha256"])
    arguments = (events, lines, tmp_path / "support", tmp_path / "conditions", tmp_path / "shared")
    with pytest.raises(SystemExit, match="and not 0000"):
        score_py.score(*arguments, tmp_path / "score", *pins, "0" * 40)
    assert nothing_written(tmp_path)
    # The five files are written together or not at all: an error while the fourth is
    # written, and an error at the one step that publishes, leave nothing behind
    revision = of_the_run["code_revision"]
    real_fsync, calls = score_py.os.fsync, []

    def fourth_fails(descriptor):
        calls.append(descriptor)
        if len(calls) == 4:
            raise OSError("no space left on device")
        real_fsync(descriptor)

    monkeypatch.setattr(score_py.os, "fsync", fourth_fails)
    with pytest.raises(OSError, match="no space left"):
        score_py.score(*arguments, tmp_path / "score", *pins, revision)
    assert len(calls) == 4 and nothing_written(tmp_path)
    monkeypatch.setattr(score_py.os, "fsync", real_fsync)

    seen = []

    def interrupted(source, target):
        # the folder is still private at the one step that publishes
        seen.append(stat.S_IMODE(os.stat(source).st_mode))
        raise KeyboardInterrupt

    monkeypatch.setattr(score_py.os, "rename", interrupted)
    with pytest.raises(KeyboardInterrupt):
        score_py.score(*arguments, tmp_path / "score", *pins, revision)
    assert nothing_written(tmp_path) and seen == [0o700]
    monkeypatch.undo()
    monkeypatch.setattr(score_py, "EXPECTED_EVENTS", dict.fromkeys(INVENTED, "iso1"))
    summary = score_py.score(*arguments, tmp_path / "score", *pins, revision)
    assert nothing_written(tmp_path) is False and not list(tmp_path.glob(".score.*"))
    assert len(list((tmp_path / "score").iterdir())) == 5
    assert stat.S_IMODE(os.stat(tmp_path / "score").st_mode) == 0o755
    # a score is written once: the folder is never written into again, also when empty
    before = {path.name: path.read_bytes() for path in (tmp_path / "score").iterdir()}
    with pytest.raises(SystemExit, match="is there already. A score is written once"):
        score_py.score(*arguments, tmp_path / "score", *pins, revision)
    assert before == {path.name: path.read_bytes() for path in (tmp_path / "score").iterdir()}
    (tmp_path / "empty").mkdir()
    with pytest.raises(SystemExit, match="is there already"):
        score_py.score(*arguments, tmp_path / "empty", *pins, revision)
    assert not list((tmp_path / "empty").iterdir()) and not list(tmp_path.glob(".empty.*"))
    results = {row["event"]: row for row in read(tmp_path, "events")}
    first, second = results["X01"], results["X02"]
    # ten molecules that cover the window at both introns, as the package counts
    assert (first["as_now_at_10"], second["as_now_at_10"]) == ("found", "found")
    # the primary result parts them: forty-five with read bases at the junction, and six
    assert (first["primary_condition"], first["primary_result"]) == (NOMINATED, "found")
    assert (second["primary_result"], second[f"most_{NOMINATED}"]) == ("below_the_cutoff", "6")
    assert (second[f"{NOMINATED}_at_5"], second[f"{NOMINATED}_at_2"]) == ("found", "found")
    # and the stricter comparison finds neither at ten
    assert (first[f"{GAPLESS}_at_2"], second[f"{GAPLESS}_at_10"]) == ("zero", "below_the_cutoff")
    assert summary["found"] == {
        "as_now": {"10": 2, "5": 2, "2": 2},
        NOMINATED: {"10": 1, "5": 2, "2": 2},
        GAPLESS: {"10": 0, "5": 1, "2": 1},
    }
    assert summary["primary_results"]["found"] == 1 and summary["assessable"] == 2
    assert summary["genome_evidence_was_run_with"]["code_revision"] == of_the_run["code_revision"]
    # the shared support of the two candidates, as the committed table of run 013 has it
    shared = {row["event"]: row for row in read(tmp_path, "shared")}
    assert (shared["X01"]["supporting"], shared["X02"]["supporting"]) == ("45", "1340")
    assert (shared["X02"]["in_the_table"], shared["X02"]["only_here"]) == ("yes", "1340")
    assert "other_genes" not in shared["X01"] and shared["X01"]["other_genes_counted"] == "0"
