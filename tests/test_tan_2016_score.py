"""The scoring script for the data of Tan et al. 2016, on made-up tables only.

Nothing of RetroDetector has been run on the nine lines, and these tests use no read of
them: the events are the real ones, and every count is invented.
"""

import csv
import json
import subprocess
import sys
from pathlib import Path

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


def support_row(gene: str, intron: str, molecules: int, supporting: int, resolved: int = 0):
    contig, place = intron.split(":")
    start, end = place.split("-")
    row = dict.fromkeys(INTRON_SUPPORT_COLUMNS, "0")
    row.update(
        gene_id=gene,
        contig=contig,
        intron_start=start,
        intron_end=end,
        intron_length=str(int(end) - int(start) + 1),
        junction_informative="yes",
        junctions="t:1",
        molecules=str(molecules),
        parent_with_intron=str(molecules - supporting),
        supporting_molecules=str(supporting),
        resolved_molecules=str(resolved),
        unresolved_molecules=str(supporting - resolved),
    )
    return row


def write(folder: Path, tables: dict[str, list[dict]], states: dict[str, str] | None = None):
    """The tables of each line, and the lines table of the preflight."""
    for line, rows in tables.items():
        path = folder / "support" / line / f"{line}.genome_intron_support.tsv"
        path.parent.mkdir(parents=True, exist_ok=True)
        with open(path, "w", newline="") as handle:
            writer = csv.DictWriter(
                handle, INTRON_SUPPORT_COLUMNS, delimiter="\t", lineterminator="\n"
            )
            writer.writeheader()
            writer.writerows(rows)
    with open(folder / "lines.tsv", "w") as out:
        out.write(
            "line\truns_used\truns_not_used\tpairs\tbases\tdepth_at_168_mb\tmate_lengths\tstate\n"
        )
        for line in LINES:
            state = (states or {}).get(line, "ok")
            out.write(f"{line}\tR\t.\t1\t1\t17.5\t45;75\t{state}\n")


def score(folder: Path) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--events", str(FOLDER / "assay_events.tsv")]
        + ["--lines", str(folder / "lines.tsv"), "--support", str(folder / "support")]
        + ["--out", str(folder / "score")],
        capture_output=True,
        text=True,
    )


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
        # T06: its intron under another gene, and thirty at another intron of its gene
        "859": [
            support_row("Dmel_other", eligible("T06")[0], 40, 40),
            support_row(gene("T06"), other_intron, 30, 30),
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
    assert sixth["that_intron"] == other_intron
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
    assert len(summary["sha256_of_what_was_read"]) == 2 + 8
    assert "2 of 10 events found at 10 molecules, 7 assessable" in done.stderr


def test_with_every_line_usable_eight_events_are_assessable(tmp_path):
    write(tmp_path, {line: [] for line in LINES})
    assert score(tmp_path).returncode == 0
    summary = json.loads((tmp_path / "score.summary.json").read_text())
    assert summary["assessable"] == 8
    assert summary["results_at_the_primary_cutoff"]["zero"] == 8


def test_what_ends_the_scoring(tmp_path):
    write(tmp_path, {line: [] for line in LINES}, {"380": "a_planned_run_failed"})
    done = score(tmp_path)
    assert done.returncode != 0 and "The preflight is not complete" in done.stderr
    assert not (tmp_path / "score.events.tsv").exists()
    write(tmp_path, {line: [] for line in LINES})
    (tmp_path / "support/714/714.genome_intron_support.tsv").unlink()
    done = score(tmp_path)
    assert done.returncode != 0 and "714.genome_intron_support.tsv is missing" in done.stderr
    row = support_row(gene("T09"), eligible("T09")[0], 2, 2)
    write(tmp_path, {line: [row, row] if line == "335" else [] for line in LINES})
    done = score(tmp_path)
    assert done.returncode != 0 and "has two rows" in done.stderr


def test_it_reads_the_table_that_the_package_writes(tmp_path):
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
        transcript.append(f"{name}\t0\t{on[0]}\t{on[1]}\t60\t100S200M100S\t*\t0\t0\t*\t*\n")
        genome.append(f"{name}\t0\tother\t5001\t60\t400M\t*\t0\t0\t*\t*\n")
    out = tmp_path / "support"
    write_junction_evidence(transcript, junctions, out, "tx")
    write_genome_evidence(
        genome, junctions, out / "tx/tx.junction_evidence.tsv", out, "306", probe=10
    )
    write(tmp_path, {line: [] for line in LINES if line != "306"})
    done = score(tmp_path)
    assert done.returncode == 0, done.stderr
    seventh = next(row for row in read(tmp_path, "events") if row["event"] == "T07")
    # six molecules on each of two transcripts: twelve at the intron
    assert seventh["most_supporting_at_an_eligible_intron"] == "12"
    assert seventh["result_at_10"] == "found"
    (row,) = [row for row in read(tmp_path, "introns") if row["event"] == "T07"]
    assert (row["before"], row["supporting"], row["resolved"]) == ("12", "12", "12")
