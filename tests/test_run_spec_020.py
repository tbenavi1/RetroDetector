"""Run specification 020: the mapped reads of line 335 at the junction of T09.

The script is fixed to one gene of one line, with its coordinates. The tests give it
made-up bases at those coordinates, and no read of any line.
"""

from __future__ import annotations

import csv
import hashlib
import importlib.util
import json
import os
import random
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest
import short_read_stage as stage

from retrodetector.cigar import parse_cigar

REPO = Path(__file__).resolve().parents[1]
SPEC = REPO / "docs/dev/run-specs/020-the-mapped-reads-of-line-335-at-the-junction-of-t09.md"
SPEC_19 = REPO / "docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md"
FOLDER = REPO / "docs/dev/run-specs/020"
SCRIPT = FOLDER / "reads_at_the_junction.py"
JUNCTIONS = FOLDER / "junctions_of_the_gene.tsv"
TAN = REPO / "docs/dev/truth-sets/tan-2016"
REPORT_19 = REPO / "docs/dev/run-reports/019"

_spec = importlib.util.spec_from_file_location("reads_at_the_junction", SCRIPT)
t9 = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(t9)

TARGET, COMPARATOR = t9.TARGET, t9.COMPARATOR
FIRST = t9.REGION[0]
STEPS = ("A", "B", "C", "D", "E")
OUTCOMES = (
    "unresolved_few_spliced_at_the_comparator",
    "unresolved_few_with_the_intron_at_the_assay_junction",
    "molecules_met_the_spliced_criterion",
    "unresolved_few_or_conflicting_spliced_readings",
    "no_record_met_the_spliced_criterion",
)


def sha256(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def run(*arguments, records: str | None = None) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(SCRIPT), *map(str, arguments)],
        input=records,
        capture_output=True,
        text=True,
    )


def blocks() -> dict[str, str]:
    """The shell blocks of the specification, by the letter of their step."""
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


def pinned(name: str) -> str:
    """The SHA-256 that the table of inputs gives for a reference file."""
    line = next(row for row in SPEC.read_text().splitlines() if row.startswith(f"| `{name}` |"))
    return re.search(r"`([0-9a-f]{64})`", line).group(1)


def once(text: str, old: str, new: str) -> str:
    assert text.count(old) == 1, old
    return text.replace(old, new)


def exons_of(rows: list[dict[str, str]]) -> list[tuple[int, int]]:
    """The exons of a transcript in the genome, from its rows of the junction table."""
    rows = sorted(rows, key=lambda row: int(row["junction_index"]))
    start = int(rows[0]["intron_start"]) - int(rows[0]["left_exon_length"])
    found = []
    for row in rows:
        found.append((start, int(row["intron_start"]) - 1))
        start = int(row["intron_end"]) + 1
    found.append((start, start + int(rows[-1]["right_exon_length"]) - 1))
    return found


def references(folder: Path, region: str, change=None) -> SimpleNamespace:
    """A genome with made-up bases at the place, and the three transcripts of it."""
    folder.mkdir(parents=True, exist_ok=True)
    rows = read(JUNCTIONS)
    transcripts = {}
    for name in sorted({row["transcript_id"] for row in rows}):
        its = exons_of([row for row in rows if row["transcript_id"] == name])
        transcripts[name] = "".join(region[a - FIRST : b - FIRST + 1] for a, b in its)
    junctions = folder / "junctions.tsv"
    lines = JUNCTIONS.read_text().splitlines()
    if change:
        lines, transcripts = change(lines, transcripts)
    # a row of another gene before and after, which the script must pass over
    other = "Gene_X\tNM_X.1\t1\t100\tNT_X.1\t+\t101\t200\t100\t100\t100"
    junctions.write_text("\n".join([lines[0], other, *lines[1:], other]) + "\n")
    fasta = folder / "transcripts.fa"
    fasta.write_text(
        ">NM_X.1 another\nACGT\n" + "".join(f">{n} made up\n{s}\n" for n, s in transcripts.items())
    )
    genome = folder / "genome.fa"
    genome.write_text(f">NT_X.1\nACGT\n>{t9.CONTIG} made up\n{'N' * (FIRST - 1)}\n{region}\nAC\n")
    return SimpleNamespace(junctions=junctions, transcripts=fasta, genome=genome)


@pytest.fixture(scope="module")
def place(tmp_path_factory) -> SimpleNamespace:
    folder = tmp_path_factory.mktemp("place")
    region = "".join(random.Random(20).choices("ACGT", k=t9.REGION[1] - FIRST + 1))
    files = references(folder, region)
    locus = folder / "t09.locus.json"
    done = run(
        "locus",
        "--junctions",
        files.junctions,
        "--transcripts",
        files.transcripts,
        "--genome",
        files.genome,
        "--out",
        locus,
    )
    assert done.returncode == 0, done.stderr
    return SimpleNamespace(folder=folder, region=region, locus=locus, **vars(files))


def bases(place, first: int, last: int) -> str:
    return place.region[first - FIRST : last - FIRST + 1]


def spliced(place, intron, left: int, right: int) -> str:
    """A read of a copy: the last bases of one exon and the first of the next."""
    start, end = intron
    return bases(place, start - left, start - 1) + bases(place, end + 1, end + right)


def unlike(*sequences: str) -> str:
    """Bases that differ from every one of some sequences, place by place."""
    return "".join(
        next(base for base in "ACGT" if base not in here) for here in zip(*sequences, strict=True)
    )


def record(name, run_, reference, position, cigar, sequence, flag=0, quality=60) -> str:
    fields = (name, flag, reference, position, quality, cigar, "*", 0, 0, sequence, "*")
    return "\t".join(map(str, fields)) + f"\tNM:i:0\tRG:Z:{run_}\n"


def records_step(place, folder: Path, space: str, lines: list[str]):
    folder.mkdir(parents=True, exist_ok=True)
    out = folder / f"{space}.records.tsv"
    done = run(
        "records", "--space", space, "--locus", place.locus, "--out", out, records="".join(lines)
    )
    return done, out


def tables_step(place, folder: Path, genome: list[str], transcripts: list[str]):
    one, first = records_step(place, folder, "transcripts", transcripts)
    two, second = records_step(place, folder, "genome", genome)
    assert one.returncode == 0 and two.returncode == 0, one.stderr + two.stderr
    out = folder / "out"
    done = run("tables", "--locus", place.locus, "--records", first, second, "--outdir", out)
    assert done.returncode == 0, done.stderr
    return done.stdout.strip(), out


def count(rows, column="molecules", **wanted) -> int:
    found = [row for row in rows if all(row[key] == value for key, value in wanted.items())]
    assert len(found) == 1, wanted
    return int(found[0][column])


# ------------------------------------------------------------- what is fixed beforehand


def test_what_the_script_is_fixed_to_is_what_the_truth_set_and_run_019_say():
    rows = [row for row in read(TAN / "assay_junctions.tsv") if row["event"] == "T09"]
    assert {row["line"] for row in rows} == {t9.LINE}
    assert {row["gene_id"] for row in rows} == {t9.GENE}
    assert {row["transcript_id"]: int(row["junction_position"]) for row in rows} == (
        t9.TARGET_JUNCTIONS
    )
    assert {(row["contig"], row["strand"]) for row in rows} == {(t9.CONTIG, "+")}
    assert {(int(row["intron_start"]), int(row["intron_end"])) for row in rows} == {TARGET}
    # the comparator is the intron that the score of run 019 names for the gene
    weaker = [row for row in read(REPORT_19 / "score/tan-2016.genes.tsv") if row["event"] == "T09"]
    assert weaker[0]["that_intron"] == t9.name_of(COMPARATOR)
    assert (weaker[0]["introns_with_support"], weaker[0]["most_supporting_at_an_intron"]) == (
        "3",
        "11",
    )
    scored = [
        row for row in read(REPORT_19 / "score/tan-2016.introns.tsv") if row["event"] == "T09"
    ]
    assert [(row["intron"], row["before"]) for row in scored] == [(t9.name_of(TARGET), "0")]
    runs = [row["run"] for row in read(REPORT_19 / "bam/335/reads_in.tsv")]
    assert set(runs) == {*t9.RUNS, "all"}
    # the rows of the gene that lie beside the script give the same junctions
    beside = read(JUNCTIONS)
    assert {row["gene_id"] for row in beside} == {t9.GENE}
    for intron, junctions in ((TARGET, t9.TARGET_JUNCTIONS), (COMPARATOR, t9.COMPARATOR_JUNCTIONS)):
        found = {
            row["transcript_id"]: int(row["junction_position"])
            for row in beside
            if (int(row["intron_start"]), int(row["intron_end"])) == intron
        }
        assert found == junctions


def test_the_specification_names_what_exists_and_pins_the_files_of_run_019():
    text = SPEC.read_text()
    assert sorted(blocks()) == sorted(("start", *STEPS))
    assert "reads_at_the_junction.py" in text and SCRIPT.is_file()
    left = {row["path_under_work"]: row for row in read(REPORT_19 / "left-on-cluster.tsv")}
    for name in (
        "bam/335/transcripts.bam",
        "bam/335/genome.bam",
        "junction/335/335.aligned.introns.tsv",
    ):
        row = left[name]
        assert row["sha256"] in text, name
        # each is checked in step A, before a record is read
        assert f"{row['sha256']}  $R19/{name}\n" in blocks()["A"], name
        assert row["copy_on_project_storage"].endswith("/RetroDetector/run019/" + name)
        assert f"$R19/{name}" in text
    # the three reference files are those of run 019, by their checksums
    before = SPEC_19.read_text()
    for name in ("J", "TX", "GENOME"):
        digest = pinned(name)
        assert digest in before and text.count(digest) == 2, name
    # what the specification says of the script is what the script has
    for intron in (TARGET, COMPARATOR):
        assert t9.name_of(intron) in text
    for transcript, position in (*t9.TARGET_JUNCTIONS.items(), *t9.COMPARATOR_JUNCTIONS.items()):
        assert transcript in text and str(position) in text
    assert f"pos>={t9.REGION[0]} && pos<={t9.REGION[1]}" in text
    assert f"{t9.CONTIG}:{t9.REGION[0]}-{t9.REGION[1]}" in text
    reading_rows = 3 * 6 * 3 * len(t9.READINGS) * (1 + len(t9.QUALITIES))
    point_rows = 2 * 6 * 3 * sum(len(bins) for _p, _m, bins in t9.measures())
    screen_rows = 6 * 3 * 2 * len(t9.OF_A_SPLICED_MOLECULE)
    assert f"{reading_rows:,}, {point_rows:,}, and {screen_rows:,} rows" in text
    for outcome in OUTCOMES:
        assert f"| `{outcome}` |" in text
    for reading in t9.READINGS[1:]:
        assert f"| `{reading}` |" in text
    for name in (*t9.SCREEN, *t9.OF_A_SPLICED_MOLECULE):
        assert f"`{name}`" in text
    assert (t9.MISMATCHES, t9.MARGIN, t9.ENOUGH, t9.WINDOW) == (2, 3, 5, 45)
    # the screen is that of the package, with the defaults that run 019 used
    assert (t9.OVERHANG, t9.MAX_INSERTED) == (10, 10)
    assert "The defaults: 10 transcript bases on each side of a junction, at most 10" in before
    # the sentences that the review agent gave for a zero and for a count
    assert (
        "No record in the inspected mappings met the prespecified spliced criterion at the "
        "assay junction." in text
    )
    assert "**So the junction table, the transcripts, and the genome agree at this gene.**" in text
    assert '"Fewer than five molecules met only the spliced criterion at the comparator."' in text
    assert "had a spliced record and no with-intron record at the assay junction." in text


# -------------------------------------------------------------------------- the place


def test_the_place_is_read_from_the_reference_files(place):
    found = json.loads(place.locus.read_text())
    assert found["region_sequence"] == place.region
    assert (found["region_start"], found["region_end"]) == t9.REGION
    assert sorted(found["transcripts"]) == sorted(t9.TARGET_JUNCTIONS)
    places = [intron["place"] for intron in found["introns"]]
    assert sorted(places) == ["comparator", "other", "other", "other", "other", "target"]
    target = next(intron for intron in found["introns"] if intron["place"] == "target")
    assert (target["start"], target["end"], target["length"]) == (*TARGET, 163)
    assert target["junctions"] == t9.TARGET_JUNCTIONS
    assert found["junctions_sha256"] == sha256(place.junctions)
    assert found["genome_sha256"] == sha256(place.genome)


def moved(lines, transcripts):
    row = next(i for i, line in enumerate(lines) if "\tNM_142141.3\t3\t1152\t" in line)
    lines[row] = lines[row].replace("\t1152\t", "\t1153\t")
    return lines, transcripts


def another_base(lines, transcripts):
    name = "NM_206490.3"
    base = "A" if transcripts[name][1300] != "A" else "C"
    transcripts[name] = transcripts[name][:1300] + base + transcripts[name][1301:]
    return lines, transcripts


def a_fourth_transcript(lines, transcripts):
    more = [line.replace("NM_142141.3", "NM_NEW.1") for line in lines if "NM_142141.3" in line]
    transcripts["NM_NEW.1"] = transcripts["NM_142141.3"]
    return [*lines, *more], transcripts


def another_strand(lines, transcripts):
    return [line.replace("\t+\t", "\t-\t") for line in lines], transcripts


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (moved, "junction 3 is out of place"),
        (another_base, "NM_206490.3 is not the sequence of its exons"),
        (a_fourth_transcript, "the transcripts of Dmel_CG3631 are"),
        (another_strand, "is not on the forward strand"),
    ],
)
def test_the_place_is_refused_when_the_annotation_is_not_as_written(
    place, tmp_path, change, message
):
    files = references(tmp_path, place.region, change)
    out = tmp_path / "t09.locus.json"
    done = run(
        "locus",
        "--junctions",
        files.junctions,
        "--transcripts",
        files.transcripts,
        "--genome",
        files.genome,
        "--out",
        out,
    )
    assert done.returncode == 1 and message in done.stderr, done.stderr
    assert not out.exists()


# ------------------------------------------------------------------------ the records


def some_records(place) -> tuple[list[str], list[str]]:
    """Records of nine molecules at the intron of the assay, in both mappings."""
    start, end = TARGET
    junction = t9.TARGET_JUNCTIONS["NM_142141.3"]
    copy = spliced(place, TARGET, 30, 15)
    gene = bases(place, start - 20, start + 24)
    past = unlike(bases(place, start, start + 19), bases(place, end + 1, end + 20))
    genome = [
        # m1, a read of a copy, clipped at the end of the exon
        record("m1", "SRR018521", t9.CONTIG, start - 30, "30M15S", copy, flag=65),
        # m2, a read of the gene, over the left end of the intron
        record("m2", "SRR018521", t9.CONTIG, start - 20, "45M", gene, flag=65),
        # m3 reaches two bases past the exon
        record("m3", "SRR018522", t9.CONTIG, start - 43, "43M2S", spliced(place, TARGET, 43, 2)),
        # m4 has bases past the exon that are of neither sequence
        record(
            "m4",
            "SRR018522",
            t9.CONTIG,
            start - 25,
            "25M20S",
            bases(place, start - 25, start - 1) + past,
        ),
        # m5 lies in the exon, at one of the places for comparison, far from the intron
        record(
            "m5", "SRR018521", t9.CONTIG, start - 100, "45M", bases(place, start - 100, start - 56)
        ),
        # m6 lies in the exon, near the intron
        record(
            "m6", "SRR018521", t9.CONTIG, start - 60, "45M", bases(place, start - 60, start - 16)
        ),
        # m7, a read of a copy with its longer part in the right exon
        record("m7", "SRR018522", t9.CONTIG, end + 1, "12S33M", spliced(place, TARGET, 12, 33)),
        # m7 again, a record with its first bases cut away, and one without bases
        record(
            "m7",
            "SRR018522",
            t9.CONTIG,
            end + 1,
            "20H25M",
            bases(place, end + 1, end + 25),
            2048,
            0,
        ),
        record("m7", "SRR018522", t9.CONTIG, end + 1, "12S33M", "*", flag=256, quality=7),
        # m9, the second mate of a pair, wholly inside the intron
        record(
            "m9",
            "SRR018521",
            t9.CONTIG,
            start + 50,
            "45M",
            bases(place, start + 50, start + 94),
            129,
        ),
    ]
    transcripts = [
        # m1 is aligned over the junction, and has a record on a second transcript
        record("m1", "SRR018521", "NM_142141.3", junction - 29, "45M", copy, flag=65),
        record("m1", "SRR018521", "NM_169605.3", 1147 - 29, "45M", copy, flag=2113),
        # m2 is clipped where the exon ends
        record("m2", "SRR018521", "NM_142141.3", junction - 19, "20M25S", gene, flag=65),
        # m8 has read bases inserted at the junction
        record(
            "m8",
            "SRR018521",
            "NM_206490.3",
            1218 - 19,
            "20M3I22M",
            bases(place, start - 20, start - 1) + "ACG" + bases(place, end + 1, end + 22),
        ),
    ]
    return genome, transcripts


def test_a_record_is_read_against_the_genome_and_against_the_spliced_sequence(place, tmp_path):
    genome, transcripts = some_records(place)
    done, out = records_step(place, tmp_path, "genome", genome)
    assert done.returncode == 0, done.stderr
    target = t9.name_of(TARGET)
    rows = [row for row in read(out) if row["intron"] == target]
    by_name = {}
    for row in rows:
        by_name.setdefault(row["read_name"], []).append(row)
    assert [row["reading"] for row in by_name["m1"]] == ["spliced"]
    assert by_name["m1"][0]["differs_from_the_spliced"] == "0"
    assert int(by_name["m1"][0]["differs_from_the_genome"]) >= 3
    assert (by_name["m1"][0]["bases_on_the_side_that_stays"], by_name["m1"][0]["mate"]) == (
        "30",
        "1",
    )
    assert "left_end:ends_there:10+" in by_name["m1"][0]["counted"]
    assert "junction:reads_as_spliced_by_shorter_side:10+" in by_name["m1"][0]["counted"]
    assert [row["reading"] for row in by_name["m2"]] == ["with_intron"]
    assert "left_end:aligned_over:10+" in by_name["m2"][0]["counted"]
    assert [row["reading"] for row in by_name["m3"]] == ["cannot_tell"]
    assert "left_end:ends_there:1-4" in by_name["m3"][0]["counted"]
    assert [row["reading"] for row in by_name["m4"]] == ["neither"]
    # far from the intron a record is counted at the place for comparison and not read
    assert [(row["near"], row["reading"]) for row in by_name["m5"]] == [("no", "")]
    assert by_name["m5"][0]["counted"] == "left_90:aligned_over:10+"
    assert [row["reading"] for row in by_name["m6"]] == ["does_not_reach"]
    assert [(row["reading"], row["primary"]) for row in by_name["m7"]] == [
        ("spliced", "yes"),
        ("does_not_reach", "no"),
        ("no_sequence", "no"),
    ]
    assert "right_end:begins_there:10+" in by_name["m7"][0]["counted"]
    assert "intron:near_by_mapping_quality:1-19" in by_name["m7"][2]["counted"]
    assert [(row["reading"], row["mate"]) for row in by_name["m9"]] == [("does_not_reach", "2")]
    summary = json.loads(Path(str(out) + ".summary.json").read_text())
    assert summary["records_read"] == len(genome)
    assert summary["records_table_sha256"] == sha256(out)

    done, out = records_step(place, tmp_path, "transcripts", transcripts)
    assert done.returncode == 0, done.stderr
    rows = {(row["read_name"], row["primary"]): row for row in read(out) if row["intron"] == target}
    assert rows["m1", "yes"]["reading"] == rows["m1", "no"]["reading"] == "spliced"
    assert "junction:aligned_over_the_junction:10+" in rows["m1", "yes"]["counted"]
    assert rows["m2", "yes"]["reading"] == "with_intron"
    assert "left_end:ends_there:10+" in rows["m2", "yes"]["counted"]
    assert (
        "junction:aligned_over_the_junction_with_inserted_bases:all"
        in (rows["m8", "yes"]["counted"])
    )


def test_an_end_of_a_record_counts_at_the_end_of_an_exon_and_not_inside_the_intron(place, tmp_path):
    start, end = TARGET
    lines = [
        # ends at the last base of the intron, and begins at its first
        record("a", "SRR018521", t9.CONTIG, end - 44, "45M", bases(place, end - 44, end)),
        record("b", "SRR018521", t9.CONTIG, start, "45M", bases(place, start, start + 44)),
        # ends at the last base of the left exon, and begins at the first of the right one
        record("c", "SRR018521", t9.CONTIG, start - 45, "45M", bases(place, start - 45, start - 1)),
        record("d", "SRR018521", t9.CONTIG, end + 1, "45M", bases(place, end + 1, end + 45)),
        # ends and begins at a place for comparison, with and without clipped bases
        record(
            "e", "SRR018521", t9.CONTIG, start - 135, "45M", bases(place, start - 135, start - 91)
        ),
        record(
            "f",
            "SRR018521",
            t9.CONTIG,
            start - 90,
            "7S38M",
            "A" * 7 + bases(place, start - 90, start - 53),
        ),
    ]
    done, out = records_step(place, tmp_path, "genome", lines)
    assert done.returncode == 0, done.stderr
    counted = {
        row["read_name"]: sorted(e for e in row["counted"].split(";") if "intron:" not in e)
        for row in read(out)
        if row["intron"] == t9.name_of(TARGET)
    }
    assert counted == {
        "a": [],
        "b": [],
        "c": ["left_end:ends_there:no_clip"],
        "d": ["right_end:begins_there:no_clip"],
        "e": ["left_135:begins_there:no_clip", "left_90:ends_there:no_clip"],
        "f": ["left_90:begins_there:5-9"],
    }


def test_a_molecule_is_counted_once_across_mates_records_transcripts_and_mappings(place, tmp_path):
    outcome, out = tables_step(place, tmp_path, *some_records(place))
    reading = read(out / "t09.reading.tsv")
    points = read(out / "t09.points.tsv")
    screen = read(out / "t09.screen.tsv")
    assert len(reading) == 3 * 6 * 3 * len(t9.READINGS) * 5 == 2160
    assert len(points) == 2 * 6 * 3 * sum(len(bins) for _p, _m, bins in t9.measures()) == 2700
    assert len(screen) == 6 * 3 * 2 * len(t9.OF_A_SPLICED_MOLECULE) == 288
    target = {"place": "target", "mapping_quality": "all"}

    def molecules(space, run_, what, column="molecules"):
        return count(reading, column, space=space, run=run_, reading=what, **target)

    # m1 and m7 read as spliced, and m1 has four records in the two mappings
    assert molecules("genome", "all", "spliced") == 2
    assert molecules("transcripts", "all", "spliced") == 1
    assert molecules("either", "all", "spliced") == 2
    assert molecules("either", "all", "spliced", "records") == 4
    assert molecules("either", "SRR018521", "spliced") == 1
    assert molecules("either", "SRR018522", "spliced") == 1
    assert molecules("transcripts", "all", "spliced", "molecules_from_primary_records_alone") == 1
    # m2 with the intron, m3 too short to tell, m4 neither, and m6 and m9 in one piece
    assert molecules("either", "all", "with_intron") == 1
    assert molecules("either", "all", "cannot_tell") == 1
    assert molecules("either", "all", "neither") == 2  # m4, and m8 with its inserted bases
    assert molecules("either", "all", "does_not_reach") == 2
    assert molecules("either", "all", "no_sequence") == 0
    # by mapping quality, a molecule is in the bin of its best record of that reading
    high = {"place": "target", "space": "either", "run": "all", "mapping_quality": "60+"}
    assert count(reading, reading="spliced", **high) == 2
    every = sum(
        count(reading, reading=what, **dict(target, space="either", run="all"))
        for what in t9.READINGS
    )
    assert every == 8  # all but m5, which is not near the intron

    def at(space, point, measure, name, column="molecules"):
        wanted = {"space": space, "place": "target", "run": "all", "point": point}
        return count(points, column, measure=measure, bin=name, **wanted)

    assert at("transcripts", "junction", "aligned_over_the_junction", "10+") == 1
    assert at("transcripts", "junction", "aligned_over_the_junction", "10+", "records") == 2
    assert (
        at("transcripts", "junction", "aligned_over_the_junction", "10+", "records_not_primary")
        == 1
    )
    assert at("genome", "junction", "aligned_over_the_junction", "10+") == 0
    assert at("genome", "left_end", "ends_there", "10+") == 2  # m1 and m4
    assert at("genome", "left_end", "aligned_over", "10+") == 1
    assert at("genome", "left_90", "aligned_over", "10+") == 1
    assert at("genome", "intron", "near", "all") == 7
    assert at("genome", "intron", "near", "all", "records") == 9
    assert at("genome", "intron", "near", "all", "records_not_primary") == 2
    # nothing of these records is at the comparator
    assert (
        count(
            reading,
            space="either",
            place="comparator",
            run="all",
            reading="spliced",
            mapping_quality="all",
        )
        == 0
    )
    # of the two molecules that read as spliced, m1 has a record on a transcript that
    # passes the screen of run 019, and m7 has no record on a transcript
    fared = {"place": "target", "run": "all", "reading": "spliced"}
    assert count(screen, in_the_screen_of_run_019="a_record_passes", **fared) == 1
    assert (
        count(
            screen,
            in_the_screen_of_run_019="no_nearby_record_on_a_transcript_with_this_junction",
            **fared,
        )
        == 1
    )
    assert sum(int(row["molecules"]) for row in screen if row["place"] == "target") == 4
    assert at("transcripts", "junction", "screen_of_run_019", "passes") == 2  # m1 and m8
    assert at("transcripts", "junction", "screen_of_run_019", "passes", "records") == 3
    assert at("transcripts", "junction", "screen_of_run_019", "right_short") == 1  # m2
    summary = json.loads((out / "t09.summary.json").read_text())
    assert summary["outcome"] == outcome == "unresolved_few_spliced_at_the_comparator"
    assert summary["the_result_of_run_019_is_unchanged"] is True
    # a record that passes the screen at the junction of the assay is against the zero
    assert summary["agrees_with_the_zero_of_run_019"] is False
    assert summary["at_the_assay_junction_passing_the_screen_of_run_019"] == {
        "records": 3,
        "molecules": 2,
    }
    assert summary["reading_table_sha256"] == sha256(out / "t09.reading.tsv")
    assert summary["screen_table_sha256"] == sha256(out / "t09.screen.tsv")
    text = "".join(
        (out / f"t09.{name}.tsv").read_text() for name in ("reading", "points", "screen")
    )
    assert not re.search(r"\bm[1-9]\b", text)  # no read name leaves the records tables


def molecules_of(place, spliced_at_the_target: int, with_intron: int, at_the_comparator: int):
    start, end = TARGET
    lines = []
    for number in range(spliced_at_the_target):
        lines.append(
            record(
                f"s{number}",
                "SRR018521",
                t9.CONTIG,
                start - 30,
                "30M15S",
                spliced(place, TARGET, 30, 15),
            )
        )
    for number in range(with_intron):
        lines.append(
            record(
                f"w{number}",
                "SRR018522",
                t9.CONTIG,
                end - 19,
                "45M",
                bases(place, end - 19, end + 25),
            )
        )
    for number in range(at_the_comparator):
        lines.append(
            record(
                f"c{number}",
                "SRR018521",
                t9.CONTIG,
                COMPARATOR[1] + 1,
                "15S30M",
                spliced(place, COMPARATOR, 15, 30),
            )
        )
    return lines


@pytest.mark.parametrize(
    ("numbers", "outcome"),
    [
        ((6, 6, 6), "molecules_met_the_spliced_criterion"),
        ((5, 5, 5), "molecules_met_the_spliced_criterion"),
        ((0, 6, 6), "no_record_met_the_spliced_criterion"),
        ((4, 6, 6), "unresolved_few_or_conflicting_spliced_readings"),
        ((1, 6, 6), "unresolved_few_or_conflicting_spliced_readings"),
        ((6, 4, 6), "unresolved_few_with_the_intron_at_the_assay_junction"),
        ((6, 6, 4), "unresolved_few_spliced_at_the_comparator"),
        ((0, 0, 0), "unresolved_few_spliced_at_the_comparator"),
    ],
)
def test_the_outcome_is_read_as_the_specification_says(place, tmp_path, numbers, outcome):
    # the mapping to the transcripts has no record of the gene here, which is no error
    found, out = tables_step(place, tmp_path, molecules_of(place, *numbers), [])
    assert found == outcome and outcome in OUTCOMES
    summary = json.loads((out / "t09.summary.json").read_text())
    both = summary["molecules_in_either_mapping"]
    assert both["target"]["all"]["spliced_alone"] == numbers[0]
    assert both["target"]["all"]["with_intron_alone"] == numbers[1]
    assert both["target"]["SRR018522"]["with_intron_alone"] == numbers[1]
    assert both["comparator"]["all"]["spliced_alone"] == numbers[2]
    assert both["comparator"]["SRR018522"]["spliced_alone"] == 0
    assert summary["agrees_with_the_zero_of_run_019"] is True


def both_ways(place, name: str, intron=TARGET) -> list[str]:
    """A molecule whose first mate reads as spliced and whose second reads the intron."""
    start, end = intron
    return [
        record(
            name, "SRR018521", t9.CONTIG, start - 30, "30M15S", spliced(place, intron, 30, 15), 65
        ),
        record(
            name, "SRR018521", t9.CONTIG, end - 19, "45M", bases(place, end - 19, end + 25), 129
        ),
    ]


@pytest.mark.parametrize(
    ("numbers", "conflicting", "outcome"),
    [
        # five that read both ways at the junction of the assay are not five spliced ones,
        # and not five with the intron: the case that the review agent made
        ((0, 0, 5), (5, 0), "unresolved_few_with_the_intron_at_the_assay_junction"),
        ((0, 6, 6), (5, 0), "unresolved_few_or_conflicting_spliced_readings"),
        ((4, 6, 6), (1, 0), "unresolved_few_or_conflicting_spliced_readings"),
        # the only spliced record is of a molecule that reads both ways: not a zero
        ((0, 6, 6), (1, 0), "unresolved_few_or_conflicting_spliced_readings"),
        ((6, 4, 6), (5, 0), "unresolved_few_with_the_intron_at_the_assay_junction"),
        ((6, 6, 4), (0, 3), "unresolved_few_spliced_at_the_comparator"),
        # the gates are met without them, and they are shown all the same
        ((5, 5, 5), (2, 2), "molecules_met_the_spliced_criterion"),
    ],
)
def test_a_molecule_that_reads_both_ways_opens_no_gate(
    place, tmp_path, numbers, conflicting, outcome
):
    lines = molecules_of(place, *numbers)
    for number in range(conflicting[0]):
        lines += both_ways(place, f"b{number}")
    for number in range(conflicting[1]):
        lines += both_ways(place, f"d{number}", COMPARATOR)
    found, out = tables_step(place, tmp_path, lines, [])
    assert found == outcome
    summary = json.loads((out / "t09.summary.json").read_text())
    assert summary["molecules_in_either_mapping"]["target"]["all"] == {
        "spliced_alone": numbers[0],
        "with_intron_alone": numbers[1],
        "spliced_and_with_intron": conflicting[0],
        "spliced_with_those_that_read_both_ways": numbers[0] + conflicting[0],
        "with_intron_with_those_that_read_both_ways": numbers[1] + conflicting[0],
    }
    at_the_comparator = summary["molecules_in_either_mapping"]["comparator"]["all"]
    assert at_the_comparator["spliced_alone"] == numbers[2]
    assert at_the_comparator["spliced_and_with_intron"] == conflicting[1]


def test_the_counts_from_primary_records_alone_are_made_from_those_records_alone(place, tmp_path):
    """Found by the review agent. The count from primary records was taken only among
    the molecules that every record had already put under a reading and a quality."""
    start, end = TARGET
    copy = spliced(place, TARGET, 30, 15)
    gene = bases(place, end - 19, end + 25)
    lines = [
        # x: with the intron by its primary record, spliced by another
        record("x", "SRR018521", t9.CONTIG, end - 19, "45M", gene, flag=0, quality=15),
        record("x", "SRR018521", t9.CONTIG, start - 30, "30M15S", copy, flag=2048, quality=60),
        # y: spliced by both, at another mapping quality
        record("y", "SRR018522", t9.CONTIG, start - 30, "30M15S", copy, flag=0, quality=0),
        record(
            "y", "SRR018522", t9.CONTIG, end + 1, "12S33M", spliced(place, TARGET, 12, 33), 2048
        ),
    ]
    genome, transcripts = some_records(place)
    _outcome, out = tables_step(place, tmp_path, lines + genome, transcripts)
    reading = read(out / "t09.reading.tsv")
    wanted = {"space": "either", "place": "target", "run": "all"}

    def both_columns(what, quality):
        row = dict(wanted, reading=what, mapping_quality=quality)
        return (
            count(reading, **row),
            count(reading, "molecules_from_primary_records_alone", **row),
        )

    # some_records has m1 and m7 as spliced at 60, by primary records
    assert both_columns("spliced_and_with_intron", "60+") == (1, 0)  # x, by every record
    assert both_columns("with_intron", "1-19") == (0, 1)  # x, by its primary record
    assert both_columns("spliced", "60+") == (3, 2)  # y is there by every record
    assert both_columns("spliced", "0") == (0, 1)  # and here by its primary record
    assert both_columns("spliced", "all") == (3, 3)
    assert both_columns("with_intron", "all") == (1, 2)

    # the same tables from the primary rows alone: their counts of molecules are the
    # column of the full tables, for every mapping, intron, run, reading, and quality
    alone = tmp_path / "alone"
    alone.mkdir()
    for space in ("transcripts", "genome"):
        rows = (tmp_path / f"{space}.records.tsv").read_text().splitlines()
        column = rows[0].split("\t").index("primary")
        kept = [rows[0]] + [row for row in rows[1:] if row.split("\t")[column] == "yes"]
        assert len(kept) < len(rows)
        (alone / f"{space}.records.tsv").write_text("\n".join(kept) + "\n")
    done = run(
        "tables",
        "--locus",
        place.locus,
        "--records",
        alone / "transcripts.records.tsv",
        alone / "genome.records.tsv",
        "--outdir",
        alone / "out",
    )
    assert done.returncode == 0, done.stderr
    from_primary = read(alone / "out/t09.reading.tsv")
    assert len(from_primary) == len(reading)
    different = 0
    for full, primary in zip(reading, from_primary, strict=True):
        assert list(full.values())[:6] == list(primary.values())[:6]
        assert full["molecules_from_primary_records_alone"] == primary["molecules"], full
        assert primary["molecules"] == primary["molecules_from_primary_records_alone"]
        different += full["molecules"] != primary["molecules"]
    assert different  # the two columns are not one column twice


def test_the_screen_of_run_019_is_applied_as_the_package_applies_it():
    junction = 1152

    def screen(cigar: str, position: int) -> str:
        return t9.screen_of(parse_cigar(cigar), position, junction)

    assert screen("45M", junction - 9) == "passes"  # ten reference bases on the left
    assert screen("45M", junction - 8) == "left_short"
    assert screen("45M", junction - 34) == "passes"  # and ten on the right
    assert screen("45M", junction - 35) == "right_short"
    assert screen("30M15S", junction - 29) == "right_short"  # clipped bases are no span
    assert screen("15S30M", junction + 1) == "left_short"
    assert screen("15M", junction - 5) == "both_short"
    assert screen("20M10I15M", junction - 19) == "passes"
    assert screen("20M11I14M", junction - 19) == "too_many_inserted"
    # a deletion counts toward the span, as in the package
    assert screen("5M20D5M", junction - 12) == "passes"


def test_a_record_that_passes_the_screen_is_kept_wherever_its_aligned_bases_lie(place, tmp_path):
    """Found by the review agent. The screen was applied only to a record with an
    aligned base within 45 bases of the intron, and it goes by where a record begins and
    ends: a record with a long deletion over the junction passes it from far away."""
    junction = t9.TARGET_JUNCTIONS["NM_142141.3"]
    start, end = TARGET
    operations = parse_cigar("20M90D25M")
    assert t9.screen_of(operations, 1088, junction) == "passes"
    # its last aligned base before the junction and its first after it are 46 bases away
    assert (junction - (1088 + 19), (1088 + 110) - junction) == (45, 46)
    far = bases(place, start - 65, start - 46) + bases(place, end + 46, end + 70)
    transcripts = [
        record("far", "SRR018522", "NM_142141.3", 1088, "20M90D25M", far),
        # a record as far away that falls short is in no count
        record("short", "SRR018522", "NM_142141.3", 1088, "20M", far[:20]),
    ]
    done, out = records_step(place, tmp_path, "transcripts", transcripts)
    assert done.returncode == 0, done.stderr
    rows = [row for row in read(out) if row["intron"] == t9.name_of(TARGET)]
    assert [(row["read_name"], row["near"], row["reading"], row["screen"]) for row in rows] == [
        ("far", "no", "", "passes")
    ]
    assert rows[0]["counted"] == "junction:screen_of_run_019:passes"
    _outcome, tables_out = tables_step(
        place, tmp_path / "t", molecules_of(place, 0, 6, 6), transcripts
    )
    summary = json.loads((tables_out / "t09.summary.json").read_text())
    assert summary["outcome"] == "no_record_met_the_spliced_criterion"
    assert summary["at_the_assay_junction_passing_the_screen_of_run_019"] == {
        "records": 1,
        "molecules": 1,
    }
    assert summary["agrees_with_the_zero_of_run_019"] is False
    points = read(tables_out / "t09.points.tsv")
    wanted = {"space": "transcripts", "place": "target", "point": "junction"}
    wanted |= {"measure": "screen_of_run_019"}
    assert count(points, run="all", bin="passes", **wanted) == 1
    assert count(points, "records", run="SRR018522", bin="passes", **wanted) == 1
    assert count(points, run="SRR018521", bin="passes", **wanted) == 0
    for name in t9.SCREEN[1:]:
        assert count(points, "records", run="all", bin=name, **wanted) == 0
    # it is not near the intron, and so it has no reading
    reading = read(tables_out / "t09.reading.tsv")
    near = {"space": "transcripts", "place": "target", "run": "all", "mapping_quality": "all"}
    assert sum(count(reading, reading=what, **near) for what in t9.READINGS) == 0


def test_the_line_of_a_molecule_at_a_junction_that_one_transcript_carries(place, tmp_path):
    """Each of the two first introns of the gene is on one transcript. A molecule with a
    nearby record on another transcript has no record on a transcript with that junction."""
    first = (14879766, 14879831)  # on NM_142141.3 alone, after its base 309
    copy = spliced(place, first, 30, 15)
    genome = [record("q", "SRR018521", t9.CONTIG, first[0] - 30, "30M15S", copy)]
    # on NM_169605.3 the same exon ends five bases earlier, at its base 304
    transcripts = [record("q", "SRR018521", "NM_169605.3", 280, "25M20S", copy, 2048)]
    _outcome, out = tables_step(place, tmp_path, genome, transcripts)
    its = {
        row["in_the_screen_of_run_019"]: int(row["molecules"])
        for row in read(out / "t09.screen.tsv")
        if (row["intron"], row["run"], row["reading"]) == (t9.name_of(first), "all", "spliced")
        and row["molecules"] != "0"
    }
    assert its == {"no_nearby_record_on_a_transcript_with_this_junction": 1}
    rows = [
        row
        for row in read(tmp_path / "transcripts.records.tsv")
        if row["intron"] == t9.name_of(first)
    ]
    assert [(row["near"], row["screen"]) for row in rows] == [("yes", "")]


def test_a_molecule_that_reads_as_spliced_is_set_against_the_screen_of_run_019(place, tmp_path):
    start, end = TARGET
    junction = t9.TARGET_JUNCTIONS["NM_142141.3"]
    first = "SRR018521"
    transcripts = [
        record("p1", first, "NM_142141.3", junction - 29, "45M", spliced(place, TARGET, 30, 15)),
        record("p2", first, "NM_142141.3", junction - 7, "45M", spliced(place, TARGET, 8, 37)),
        record("p3", first, "NM_142141.3", junction - 36, "45M", spliced(place, TARGET, 37, 8)),
        # p4 falls short on the left on one transcript and on the right on another
        record("p4", first, "NM_142141.3", junction - 7, "45M", spliced(place, TARGET, 8, 37)),
        record(
            "p4", first, "NM_169605.3", 1147 - 29, "30M15S", spliced(place, TARGET, 30, 15), 2048
        ),
        # p5 lies in the exon on the transcript, and is spliced on the genome alone
        record(
            "p5",
            first,
            "NM_142141.3",
            junction - 59,
            "45M",
            bases(place, start - 60, start - 16),
            129,
        ),
    ]
    genome = [
        record("p5", first, t9.CONTIG, start - 30, "30M15S", spliced(place, TARGET, 30, 15), 65),
        record("p6", "SRR018522", t9.CONTIG, end + 1, "12S33M", spliced(place, TARGET, 12, 33)),
        # w has the intron, and is in no line of the screen table
        record("w", first, t9.CONTIG, end - 19, "45M", bases(place, end - 19, end + 25)),
    ]
    _outcome, out = tables_step(place, tmp_path, genome, transcripts)
    screen = read(out / "t09.screen.tsv")
    reading = read(out / "t09.reading.tsv")

    def fared(run_: str, what: str = "spliced") -> dict[str, int]:
        return {
            row["in_the_screen_of_run_019"]: int(row["molecules"])
            for row in screen
            if (row["place"], row["run"], row["reading"]) == ("target", run_, what)
            and row["molecules"] != "0"
        }

    assert fared("all") == {
        "a_record_passes": 1,
        "left_short": 1,
        "right_short": 1,
        "mixed": 1,
        "no_such_record_reads_as_spliced": 1,
        "no_nearby_record_on_a_transcript_with_this_junction": 1,
    }
    assert fared("SRR018522") == {"no_nearby_record_on_a_transcript_with_this_junction": 1}
    assert fared("all", "spliced_and_with_intron") == {}
    # every molecule once, and as many as the reading has
    for row in reading:
        if row["space"] == "either" and row["mapping_quality"] == "all":
            if row["reading"] in ("spliced", "spliced_and_with_intron"):
                its = [
                    int(other["molecules"])
                    for other in screen
                    if all(other[key] == row[key] for key in ("intron", "run", "reading"))
                ]
                assert len(its) == len(t9.OF_A_SPLICED_MOLECULE)
                assert sum(its) == int(row["molecules"])
    summary = json.loads((out / "t09.summary.json").read_text())
    assert summary["at_the_assay_junction_passing_the_screen_of_run_019"] == {
        "records": 1,
        "molecules": 1,
    }
    assert summary["agrees_with_the_zero_of_run_019"] is False


def test_the_side_that_fell_short_is_in_the_tables(place, tmp_path):
    """Found by the review agent. The clipped ends were counted apart from the reading,
    so a spliced molecule and one with the intron could exchange their sides, and the
    tables stayed the same."""
    start, end = TARGET
    junction = t9.TARGET_JUNCTIONS["NM_142141.3"]
    name = "NM_142141.3"

    def tables_of(folder: Path, spliced_side: str):
        genome = molecules_of(place, 0, 6, 5)
        transcripts = []
        for number in range(6):
            if spliced_side == "left":  # a read of a copy, clipped at the end of the left exon
                transcripts.append(
                    record(
                        f"s{number}",
                        "SRR018521",
                        name,
                        junction - 29,
                        "30M15S",
                        spliced(place, TARGET, 30, 15),
                    )
                )
                # and a read of the gene, clipped where the right exon begins
                transcripts.append(
                    record(
                        f"g{number}",
                        "SRR018521",
                        name,
                        junction + 1,
                        "15S30M",
                        bases(place, end - 14, end + 30),
                    )
                )
            else:
                transcripts.append(
                    record(
                        f"s{number}",
                        "SRR018521",
                        name,
                        junction + 1,
                        "15S30M",
                        spliced(place, TARGET, 15, 30),
                    )
                )
                transcripts.append(
                    record(
                        f"g{number}",
                        "SRR018521",
                        name,
                        junction - 29,
                        "30M15S",
                        bases(place, start - 30, start + 14),
                    )
                )
        outcome, out = tables_step(place, folder, genome, transcripts)
        assert outcome == "molecules_met_the_spliced_criterion"
        summary = json.loads((out / "t09.summary.json").read_text())
        assert summary["molecules_in_either_mapping"]["target"]["all"]["spliced_alone"] == 6
        assert summary["molecules_in_either_mapping"]["target"]["all"]["with_intron_alone"] == 12
        assert summary["agrees_with_the_zero_of_run_019"] is True
        return {
            row["in_the_screen_of_run_019"]: int(row["molecules"])
            for row in read(out / "t09.screen.tsv")
            if (row["place"], row["run"], row["reading"]) == ("target", "all", "spliced")
            and row["molecules"] != "0"
        }, (out / "t09.points.tsv").read_text()

    one, points_one = tables_of(tmp_path / "one", "left")
    other, points_other = tables_of(tmp_path / "other", "right")
    assert one == {"right_short": 6}
    assert other == {"left_short": 6}
    assert points_one == points_other  # the ends alone do not tell the two apart


def test_a_record_without_a_stretch_in_an_exon_is_counted_apart(place, tmp_path):
    start, end = TARGET
    copy = spliced(place, TARGET, 30, 15)
    lines = [
        # clipped bases reach into the exon, and the aligned stretch is inside the intron
        record("n1", "SRR018521", t9.CONTIG, start, "5S40M", bases(place, start - 5, start + 39)),
        record("n2", "SRR018521", t9.CONTIG, end - 39, "40M5S", bases(place, end - 39, end + 5)),
        # wholly inside the intron
        record(
            "n3", "SRR018521", t9.CONTIG, start + 60, "45M", bases(place, start + 60, start + 104)
        ),
        # a base N is not compared: three of the bases past the exon are unknown
        record("n4", "SRR018521", t9.CONTIG, start - 30, "30M15S", copy[:35] + "NNN" + copy[38:]),
        # hard-clipped bases are not read: what is left lies in the exon
        record("n5", "SRR018521", t9.CONTIG, start - 30, "30M15H", copy[:30], flag=2048),
    ]
    done, out = records_step(place, tmp_path, "genome", lines)
    assert done.returncode == 0, done.stderr
    rows = {row["read_name"]: row for row in read(out) if row["intron"] == t9.name_of(TARGET)}
    assert rows["n1"]["reading"] == rows["n2"]["reading"] == "no_anchor_in_an_exon"
    assert rows["n1"]["differs_from_the_genome"] == rows["n2"]["differs_from_the_genome"] == "0"
    assert rows["n3"]["reading"] == "does_not_reach"
    assert (rows["n4"]["reading"], rows["n4"]["differs_from_the_spliced"]) == ("spliced", "0")
    assert rows["n5"]["reading"] == "does_not_reach"
    _outcome, tables_out = tables_step(place, tmp_path / "t", lines, [])
    reading = read(tables_out / "t09.reading.tsv")
    wanted = {"space": "either", "place": "target", "run": "all", "mapping_quality": "all"}
    assert count(reading, reading="no_anchor_in_an_exon", **wanted) == 2
    assert count(reading, reading="does_not_reach", **wanted) == 2  # n3 and n5
    assert count(reading, reading="spliced", **wanted) == 1  # n4


@pytest.mark.parametrize(
    ("space", "line", "message"),
    [
        ("genome", ("m", "SRR018521", "NT_X.1", 14880700, "45M", "A" * 45), "is at NT_X.1"),
        ("genome", ("m", "SRR018521", "NT_033777.3", 14878956, "45M", "A" * 45), "is at"),
        ("genome", ("m", "SRR018521", "NT_033777.3", 14883132, "45M", "A" * 45), "is at"),
        ("transcripts", ("m", "SRR018521", "NM_X.1", 1100, "45M", "A" * 45), "is of NM_X.1"),
        ("genome", ("m", "SRR933575", "NT_033777.3", 14880700, "45M", "A" * 45), "read group"),
        ("genome", ("m", "SRR018521", "NT_033777.3", 14880700, "45M", "A" * 45, 4), "not mapped"),
        ("genome", ("m", "SRR018521", "NT_033777.3", 14880700, "45S", "A" * 45), "no aligned base"),
    ],
)
def test_a_record_that_is_not_of_the_gene_and_the_line_ends_the_step(
    place, tmp_path, space, line, message
):
    done, _out = records_step(place, tmp_path, space, [record(*line)])
    assert done.returncode == 1 and message in done.stderr, done.stderr
    without = record("m", "SRR018521", "NT_033777.3", 14880700, "45M", "A" * 45)
    done, _out = records_step(place, tmp_path, "genome", [without.replace("\tRG:Z:SRR018521", "")])
    assert done.returncode == 1 and "read group" in done.stderr


def test_two_tables_of_one_mapping_are_refused(place, tmp_path):
    done, out = records_step(place, tmp_path, "genome", molecules_of(place, 1, 1, 1))
    assert done.returncode == 0
    again = run("tables", "--locus", place.locus, "--records", out, out, "--outdir", tmp_path / "o")
    assert again.returncode == 1 and "not one of each mapping" in again.stderr


def test_only_the_rows_of_the_gene_are_copied_from_a_table_of_run_019(tmp_path):
    table = tmp_path / "335.aligned.introns.tsv"
    table.write_text(
        "gene_id\tcontig\tintron_start\tintron_end\tas_now\n"
        "Gene_A\tNT_1\t10\t20\t12\n"
        f"{t9.GENE}\t{t9.CONTIG}\t14881797\t14881852\t11\n"
        "Gene_B\tNT_2\t30\t40\t3\n"
        f"{t9.GENE}\t{t9.CONTIG}\t14881536\t14881595\t2\n"
    )
    out = tmp_path / "t09.run019_introns.tsv"
    done = run("rows-of-the-gene", "--table", table, "--sha256", sha256(table), "--out", out)
    assert done.returncode == 0, done.stderr
    assert [row["gene_id"] for row in read(out)] == [t9.GENE, t9.GENE]
    assert "Gene_" not in out.read_text()
    summary = json.loads(Path(str(out) + ".summary.json").read_text())
    assert summary["rows_of_the_gene"] == 2 and summary["table_sha256"] == sha256(table)
    other = tmp_path / "other.tsv"
    done = run("rows-of-the-gene", "--table", table, "--sha256", "0" * 64, "--out", other)
    assert done.returncode == 1 and "has the SHA-256" in done.stderr
    assert not other.exists()


# ------------------------------------------------------- the steps, as they are written


def pairs(source: str, depth: float, tag: str, rng: random.Random) -> list[tuple[str, str, str]]:
    """Made-up pairs of 45 bases from a sequence, with a few wrong bases."""
    complement = str.maketrans("ACGT", "TGCA")

    def read_of(text: str) -> str:
        return "".join(rng.choice("ACGT") if rng.random() < 0.005 else base for base in text)

    found = []
    for number in range(int(depth * len(source) / 90)):
        length = max(60, int(rng.gauss(220, 30)))
        start = rng.randrange(0, len(source) - length)
        piece = source[start : start + length]
        one, two = piece[:45], piece[-45:].translate(complement)[::-1]
        if rng.random() < 0.5:
            one, two = two, one
        found.append((f"{tag}{number}", read_of(one), read_of(two)))
    return found


def test_the_steps_on_made_up_pairs_of_the_gene_and_a_copy(place, tmp_path):
    """Steps A to E as the specification writes them, on pairs that were drawn from the
    made-up place and from a copy of one transcript, and mapped as run 019 maps."""
    missing = stage.missing_tools()
    if missing:
        message = f"needs {' and '.join(missing)} on the PATH"
        if os.environ.get("RETRODETECTOR_REQUIRE_ALIGNERS"):
            pytest.fail(f"RETRODETECTOR_REQUIRE_ALIGNERS is set, and this {message}")
        pytest.skip(message)
    rng = random.Random(335)
    transcript = "".join(
        bases(place, a, b)
        for a, b in exons_of(
            [row for row in read(JUNCTIONS) if row["transcript_id"] == "NM_142141.3"]
        )
    )
    reads = pairs(place.region, 16.2, "g", rng) + pairs(transcript, 16.2, "c", rng)
    rng.shuffle(reads)
    by_run = {run_: [] for run_ in t9.RUNS}
    for one in reads:
        by_run[t9.RUNS[0] if rng.random() < 0.7 else t9.RUNS[1]].append(one)
    run19 = tmp_path / "run019"
    (run19 / "bam/335").mkdir(parents=True)
    (run19 / "junction/335").mkdir(parents=True)
    work = tmp_path / "work"
    work.mkdir()
    # the genome of the test is the place alone, under the name and the coordinates of
    # the contig: the bases before it are made up as well, and no read comes from them
    rng_before = random.Random(1)
    genome = tmp_path / "contig.fa"
    before = "".join(rng_before.choices("ACGT", k=FIRST - 1))
    genome.write_text(f">{t9.CONTIG}\n{before}{place.region}\n")
    three = tmp_path / "three.fa"
    names = sorted(t9.TARGET_JUNCTIONS)
    text = place.transcripts.read_text()
    three.write_text(
        "".join(f">{n}\n" + text.split(f">{n} made up\n")[1].split("\n")[0] + "\n" for n in names)
    )
    script = [
        "set -euo pipefail",
        f"bwa index -p tx {three} 2>/dev/null",
        f"bwa index -p genome {genome} 2>/dev/null",
    ]
    for run_, its in by_run.items():
        for mate in (1, 2):
            with open(tmp_path / f"{run_}_{mate}.fastq", "w") as handle:
                for name, one, two in its:
                    bases_ = one if mate == 1 else two
                    handle.write(f"@{name}\n{bases_}\n+\n{'I' * len(bases_)}\n")
        group = f"@RG\\tID:{run_}\\tSM:335\\tPL:ILLUMINA"
        fastq = f"{tmp_path}/{run_}_1.fastq {tmp_path}/{run_}_2.fastq"
        script.append(
            f"bwa mem -B 3 -D 0.0 -X 10.0 -h 1000 -K 100000000 -R '{group}' tx {fastq} "
            f"2>/dev/null | samtools view -F 4 -b -o {run_}.transcripts.bam -"
        )
        script.append(
            f"bwa mem -K 100000000 -R '{group}' genome {fastq} 2>/dev/null "
            f"| samtools view -F 4 -b -o {run_}.genome.bam -"
        )
    for target in ("transcripts", "genome"):
        parts = " ".join(f"{run_}.{target}.bam" for run_ in t9.RUNS)
        script.append(f"samtools cat -o {run19}/bam/335/{target}.bam {parts}")
    done = subprocess.run(
        ["bash", "-c", "\n".join(script)], cwd=tmp_path, capture_output=True, text=True
    )
    assert done.returncode == 0, done.stderr
    introns = run19 / "junction/335/335.aligned.introns.tsv"
    introns.write_text(f"gene_id\tas_now\nGene_A\t3\n{t9.GENE}\t11\n")

    steps = blocks()
    start = steps["start"]
    for line in (
        'test "$(git -C $C rev-parse HEAD)" = "$RUN_COMMIT"\n',
        'test -z "$(git -C $C status --porcelain --untracked-files=no)"\n',
        'test "$(sed -n 1p provenance/versions.txt)" = "samtools 1.16.1"\n',
    ):
        start = once(start, line, "")
    left = {
        row["path_under_work"]: row["sha256"] for row in read(REPORT_19 / "left-on-cluster.tsv")
    }
    inputs = steps["A"]
    for old, new in (
        (pinned("J"), sha256(place.junctions)),
        (pinned("TX"), sha256(place.transcripts)),
        (pinned("GENOME"), sha256(place.genome)),
        (left["bam/335/transcripts.bam"], sha256(run19 / "bam/335/transcripts.bam")),
        (left["bam/335/genome.bam"], sha256(run19 / "bam/335/genome.bam")),
        (left["junction/335/335.aligned.introns.tsv"], sha256(introns)),
    ):
        inputs = once(inputs, old, new)
    last = once(steps["E"], left["junction/335/335.aligned.introns.tsv"], sha256(introns))
    job = (
        f"C={REPO}\nR19={run19}\nJ={place.junctions}\nTX={place.transcripts}\n"
        f"GENOME={place.genome}\n" + start + inputs + steps["B"] + steps["C"] + steps["D"] + last
    )
    done = subprocess.run(["bash", "-c", job], cwd=work, capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert done.stdout.strip().endswith("molecules_met_the_spliced_criterion")
    summary = json.loads((work / "out/t09.summary.json").read_text())
    both = summary["molecules_in_either_mapping"]
    for where in ("target", "comparator"):
        assert both[where]["all"]["spliced_alone"] >= 8, both
        assert both[where]["all"]["with_intron_alone"] >= 15, both
        assert both[where]["all"]["spliced_and_with_intron"] == 0
        for run_ in t9.RUNS:
            assert both[where][run_]["spliced_alone"] >= 1
    points = read(work / "out/t09.points.tsv")
    wanted = {"space": "transcripts", "place": "target", "run": "all", "point": "junction"}
    over = count(points, measure="aligned_over_the_junction", bin="10+", **wanted)
    assert 5 <= over <= both["target"]["all"]["spliced_alone"]
    # a made-up copy has reads that pass the screen of run 019, which the summary flags,
    # and every molecule that reads as spliced is in one line of the screen table
    passing = count(points, measure="screen_of_run_019", bin="passes", **wanted)
    assert passing >= over
    assert summary["agrees_with_the_zero_of_run_019"] is False
    assert summary["at_the_assay_junction_passing_the_screen_of_run_019"]["molecules"] == passing
    screen = [
        row
        for row in read(work / "out/t09.screen.tsv")
        if (row["place"], row["run"], row["reading"]) == ("target", "all", "spliced")
    ]
    assert sum(int(row["molecules"]) for row in screen) == both["target"]["all"]["spliced_alone"]
    fared = {row["in_the_screen_of_run_019"]: int(row["molecules"]) for row in screen}
    assert (
        fared["a_record_passes"] >= 5
        and fared["no_nearby_record_on_a_transcript_with_this_junction"] == 0
    )
    # every read has a record on each transcript that has the junction
    records = count(points, "records", measure="aligned_over_the_junction", bin="10+", **wanted)
    assert records == 3 * over
    assert [row["gene_id"] for row in read(work / "out/t09.run019_introns.tsv")] == [t9.GENE]
    assert (
        json.loads((work / "locus/t09.locus.json").read_text())["region_sequence"] == place.region
    )
    # the job cannot run over an earlier one
    again = subprocess.run(["bash", "-c", job], cwd=work, capture_output=True, text=True)
    assert again.returncode != 0 and "File exists" in again.stderr
