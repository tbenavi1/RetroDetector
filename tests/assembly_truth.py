"""Simulated genomes as "assemblies" for the truth-set script, with the expected answer.

Used by the tests and by ``docs/dev/benchmarks/truth_alignment_settings.py``. The spliced
transcripts are aligned to the reference or to a haplotype of the sample with minimap2 in
splice mode, and the alignments are given to
``docs/dev/truth-sets/assembly_junctions.py`` as SAM text.
"""

from __future__ import annotations

import csv
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

from conftest import ALL_CHAINS, sam_lines_from_minimap2

SCRIPT = Path(__file__).resolve().parents[1] / "docs/dev/truth-sets/assembly_junctions.py"
EQX = 0x4000000  # minimap2 --eqx: write = and X in place of M
ASSEMBLIES = {
    "reference": "reference.fa",
    "haplotype1": "sample.haplotype1.fa",
    "haplotype2": "sample.haplotype2.fa",
}
# the seed settings with which every simulated junction was found, down to 75% identity,
# also when the diverged copies have insertions and deletions
SENSITIVE = (("k", 9), ("w", 3))


def expected_junctions(simulation, assembly: str) -> tuple[dict, dict]:
    """What the assembly really holds: (junctions without their intron, with it).

    Both map (transcript, junction index, contig, position) to an event label, or to
    "parent" for the gene itself. The position is the lower of the two assembly bases
    on either side of the junction.
    """
    without: dict[tuple, str] = {}
    with_intron: dict[tuple, str] = {}
    transcripts = {t.transcript_id: t for t in simulation.transcripts}
    if assembly == "reference":
        haplotype = None
        for event in simulation.events:
            if not event.in_reference:
                continue
            for junction in event.retained_junctions:
                if event.orientation == "+":
                    position = event.position + junction.left_flank - 1
                else:
                    position = event.position + event.poly_a + junction.right_flank - 1
                key = (event.transcript_id, junction.index, event.contig, position)
                without[key] = event.label
    else:
        haplotype = int(assembly[-1])
        labels = {event.event_id: event.label for event in simulation.events}
        for site in simulation.junction_sites:
            if site.haplotype == haplotype:
                position = min(site.left[1], site.right[1])
                key = (site.transcript_id, site.index, site.contig, position)
                without[key] = labels[site.event_id]
        for event in simulation.events:
            if event.kind == "dna_duplication" and haplotype in event.haplotype_intervals:
                # the gene with its introns, copied as it lies in the reference
                transcript = transcripts[event.transcript_id]
                first = event.haplotype_intervals[haplotype][0]
                for junction in transcript.junctions:
                    position = first + junction.intron_start - 1 - transcript.start
                    key = (transcript.transcript_id, junction.index, event.contig, position)
                    with_intron[key] = event.label
    lost = {key[:2] for key, label in without.items() if label == "control_intron_deletion"}
    for transcript in simulation.transcripts:
        for junction in transcript.junctions:
            if (transcript.transcript_id, junction.index) in lost:
                continue
            position = junction.intron_start - 1
            if haplotype is not None:
                position = simulation.haplotype_position(haplotype, transcript.contig, position)
            key = (transcript.transcript_id, junction.index, transcript.contig, position)
            with_intron[key] = "parent"
    return without, with_intron


def transcript_alignments(simulation, root: Path, assembly: str, mapping=SENSITIVE) -> str:
    """Align the spliced transcripts to one assembly, and return the alignments as SAM text.

    ``root`` holds the simulation in ``sim``. ``mapping`` holds keyword options of
    mappy.Aligner on top of the splice preset. Every chain is kept, as with minimap2 -P.
    """
    import mappy

    aligner = mappy.Aligner(
        str(root / "sim" / ASSEMBLIES[assembly]),
        preset="splice",
        best_n=100,
        extra_flags=ALL_CHAINS | EQX,
        **dict(mapping),
    )
    transcripts = [
        SimpleNamespace(name=t.transcript_id, sequence=simulation.spliced(t))
        for t in simulation.transcripts
    ]
    return "".join(sam_lines_from_minimap2(aligner, transcripts))


def junction_rows(
    simulation,
    root: Path,
    assembly: str,
    mapping=SENSITIVE,
    options=(),
    sam: str | None = None,
    name: str = "truth",
) -> list:
    """Run the script on the alignments to one assembly and return the rows it writes.

    The script is given the junction table of prepare-annotation in ``root/ref`` and the
    alignments, and nothing of the simulation's truth. ``options`` holds further
    command-line options of the script. ``sam`` reuses alignments made before. The
    output files are ``root/NAME.ASSEMBLY.*``.
    """
    if sam is None:
        sam = transcript_alignments(simulation, root, assembly, mapping)
    prefix = root / f"{name}.{assembly}"
    command = [
        sys.executable,
        str(SCRIPT),
        str(root / "ref/annotation/annotation.junctions.tsv"),
        str(prefix),
        *(["--annotated-assembly"] if assembly == "reference" else []),
        *options,
    ]
    subprocess.run(command, input=sam, text=True, check=True)
    with open(f"{prefix}.junctions.tsv", newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t", quoting=csv.QUOTE_NONE))


def found_positions(rows: list, state: str) -> dict[tuple, list[int]]:
    """Positions of the rows in one state, per (transcript, junction index, contig)."""
    found: dict[tuple, list[int]] = {}
    for row in rows:
        if row["state"] == state:
            key = (row["transcript_id"], int(row["junction_index"]), row["contig"])
            position = min(int(row["left_position"]), int(row["right_position"]))
            found.setdefault(key, []).append(position)
    return found


def match_one_to_one(wanted: list[int], observed: list[int], tolerance: int) -> list[tuple]:
    """Pair expected positions with observed ones, each used once, nearest pairs first.

    Returns (index in wanted, index in observed) for the pairs within ``tolerance``.
    """
    pairs = sorted(
        (abs(position - target), i, j)
        for i, target in enumerate(wanted)
        for j, position in enumerate(observed)
        if abs(position - target) <= tolerance
    )
    used_wanted: set[int] = set()
    used_observed: set[int] = set()
    matched = []
    for _distance, i, j in pairs:
        if i not in used_wanted and j not in used_observed:
            used_wanted.add(i)
            used_observed.add(j)
            matched.append((i, j))
    return matched


def compare(rows: list, expected: tuple[dict, dict], tolerance: int = 3, nearby: int = 10) -> dict:
    """Score the rows of one assembly against ``expected_junctions``.

    A row matches an expected junction when it has the right state and lies within
    ``tolerance`` bases of it. Rows and expected junctions are matched one to one: a row
    counts for one expected junction only, and a second row at the same expected
    junction is unexpected.

    In a diverged copy the aligner can place the junction to the side, since an
    insertion or deletion next to the junction can be written on either side of it. An
    expected junction with no row within ``tolerance`` and one within ``nearby`` bases
    is ``nearby``: found at the copy, and not where the simulation holds it.

    ``unexpected`` holds rows that state something the simulation does not hold: a
    junction with or without its intron where there is none within ``nearby`` bases.
    ``unresolved`` holds the rows in the state ``other_gap``, with which the script says
    that it cannot tell.
    """
    result = {"found": {}, "nearby": {}, "missed": {}, "unexpected": [], "unresolved": []}
    for state, wanted in zip(("no_intron", "intron_like"), expected, strict=True):
        found = found_positions(rows, state)
        by_place: dict[tuple, list[tuple]] = {}
        for key, label in wanted.items():
            by_place.setdefault(key[:3], []).append((key, label))
        for place in sorted(set(by_place) | set(found)):
            targets = by_place.get(place, [])
            observed = found.get(place, [])
            outcome = ["missed"] * len(targets)
            used: set[int] = set()
            for name, distance in (("found", tolerance), ("nearby", nearby)):
                open_targets = [i for i, value in enumerate(outcome) if value == "missed"]
                open_rows = [j for j in range(len(observed)) if j not in used]
                pairs = match_one_to_one(
                    [targets[i][0][3] for i in open_targets],
                    [observed[j] for j in open_rows],
                    distance,
                )
                for i, j in pairs:
                    outcome[open_targets[i]] = name
                    used.add(open_rows[j])
            for (key, label), name in zip(targets, outcome, strict=True):
                result[name].setdefault(label, []).append(key)
            result["unexpected"] += [
                (state, *place, position) for j, position in enumerate(observed) if j not in used
            ]
    result["unresolved"] = [
        ("other_gap", row["transcript_id"], int(row["junction_index"]), row["contig"])
        for row in rows
        if row["state"] == "other_gap"
    ]
    return result
