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


def cheapest_assignment(cost: list[list[int]]) -> list[int]:
    """For a square table of costs, the column of each row in the assignment that costs
    the least in total (the Hungarian method)."""
    size = len(cost)
    infinite = float("inf")
    row_potential = [0] * (size + 1)
    column_potential = [0] * (size + 1)
    row_of = [0] * (size + 1)  # the row assigned to each column, 1-based, 0 for none
    way = [0] * (size + 1)
    for row in range(1, size + 1):
        row_of[0] = row
        column = 0
        least = [infinite] * (size + 1)
        used = [False] * (size + 1)
        while True:
            used[column] = True
            current, delta, following = row_of[column], infinite, 0
            for other in range(1, size + 1):
                if used[other]:
                    continue
                reduced = (
                    cost[current - 1][other - 1] - row_potential[current] - column_potential[other]
                )
                if reduced < least[other]:
                    least[other], way[other] = reduced, column
                if least[other] < delta:
                    delta, following = least[other], other
            for other in range(size + 1):
                if used[other]:
                    row_potential[row_of[other]] += delta
                    column_potential[other] -= delta
                else:
                    least[other] -= delta
            column = following
            if row_of[column] == 0:
                break
        while column:
            row_of[column] = row_of[way[column]]
            column = way[column]
    columns = [0] * size
    for column in range(1, size + 1):
        columns[row_of[column] - 1] = column - 1
    return columns


def match_one_to_one(wanted: list[int], observed: list[int], limits: tuple[int, ...]) -> list:
    """Pair expected positions with observed ones, each used once, in the best way.

    ``limits`` holds distances in rising order, one for each kind of match: (3,) for
    pairs within 3 bases, and (3, 10) to tell pairs within 3 bases from pairs 4 to 10
    bases apart. The pairing has as many pairs of the first kind as any pairing can
    have. Among those it has as many of the second kind as possible, and so on. Among
    those it has the smallest sum of distances, and among those it keeps the expected
    and the observed positions in the same order where it can. So the result does not
    depend on the order of the input, and a near pair is not made at the price of
    another pair, as it is when the nearest pairs are simply made first.

    Returns (index in wanted, index in observed, kind) with the kind counted from 0.
    """
    if not wanted or not observed:
        return []
    by_place = sorted(range(len(wanted)), key=lambda i: (wanted[i], i))
    by_position = sorted(range(len(observed)), key=lambda j: (observed[j], j))
    size = len(wanted) + len(observed)
    # one pair of a kind must weigh more than every pair of the next kind together,
    # and one pair of the last kind more than every distance together
    weights = [limits[-1] * size + 1]
    for _ in limits[1:]:
        weights.insert(0, weights[0] * size + limits[-1] * size + 1)
    order = size**3 + 1  # the cost of a pair, against the squares of the rank differences
    forbidden = (weights[0] + 1) * size * order
    cost = [[0] * size for _ in range(size)]
    kinds = {}
    for row, i in enumerate(by_place):
        for column, j in enumerate(by_position):
            distance = abs(wanted[i] - observed[j])
            kind = next((k for k, limit in enumerate(limits) if distance <= limit), None)
            if kind is None:
                cost[row][column] = forbidden
            else:
                cost[row][column] = (distance - weights[kind]) * order + (row - column) ** 2
                kinds[(row, column)] = kind
    # the other rows and columns stand for "no partner", at no cost
    columns = cheapest_assignment(cost)
    return [
        (by_place[row], by_position[column], kinds[(row, column)])
        for row, column in enumerate(columns[: len(wanted)])
        if (row, column) in kinds
    ]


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

    The matching is the one with the most pairs within ``tolerance``, and among those
    the one with the most pairs within ``nearby`` (see ``match_one_to_one``).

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
            pairs = match_one_to_one([key[3] for key, _ in targets], observed, (tolerance, nearby))
            outcome = {i: ("found", "nearby")[kind] for i, _j, kind in pairs}
            for i, (key, label) in enumerate(targets):
                result[outcome.get(i, "missed")].setdefault(label, []).append(key)
            used = {j for _i, j, _kind in pairs}
            result["unexpected"] += [
                (state, *place, position) for j, position in enumerate(observed) if j not in used
            ]
    result["unresolved"] = [
        ("other_gap", row["transcript_id"], int(row["junction_index"]), row["contig"])
        for row in rows
        if row["state"] == "other_gap"
    ]
    return result


# ---- loci: what another assembly holds at the places of one assembly

LOCUS_SCRIPT = SCRIPT.with_name("locus_alleles.py")


def read_rows(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        lines = (line for line in handle if not line.startswith("#"))
        return list(csv.DictReader(lines, delimiter="\t", quoting=csv.QUOTE_NONE))


def run_locus_script(*arguments) -> subprocess.CompletedProcess:
    command = [sys.executable, str(LOCUS_SCRIPT), *map(str, arguments)]
    return subprocess.run(command, capture_output=True, text=True, check=False)


def flank_alignments(assembly: Path, flanks: Path, every_chain: bool = True) -> str:
    """Align flanks to an assembly, as minimap2 -a --eqx -x asm20 -s 100 -P.

    ``-P`` keeps every chain. Without it, minimap2 drops a second alignment that scores
    under 0.8 of the best one, and a second copy of half a flank is then not seen.
    ``every_chain=False`` aligns without it, for the test that shows the difference.
    """
    import mappy

    flags = EQX | ALL_CHAINS if every_chain else EQX
    aligner = mappy.Aligner(
        str(assembly), preset="asm20", best_n=20, min_dp_score=100, extra_flags=flags
    )
    records = []
    name = None
    for line in flanks.read_text().splitlines():
        if line.startswith(">"):
            name = line[1:]
        else:
            records.append(SimpleNamespace(name=name, sequence=line.encode()))
    return "".join(sam_lines_from_minimap2(aligner, records))


def places_of(root: Path, assembly: str, fasta: Path | None = None, options=()) -> list:
    """Step 1 of the locus script for one assembly, from the junction rows in ``root``.

    ``junction_rows`` must have been run for the assembly. Writes ``root/ASSEMBLY.places.tsv``
    and the flanks, and returns the places.
    """
    fasta = fasta or root / "sim" / ASSEMBLIES[assembly]
    done = run_locus_script(
        "places", root / f"truth.{assembly}.junctions.tsv", fasta, root / assembly, *options
    )
    assert done.returncode == 0, done.stderr
    return read_rows(root / f"{assembly}.places.tsv")


def alleles_at(
    root: Path,
    source: str,
    other: str,
    other_fasta: Path | None = None,
    options=(),
    annotation: bool = True,
    other_junctions: Path | None = None,
) -> list:
    """Step 2: what ``other`` holds at the places of ``source``. Both need ``places_of``.

    ``other_fasta`` and ``other_junctions`` stand in for the assembly of ``other`` and
    for its junction rows, as when a test edits that assembly.
    """
    flanks = root / f"{source}.flanks.fa"
    own = root / f"{source}.on_{source}.sam"
    if not own.exists():
        own.write_text(flank_alignments(root / "sim" / ASSEMBLIES[source], flanks))
    other_fasta = other_fasta or root / "sim" / ASSEMBLIES[other]
    there = root / f"{source}.on_{other}.sam"
    there.write_text(flank_alignments(other_fasta, flanks))
    prefix = root / f"{source}_at_{other}"
    extra = ["--other-places", root / f"{other}.places.tsv"]
    if annotation and other == "reference":
        extra += ["--annotation", root / "ref/annotation/annotation.junctions.tsv"]
    done = run_locus_script(
        "compare",
        root / f"{source}.places.tsv",
        prefix,
        "--own-sam",
        own,
        "--other-sam",
        there,
        "--source-assembly",
        root / "sim" / ASSEMBLIES[source],
        "--other-assembly",
        other_fasta,
        "--other-junctions",
        other_junctions or root / f"truth.{other}.junctions.tsv",
        *extra,
        *options,
    )
    assert done.returncode == 0, done.stderr
    return read_rows(Path(f"{prefix}.alleles.tsv"))


def holds(event, assembly: str) -> bool:
    """Whether an assembly of the simulation holds an event."""
    if assembly == "reference":
        return event.in_reference
    return int(assembly[-1]) in event.haplotypes


def expected_stretch(simulation, event, other: str) -> tuple[str, int, int]:
    """Where the other assembly holds an event, or the site where it would be.

    Returns contig, first base, and last base in the other assembly: the copy when the
    assembly holds the event, the introns when it holds what the source lost, and the
    two bases on either side of the insertion point when it lacks a copy.
    """
    haplotype = None if other == "reference" else int(other[-1])
    if holds(event, other):
        if haplotype is None:
            return event.contig, event.position, event.reference_end
        return (event.contig, *event.haplotype_intervals[haplotype])
    if event.kind == "intron_deletion":
        transcript = next(
            t for t in simulation.transcripts if t.transcript_id == event.transcript_id
        )
        introns = [transcript.junctions[j.index - 1] for j in event.retained_junctions]
        first = min(intron.intron_start for intron in introns)
        last = max(intron.intron_end for intron in introns)
    else:
        first, last = event.position, event.position + 1
    if haplotype is not None:
        first = simulation.haplotype_position(haplotype, event.contig, first)
        last = simulation.haplotype_position(haplotype, event.contig, last)
        assert first is not None and last is not None, event.label
    return event.contig, first, last


def destination(row: dict, stretch: tuple | None) -> str:
    """Whether the stretch that the script reports in the other assembly is the right one.

    ``right`` when it lies on the contig of the stretch of ``expected_stretch``, in the
    orientation of the source assembly, and holds at least half of that stretch.
    ``wrong`` when it does not, and ``.`` when the script reports no stretch or the place
    is no single event. Half, since the alignment of a diverged copy can cover a part of
    the copy only, and a flank then lies in the rest of it. The simulated assemblies all
    run the same way, so the strand that the script reports must be ``+``.
    """
    if row["other_contig"] == "." or stretch is None:
        return "."
    contig, first, last = stretch
    shared = min(last, int(row["other_end"])) - max(first, int(row["other_start"])) + 1
    here = row["other_contig"] == contig and row["other_strand"] == "+"
    return "right" if here and 2 * shared >= last - first + 1 else "wrong"


def expected_alleles(simulation, source: str, other: str, places: list) -> dict[str, tuple]:
    """place ID to (event label, the state the other assembly should be in, and where).

    A place belongs to the event whose junctions lie in it. A place that holds junctions
    of no event, or of more than one, maps to ("?", "?", None). The third value is the
    stretch of ``expected_stretch``.
    """
    without, _with = expected_junctions(simulation, source)
    events = {event.label: event for event in simulation.events}
    expected = {}
    for place in places:
        low, high = int(place["start"]) - 10, int(place["end"]) + 10
        # a transcript name can hold a colon: the junction numbers follow the last one
        names = {member.rpartition(":")[0] for member in place["members"].split(";")}
        labels = {
            label
            for (transcript, _index, contig, position), label in without.items()
            if transcript in names and contig == place["contig"] and low <= position <= high
        }
        if len(labels) != 1:
            expected[place["place_id"]] = ("?", "?", None)
            continue
        (label,) = labels
        event = events[label]
        if holds(event, other):
            state = "occupied"
        elif event.kind == "intron_deletion":
            state = "with_introns"
        else:
            state = "empty"
        expected[place["place_id"]] = (label, state, expected_stretch(simulation, event, other))
    return expected
