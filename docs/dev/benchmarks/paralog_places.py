#!/usr/bin/env python3
"""Short read pairs of a copy whose parent gene has a close paralog: which gene is
called, with the places that ``bwa`` writes as records and with those it names only in
a tag, as the package counts and as two proposed rules for competing genes would.

Every sample has the panel of the simulator and eight paralogs at one identity
(``retrodetector simulate --paralog``): one for the parent of each of the five copies
that the reference lacks, and three for genes that have no copy. A paralog is a gene
of the reference with the exons of the other gene at that identity and introns of its
own. No paralog has a copy, so **every call for an intron of a paralog is a call for
the wrong parent.**

    python docs/dev/benchmarks/paralog_places.py --seeds 11 12 13 \\
        --read-lengths 76 --out docs/dev/benchmarks/paralog_places/calls_76.tsv

The pairs are mapped to the transcripts twice: with the workflow's options for
``bwa mem`` (``-B 3 -D 0.0 -X 10.0 -h 1000``), with which bwa writes the other place of
a read as a supplementary record, and with bwa's defaults, with which it names the
other place in an ``XA`` tag. Each mapping is then counted twice: with its records
(``records``), and with a record added for every place that only a tag has
(``records_and_tags``, by ``docs/dev/benchmarks/tag_places.py``). The stages are
``junction-evidence`` and ``genome-evidence --probe 10``.

**What is counted** (``counted``). ``as_the_package`` is the stage's own call: a row of
``genome_intron_support.tsv`` that meets the minimum of ten molecules. The four others
are what ``docs/dev/benchmarks/between_genes.py`` says the call would be under a rule
for competing genes. The package has no such rule. A molecule that counts for an
intron is compared, mate by mate, with the rows of the same mate at other genes, by
the edit distance of its records (``edit``) or by the edit distance plus the clipped
bases (``edit_and_clips``):

``without_elsewhere_better_by_...``
    the molecules that fit another gene better do not count. A molecule that fits two
    genes alike counts for both.
``here_best_by_...``
    only the molecules that fit this gene better than every other, or have no row at
    another gene, count. A molecule that fits two genes alike counts for neither.

One row for a read length, a seed or ``total``, an identity, the options of bwa, the
places counted, what is counted, and a kind of gene:

``gene_with_a_copy``
    The parents of the five copies. A call here is right.
``paralog_of_it``
    The paralogs of those five genes. A call here is for the wrong parent.
``gene_without_a_copy``, ``paralog_of_none``
    The three other genes and their paralogs. Neither has a copy, and a call is wrong.

The columns of calls. The sets are made for each sample before anything is tallied:

``introns``
    all introns of the genes of the kind.
``eligible``
    of a gene with a copy: the introns that its copy retains and that ten pairs span
    by one mate with ten bases of the copy on each side, by the simulator. This is
    what a detector of direct support can be asked for. 0 for the other kinds.
``called``, ``eligible_called``, ``eligible_missed``
    all introns called, and the eligible ones that are called and that are not.
``retained_below_called``
    called introns that the copy retains and that fewer than ten pairs span.
``not_retained_called``
    called introns of a gene with a copy that its copy does not hold.
``called_with_its_pair``
    called introns whose partner is called too: the intron with the same number in
    the paralog of the gene, or in the gene of the paralog.
``molecules``
    the molecules that count, over the introns of the row. Under a rule, those that
    the rule leaves.
``of_a_copy_there``
    ``as_the_package`` only: of those, the molecules that are pairs of a copy which
    span that junction by the simulator. For a paralog, the junction with the same
    number in its gene. The others are counted for a junction that they do not hold.

How the molecules fit, on the rows of ``as_the_package`` (0 on the others): of the
molecules that count for an intron, ``only_here`` have no mate with a row at this
intron and a row at another gene, so nothing is compared for them. Another mate of
such a molecule can still have a row at another gene. For
each measure ``here_better``, ``alike``, ``elsewhere_better``, and ``mates_disagree``
say what the mates with a row at this intron and at another gene say. For a paralog,
``elsewhere_better`` is a molecule that fits the gene it came from better.

On the rows of ``records_and_tags`` (0 on those of ``records``), intron by intron
against the same mapping counted with its records alone: ``called_with_records_too``,
``called_with_tags_only``, and ``called_with_records_only``, and for ``as_the_package``
the same for the pairs of a molecule and an intron that count (``pairs_...``).

The last five columns are of the mapping and are repeated on its rows: the transcript
records, those with an ``XA`` tag, the places that were added from tags, the places
that a tag named again, and the places of ``SA`` tags that no record of the input has.
"""

from __future__ import annotations

import argparse
import contextlib
import csv
import importlib.util
import io
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from pathlib import Path
from types import SimpleNamespace

REPO = Path(__file__).resolve().parents[3]
sys.path.insert(0, str(REPO / "tests"))

import short_read_stage as stage  # noqa: E402

from retrodetector.genome_evidence import write_genome_evidence  # noqa: E402
from retrodetector.junction_evidence import write_junction_evidence  # noqa: E402

IDENTITIES = (0.99, 0.95, 0.9)
ABSENT = (
    "nonref_hom_full",
    "nonref_het_full",
    "nonref_het_5prime_truncated",
    "nonref_het_3prime_truncated",
    "nonref_het_near_parent",
)
WITHOUT_A_COPY = 3
RULES = ("without_elsewhere_better", "here_best")
OPTIONS = (("workflow", stage.TRANSCRIPT_BWA_OPTIONS), ("bwa_defaults", ()))
PLACES = ("records", "records_and_tags")
MEASURES = ("edit", "edit_and_clips")
COUNTED = (
    "as_the_package",
    *(f"{rule}_by_{measure}" for measure in MEASURES for rule in RULES),
)
KINDS = ("gene_with_a_copy", "paralog_of_it", "gene_without_a_copy", "paralog_of_none")
CALLS = (
    "introns",
    "eligible",
    "called",
    "eligible_called",
    "eligible_missed",
    "retained_below_called",
    "not_retained_called",
    "called_with_its_pair",
    "molecules",
    "of_a_copy_there",
)
FIT_CLASSES = ("here_better", "alike", "elsewhere_better", "mates_disagree")
FITS = ("only_here", *(f"{name}_by_{measure}" for measure in MEASURES for name in FIT_CLASSES))
CHANGES = tuple(
    f"{unit}_with_{which}"
    for unit in ("called", "pairs")
    for which in ("records_too", "tags_only", "records_only")
)
COUNTS = (*CALLS, *FITS, *CHANGES)
MAPPING = (
    "records",
    "records_with_XA",
    "XA_places_added",
    "XA_places_named_again",
    "SA_places_without_a_record",
)
COLUMNS = ("read_length", "seed", "identity", "bwa", "places", "counted", "kind")
COLUMNS += (*COUNTS, *MAPPING)
PROBE = 10
SUPPORT = stage.READ_SUPPORT


def script(name: str):
    path = REPO / f"docs/dev/benchmarks/{name}.py"
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def table(path: Path) -> list[dict[str, str]]:
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def by_read(lines: list[str]) -> list[list[str]]:
    """The records of a SAM file, those of a read together, in the order of the names."""
    groups: dict[str, list[str]] = defaultdict(list)
    for line in lines:
        groups[line.split("\t", 1)[0]].append(line)
    return [groups[name] for name in sorted(groups)]


def truth_of(mapped) -> SimpleNamespace:
    """What is known of one sample, made before anything is tallied."""
    simulation = mapped.simulation
    junctions = mapped.root / "ref/annotation/annotation.junctions.tsv"
    kind_of, partner_gene = {}, {}
    events = {event.label: event for event in simulation.events}
    for paralog in simulation.paralogs:
        with_copy = paralog.of_event != "none"
        kind_of[paralog.of_gene_id] = KINDS[0] if with_copy else KINDS[2]
        kind_of[paralog.gene_id] = KINDS[1] if with_copy else KINDS[3]
        partner_gene[paralog.gene_id] = paralog.of_gene_id
        partner_gene[paralog.of_gene_id] = paralog.gene_id
    retained_junctions = {  # the junctions that the copies of the five parents retain
        (events[label].transcript_id, junction.index)
        for label in ABSENT
        for junction in events[label].retained_junctions
    }
    intron_at, junction_of, intron_of = {}, {}, {}
    for row in table(junctions):
        if row["gene_id"] not in kind_of:
            continue
        intron = (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"])
        # one transcript for a gene here, so an intron has one junction
        if intron in junction_of or (row["gene_id"], row["junction_index"]) in intron_at:
            raise SystemExit(f"{junctions}: a gene of the panel has two transcripts")
        intron_at[(row["gene_id"], row["junction_index"])] = intron
        junction_of[intron] = (row["transcript_id"], int(row["junction_index"]))
        intron_of[(row["transcript_id"], row["junction_index"])] = intron

    def spanning(junction) -> set[str]:
        return set().union(*mapped.mate_spanning.get(junction, {}).values())

    truth = SimpleNamespace(
        junctions=junctions, kind_of=kind_of, introns={kind: set() for kind in KINDS}
    )
    truth.retained, truth.eligible, truth.partner, truth.of_a_copy = set(), set(), {}, {}
    for intron, junction in junction_of.items():
        gene = intron[0]
        kind = kind_of[gene]
        truth.introns[kind].add(intron)
        truth.partner[intron] = intron_at.get((partner_gene[gene], str(junction[1])))
        if kind == KINDS[0] and junction in retained_junctions:
            truth.retained.add(intron)
            if len(spanning(junction)) >= SUPPORT:
                truth.eligible.add(intron)
    for intron, junction in junction_of.items():
        # the pairs of a copy that hold this junction. For a paralog, the junction with
        # the same number in its gene: no paralog has a copy
        kind = kind_of[intron[0]]
        if kind in (KINDS[1], KINDS[3]):
            partner = truth.partner[intron]
            junction = junction_of[partner] if partner else None
        truth.of_a_copy[intron] = spanning(junction) if junction else set()
    truth.intron_of = intron_of
    return truth


def tally(truth, calls: set, molecules: dict) -> dict[str, Counter]:
    """The columns of calls for each kind, from the introns that are called and the
    number of molecules that count for each intron."""
    found = {kind: Counter() for kind in KINDS}
    for kind in KINDS:
        here = found[kind]
        introns = truth.introns[kind]
        here["introns"] = len(introns)
        called = calls & introns
        here["called"] = len(called)
        if kind == KINDS[0]:
            here["eligible"] = len(truth.eligible)
            here["eligible_called"] = len(called & truth.eligible)
            here["eligible_missed"] = len(truth.eligible - called)
            here["retained_below_called"] = len(called & (truth.retained - truth.eligible))
            here["not_retained_called"] = len(called - truth.retained)
        here["called_with_its_pair"] = sum(truth.partner[intron] in calls for intron in called)
        here["molecules"] = sum(molecules.get(intron, 0) for intron in introns)
    return found


def measure(mapped) -> dict[tuple[str, str, str], Counter]:
    """Counts by the places counted, what is counted, and the kind of gene, for one
    mapped sample."""
    work = mapped.work
    truth = truth_of(mapped)
    between = script("between_genes")

    def sam(name: str, header: bool) -> list[str]:
        command = ["samtools", "view", *(["-h"] if header else []), f"{name}.sorted.bam"]
        done = subprocess.run(command, cwd=work, check=True, capture_output=True, text=True)
        return done.stdout.splitlines(True)

    transcript_sam = sam("transcripts", True)
    head = [line for line in transcript_sam if line.startswith("@")]
    groups = by_read([line for line in transcript_sam if not line.startswith("@")])
    tags = Counter()
    with_tags: list[str] = []
    module = script("tag_places")
    for group in groups:
        with_tags += module.with_tag_places(group, tags, [])
    genome = sam("genome", False)
    mapping = {name: tags[name] for name in MAPPING}

    found = {}
    of_records: dict[str, dict] = {}
    for places, body in (
        (PLACES[0], [line for group in groups for line in group]),
        (PLACES[1], with_tags),
    ):
        out = mapped.root / places
        write_junction_evidence([*head, *body], truth.junctions, out, "tx")
        evidence = out / "tx/tx.junction_evidence.tsv"
        write_genome_evidence(genome, truth.junctions, evidence, out, "g", probe=PROBE)
        between.write_distances(body, evidence, out / "distances.tsv")
        options = SimpleNamespace(
            evidence=str(evidence),
            rows=str(out / "g/g.genome_evidence.tsv"),
            introns=str(out / "g/g.genome_intron_support.tsv"),
            distances=str(out / "distances.tsv"),
            min_support=SUPPORT,
            legacy=[],
            gene_prefix="",
            out=str(out / "between"),
        )
        with contextlib.redirect_stderr(io.StringIO()):
            between.compare(options)
        # the names of the molecules that count for each intron, as the stage counts
        rank: dict[tuple, dict[str, int]] = defaultdict(dict)
        for row in table(Path(options.rows)):
            intron = truth.intron_of.get((row["transcript_id"], row["junction_index"]))
            if intron is None:
                continue
            index = between.CATEGORIES.index(row["category"])
            names = rank[intron]
            names[row["read_name"]] = min(index, names.get(row["read_name"], index))
        not_counted = between.CATEGORIES.index(between.NOT_COUNTED)
        counting = {
            intron: {name for name, index in names.items() if index != not_counted}
            for intron, names in rank.items()
        }
        rows = {
            (row["gene_id"], row["contig"], row["intron_start"], row["intron_end"]): row
            for row in table(Path(options.out + ".introns.tsv"))
        }
        here = {}
        for counted in COUNTED:
            calls, left = set(), {}
            for intron, row in rows.items():
                if intron[0] not in truth.kind_of:
                    continue
                supporting = int(row["supporting"])
                if supporting != len(counting.get(intron, ())):
                    raise SystemExit(f"{intron}: two counts of the molecules that count")
                if counted == COUNTED[0]:
                    meets, kept = row["called"], supporting
                else:
                    rule, _, by = counted.partition("_by_")
                    if rule == RULES[0]:
                        meets = row[f"meets_without_elsewhere_better_by_{by}"]
                        kept = supporting - int(row[f"elsewhere_better_by_{by}"])
                    else:
                        meets = row[f"meets_on_here_best_by_{by}"]
                        kept = int(row["only_here"]) + int(row[f"here_better_by_{by}"])
                if meets == "yes":
                    calls.add(intron)
                left[intron] = kept
            counts = tally(truth, calls, left)
            here[counted] = (calls, counts)
            if counted == COUNTED[0]:
                for intron, row in rows.items():
                    kind = truth.kind_of.get(intron[0])
                    if kind is None:
                        continue
                    for name in FITS:
                        counts[kind][name] += int(row[name])
                    counts[kind]["of_a_copy_there"] += len(
                        counting.get(intron, set()) & truth.of_a_copy[intron]
                    )
        if places == PLACES[0]:
            of_records = {"calls": {c: here[c][0] for c in COUNTED}, "counting": counting}
        else:
            for counted in COUNTED:
                calls, counts = here[counted]
                before = of_records["calls"][counted]
                for kind in KINDS:
                    introns = truth.introns[kind]
                    counts[kind]["called_with_records_too"] = len(calls & before & introns)
                    counts[kind]["called_with_tags_only"] = len((calls - before) & introns)
                    counts[kind]["called_with_records_only"] = len((before - calls) & introns)
                    if counted != COUNTED[0]:
                        continue
                    for intron in introns:
                        now = counting.get(intron, set())
                        then = of_records["counting"].get(intron, set())
                        counts[kind]["pairs_with_records_too"] += len(now & then)
                        counts[kind]["pairs_with_tags_only"] += len(now - then)
                        counts[kind]["pairs_with_records_only"] += len(then - now)
        for counted in COUNTED:
            for kind in KINDS:
                here[counted][1][kind].update(mapping)
                found[(places, counted, kind)] = here[counted][1][kind]
    return found


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--seeds", type=int, nargs="+", required=True)
    parser.add_argument("--read-lengths", type=int, nargs="+", default=[76])
    parser.add_argument("--out", required=True)
    options = parser.parse_args()
    missing = stage.missing_tools()
    if missing:
        raise SystemExit(f"needs {' and '.join(missing)} on the PATH")
    lines = []
    for length in options.read_lengths:
        for identity in IDENTITIES:
            paralogs = tuple((label, identity) for label in ABSENT)
            paralogs += (("none", identity),) * WITHOUT_A_COPY
            totals: dict[tuple, Counter] = defaultdict(Counter)
            for seed in options.seeds:
                for name, bwa in OPTIONS:
                    with tempfile.TemporaryDirectory() as folder:
                        mapped = stage.map_reads(
                            Path(folder) / "sample",
                            seed,
                            transcript_options=bwa,
                            short_read_length=length,
                            paralogs=paralogs,
                        )
                        found = measure(mapped)
                    for (places, counted, kind), counts in found.items():
                        totals[(name, places, counted, kind)].update(counts)
                        values = [counts[column] for column in (*COUNTS, *MAPPING)]
                        key = [length, seed, f"{identity:g}", name, places, counted, kind]
                        lines.append([*key, *values])
                print(
                    f"read length {length}, identity {identity:g}, seed {seed}",
                    file=sys.stderr,
                    flush=True,
                )
            for (name, places, counted, kind), counts in totals.items():
                values = [counts[column] for column in (*COUNTS, *MAPPING)]
                key = [length, "total", f"{identity:g}", name, places, counted, kind]
                lines.append([*key, *values])
    tools = stage.versions()
    Path(options.out).parent.mkdir(parents=True, exist_ok=True)
    with open(options.out, "w") as out:
        out.write(
            "# made by docs/dev/benchmarks/paralog_places.py --seeds "
            + " ".join(map(str, options.seeds))
            + " --read-lengths "
            + " ".join(map(str, options.read_lengths))
            + "\n"
        )
        out.write(f"# bwa {tools['bwa']}. {tools['samtools']}. {tools['htslib']}.\n")
        out.write("\t".join(COLUMNS) + "\n")
        for line in lines:
            out.write("\t".join(map(str, line)) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())
