"""The support of an intron of a gene, over every transcript of the gene that has it.

``genome-evidence`` writes one row for each junction of a transcript, and one row for
each intron of a gene. A molecule counts once for an intron, with the first of the
categories that its rows have, in the order of the package.
"""

import csv

import pytest

from retrodetector.genome_evidence import (
    INTRON_SUPPORT_COLUMNS,
    GenomeEvidenceError,
    write_genome_evidence,
)
from retrodetector.junction_evidence import write_junction_evidence

# two transcripts of gene g that share an intron: t1 has it after base 100 and t2, which
# starts 50 bases earlier, after base 150. Gene h has an intron at the same place.
JUNCTIONS = (
    "gene_id\ttranscript_id\tjunction_index\tjunction_position\tcontig\tstrand\t"
    "intron_start\tintron_end\tintron_length\tleft_exon_length\tright_exon_length\n"
    "g\tt1\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
    "g\tt2\t1\t40\tchr1\t+\t501\t900\t400\t40\t110\n"
    "g\tt2\t2\t150\tchr1\t+\t1101\t1600\t500\t110\t100\n"
    "h\tu\t1\t100\tchr1\t+\t1101\t1600\t500\t100\t100\n"
)


def record(name: str, flag: int, reference: str, position: int, cigar: str) -> str:
    return f"{name}\t{flag}\t{reference}\t{position}\t60\t{cigar}\t*\t0\t0\t*\t*\n"


def copy_on(name: str, transcript: str) -> tuple[list[str], list[str]]:
    """A read of a copy at another place, aligned to one transcript: read bases 101 to
    300 hold 100 transcript bases on each side of the shared intron's junction."""
    start = {"t1": 1, "t2": 51, "u": 1}[transcript]
    return (
        [record(name, 0, transcript, start, "100S200M100S")],
        [record(name, 0, "chr2", 5001, "400M")],
    )


def both(name: str, gene_on: str, copy: str) -> tuple[list[str], list[str]]:
    """A read that holds the gene with its intron and, further on, a copy. The transcript
    aligns to it twice: at the gene on one transcript, and at the copy on another."""
    start = {"t1": 1, "t2": 51}[copy]
    at_the_gene = {"t1": 90, "t2": 140}[gene_on]
    return (
        [
            record(name, 0, gene_on, at_the_gene, "389S111M1500S"),
            record(name, 256, copy, start, "1300S200M500S"),
        ],
        [
            record(name, 0, "chr1", 1201, "1000M1000S"),
            record(name, 2048, "chr2", 5001, "1200H400M400H"),
        ],
    )


def stage(tmp_path, reads, junctions=JUNCTIONS, **options):
    table = tmp_path / "junctions.tsv"
    table.write_text(junctions)
    transcript = [line for on_transcript, _genome in reads for line in on_transcript]
    genome = [line for _transcript, on_genome in reads for line in on_genome]
    write_junction_evidence(transcript, table, tmp_path / "out", "tx")
    summary = write_genome_evidence(
        genome,
        table,
        tmp_path / "out/tx/tx.junction_evidence.tsv",
        tmp_path / "out",
        "g",
        **options,
    )

    def read(name: str) -> list[dict[str, str]]:
        with open(tmp_path / f"out/g/g.{name}.tsv", newline="") as handle:
            return list(csv.DictReader(handle, delimiter="\t"))

    return read("genome_support"), read("genome_intron_support"), summary


def test_molecules_of_two_transcripts_are_counted_once_for_their_intron(tmp_path):
    reads = [copy_on(f"a{number}", "t1") for number in range(6)]
    reads += [copy_on(f"b{number}", "t2") for number in range(6)]
    junctions, introns, summary = stage(tmp_path, reads)
    by_junction = {(row["transcript_id"], row["junction_index"]): row for row in junctions}
    # six molecules for each transcript: neither junction meets the minimum of ten
    assert {key: row["supporting_molecules"] for key, row in by_junction.items()} == {
        ("t1", "1"): "6",
        ("t2", "2"): "6",
    }
    assert {row["meets_min_support"] for row in junctions} == {"no"}
    (intron,) = introns
    assert list(intron) == list(INTRON_SUPPORT_COLUMNS)
    assert (intron["gene_id"], intron["contig"]) == ("g", "chr1")
    assert (intron["intron_start"], intron["intron_end"], intron["intron_length"]) == (
        "1101",
        "1600",
        "500",
    )
    assert intron["junctions"] == "t1:1;t2:2"
    assert (intron["molecules"], intron["supporting_molecules"]) == ("12", "12")
    assert intron["elsewhere"] == "12" and intron["resolved_molecules"] == "12"
    assert intron["meets_min_support"] == "yes" and intron["met_min_support_before"] == "yes"
    assert intron["resolved_meets_min_support"] == "yes"
    assert intron["a_junction_meets_min_support"] == "no"
    assert summary.junctions_meeting_min_support == 0
    assert summary.introns_with_support_before == 1
    assert summary.introns_of_several_transcripts == 1
    assert summary.introns_meeting_min_support == 1
    assert summary.introns_meeting_min_support_with_no_junction_that_does == 1
    assert summary.genes_meeting_min_support == 0
    assert summary.genes_meeting_min_support_by_an_intron == 1


def test_a_molecule_of_both_transcripts_is_one_molecule(tmp_path):
    # the same reads aligned to both transcripts, as an aligner writes them with
    # secondary records
    reads = []
    for number in range(10):
        on_t1, genome = copy_on(f"a{number}", "t1")
        on_t2, _genome = copy_on(f"a{number}", "t2")
        reads.append((on_t1 + [on_t2[0].replace("\t0\t", "\t256\t", 1)], genome))
    junctions, introns, summary = stage(tmp_path, reads)
    assert [row["supporting_molecules"] for row in junctions] == ["10", "10"]
    (intron,) = introns
    assert intron["molecules"] == "10" and intron["a_junction_meets_min_support"] == "yes"
    assert summary.introns_meeting_min_support_with_no_junction_that_does == 0


def test_a_molecule_has_the_first_category_of_its_rows_at_the_intron(tmp_path):
    """Nine molecules of a copy on t1, and a tenth that holds the gene on t1 and a copy
    on t2. The review of pull request 33 asked which it is: ten molecules, by the order
    of the package, and not nine."""
    reads = [copy_on(f"a{number}", "t1") for number in range(9)] + [both("m", "t1", "t2")]
    junctions, introns, _summary = stage(tmp_path, reads)
    by_junction = {(row["transcript_id"], row["junction_index"]): row for row in junctions}
    first = by_junction[("t1", "1")]
    assert (first["molecules"], first["supporting_molecules"]) == ("10", "9")
    assert first["parent_with_intron"] == "1" and first["meets_min_support"] == "no"
    assert by_junction[("t2", "2")]["elsewhere"] == "1"
    (intron,) = introns
    assert (intron["molecules"], intron["supporting_molecules"]) == ("10", "10")
    assert intron["parent_with_intron"] == "0" and intron["elsewhere"] == "10"
    assert intron["meets_min_support"] == "yes"
    assert intron["a_junction_meets_min_support"] == "no"


def test_a_molecule_is_left_out_only_when_every_row_holds_the_intron(tmp_path):
    reads = [copy_on(f"a{number}", "t1") for number in range(9)]
    # a read of the gene alone, which the transcript aligner put on both transcripts
    gene = (
        [record("p", 0, "t1", 90, "389S111M500S"), record("p", 256, "t2", 140, "389S111M500S")],
        [record("p", 0, "chr1", 1201, "1000M")],
    )
    _junctions, introns, _summary = stage(tmp_path, reads + [gene])
    (intron,) = introns
    assert (intron["molecules"], intron["supporting_molecules"]) == ("10", "9")
    assert intron["parent_with_intron"] == "1"
    assert (intron["met_min_support_before"], intron["meets_min_support"]) == ("yes", "no")


def test_the_same_intron_under_another_gene_is_another_row(tmp_path):
    reads = [copy_on(f"a{number}", "t1") for number in range(10)]
    reads += [copy_on(f"c{number}", "u") for number in range(3)]
    _junctions, introns, summary = stage(tmp_path, reads)
    assert [(row["gene_id"], row["junctions"], row["molecules"]) for row in introns] == [
        ("g", "t1:1", "10"),
        ("h", "u:1", "3"),
    ]
    assert summary.introns_with_support_before == 2
    assert summary.introns_of_several_transcripts == 0
    assert summary.introns_meeting_min_support == 1


# ---- what is known of an intron goes before what is not

HEAD = JUNCTIONS.splitlines()[0] + "\n"


def short_intron(first: str, second: str, lengths=("", "8"), strands=("+", "+")) -> str:
    """Two transcripts that share an intron of eight bases. The junction table gives
    the length for the second and leaves it empty for the first."""
    return HEAD + "".join(
        f"g\t{name}\t1\t100\tchr1\t{strand}\t1101\t1108\t{length}\t100\t100\n"
        for name, length, strand in zip((first, second), lengths, strands, strict=True)
    )


def ten_on_each(first: str, second: str):
    reads = []
    for transcript in (first, second):
        for number in range(10):
            reads.append(
                (
                    [record(f"{transcript}{number}", 0, transcript, 1, "100S200M100S")],
                    [record(f"{transcript}{number}", 0, "chr2", 5001, "400M")],
                )
            )
    return reads


@pytest.mark.parametrize(("unknown", "known"), [("a", "b"), ("b", "a")])
def test_the_call_for_an_intron_does_not_depend_on_the_names_of_the_transcripts(
    tmp_path, unknown, known
):
    """The case of the review of pull request 36. An intron of eight bases cannot be
    judged, and the table says so for one transcript and gives no length for the other.
    Whichever name sorts first, the intron is not called."""
    junctions, introns, summary = stage(
        tmp_path, ten_on_each(unknown, known), junctions=short_intron(unknown, known)
    )
    by_transcript = {row["transcript_id"]: row for row in junctions}
    assert by_transcript[known]["junction_informative"] == "no"
    assert by_transcript[known]["meets_min_support"] == "no"
    # the transcript without a length is counted, as documented for a junction by itself
    assert by_transcript[unknown]["junction_informative"] == "unknown"
    assert by_transcript[unknown]["meets_min_support"] == "yes"
    (intron,) = introns
    assert intron["junction_informative"] == "no" and intron["molecules"] == "20"
    assert intron["meets_min_support"] == "no" and intron["met_min_support_before"] == "no"
    # and the row says what the rows of the junctions say
    assert intron["a_junction_meets_min_support"] == "yes"
    assert summary.introns_meeting_min_support == 0


@pytest.mark.parametrize(("unknown", "known"), [("a", "b"), ("b", "a")])
def test_an_intron_that_cannot_be_judged_counts_when_that_is_asked_for(tmp_path, unknown, known):
    _junctions, introns, _summary = stage(
        tmp_path,
        ten_on_each(unknown, known),
        junctions=short_intron(unknown, known),
        count_uninformative=True,
    )
    assert introns[0]["junction_informative"] == "no"
    assert introns[0]["meets_min_support"] == "yes"


def test_an_intron_of_which_no_transcript_gives_the_length_stays_unknown(tmp_path):
    _junctions, introns, _summary = stage(
        tmp_path, ten_on_each("a", "b"), junctions=short_intron("a", "b", lengths=("", ""))
    )
    assert introns[0]["junction_informative"] == "unknown"
    assert introns[0]["meets_min_support"] == "yes"


@pytest.mark.parametrize("on_the_known", [0, 1])
@pytest.mark.parametrize(("unknown", "known"), [("a", "b"), ("b", "a")])
def test_a_transcript_without_a_read_can_hold_the_only_known_length(
    tmp_path, unknown, known, on_the_known
):
    """The case of the second review of pull request 36. The same intron of eight bases
    on two transcripts, and the table gives its length for one of them only. Ten
    molecules on the other one alone must give what eleven give when one of them lies
    on the transcript with the length: the intron is known to be too short to judge."""
    reads = ten_on_each(unknown, known)[:10]
    if on_the_known:
        reads.append(
            (
                [record("extra", 0, known, 1, "100S200M100S")],
                [record("extra", 0, "chr2", 5001, "400M")],
            )
        )
    junctions, introns, summary = stage(tmp_path, reads, junctions=short_intron(unknown, known))
    by_transcript = {row["transcript_id"]: row for row in junctions}
    assert set(by_transcript) == ({unknown, known} if on_the_known else {unknown})
    assert by_transcript[unknown]["meets_min_support"] == "yes"
    (intron,) = introns
    assert intron["molecules"] == str(10 + on_the_known)
    # only the junctions with a read are named, and both are counted
    assert intron["junctions"].count(":") == 1 + on_the_known
    assert intron["junctions_in_the_junction_table"] == "2"
    assert intron["junction_informative"] == "no"
    assert intron["meets_min_support"] == "no" and intron["met_min_support_before"] == "no"
    assert intron["a_junction_meets_min_support"] == "yes"
    assert summary.introns_meeting_min_support == 0
    assert summary.introns_not_meeting_min_support_with_a_junction_that_does == 1
    assert (summary.max_insertions, summary.max_insertions_from) == (10, "evidence summary")


def test_the_allowance_is_that_of_the_evidence_stage(tmp_path):
    """An intron of eight bases is informative when the evidence was made with an
    allowance of five, and the length comes from a transcript without a read."""
    table = tmp_path / "junctions.tsv"
    table.write_text(short_intron("a", "b"))
    reads = ten_on_each("a", "b")[:10]
    transcript = [line for on_transcript, _genome in reads for line in on_transcript]
    genome = [line for _transcript, on_genome in reads for line in on_genome]
    write_junction_evidence(transcript, table, tmp_path / "out", "tx", max_insertions=5)
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"

    def intron_of(prefix: str, **options):
        summary = write_genome_evidence(
            genome, table, evidence, tmp_path / "out", prefix, **options
        )
        with open(
            tmp_path / f"out/{prefix}/{prefix}.genome_intron_support.tsv", newline=""
        ) as handle:
            (row,) = csv.DictReader(handle, delimiter="\t")
        return row, summary

    # read from the summary beside the evidence table
    row, summary = intron_of("read")
    assert (summary.max_insertions, summary.max_insertions_from) == (5, "evidence summary")
    assert (row["junction_informative"], row["meets_min_support"]) == ("yes", "yes")
    # given, it goes before the summary
    row, summary = intron_of("given", max_insertions=8)
    assert (summary.max_insertions, summary.max_insertions_from) == (8, "given")
    assert (row["junction_informative"], row["meets_min_support"]) == ("no", "no")
    # without the summary it is the default of the evidence stage
    moved = tmp_path / "moved.tsv"
    moved.write_text(evidence.read_text())
    summary = write_genome_evidence(genome, table, moved, tmp_path / "out", "moved")
    assert (summary.max_insertions, summary.max_insertions_from) == (10, "default")
    with pytest.raises(GenomeEvidenceError, match="must not be negative"):
        write_genome_evidence(genome, table, evidence, tmp_path / "out", "bad", max_insertions=-1)
    # a summary that does not say it is no reason to guess
    (tmp_path / "out/tx/tx.junction_evidence.summary.json").write_text("{}")
    with pytest.raises(GenomeEvidenceError, match="no usable max_insertions"):
        write_genome_evidence(genome, table, evidence, tmp_path / "out", "empty")


def test_an_allowance_that_the_evidence_contradicts_is_an_error(tmp_path):
    """The evidence was made with the default of ten and says that an intron of eight
    bases is not informative. An allowance of five says that it is."""
    table = tmp_path / "junctions.tsv"
    table.write_text(short_intron("a", "b", lengths=("8", "8")))
    reads = ten_on_each("a", "b")
    write_junction_evidence(
        [line for on_transcript, _genome in reads for line in on_transcript],
        table,
        tmp_path / "out",
        "tx",
    )
    genome = [line for _transcript, on_genome in reads for line in on_genome]
    with pytest.raises(GenomeEvidenceError, match="insertion allowance of 5 .given. does not give"):
        write_genome_evidence(
            genome,
            table,
            tmp_path / "out/tx/tx.junction_evidence.tsv",
            tmp_path / "out",
            "g",
            max_insertions=5,
        )


def test_an_intron_on_both_strands_is_an_error(tmp_path):
    with pytest.raises(GenomeEvidenceError, match="on both strands"):
        stage(
            tmp_path,
            ten_on_each("a", "b"),
            junctions=short_intron("a", "b", lengths=("8", "8"), strands=("+", "-")),
        )


@pytest.mark.parametrize("on_the_second", [0, 1])
def test_the_strand_is_asked_of_a_transcript_without_a_read_too(tmp_path, on_the_second):
    """The case of the third review of pull request 36: the transcript without a length
    on one strand, and the one with the length on the other, for the same gene and
    place. With no read on the second or with one, it is the same error."""
    reads = ten_on_each("a", "b")[: 10 + on_the_second]
    with pytest.raises(GenomeEvidenceError, match="on both strands"):
        stage(tmp_path, reads, junctions=short_intron("a", "b", strands=("+", "-")))


def test_transcripts_that_contradict_each_other_on_one_intron_are_an_error(tmp_path):
    """Two evidence tables cannot say yes and no of one intron. The loader of the
    junction table already refuses a length that is not that of the place, so the case
    is made here by changing the evidence."""
    table = tmp_path / "junctions.tsv"
    table.write_text(short_intron("a", "b", lengths=("8", "8")))
    reads = ten_on_each("a", "b")
    write_junction_evidence(
        [line for on_transcript, _genome in reads for line in on_transcript],
        table,
        tmp_path / "out",
        "tx",
    )
    evidence = tmp_path / "out/tx/tx.junction_evidence.tsv"
    lines = evidence.read_text().splitlines()
    column = lines[0].split("\t").index("junction_informative")
    changed = [lines[0]]
    for line in lines[1:]:
        fields = line.split("\t")
        if fields[lines[0].split("\t").index("transcript_id")] == "a":
            fields[column] = "yes"
        changed.append("\t".join(fields))
    # under a name of its own: beside its summary, a changed table is refused as such
    with_summary = evidence
    evidence = tmp_path / "changed.junction_evidence.tsv"
    evidence.write_text("\n".join(changed) + "\n")
    genome = [line for _transcript, on_genome in reads for line in on_genome]
    with_summary.write_text("\n".join(changed) + "\n")
    with pytest.raises(GenomeEvidenceError, match="is not the table that .* describes"):
        write_genome_evidence(genome, table, with_summary, tmp_path / "out", "g")
    with pytest.raises(GenomeEvidenceError, match="informative for one transcript and not"):
        write_genome_evidence(genome, table, evidence, tmp_path / "out", "g")
