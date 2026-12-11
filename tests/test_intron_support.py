"""The support of an intron of a gene, over every transcript of the gene that has it.

``genome-evidence`` writes one row for each junction of a transcript, and one row for
each intron of a gene. A molecule counts once for an intron, with the first of the
categories that its rows have, in the order of the package.
"""

import csv

from retrodetector.genome_evidence import INTRON_SUPPORT_COLUMNS, write_genome_evidence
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


def stage(tmp_path, reads, **options):
    table = tmp_path / "junctions.tsv"
    table.write_text(JUNCTIONS)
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
