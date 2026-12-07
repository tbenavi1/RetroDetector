"""Write a junction table for the legacy transcript reference of run 001.

    python legacy_junction_table.py LEGACY.junctions.tsv LEGACY.introns.tsv > junctions.tsv

The legacy workflow writes, for each multi-exon transcript, one row of junction
positions and one row of intron coordinates, both in transcript order. This script
pairs them and writes the table that ``retrodetector junction-evidence`` reads, with
the same column names as ``retrodetector prepare-annotation``. The strand is written
as a dot, because the legacy tables do not record it.

It stops with an error if the two files do not describe the same transcripts and the
same number of junctions, or if junction positions do not increase.
"""

from __future__ import annotations

import sys

COLUMNS = (
    "gene_id",
    "transcript_id",
    "junction_index",
    "junction_position",
    "contig",
    "strand",
    "intron_start",
    "intron_end",
    "intron_length",
)


def rows(junctions_path: str, introns_path: str):
    introns = {}
    with open(introns_path) as handle:
        for line in handle:
            gene, transcript, *coordinates = line.rstrip("\n").split("\t")
            if transcript in introns:
                raise SystemExit(f"{introns_path}: transcript {transcript} is listed twice")
            introns[transcript] = (gene, coordinates)
    seen = set()
    with open(junctions_path) as handle:
        for number, line in enumerate(handle, start=1):
            gene, transcript, *positions = line.rstrip("\n").split("\t")
            where = f"{junctions_path}, line {number}"
            if transcript in seen:
                raise SystemExit(f"{where}: transcript {transcript} is listed twice")
            seen.add(transcript)
            if transcript not in introns:
                raise SystemExit(f"{where}: transcript {transcript} is not in {introns_path}")
            intron_gene, coordinates = introns[transcript]
            if intron_gene != gene or len(coordinates) != len(positions):
                raise SystemExit(f"{where}: {transcript} differs between the two files")
            positions = [int(position) for position in positions]
            if positions != sorted(set(positions)):
                raise SystemExit(f"{where}: junction positions of {transcript} do not increase")
            for index, (position, coordinate) in enumerate(
                zip(positions, coordinates, strict=True), start=1
            ):
                contig, span = coordinate.rsplit(":", 1)
                start, end = sorted(int(value) for value in span.split("-"))
                yield gene, transcript, index, position, contig, ".", start, end, end - start + 1
    missing = set(introns) - seen
    if missing:
        raise SystemExit(
            f"{len(missing)} transcripts of {introns_path} are not in {junctions_path}"
        )


def main() -> None:
    if len(sys.argv) != 3:
        raise SystemExit(__doc__)
    sys.stdout.write("\t".join(COLUMNS) + "\n")
    count = transcripts = 0
    last = None
    for row in rows(sys.argv[1], sys.argv[2]):
        sys.stdout.write("\t".join(str(value) for value in row) + "\n")
        count += 1
        transcripts += row[1] != last
        last = row[1]
    print(f"{transcripts} transcripts, {count} junctions", file=sys.stderr)


if __name__ == "__main__":
    main()
