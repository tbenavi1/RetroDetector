#!/usr/bin/env python3
"""Run 005, step I: the Drosophila part of Dfam's curated library, as FASTA.

    dfam_drosophila.py Dfam-curated_only-1.embl.gz OUT.fa OUT.records.tsv

Written by the HPC agent, since Dfam distributes its curated families as EMBL records and the
specification asks for FASTA. A record is taken when the genus Drosophila is named in its OS
lines (the taxon the family is assigned to) or in its OC lines (the lineage above that taxon).
Nothing else is selected or left out: satellites and RNA genes that Dfam holds for these taxa
are written as well, and the table says what each record is.

The FASTA name of a record is its NM line (the family name), which is unique among the records
taken. The script stops if a name repeats or if a sequence has not the length its ID line gives.
"""

from __future__ import annotations

import gzip
import sys

source, out_fasta, out_table = sys.argv[1:4]


def records(path):
    record = None
    in_sequence = False
    with gzip.open(path, "rt") as handle:
        for line in handle:
            tag = line[:2]
            if tag == "ID":
                fields = line[5:].split(";")
                record = {
                    "accession": fields[0].strip(),
                    "version": fields[1].strip().removeprefix("SV").strip(),
                    "bases": int(fields[-1].strip().rstrip(".").split()[0]),
                    "name": "",
                    "taxa": [],
                    "lineage": "",
                    "keywords": "",
                    "description": "",
                    "sequence": [],
                }
                in_sequence = False
            elif record is None:
                continue
            elif tag == "//":
                record["sequence"] = "".join(record["sequence"]).upper()
                yield record
                record = None
                in_sequence = False
            elif in_sequence:
                record["sequence"].append("".join(c for c in line if c.isalpha()))
            elif tag == "NM":
                record["name"] = line[5:].strip()
            elif tag == "OS":
                record["taxa"].append(line[5:].strip())
            elif tag == "OC":
                record["lineage"] += " " + line[5:].strip()
            elif tag == "KW":
                record["keywords"] += " " + line[5:].strip()
            elif tag == "DE":
                record["description"] += " " + line[5:].strip()
            elif tag == "SQ":
                in_sequence = True


def of_drosophila(record):
    lineage = [taxon.strip() for taxon in record["lineage"].rstrip(".").split(";")]
    return "Drosophila" in lineage or any(taxon.split()[0] == "Drosophila" for taxon in record["taxa"])


total = 0
taken = []
for record in records(source):
    total += 1
    if of_drosophila(record):
        taken.append(record)
names = [record["name"] for record in taken]
if "" in names or len(set(names)) != len(names) or any(any(c.isspace() for c in name) for name in names):
    raise SystemExit("a record without a name, a name with a blank, or a name that repeats")
for record in taken:
    if len(record["sequence"]) != record["bases"]:
        raise SystemExit(f"{record['accession']}: {len(record['sequence'])} bases read, {record['bases']} in the ID line")
with open(out_fasta, "w") as fasta, open(out_table, "w") as table:
    table.write("name\taccession\tversion\tlength\ttaxa\tkeywords\tdescription\n")
    for record in taken:
        fasta.write(f">{record['name']} {record['accession']}.{record['version']}\n")
        for start in range(0, len(record["sequence"]), 60):
            fasta.write(record["sequence"][start:start + 60] + "\n")
        table.write(
            "\t".join(
                [record["name"], record["accession"], record["version"], str(record["bases"]), "; ".join(record["taxa"]),
                 record["keywords"].strip(), record["description"].strip()]
            )
            + "\n"
        )
print(f"records read: {total}")
print(f"records taken (genus Drosophila in OS or OC): {len(taken)}")
print(f"bases written: {sum(record['bases'] for record in taken)}")
