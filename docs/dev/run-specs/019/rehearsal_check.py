#!/usr/bin/env python3
"""Run specification 019: does the scoring script accept what the steps wrote for the
line of the rehearsal?

The scoring script scores the ten events of Tan et al. and nothing else, so it cannot
be run on the rehearsal. This script calls the part of it that reads one line
(``score.line_of``), with every check that the scored run will meet: the settings of
the rule, the table of introns by the digest of its summary, both stages for the sample
of the line, read groups that are runs of the line, the table of conditions and the
table of shared support, each with the rows and the counts of the package's table, and
the chain of digests from the evidence table to both. It then checks the two pins that
the scored run gives for all lines, the junction table and the revision of the code, and
that every run of the line has reads in the evidence.

    python rehearsal_check.py --lines rehearsal/tables/preflight.lines.tsv \\
        --support genome --conditions junction --shared compare \\
        --junctions-sha256 $J_SUM --revision $RUN_COMMIT --out rehearsal/check.json

It ends with the error of the scoring script when a check fails. Otherwise it writes how
many introns that can be judged reach 10, 5, and 2 molecules under each of the three
conditions, **as a sign that the path ran, and as no result:** the reads are a small
part of a sample of development data.
"""

from __future__ import annotations

import argparse
import csv
import importlib.util
import json
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[4]
SCORE = REPO / "docs/dev/truth-sets/tan-2016/score.py"
LINE = "rehearsal"


def scoring_script():
    spec = importlib.util.spec_from_file_location("tan_2016_score", SCORE)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def check(
    lines: Path, support: Path, conditions: Path, shared: Path, junctions: str, revision: str
) -> dict:
    score = scoring_script()
    with open(lines, newline="") as handle:
        rows = [row for row in csv.DictReader(handle, delimiter="\t") if row["line"] == LINE]
    if len(rows) != 1 or rows[0]["state"] != score.USABLE:
        raise SystemExit(f"{lines}: the line {LINE} is not there once with a usable run")
    found = score.line_of(support, conditions, shared, LINE, rows[0]["runs_used"])
    if found.settings["junction_table_sha256"] != junctions.lower():
        raise SystemExit(
            f"the junction table of the rehearsal has the SHA-256 "
            f"{found.settings['junction_table_sha256']}, and not {junctions}"
        )
    if found.settings["code_revision"] != revision:
        raise SystemExit(
            f"the rehearsal was made with the code revision "
            f"{found.settings['code_revision']!r}, and not {revision!r}"
        )
    beside = support / LINE / f"{LINE}.genome_evidence.summary.json"
    groups = json.loads(beside.read_text())["reads_by_read_group"]
    without = [run for run in rows[0]["runs_used"].split(";") if run not in groups]
    if without:
        raise SystemExit(f"{beside}: no read of {', '.join(without)} is in the evidence")
    judged = [
        counts
        for place, counts in found.under.items()
        if found.by_place[place]["junction_informative"] != "no"
    ]
    return {
        "line": LINE,
        "runs": rows[0]["runs_used"].split(";"),
        "the_scoring_script_reads_the_line": True,
        "rule_version": score.RULE_VERSION,
        "primary_condition": score.PRIMARY_CONDITION,
        "code_revision": found.settings["code_revision"],
        "introns_in_the_table": len(found.under),
        "introns_with_a_molecule_at_another_gene": sum(
            int(row["at_another_gene"]) > 0 for row in found.shared.values()
        ),
        "introns_reaching": {
            condition: {
                str(cutoff): sum(counts[condition] >= cutoff for counts in judged)
                for cutoff in score.CUTOFFS
            }
            for condition in score.CONDITIONS
        },
        "sha256_of_what_was_read": found.read,
    }


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--lines", type=Path, required=True)
    parser.add_argument("--support", type=Path, required=True)
    parser.add_argument("--conditions", type=Path, required=True)
    parser.add_argument("--shared", type=Path, required=True)
    parser.add_argument("--junctions-sha256", required=True)
    parser.add_argument("--revision", required=True)
    parser.add_argument("--out", type=Path, required=True)
    options = parser.parse_args()
    found = check(
        options.lines,
        options.support,
        options.conditions,
        options.shared,
        options.junctions_sha256,
        options.revision,
    )
    options.out.write_text(json.dumps(found, indent=2) + "\n")
    print(
        f"the scoring script reads the line of the rehearsal: {found['introns_in_the_table']} "
        "introns",
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
