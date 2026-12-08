#!/usr/bin/env python3
"""Check that the aligner shows a second copy of half a flank, for run 004.

    python flank_rival_check.py WORK_DIRECTORY

``locus_alleles.py`` judges a place only when each flank lies once in an assembly. It
can see a second placement only if minimap2 writes it. This script makes a flank of 500
bases, an assembly that holds the flank once, and a second copy of 260 of its bases on
another contig. It aligns the flank with the options of the specification, and again
without ``-P``, and prints what minimap2 wrote each time. ``minimap2`` must be on the
PATH. It needs Python 3.10 and nothing else.

Expected with minimap2 2.31: two alignments with ``-P`` (the flank on ``first`` and the
second copy on ``second``), and one without it. The script exits with an error if the
options of the specification do not show the second copy.
"""

from __future__ import annotations

import json
import random
import subprocess
import sys
from pathlib import Path

WITH_EVERY_CHAIN = ("-a", "--eqx", "-x", "asm20", "-s", "100", "-P")
WITHOUT = ("-a", "--eqx", "-x", "asm20", "-s", "100", "-N", "20")


def alignments(options: tuple[str, ...], assembly: Path, flank: Path) -> list[str]:
    done = subprocess.run(
        ["minimap2", *options, str(assembly), str(flank)],
        capture_output=True,
        text=True,
        check=False,
    )
    if done.returncode:
        raise SystemExit(f"minimap2 failed:\n{done.stderr}")
    records = [line.split("\t") for line in done.stdout.splitlines() if not line.startswith("@")]
    return sorted(f"{r[2]}:{r[3]}:{r[5]}" for r in records if not int(r[1]) & 4)


def main() -> int:
    if len(sys.argv) != 2:
        raise SystemExit(__doc__.split("\n\n")[1])
    work = Path(sys.argv[1])
    work.mkdir(parents=True, exist_ok=True)
    generator = random.Random(4)

    def bases(length: int) -> str:
        return "".join(generator.choice("ACGT") for _ in range(length))

    flank = bases(500)
    first = bases(3000) + flank + bases(3000)
    second = bases(2000) + flank[120:380] + bases(2000)
    (work / "flank.fa").write_text(f">flank\n{flank}\n")
    (work / "assembly.fa").write_text(f">first\n{first}\n>second\n{second}\n")
    version = subprocess.run(["minimap2", "--version"], capture_output=True, text=True, check=False)
    result = {
        "minimap2": version.stdout.strip(),
        "with_every_chain": alignments(WITH_EVERY_CHAIN, work / "assembly.fa", work / "flank.fa"),
        "without": alignments(WITHOUT, work / "assembly.fa", work / "flank.fa"),
    }
    print(json.dumps(result, indent=2))
    contigs = [record.split(":")[0] for record in result["with_every_chain"]]
    if contigs != ["first", "second"]:
        raise SystemExit("the options of the specification do not show the second copy")
    return 0


if __name__ == "__main__":
    sys.exit(main())
