#!/usr/bin/env python3
"""The files that the freeze record of the test on Tan et al. 2016 binds, with their
SHA-256 (``freeze-files.sha256``, in the format of ``sha256sum``).

    python freeze_files.py --check      # every file is the one of the manifest
    python freeze_files.py --write      # write the manifest again, before the freeze only

The files are named here and not in the manifest alone, so that a file of the package
that is added later is missing from the manifest and not passed over:

- the package (``src/retrodetector/*.py``) and ``pyproject.toml``,
- the two scripts beside the package that the scored run counts with
  (``docs/dev/benchmarks/aligned_at_junction.py`` and ``between_genes.py``),
- everything in this folder but the manifest: the events, the runs, the junctions, the
  rule, the scoring script, the freeze record, and this script,
- the three tables of the preflight that the scored run reads (run report 008),
- the specification of the scored run and its scripts.

``--check`` ends with an error when a file has another checksum, when a file that
belongs to the list is not in the manifest, or when the manifest names a file that does
not belong to it. **After the freeze the manifest is not written again.** A change of
one of these files before the scored run ends the freeze, and is a decision of Rhyker
and the review agent, not a repair.
"""

from __future__ import annotations

import argparse
import hashlib
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
MANIFEST = HERE / "freeze-files.sha256"
SPECIFICATION = "docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md"


def bound() -> list[str]:
    """The files that the freeze binds, as paths from the top of the repository."""
    found = ["pyproject.toml", SPECIFICATION]
    found += [f"docs/dev/benchmarks/{name}.py" for name in ("aligned_at_junction", "between_genes")]
    found += [
        f"docs/dev/run-reports/008/{name}.tsv"
        for name in ("preflight.lines", "preflight.runs", "left-on-cluster")
    ]
    for folder, pattern in (
        ("src/retrodetector", "*.py"),
        ("docs/dev/truth-sets/tan-2016", "*"),
        ("docs/dev/run-specs/019", "*"),
    ):
        found += [
            path.relative_to(REPO).as_posix()
            for path in (REPO / folder).glob(pattern)
            if path.is_file() and path != MANIFEST
        ]
    return sorted(found)


def digest(name: str) -> str:
    return hashlib.sha256((REPO / name).read_bytes()).hexdigest()


def problems() -> list[str]:
    """What is wrong between the manifest and the files, one line for each."""
    if not MANIFEST.exists():
        return [f"{MANIFEST.name} is missing"]
    said: dict[str, str] = {}
    for line in MANIFEST.read_text().splitlines():
        checksum, _, name = line.partition("  ")
        if len(checksum) != 64 or not name or name in said:
            return [f"{MANIFEST.name}: not a line of sha256sum, or a file twice: {line!r}"]
        said[name] = checksum
    names = bound()
    wrong = [
        f"{name}: belongs to the freeze and is not in the manifest"
        for name in names
        if name not in said
    ]
    wrong += [
        f"{name}: is in the manifest and does not belong to the freeze"
        for name in said
        if name not in names
    ]
    wrong += [
        f"{name}: has the SHA-256 {digest(name)}, and the manifest says {said[name]}"
        for name in names
        if name in said and digest(name) != said[name]
    ]
    return wrong


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    action = parser.add_mutually_exclusive_group(required=True)
    action.add_argument("--check", action="store_true")
    action.add_argument("--write", action="store_true")
    options = parser.parse_args()
    if options.write:
        MANIFEST.write_text("".join(f"{digest(name)}  {name}\n" for name in bound()))
        print(f"{MANIFEST.name}: {len(bound())} files", file=sys.stderr)
        return 0
    wrong = problems()
    for line in wrong:
        print(line, file=sys.stderr)
    if wrong:
        print("The files are not those of the freeze record.", file=sys.stderr)
        return 1
    print(f"{len(bound())} files, as in the manifest", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
