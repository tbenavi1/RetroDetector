#!/usr/bin/env python3
"""The files that the freeze record of the test on Tan et al. 2016 binds, with their
SHA-256 (``freeze-files.sha256``, in the format of ``sha256sum``).

    python freeze_files.py --check      # every file is the one of the manifest
    python freeze_files.py --signed     # and the record is signed for a reviewed commit
    python freeze_files.py --write      # write the manifest again, before the freeze only

The files are named here and not in the manifest alone, so that a file of the package
that is added later is missing from the manifest and not passed over:

- the package (``src/retrodetector/*.py``) and ``pyproject.toml``,
- the two scripts beside the package that the scored run counts with
  (``docs/dev/benchmarks/aligned_at_junction.py`` and ``between_genes.py``),
- everything in this folder but the manifest: the events, the runs, the junctions, the
  rule, the scoring script, the freeze record, and this script,
- the three tables of the preflight that the scored run reads (run report 008), and
  the checksums of the downloads of run 001, which name the two files of ISO1 that the
  rehearsal reads,
- the specification of the scored run and its scripts.

``--check`` ends with an error when a file has another checksum, when a file that
belongs to the list is not in the manifest, or when the manifest names a file that does
not belong to it. That says that the files and the manifest agree with each other. It
does not say that they are the files that were reviewed.

**``--signed`` says that.** The freeze record is signed by one line, in a pull request
of its own:

    **Status: frozen on 14 December 2026, with the code of commit <40 hex digits>.**

The commit is the one of ``dev`` that the review agent reviewed (R). ``--signed`` ends
with an error unless

- the record has exactly one status line, and it is that line,
- R is a commit of this repository and an ancestor of the checkout,
- the files that the freeze binds are the same list at R and in the checkout, and
  every one of them but the record has the content that it has at R,
- the record at R was the draft, and differs from the record now in its status line
  and in nothing else,
- the manifest differs from the manifest at R in the line of the record and in nothing
  else,
- and ``--check`` holds.

So a scorer that was changed after the review, with the manifest written again to
match, is found. The first job of the scored run runs ``--signed``, and the job scripts
are given the commit of the run by the message that starts it, and do not read it from
the checkout. **After the freeze the manifest is not written again.** A change of
one of these files before the scored run ends the freeze, and is a decision of Rhyker
and the review agent, not a repair.
"""

from __future__ import annotations

import argparse
import hashlib
import re
import subprocess
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[3]
MANIFEST = HERE / "freeze-files.sha256"
RECORD = HERE / "freeze-record.md"
# the manifest by its path from the top of the repository: the one file of the folder
# that is not bound
MANIFEST_NAME = "docs/dev/truth-sets/tan-2016/freeze-files.sha256"
STATUS = "**Status: "
SIGNED = re.compile(
    r"\*\*Status: frozen on (\d{1,2} [A-Z][a-z]+ \d{4}), with the code of commit "
    r"([0-9a-f]{40})\.\*\*"
)
FIXED = (
    "pyproject.toml",
    "docs/dev/benchmarks/aligned_at_junction.py",
    "docs/dev/benchmarks/between_genes.py",
    "docs/dev/run-reports/001/provenance/inputs/downloads.sha256",
    "docs/dev/run-reports/008/preflight.lines.tsv",
    "docs/dev/run-reports/008/preflight.runs.tsv",
    "docs/dev/run-reports/008/left-on-cluster.tsv",
)
# folders of which every file is bound, or every file with one ending
FOLDERS = (
    ("src/retrodetector", ".py"),
    ("docs/dev/truth-sets/tan-2016", ""),
    ("docs/dev/run-specs/019", ""),
)
SPECIFICATION = "docs/dev/run-specs/019-the-scored-run-on-the-lines-of-tan-2016.md"


def belongs(name: str) -> bool:
    """Whether a file, by its path from the top of the repository, is bound."""
    if name in FIXED or name == SPECIFICATION:
        return True
    if name == MANIFEST_NAME:
        return False
    folder, _, last = name.rpartition("/")
    return any(folder == bound_folder and last.endswith(ending) for bound_folder, ending in FOLDERS)


def bound() -> list[str]:
    """The files that the freeze binds, as paths from the top of the repository."""
    found = [*FIXED, SPECIFICATION]
    for folder, _ in FOLDERS:
        found += [
            path.relative_to(REPO).as_posix()
            for path in (REPO / folder).iterdir()
            if path.is_file() and belongs(path.relative_to(REPO).as_posix())
        ]
    return sorted(found)


def git(*arguments: str) -> subprocess.CompletedProcess:
    return subprocess.run(["git", "-C", str(REPO), *arguments], capture_output=True, text=True)


def status_lines(text: str) -> list[str]:
    return [line for line in text.splitlines() if line.startswith(STATUS)]


def without_status(text: str) -> list[str]:
    return [line for line in text.splitlines() if not line.startswith(STATUS)]


def signing_problems() -> list[str]:
    """What is wrong with the signing of the record, one line for each. Empty when the
    record is signed for a commit at which the bound files were what they are now."""
    record = RECORD.relative_to(REPO).as_posix()
    manifest = MANIFEST_NAME
    now = RECORD.read_text()
    said = status_lines(now)
    match = SIGNED.fullmatch(said[0]) if len(said) == 1 else None
    if match is None:
        return [
            f"{RECORD.name}: not signed. It must have exactly one status line, and that "
            f"line must be: **Status: frozen on <date>, with the code of commit <commit>.** "
            f"It has: {said!r}"
        ]
    reviewed = match.group(2)
    if git("cat-file", "-e", f"{reviewed}^{{commit}}").returncode != 0:
        return [f"{reviewed} is no commit of this repository"]
    if git("merge-base", "--is-ancestor", reviewed, "HEAD").returncode != 0:
        return [f"the reviewed commit {reviewed} is no ancestor of the checkout"]
    listed = git("ls-tree", "-r", "--name-only", reviewed)
    if listed.returncode != 0:
        return [f"the files of {reviewed} cannot be listed: {listed.stderr.strip()}"]
    then = sorted(name for name in listed.stdout.splitlines() if belongs(name))
    wrong = [
        f"{name}: bound now, and not a file of {reviewed}" for name in bound() if name not in then
    ]
    wrong += [
        f"{name}: a bound file of {reviewed}, and not there now"
        for name in then
        if name not in bound()
    ]
    for name in bound():
        if name == record or name not in then:
            continue
        at_review = git("rev-parse", f"{reviewed}:{name}").stdout.strip()
        in_checkout = git("hash-object", str(REPO / name)).stdout.strip()
        if not at_review or at_review != in_checkout:
            wrong.append(f"{name}: is not the file of the reviewed commit {reviewed}")
    before = git("show", f"{reviewed}:{record}")
    if before.returncode != 0:
        wrong.append(f"{record}: is no file of {reviewed}")
    else:
        drafts = status_lines(before.stdout)
        if len(drafts) != 1 or not drafts[0].startswith(STATUS + "draft"):
            wrong.append(f"{record}: was no draft at {reviewed}: {drafts!r}")
        if without_status(before.stdout) != without_status(now):
            wrong.append(
                f"{record}: differs from the draft of {reviewed} in more than its status line"
            )
    listed_then = git("show", f"{reviewed}:{manifest}")
    if listed_then.returncode != 0 or not MANIFEST.exists():
        wrong.append(f"{manifest}: is no file of {reviewed}, or is not there now")
    else:
        other = [
            [line for line in text.splitlines() if not line.endswith("  " + record)]
            for text in (listed_then.stdout, MANIFEST.read_text())
        ]
        if other[0] != other[1]:
            wrong.append(
                f"{manifest}: differs from that of {reviewed} in more than the line of the record"
            )
    return wrong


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
    action.add_argument("--signed", action="store_true")
    action.add_argument("--write", action="store_true")
    options = parser.parse_args()
    if options.write:
        MANIFEST.write_text("".join(f"{digest(name)}  {name}\n" for name in bound()))
        print(f"{MANIFEST.name}: {len(bound())} files", file=sys.stderr)
        return 0
    wrong = (signing_problems() if options.signed else []) + problems()
    for line in wrong:
        print(line, file=sys.stderr)
    if wrong:
        print("The files are not those of the freeze record.", file=sys.stderr)
        return 1
    if options.signed:
        print(status_lines(RECORD.read_text())[0], file=sys.stderr)
        print("the bound files are those of the reviewed commit", file=sys.stderr)
    print(f"{len(bound())} files, as in the manifest", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
